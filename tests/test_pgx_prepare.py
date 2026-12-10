"""The fill rule on synthetic data: a PGx position becomes an explicit 0/0 only when it has no
record, no overlapping variant, and its whole REF span is callable. Positions and alleles here
are invented; no real genotype is involved."""

from __future__ import annotations

import shutil
import subprocess

import duckdb
import pytest

from genomemo.config import Sample
from genomemo.pgx.prepare import FILL_FLAG, FILL_WEAK_FLAG, decide, write_input_vcf

CALLS_COLS = (
    "sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gt VARCHAR, zygosity VARCHAR, "
    "dosage TINYINT, phased BOOLEAN, dp INTEGER, gq INTEGER, vaf FLOAT, filter VARCHAR"
)


@pytest.fixture()
def con() -> duckdb.DuckDBPyConnection:
    c = duckdb.connect()
    c.execute("CREATE MACRO chrom_rank(c) AS list_position(['chr1', 'chr2', 'chrX'], c)")
    c.execute(f"CREATE TABLE calls ({CALLS_COLS})")
    c.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    # S1: callable [50, 250] and [350, 501] and [590, 900]; S2 has no callable data at all.
    c.execute("INSERT INTO callable VALUES ('S1','chr1',50,250), ('S1','chr1',350,501), ('S1','chr1',590,900)")
    c.execute(
        "INSERT INTO calls VALUES "
        "('S1','chr1',400,'G','A','0/1','het',1,false,30,60,0.5,'PASS'),"
        "('S1','chr1',598,'ACGT','A','0/1','het',1,false,30,60,0.5,'PASS'),"
        "('S2','chr1',400,'G','A','0/1','het',1,false,30,60,0.5,'PASS')"
    )
    c.execute(
        """
        CREATE TEMP TABLE pgx_pos AS SELECT * FROM (VALUES
          ('chr1', 100, 100, 'A', 'G',   'rs1', 'G1', false),  -- no record, callable        -> ref_fill
          ('chr1', 300, 300, 'C', 'T',   'rs2', 'G1', false),  -- no record, in a gap        -> missing_not_callable
          ('chr1', 400, 400, 'G', 'A',   'rs3', 'G1', false),  -- carried                    -> carried
          ('chr1', 500, 502, 'TGA', 'T', NULL,  'G1', false),  -- REF span leaves callable   -> missing_not_callable
          ('chr1', 600, 600, 'C', 'T',   'rs5', 'G2', false),  -- inside a sample deletion   -> other_record
          ('chr1', 700, 700, 'G', 'A',   'rs6', 'G2', false),  -- raw ./. record, not in calls -> other_record
          ('chr1', 800, 800, 'A', 'C,T', 'rs7', 'G2', false)   -- multi-allelic, callable    -> ref_fill
        ) t(chrom, pos, end_pos, ref, alt, rsid, gene, is_poi)
        """
    )
    c.execute(
        """
        CREATE TEMP TABLE pgx_allele AS SELECT * FROM (VALUES
          ('chr1',100,'A','G'), ('chr1',300,'C','T'), ('chr1',400,'G','A'), ('chr1',500,'TGA','T'),
          ('chr1',600,'C','T'), ('chr1',700,'G','A'), ('chr1',800,'A','C'), ('chr1',800,'A','T')
        ) t(chrom, pos, ref, alt)
        """
    )
    c.execute(
        """
        CREATE TEMP TABLE sample_rec AS SELECT * FROM (VALUES
          ('raw', 'chr1', 400, 'G', 'A', 'PASS', '0/1'),
          ('raw', 'chr1', 598, 'ACGT', 'A', 'PASS', '0/1'),
          ('raw', 'chr1', 700, 'G', 'A', 'PASS', './.')
        ) t(form, chrom, pos, ref, alt, filter, gt)
        """
    )
    return c


def _states(con: duckdb.DuckDBPyConnection) -> dict[int, str]:
    return dict(con.execute("SELECT pos, input_state FROM pgx_input").fetchall())


def test_fill_rule(con: duckdb.DuckDBPyConnection) -> None:
    out = decide(con, "S1")
    assert out["has_callable"] is True
    assert _states(con) == {
        100: "ref_fill",
        300: "missing_not_callable",
        400: "carried",
        500: "missing_not_callable",
        600: "other_record",
        700: "other_record",
        800: "ref_fill",
    }


def test_no_callable_data_means_no_fills(con: duckdb.DuckDBPyConnection) -> None:
    out = decide(con, "S2")
    assert out["has_callable"] is False
    states = _states(con)
    assert "ref_fill" not in states.values()
    assert states[400] == "carried"
    assert states[100] == "missing_no_callable_data"


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
def test_fill_records_copy_pharmcat_alleles(con: duckdb.DuckDBPyConnection, tmp_path) -> None:
    decide(con, "S1")
    records = tmp_path / "records.vcf"
    records.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t400\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n"
        "chr1\t598\t.\tACGT\tA\t.\tPASS\t.\tGT\t0/1\n"
        "chr1\t700\t.\tG\tA\t.\tPASS\t.\tGT\t./.\n"
    )
    gz = tmp_path / "records.vcf.gz"
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(gz), str(records)], check=True)
    subprocess.run(["bcftools", "index", "-t", str(gz)], check=True)
    sample = Sample("S1", "S1", None, None, gz, None, None, None, None)
    out = tmp_path / "input.vcf.gz"
    assert write_input_vcf(con, sample, gz, out, tmp_path) == 2
    body = subprocess.run(
        ["bcftools", "query", "-f", "%POS\\t%REF\\t%ALT\\t%INFO/" + FILL_FLAG + "\\t[%GT]\\n", str(out)],
        capture_output=True, text=True, check=True,
    ).stdout.splitlines()  # fmt: skip
    assert body == [
        "100\tA\tG\t1\t0/0",
        "400\tG\tA\t.\t0/1",
        "598\tACGT\tA\t.\t0/1",
        "700\tG\tA\t.\t./.",
        "800\tA\tC,T\t1\t0/0",
    ]


# --- a position on bases that are a hint of reference and no more (table callable_weak)


@pytest.fixture()
def weakcon(con: duckdb.DuckDBPyConnection) -> duckdb.DuckDBPyConnection:
    """The gap at 251-349 and the base 502 are weak bases; 600 and 700 too, where a record blocks the fill."""
    con.execute("CREATE TABLE callable_weak (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER, reason VARCHAR)")
    con.execute(
        "INSERT INTO callable_weak VALUES ('S1','chr1',300,300,'low_gq'), ('S1','chr1',502,502,'low_gq'), "
        "('S1','chr1',600,600,'low_gq'), ('S1','chr1',700,700,'low_gq'), ('S2','chr1',100,100,'low_gq')"
    )
    return con


def test_a_hint_of_reference_is_given_to_pharmcat_and_kept_apart(weakcon: duckdb.DuckDBPyConnection) -> None:
    decide(weakcon, "S1")
    assert _states(weakcon) == {
        100: "ref_fill",
        300: "ref_fill_weak",  # no record, a weak base
        400: "carried",
        500: "ref_fill_weak",  # REF span 500-502: callable to 501, then the weak base 502
        600: "other_record",  # a record over the position blocks the fill, weak base or not
        700: "other_record",
        800: "ref_fill",
    }


def test_a_sample_without_callable_data_gets_no_fill_from_weak_bases(weakcon: duckdb.DuckDBPyConnection) -> None:
    decide(weakcon, "S2")
    assert _states(weakcon)[100] == "missing_no_callable_data"


def test_a_span_that_weak_bases_do_not_complete_stays_missing(weakcon: duckdb.DuckDBPyConnection) -> None:
    weakcon.execute("DELETE FROM callable_weak WHERE start_pos = 502")
    decide(weakcon, "S1")
    assert _states(weakcon)[500] == "missing_not_callable"


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
def test_weak_fills_carry_their_own_flag(weakcon: duckdb.DuckDBPyConnection, tmp_path) -> None:
    decide(weakcon, "S1")
    records = tmp_path / "records.vcf"
    records.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t400\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n"
    )
    gz = tmp_path / "records.vcf.gz"
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(gz), str(records)], check=True)
    subprocess.run(["bcftools", "index", "-t", str(gz)], check=True)
    sample = Sample("S1", "S1", None, None, gz, None, None, None, None)
    out = tmp_path / "input.vcf.gz"
    assert write_input_vcf(weakcon, sample, gz, out, tmp_path) == 4
    fmt = "%POS\\t%REF\\t%ALT\\t%INFO/" + FILL_FLAG + "\\t%INFO/" + FILL_WEAK_FLAG + "\\t[%GT]\\n"
    body = subprocess.run(["bcftools", "query", "-f", fmt, str(out)], capture_output=True, text=True, check=True).stdout
    assert body.splitlines() == [
        "100\tA\tG\t1\t.\t0/0",
        "300\tC\tT\t.\t1\t0/0",
        "400\tG\tA\t.\t.\t0/1",
        "500\tTGA\tT\t.\t1\t0/0",
        "800\tA\tC,T\t1\t.\t0/0",
    ]
