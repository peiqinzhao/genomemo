"""genotype_sites must never turn "no record" into "normal" without callable evidence.

All data here is synthetic; no real genotype belongs in tests.
"""

import duckdb
import pytest

from genomemo.genotype import Site, genotype_sites


@pytest.fixture
def con():
    c = duckdb.connect()
    c.execute(
        """CREATE TABLE calls (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gt VARCHAR,
               zygosity VARCHAR, dosage TINYINT, phased BOOLEAN, dp INTEGER, gq INTEGER, vaf FLOAT, filter VARCHAR)"""
    )
    c.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    c.executemany(
        "INSERT INTO calls VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("S1", "chr1", 100, "A", "G", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 200, "C", "T", "1/1", "hom", 2, False, 30, 99, 1.0, "PASS"),
            ("S1", "chr1", 300, "G", "A", "0/1", "het", 1, False, 4, 10, 0.5, "LowQual"),
            ("S1", "chr1", 400, "T", "C", "1/.", "het_alt", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 400, "T", "G", "./1", "het_alt", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 500, "ACGT", "A", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 5000, "A", "T", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),
            ("S2", "chr1", 100, "A", "G", "1/1", "hom", 2, False, 30, 99, 1.0, "PASS"),
        ],
    )
    c.execute("INSERT INTO callable VALUES ('S1', 'chr1', 1, 1000)")
    return c


def one(con, sample, chrom, pos, ref, alt):
    return genotype_sites(con, sample, [Site(chrom, pos, ref, alt)])[0]


def test_carried_het_and_hom(con):
    het = one(con, "S1", "chr1", 100, "A", "G")
    assert (het["status"], het["genotype"], het["dosage"], het["confident"]) == ("het", "A/G", 1, True)
    hom = one(con, "S1", "chr1", 200, "C", "T")
    assert (hom["status"], hom["genotype"], hom["dosage"]) == ("hom", "T/T", 2)


def test_absent_but_callable_is_hom_ref(con):
    r = one(con, "S1", "chr1", 150, "G", "A")
    assert (r["status"], r["genotype"], r["dosage"], r["confident"]) == ("hom_ref", "G/G", 0, True)


def test_absent_and_not_callable_is_unknown(con):
    r = one(con, "S1", "chr1", 2000, "G", "A")
    assert r["status"] == "unknown" and r["dosage"] is None and not r["confident"]
    assert "outside the callable regions" in r["notes"][0]


def test_sample_without_callable_data_is_unknown(con):
    r = one(con, "S2", "chr1", 150, "G", "A")
    assert r["status"] == "unknown" and r["in_callable"] is None
    assert "no callable-region information" in r["notes"][0]


def test_low_quality_call_is_not_confident(con):
    r = one(con, "S1", "chr1", 300, "G", "A")
    assert r["status"] == "het" and not r["confident"]
    assert any("FILTER" in n for n in r["notes"]) and any("GQ" in n for n in r["notes"])


def test_carried_call_outside_callable_is_flagged(con):
    r = one(con, "S1", "chr1", 5000, "A", "T")
    assert r["status"] == "het" and not r["confident"]


def test_other_allele_at_the_site(con):
    r = one(con, "S1", "chr1", 100, "A", "T")
    assert r["status"] == "other_allele" and r["dosage"] == 0
    assert "A>G" in r["notes"][0]


def test_two_different_alts_is_het_alt_not_het(con):
    r = one(con, "S1", "chr1", 400, "T", "C")
    assert r["status"] == "het_alt" and r["genotype"] == "C/other"
    assert any("T>G" in n for n in r["notes"])


def test_site_inside_a_deletion_is_not_reference(con):
    # chr1:502 lies within the ACGT>A deletion starting at 500
    r = one(con, "S1", "chr1", 502, "G", "A")
    assert r["status"] == "other_allele"


def test_order_is_preserved(con):
    sites = [Site("chr1", 200, "C", "T", "b"), Site("chr1", 100, "A", "G", "a"), Site("chr1", 150, "G", "A", "c")]
    assert [r["site_id"] for r in genotype_sites(con, "S1", sites)] == ["b", "a", "c"]
