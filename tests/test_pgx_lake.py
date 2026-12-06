"""Checks on real PharmCAT results in the lake (skipped when `genomemo pgx run` has not been run).
Nothing here hard-codes a genotype: every expectation is derived from the samples' own data."""

from __future__ import annotations

import re

import pytest

from genomemo import db
from genomemo.config import load_samples


@pytest.fixture(scope="module")
def con():
    c = db.connect()
    if "pgx_genes" not in db.lake_datasets():
        pytest.skip("no pgx tables in the lake")
    return c


def _samples(con) -> list[str]:
    return [r[0] for r in con.execute("SELECT DISTINCT sample FROM pgx_genes ORDER BY 1").fetchall()]


def test_filled_positions_reach_pharmcat_as_reference(con) -> None:
    bad = con.execute(
        """
        SELECT sample, chrom, pos, pharmcat_input_gt FROM pgx_positions
        WHERE status = 'ref_callable'
          AND (NOT in_pharmcat_input OR NOT list_bool_and(
                 [a = split_part(ref, ',', 1) for a in regexp_split_to_array(pharmcat_input_gt, '[/|]')]))
        """
    ).fetchall()
    assert bad == []


def test_uncallable_positions_stay_missing_and_are_listed(con) -> None:
    leaked = con.execute(
        "SELECT sample, chrom, pos FROM pgx_positions WHERE status LIKE 'missing%' AND in_pharmcat_input"
    ).fetchall()
    assert leaked == []
    # Every position PharmCAT reports missing for a gene it matches is listed in pgx_genes.
    unlisted = con.execute(
        """
        SELECT p.sample, p.gene, p.chrom, p.pos FROM pgx_positions p
        JOIN pgx_genes g ON g.sample = p.sample AND g.gene = p.gene
        WHERE p.pharmcat_missing
          AND NOT list_contains(g.missing_positions, coalesce(p.rsid, p.chrom || ':' || p.pos))
        """
    ).fetchall()
    assert unlisted == []


def test_no_fill_outside_callable(con) -> None:
    assert con.execute(
        "SELECT count(*) FROM pgx_positions WHERE status = 'ref_callable' AND NOT callable"
    ).fetchone()[0] == 0


def test_genes_without_contig_data_are_not_called(con) -> None:
    for sample in _samples(con):
        has_x = con.execute(
            "SELECT count(*) > 0 FROM callable WHERE sample = ? AND chrom = 'chrX'", [sample]
        ).fetchone()[0]
        status = dict(con.execute("SELECT gene, status FROM pgx_genes WHERE sample = ?", [sample]).fetchall())
        source = dict(con.execute("SELECT gene, call_source FROM pgx_genes WHERE sample = ?", [sample]).fetchall())
        if not has_x:
            assert status["G6PD"] == "not_called", sample
        for gene in ("MT-RNR1", "HLA-A", "HLA-B", "CYP2D6"):  # never called from a VCF; only an outside call
            assert status[gene] == "not_called" or source[gene] == "OUTSIDE", (sample, gene)


def test_cyp2d6_from_the_reads_reaches_pharmcat_only_when_called(con) -> None:
    """pgx_genes has a CYP2D6 call only where `genomemo reads cyp2d6` stored a `called` result, and it is
    that result in PharmCAT's names (when the two were run in that order)."""
    if "cyp2d6" not in db.lake_datasets():
        pytest.skip("no cyp2d6 table in the lake")
    from genomemo.pgx.pharmcat import find_bundle
    from genomemo.reads.cyp2d6 import pharmcat_names, to_pharmcat

    known = pharmcat_names(find_bundle().jar)
    rows = con.execute(
        """
        SELECT g.sample, g.status, g.call_source, g.diplotype, c.status, c.diplotype
        FROM pgx_genes g LEFT JOIN cyp2d6 c USING (sample) WHERE g.gene = 'CYP2D6'
        """
    ).fetchall()
    for sample, status, source, dip, reads_status, reads_dip in rows:
        if source == "OUTSIDE":
            assert reads_status == "called", sample
            passed = to_pharmcat(reads_dip, known)[0]
            assert passed and sorted(dip.split("/")) == sorted(passed.split("/")), sample  # PharmCAT may reorder
        if reads_status is not None and reads_status != "called":
            assert status == "not_called", sample


def test_trio_consistency(con) -> None:
    """Child's diplotype = one haplotype from each parent; child's genotype at each position =
    one allele from each parent (positions PharmCAT read in all three)."""
    samples = load_samples()
    done = set(_samples(con))
    trios = [(s.id, s.father, s.mother) for s in samples.values()
             if s.father and s.mother and {s.id, s.father, s.mother} <= done]  # fmt: skip
    if not trios:
        pytest.skip("no complete trio in pgx tables")
    for child, father, mother in trios:
        rows = con.execute(
            "SELECT gene, sample, status, haplotype1, haplotype2 FROM pgx_genes WHERE sample IN (?, ?, ?)",
            [child, father, mother],
        ).fetchall()
        by_gene: dict[str, dict] = {}
        for gene, s, st, h1, h2 in rows:
            by_gene.setdefault(gene, {})[s] = (st, h1, h2)
        problems = []
        for gene, d in by_gene.items():
            if len(d) < 3 or any(d[s][0] not in ("called", "incomplete") for s in d):
                continue
            a, b = d[child][1], d[child][2]
            f, m = set(d[father][1:]), set(d[mother][1:])
            if not ((a in f and b in m) or (b in f and a in m)):
                problems.append(gene)
        assert problems == [], f"{child}: diplotype not explained by parents: {problems}"

        calls = con.execute(
            """
            SELECT chrom, pos, sample, pharmcat_call FROM pgx_positions
            WHERE sample IN (?, ?, ?) AND pharmcat_call IS NOT NULL
            """,
            [child, father, mother],
        ).fetchall()
        by_pos: dict[tuple, dict] = {}
        for chrom, pos, s, call in calls:
            by_pos.setdefault((chrom, pos), {})[s] = re.split(r"[/|]", call)
        bad = []
        for key, d in by_pos.items():
            if len(d) == 3 and len(d[child]) == 2:
                x, y = d[child]
                if not ((x in d[father] and y in d[mother]) or (y in d[father] and x in d[mother])):
                    bad.append(key)
        assert bad == [], f"{child}: Mendelian inconsistencies at {bad[:5]}"
