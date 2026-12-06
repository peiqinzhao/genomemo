"""The query that turns split VCF records into rows of `calls`. Made-up records only."""

import duckdb

from genomemo.ingest.sample import calls_query

CHROMS = "['chr1', 'chrX']"


def run(rows, **kw):
    con = duckdb.connect()
    con.execute(
        "CREATE TEMP TABLE raw (chrom VARCHAR, pos INTEGER, id VARCHAR, ref VARCHAR, alt VARCHAR, qual FLOAT, "
        "filter VARCHAR, gt VARCHAR, ps BIGINT, dp INTEGER, gq INTEGER, ad VARCHAR)"
    )
    con.executemany("INSERT INTO raw VALUES (?, ?, NULL, ?, ?, ?, ?, ?, NULL, ?, ?, ?)", rows)
    cur = con.execute(calls_query(CHROMS, **kw))
    cols = [d[0] for d in cur.description]
    return [dict(zip(cols, r)) for r in cur.fetchall()]


def test_zygosity_follows_the_genotype():
    rows = run([
        ("chr1", 100, "A", "G", 50.0, "PASS", "0/1", 30, 99, "15,15"),
        ("chr1", 200, "A", "G", 50.0, "PASS", "1|1", 30, 99, "0,30"),
        ("chr1", 300, "A", "G", 50.0, "PASS", "1/.", 30, 99, "0,15"),  # the other allele is another ALT
        ("chr1", 400, "A", "G", 50.0, "PASS", "0/0", 30, 99, "30,0"),  # not carried: no row
        ("chrX", 500, "A", "G", 50.0, "PASS", "1", 15, 40, "0,15"),
    ])  # fmt: skip
    assert [(r["pos"], r["zygosity"], r["dosage"], r["phased"]) for r in rows] == [
        (100, "het", 1, False), (200, "hom", 2, True), (300, "het_alt", 1, False), (500, "hemi", 1, False)]  # fmt: skip
    assert rows[0]["vaf"] == 0.5


def test_an_allele_reported_twice_is_kept_once():
    # The same allele from two callers: the record that passed its filters wins, whatever the order.
    twice = [
        ("chr1", 100, "A", "T", 44.8, "TargetedConflict", "1|1", 14, 32, "0,14"),
        ("chr1", 100, "A", "T", 150.0, None, "1/1", None, 126, None),  # FILTER '.' reads as PASS
    ]
    for rows in (twice, twice[::-1]):
        out = run(rows)
        assert [(r["filter"], r["gq"], r["gt"]) for r in out] == [("PASS", 126, "1/1")]
    # Both filtered: the higher genotype quality.
    out = run([("chr1", 100, "A", "T", 10.0, "LowQual", "0/1", 8, 12, "4,4"),
               ("chr1", 100, "A", "T", 10.0, "LowQual", "0/1", 9, 30, "4,5")])  # fmt: skip
    assert [r["gq"] for r in out] == [30]
    # Two different alleles at one position are two rows.
    out = run([("chr1", 100, "A", "T", 50.0, "PASS", "1/.", 30, 99, "0,15"),
               ("chr1", 100, "A", "C", 50.0, "PASS", "./1", 30, 99, "0,15")])  # fmt: skip
    assert sorted(r["alt"] for r in out) == ["C", "T"]
    assert len(run(twice, dedupe=False)) == 2
