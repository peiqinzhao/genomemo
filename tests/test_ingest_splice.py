"""SpliceAI predictions (genomemo.ingest.splice): where an allele sits, reading SpliceAI's output, the masked score,
and the incremental lake table, on synthetic data. SpliceAI itself is never run here: a stand-in returns made-up
scores."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import duckdb
import pytest
import synthetic_lake

from genomemo.ingest import splice
from genomemo.ingest.splice import (
    Transcript,
    locate,
    parse_output,
    scores_row,
    spliceai_nearest_boundary,
)


def tx(strand: str = "+", exons=((101, 200), (301, 400), (1001, 1100)), cds=None) -> Transcript:
    """A synthetic transcript; coding over every exon unless `cds` is given."""
    return Transcript("ENSTX1", "GENEX", "ENSGX1", "chr1", strand, exons[0][0], exons[-1][1], list(exons),
                      list(exons if cds is None else cds))  # fmt: skip


def region(t: Transcript, pos: int, ref: str = "A", alt: str = "G") -> tuple:
    r = locate(t, pos, ref, alt)
    return r["region"], r["junction_distance"], r["junction_side"]


# --------------------------------------------------------------------------- regions (Walker et al. 2023)


@pytest.mark.parametrize("pos, expected", [
    (200, ("donor_region", 1, "donor")),      # last exonic base before the intron
    (198, ("donor_region", 3, "donor")),      # the donor region takes the last three exonic bases
    (197, ("exon", 4, "donor")),
    (201, ("canonical", 1, "donor")),         # +1
    (202, ("canonical", 2, "donor")),         # +2
    (203, ("donor_region", 3, "donor")),      # +3 to +6
    (206, ("donor_region", 6, "donor")),
    (207, ("intron_near", 7, "donor")),
    (299, ("canonical", 2, "acceptor")),      # -2
    (298, ("acceptor_region", 3, "acceptor")),
    (281, ("acceptor_region", 20, "acceptor")),  # -3 to -20
    (280, ("intron_near", 21, "acceptor")),
    (301, ("acceptor_region", 1, "acceptor")),   # first exonic base after the intron
    (302, ("exon", 2, "acceptor")),
    (450, ("intron_near", 50, "donor")),      # 50 bases: still inside the window SpliceAI looks at
    (451, ("intron_far", 51, "donor")),
    (700, ("intron_far", 300, "donor")),
    (101, ("exon", 100, "donor")),            # the transcript's own start is not a splice junction
    (50, ("outside_transcript", None, None)),
])  # fmt: skip
def test_regions_on_the_plus_strand(pos, expected):
    assert region(tx("+"), pos) == expected


@pytest.mark.parametrize("pos, expected", [
    (200, ("acceptor_region", 1, "acceptor")),  # on the minus strand the right end of an exon faces an acceptor
    (199, ("exon", 2, "acceptor")),
    (201, ("canonical", 1, "acceptor")),
    (205, ("acceptor_region", 5, "acceptor")),
    (298, ("donor_region", 3, "donor")),
    (294, ("intron_near", 7, "donor")),
    (301, ("donor_region", 1, "donor")),
    (303, ("donor_region", 3, "donor")),
    (304, ("exon", 4, "donor")),
])  # fmt: skip
def test_regions_on_the_minus_strand(pos, expected):
    assert region(tx("-"), pos) == expected


def test_an_indel_takes_the_region_of_the_base_nearest_the_junction():
    t = tx("+")
    assert region(t, 197, "ACGTAC", "A")[0] == "canonical"  # the deletion reaches +1 and +2
    assert region(t, 200, "A", "AT")[0] == "canonical"  # an insertion is judged by its anchor and the next base
    assert region(t, 206, "A", "AT")[:2] == ("donor_region", 6)


def test_a_single_exon_gene_has_no_junction():
    assert region(tx("+", ((101, 900),)), 500)[0] == "single_exon"


def test_exonic_bases_outside_the_coding_sequence_are_their_own_region():
    t = tx("+", cds=((150, 200), (301, 350)))  # 5' UTR 101-149, 3' UTR from 351
    assert region(t, 120)[0] == "exon_noncoding"
    assert region(t, 160)[0] == "exon"
    assert region(t, 360)[0] == "exon_noncoding"
    assert region(t, 1050)[0] == "exon_noncoding"  # an exon with no coding base at all
    assert region(t, 1001)[0] == "acceptor_region"  # the junction regions are kept whether coding or not
    assert locate(t, 360, "A", "G")["in_cds"] is False and locate(t, 160, "A", "G")["in_cds"] is True
    assert locate(t, 349, "ACGT", "A")["region"] == "exon"  # an indel takes its most junction-near, coding base
    assert region(Transcript("T", "G", "GI", "chr1", "+", 101, 1100, [(101, 200), (301, 400)]), 150)[0] == "exon_noncoding"


@pytest.mark.parametrize("region_name, scored", [
    ("donor_region", True), ("acceptor_region", True), ("exon", True), ("intron_near", True),
    ("canonical", False),  # the loss-of-function rule's
    ("intron_far", False), ("exon_noncoding", False), ("single_exon", False), ("outside_transcript", False),
])  # fmt: skip
def test_the_scope_is_what_the_measurements_support(region_name, scored):
    assert splice.in_scope(region_name) is scored
    assert set(splice.SCORED_REGIONS) | set(splice.NOT_SCORED_REGIONS) | set(splice.LOF_RULE_REGIONS) == set(splice.REGION_ORDER)


def test_a_row_outside_the_scope_is_never_read_even_when_the_table_holds_it():
    con = duckdb.connect()
    rows = con.execute(f"""
        SELECT region, in_cds FROM (VALUES ('exon', true), ('exon', false), ('exon', NULL), ('donor_region', false),
          ('acceptor_region', NULL), ('intron_near', false), ('intron_far', false), ('exon_noncoding', false),
          ('canonical', false), ('single_exon', true)) s(region, in_cds)
        WHERE {splice.scope_sql("s")} ORDER BY ALL""").fetchall()  # fmt: skip
    assert rows == [("acceptor_region", None), ("donor_region", False), ("exon", True), ("intron_near", False)]


def test_scope_counts_count_each_allele_once_by_its_best_region():
    t1, t2 = tx("+"), tx("-")
    a, b, c, d = ("chr1", 1, "A", "G"), ("chr1", 2, "A", "G"), ("chr1", 3, "A", "G"), ("chr1", 4, "A", "G")
    found = [(a, t1, 0.0, "intron_far"), (a, t2, 0.0, "intron_near"),  # in scope on one transcript: in scope
             (b, t1, 0.0, "intron_far"), (b, t2, 0.0, "exon_noncoding"),  # not assessed, by the junction-nearer region
             (c, t1, 0.0, "canonical"), (d, t1, 0.0, "outside_transcript")]
    out = splice.scope_counts(found)
    assert (out["n_rare_alleles"], out["n_in_scope"], out["n_canonical_left_to_lof_rule"]) == (4, 1, 1)
    assert out["not_assessed_by_region"] == {"intron_far": 0, "exon_noncoding": 1, "single_exon": 0,
                                             "outside_transcript": 1}  # fmt: skip


def test_the_masking_boundary_is_spliceais_nearest_exon_end_upstream_on_a_tie():
    t = tx("+", ((101, 200), (300, 400)))
    assert spliceai_nearest_boundary(t, 250) == -50  # 200 and 300 are both 50 away
    assert spliceai_nearest_boundary(t, 290) == 10


# --------------------------------------------------------------------------- SpliceAI output


VCF = """##fileformat=VCFv4.2
##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv9.9.9 variant annotation. Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t250\t.\tA\tG\t.\t.\tSpliceAI=G|ENSTX1|0.01|0.00|0.62|0.10|-3|12|5|-50,G|ENSTX2|0.00|0.00|0.00|0.00|0|0|0|0
chr1\t260\t.\tAC\tGT\t.\t.\tSpliceAI=GT|ENSTX1|.|.|.|.|.|.|.|.
chr1\t270\t.\tA\tT\t.\t.\t.
"""


def test_spliceai_output_is_read_per_allele_and_transcript(tmp_path):
    p = tmp_path / "out.vcf"
    p.write_text(VCF)
    version, out = parse_output(p)
    assert version == "9.9.9"
    first = out[("chr1", 250, "A", "G")]
    assert [e["transcript_id"] for e in first] == ["ENSTX1", "ENSTX2"]
    assert first[0]["ds"] == [0.01, 0.0, 0.62, 0.1] and first[0]["dp"] == [-3, 12, 5, -50]
    assert out[("chr1", 260, "AC", "GT")] == [{"transcript_id": "ENSTX1", "scored": False}]
    assert out[("chr1", 270, "A", "T")] == []  # no entry at all: SpliceAI skipped it


def test_the_largest_score_and_the_masked_score():
    t = tx("+", ((101, 200), (301, 400)))
    pos = 250  # nearest annotated boundary: 200, i.e. -50
    row = scores_row(t, pos, {"ds": [0.5, 0.3, 0.0, 0.0], "dp": [-50, 10, 0, 0]})
    assert (row["ds_max"], row["ds_max_kind"], row["ds_max_pos"]) == (0.5, "acceptor_gain", 200)
    assert row["ds_max_masked"] == 0.0  # a gain at the annotated junction and a loss away from it count 0
    row = scores_row(t, pos, {"ds": [0.0, 0.4, 0.2, 0.0], "dp": [0, -50, 7, 0]})
    assert (row["ds_max"], row["ds_max_kind"], row["ds_max_masked"]) == (0.4, "acceptor_loss", 0.4)
    assert row["pos_dg"] == 257


def test_the_annotation_file_uses_zero_based_starts(tmp_path):
    p = tmp_path / "ann.txt"
    splice.write_annotation(p, [tx("-")])
    lines = p.read_text().splitlines()
    assert lines[0].startswith("#NAME\tCHROM\tSTRAND")
    assert lines[1] == "ENSTX1\tchr1\t-\t100\t1100\t100,300,1000,\t200,400,1100,"


def test_a_missing_tool_is_reported_not_guessed(tmp_path, monkeypatch):
    monkeypatch.setenv(splice.ENV_TOOL, str(tmp_path / "nowhere" / "spliceai"))
    with pytest.raises(splice.ToolMissing):
        splice.find_tool()
    monkeypatch.delenv(splice.ENV_TOOL)
    monkeypatch.setattr(splice, "TOOLS", tmp_path / "tools")
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(splice.ToolMissing, match="uv venv"):
        splice.find_tool()


# --------------------------------------------------------------------------- the lake table


@pytest.fixture
def lake(tmp_path, monkeypatch):
    """The synthetic lake, with GENEA's canonical transcript (exons 50-120, 190-260, 330-400 on chr1, plus strand; coding
    90-120, 190-260, 330-370) and S1 also carrying a complex indel, a deletion longer than SpliceAI's window, an allele
    in the 3' UTR and one at a canonical +1. Rare in GENEA and in scope: chr1:200 (coding exon), chr1:300 (intron, 30
    bases from the acceptor) and the two indels; out of scope: chr1:390 (exon_noncoding) and chr1:121 (canonical);
    chr1:100 is 3% in WBBC, so not rare."""
    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    lk = root / "lake"
    monkeypatch.setattr(splice, "LAKE", lk)
    monkeypatch.setattr(splice, "TMP", root / "tmp")
    gff = root / "canonical.gff3"
    gff.write_text("".join(f"chr1\tsyn\texon\t{s}\t{e}\t.\t+\t.\tParent=transcript:ENSTSYN1;rank={i}\n"
                           for i, (s, e) in enumerate([(50, 120), (190, 260), (330, 400)], 1)))  # fmt: skip
    monkeypatch.setattr(splice, "CANONICAL_GFF", gff)
    con = duckdb.connect()
    (lk / "transcripts").mkdir()
    con.execute(f"""COPY (SELECT 'ENSTSYN1' AS transcript_id, 'ENSGSYN1' AS gene_id, 'chr1' AS chrom, '+' AS strand,
                         50 AS start_pos, 400 AS end_pos) TO '{lk / 'transcripts' / 'part.parquet'}' (FORMAT parquet)""")
    con.execute(f"""COPY (SELECT * FROM (VALUES ('ENSTSYN1', 'chr1', 90, 120), ('ENSTSYN1', 'chr1', 190, 260),
                                                ('ENSTSYN1', 'chr1', 330, 370)) t(transcript_id, chrom, start_pos, end_pos))
                    TO '{lk / 'cds' / 'part.parquet'}' (FORMAT parquet)""")  # fmt: skip
    long_ref = "A" * 101
    con.execute(f"""
        CREATE TABLE allc AS
        SELECT * EXCLUDE (sample), sample FROM read_parquet('{lk}/calls/*/*.parquet', hive_partitioning=true)
        UNION ALL BY NAME
        SELECT * FROM (VALUES
          ('chr1', 255, 'AC', 'GT', 'mnv', '0/1', 'het', 1::TINYINT, false, NULL::BIGINT, 50.0::FLOAT, 'PASS', 30, 99, 15, 15, 0.5::FLOAT, NULL, true, 'S1'),
          ('chr1', 340, '{long_ref}', 'A', 'del', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1'),
          ('chr1', 390, 'G', 'T', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1'),
          ('chr1', 121, 'G', 'A', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, true, 'S1')
        ) t(chrom, pos, ref, alt, vtype, gt, zygosity, dosage, phased, ps, qual, filter, dp, gq, ad_ref, ad_alt, vaf, vcf_id, in_callable, sample)
        """)  # fmt: skip
    shutil.rmtree(lk / "calls")
    con.execute(f"COPY (SELECT * FROM allc) TO '{lk / 'calls'}' (FORMAT parquet, PARTITION_BY (sample))")
    con.close()
    monkeypatch.setattr(splice, "find_tool", lambda: Path("spliceai"))
    monkeypatch.setattr(splice, "tool_version", lambda tool: "9.9.9")
    return root


class StandIn:
    """Plays SpliceAI: made-up entries per allele; `fail` alleles come back as SpliceAI errors."""

    def __init__(self, scores: dict, fail=(), version="9.9.9"):
        self.scores, self.fail, self.version, self.sent = scores, set(fail), version, []

    def __call__(self, alleles, annotation, work, *, tool, n_jobs, distance=50, batch=250, on_batch=None, log=print):
        assert Path(annotation).read_text().count("ENSTSYN1") == 1
        self.sent += list(alleles)
        for a in alleles:
            if a in self.fail:
                on_batch([a], {}, self.version, {a})
            else:
                ds, dp = self.scores[a]
                on_batch([a], {a: [{"transcript_id": "ENSTSYN1", "scored": True, "ds": ds, "dp": dp}]}, self.version, set())
        return {"version": self.version, "seconds": 0.0, "n_alleles": len(alleles), "n_batches_rerun": 0,
                "n_alleles_failed": len(self.fail & set(alleles))}  # fmt: skip


EXON, INTRON = ("chr1", 200, "C", "T"), ("chr1", 300, "G", "A")
SCORES = {EXON: ([0.0, 0.0, 0.62, 0.05], [3, -10, 5, 60]), INTRON: ([0.31, 0.0, 0.0, 0.0], [10, 0, 0, 0])}


def table(root):
    con = duckdb.connect()
    return con.execute(f"""SELECT pos, status, not_scored_reason, ds_max, ds_max_kind, ds_max_pos, region, junction_distance,
                                  junction_side, tool_version, max_distance
                           FROM read_parquet('{root}/lake/splice_pred/*.parquet') ORDER BY pos""").fetchall()  # fmt: skip


def test_ingest_scores_rare_alleles_in_disease_genes_and_is_incremental(lake, monkeypatch):
    first = StandIn(SCORES, fail={INTRON})
    monkeypatch.setattr(splice, "run_spliceai", first)
    out = splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    # chr1:100 is too common; the two indels are not sent; the UTR and canonical-site alleles are out of scope
    assert sorted(first.sent) == [EXON, INTRON]
    rows = {r[0]: r for r in table(lake)}
    assert set(rows) == {200, 255, 300, 340}  # nothing out of scope is written either
    assert rows[200][1:7] == ("scored", None, pytest.approx(0.62), "donor_gain", 205, "exon")
    assert rows[300][1:3] == ("not_scored", "tool_error")  # never a low score
    assert rows[255][1:3] == ("not_scored", "complex_indel")
    assert rows[340][1:3] == ("not_scored", "deletion_too_long")
    assert out["n_target_alleles"] == 4 and out["not_scored_by_reason"]["tool_error"] == 1
    assert out["scope"] == {"n_rare_alleles": 6, "n_in_scope": 4, "n_canonical_left_to_lof_rule": 1,
                            "not_assessed_by_region": {"intron_far": 0, "exon_noncoding": 1, "single_exon": 0,
                                                       "outside_transcript": 0}}  # fmt: skip
    assert out["scored_regions"] == ["donor_region", "acceptor_region", "exon", "intron_near"]
    meta = json.loads((lake / "lake" / "_meta" / "splice_pred.json").read_text())
    assert meta["version"].startswith("SpliceAI 9.9.9")

    second = StandIn(SCORES)
    monkeypatch.setattr(splice, "run_spliceai", second)
    splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    assert second.sent == [INTRON]  # only the allele SpliceAI failed on is sent again
    rows = {r[0]: r for r in table(lake)}
    assert len(table(lake)) == 4
    assert rows[300][1:4] == ("scored", None, pytest.approx(0.31))
    assert rows[300][6:9] == ("intron_near", 30, "acceptor")

    third = StandIn(SCORES)
    monkeypatch.setattr(splice, "run_spliceai", third)
    splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    assert third.sent == []  # nothing new

    monkeypatch.setattr(splice, "tool_version", lambda tool: "9.9.10")
    fourth = StandIn(SCORES, version="9.9.10")
    monkeypatch.setattr(splice, "run_spliceai", fourth)
    splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    assert sorted(fourth.sent) == [EXON, INTRON]  # another tool version: everything is scored again
    assert {r[9] for r in table(lake)} == {"9.9.10"}


def test_rows_outside_the_scope_are_removed_and_an_older_table_is_scored_again(lake, monkeypatch):
    monkeypatch.setattr(splice, "run_spliceai", StandIn(SCORES))
    splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    d = lake / "lake" / "splice_pred"
    con = duckdb.connect()
    # A row written under a wider rule (a deep intronic allele) is dropped on the next run and never sent again.
    con.execute(f"""COPY (SELECT * REPLACE (391 AS pos, 'intron_far' AS region) FROM read_parquet('{d}/*.parquet')
                          WHERE pos = 200) TO '{d / 'part-wider.parquet'}' (FORMAT parquet)""")  # fmt: skip
    again = StandIn(SCORES)
    monkeypatch.setattr(splice, "run_spliceai", again)
    splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    assert again.sent == [] and {r[0] for r in table(lake)} == {200, 255, 300, 340}
    # A table without in_cds predates the scope rule: which exonic rows were coding cannot be told, so all is redone.
    con.execute(f"COPY (SELECT * EXCLUDE (in_cds) FROM read_parquet('{d}/*.parquet')) TO '{lake / 'old.parquet'}' (FORMAT parquet)")
    shutil.rmtree(d)
    d.mkdir()
    shutil.move(lake / "old.parquet", d / "part-old.parquet")
    redo = StandIn(SCORES)
    monkeypatch.setattr(splice, "run_spliceai", redo)
    splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    assert sorted(redo.sent) == [EXON, INTRON]
    assert con.execute(f"SELECT count(*) FROM read_parquet('{d}/*.parquet') WHERE in_cds IS NOT NULL").fetchone()[0] == 4


def test_the_leads_count_what_lies_outside_the_scope_as_not_assessed_by_region(lake, monkeypatch):
    from genomemo import candidates, db

    con = db.connect()
    assert candidates.splice_coverage(con, "S1")["assessed"] is False  # never run: not assessed at all
    con.close()
    monkeypatch.setattr(splice, "run_spliceai", StandIn(SCORES, fail={INTRON}))
    splice.ingest_splice(n_jobs=1, log=lambda *a: None)
    con = db.connect()
    cov = candidates.splice_coverage(con, "S1")
    assert (cov["assessed"], cov["n_rare_alleles_in_disease_genes"], cov["n_in_scope"]) == (True, 6, 4)
    assert cov["not_assessed_by_region"] == {"intron_far": 0, "exon_noncoding": 1, "single_exon": 0, "outside_transcript": 0}
    assert cov["n_canonical_left_to_lof_rule"] == 1
    assert (cov["n_scored"], cov["n_not_scored"], cov["n_not_in_table"]) == (1, 3, 0)
    assert cov["not_scored_by_reason"] == {"tool_error": 1, "complex_indel": 1, "deletion_too_long": 1}
    con.close()
    d = lake / "lake" / "splice_pred"
    con = duckdb.connect()
    con.execute(f"COPY (SELECT * EXCLUDE (in_cds) FROM read_parquet('{d}/*.parquet')) TO '{lake / 'old.parquet'}' (FORMAT parquet)")
    con.close()
    shutil.rmtree(d)
    d.mkdir()
    shutil.move(lake / "old.parquet", d / "part-old.parquet")
    con = db.connect()
    cov = candidates.splice_coverage(con, "S1")
    assert cov["assessed"] is False and "predates the scope rule" in cov["reason"]
    assert candidates.gather_splice(con, "S1") == []


def test_a_version_the_tool_reports_differently_stops_the_run(lake, monkeypatch):
    monkeypatch.setattr(splice, "run_spliceai", StandIn(SCORES, version="1.0.0"))
    with pytest.raises(RuntimeError, match="reported version"):
        splice.ingest_splice(n_jobs=1, log=lambda *a: None)


# --------------------------------------------------------------------------- the pipeline step


def test_the_pipeline_scores_after_the_frequencies_and_before_the_leads_when_spliceai_is_installed(tmp_path, monkeypatch, capsys):
    from genomemo import cli, config

    sample = config.Sample(id="S1", label="S1", sex=None, role=None, vcf=tmp_path / "s.vcf.gz",
                           callable_bed=tmp_path / "s.bed", mother=None, father=None, notes=None)  # fmt: skip
    monkeypatch.setattr(cli, "get_sample", lambda _id: sample)
    ran: list[str] = []
    monkeypatch.setattr(cli, "_run_steps", lambda steps: ran.extend(" ".join(args) for _, args in steps))
    monkeypatch.setattr(splice, "find_tool", lambda: Path("spliceai"))
    cli.pipeline("S1")
    assert ran.index("ingest freq") < ran.index("ingest splice")
    if "candidates" in cli.MOUNTED:
        assert ran.index("ingest splice") < ran.index("candidates run S1")
    ran.clear()
    cli.pipeline("S1", skip_shared=True)  # shared by every sample, like the other annotations
    assert "ingest splice" not in ran

    def missing() -> Path:
        raise splice.ToolMissing("SpliceAI was not found. Install it ...")

    monkeypatch.setattr(splice, "find_tool", missing)
    ran.clear()
    cli.pipeline("S1")
    assert "ingest splice" not in ran  # the leads still run: splicing then reads "not assessed"
    assert "candidates run S1" in ran or "candidates" not in cli.MOUNTED
    assert "splice predictions: skipped" in capsys.readouterr().out
