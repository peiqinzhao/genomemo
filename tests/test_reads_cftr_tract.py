"""CFTR's 5T tract counted in the reads (`reads/cftr_tract.py`), on synthetic reads built from the public GRCh38
sequence around the tract; no person's data."""

import shutil
from collections import Counter

import duckdb
import pytest

from genomemo.config import REF_FASTA
from genomemo.reads import cftr_tract as m

# GRCh38 chr7:117,548,564-117,548,593 and 117,548,648-117,548,677, either side of the two anchors
LEFT_FLANK = "GCATCTATTGAAAATATCTGACAAACTCAT"
RIGHT_FLANK = "GGGAATTATTTGAGAAAGCAAAACAAAACA"


def tract(tg: int, t: int) -> str:
    return "TG" * tg + "T" * t


def read(tg: int = 11, t: int = 7, between: str | None = None, left: str = m.LEFT_ANCHOR, right: str = m.RIGHT_ANCHOR) -> str:
    """A read across the tract: reference flanks, the two anchors, and the bases between them."""
    return LEFT_FLANK + left + (tract(tg, t) if between is None else between) + right + RIGHT_FLANK


def frags(*alleles_n: tuple[str, int]) -> Counter:
    return Counter(dict(alleles_n))


# --- one read ----------------------------------------------------------------------------------------------------


def test_the_reference_read_gives_the_reference_allele():
    assert m.LEFT_ANCHOR + m.REF_TRACT + m.RIGHT_ANCHOR in read()
    assert m.parse_sequence(read()) == m.REF_ALLELE == "TG11-T7"
    assert m.parse_sequence(read(12, 5)) == "TG12-T5"
    assert m.parse_sequence(read(13, 5)) == "TG13-T5"


def test_one_mismatch_in_an_anchor_is_allowed_and_two_are_not():
    one = "CTTTTATTTTTGT"  # last base of the left anchor changed
    two = "CTTTTATTTTAGT"
    assert m.parse_sequence(read(11, 5, left=one)) == "TG11-T5"
    assert m.parse_sequence(read(11, 5, left=two)) is None
    assert m.parse_sequence(read(11, 5, right="AACAGGGATTTC")) == "TG11-T5"


def test_a_read_that_does_not_span_both_anchors_says_nothing():
    full = read(12, 5)
    cut = full.index(m.RIGHT_ANCHOR) + 5  # ends inside the right anchor
    assert m.parse_sequence(full[:cut]) is None
    assert m.parse_sequence(full[full.index(m.LEFT_ANCHOR) + 3:]) is None


def test_the_gap_between_the_anchors_must_be_10_to_60_bases():
    assert m.parse_sequence(read(between=tract(4, 2))) == "TG4-T2"  # 10 bases
    assert m.parse_sequence(read(between=tract(4, 1))) is None  # 9
    assert m.parse_sequence(read(between=tract(25, 10))) == "TG25-T10"  # 60
    assert m.parse_sequence(read(between=tract(25, 11))) is None  # 61


def test_an_anchor_found_twice_is_not_read():
    doubled = LEFT_FLANK + m.LEFT_ANCHOR + "A" + m.LEFT_ANCHOR + tract(11, 7) + m.RIGHT_ANCHOR + RIGHT_FLANK
    assert m.parse_sequence(doubled) is None


def test_other_shapes_are_other_with_their_bases():
    assert m.parse_sequence(read(between="TGTGTGGGTGTGTGTTTTTTT")) == "other:TGTGTGGGTGTGTGTTTTTTT"  # GG inside
    assert m.parse_sequence(read(between="TTTTTTTGTGTGTGTGTG")) == "other:TTTTTTTGTGTGTGTGTG"  # Ts first
    assert m.parse_sequence(read(between="TGTGTGTGTGTGTGTGTGTG")) == "other:TGTGTGTGTGTGTGTGTGTG"  # no T run


def test_records_are_filtered_by_kind_placement_and_mapping_quality():
    seq = read(12, 5)
    assert m.read_observation(99, "chr7", 60, seq) == "TG12-T5"
    assert m.read_observation(99 | 0x400, "chr7", 60, seq) is None  # duplicate
    assert m.read_observation(99 | 0x100, "chr7", 60, seq) is None  # secondary
    assert m.read_observation(99 | 0x800, "chr7", 60, seq) is None  # supplementary
    assert m.read_observation(99 | 0x200, "chr7", 60, seq) is None  # QC-failed
    assert m.read_observation(99, "chr20", 60, seq) is None  # a paralogous copy elsewhere
    assert m.read_observation(99, "chr7", 19, seq) is None and m.read_observation(99, "chr7", 20, seq) == "TG12-T5"


def test_the_two_reads_of_a_fragment_count_once_and_disagreeing_ones_not_at_all():
    recs = [
        ("a", 99, "chr7", 60, read(12, 5)), ("a", 147, "chr7", 60, read(12, 5)),  # one fragment, both reads agree
        ("b", 99, "chr7", 60, read(11, 7)), ("b", 147, "chr7", 60, read(12, 5)),  # disagree: not used
        ("c", 99, "chr7", 60, read(11, 7)), ("c", 147, "chr7", 60, "ACGT" * 30),  # only one read spans
        ("d", 99, "chr7", 60, read(between="TGTGGGTGTGTTTTTT")), ("d", 147, "chr7", 60, read(between="TGTGGGTGTGTTTTTT")),
        ("e", 99, "chr7", 60, read(between="TGTGGGTGTGTTTTTT")), ("e", 147, "chr7", 60, read(between="TGTGCCTGTGTTTTTT")),
        ("f", 99, "chr7", 5, read(11, 7)),  # low mapping quality: counted as such, not used
    ]  # fmt: skip
    counts, reads = m.fragments(recs)
    assert counts == Counter({"TG12-T5": 1, "TG11-T7": 1, m.OTHER: 1, m.CONFLICT: 2})
    assert reads == {"spanning": 9, "low_mapq": 1}


def test_sam_lines_are_parsed_and_the_header_skipped():
    lines = ["@HD\tVN:1.6", f"q1\t99\tchr7\t117548560\t60\t150M\t=\t117548700\t300\t{read(12, 5)}\t*"]
    assert list(m.parse_sam(lines)) == [("q1", 99, "chr7", 60, read(12, 5))]


# --- the genotype ------------------------------------------------------------------------------------------------


def test_a_homozygote_and_a_heterozygote_are_called():
    hom = m.call(frags(("TG11-T7", 20)))
    assert (hom["status"], hom["pair"], hom["lod"]) == ("called", ["TG11-T7", "TG11-T7"], None)  # one candidate
    het = m.call(frags(("TG11-T7", 10), ("TG12-T5", 9)))
    assert (het["status"], het["pair"]) == ("called", ["TG11-T7", "TG12-T5"]) and het["lod"] >= m.MIN_LOD
    # a homozygote with one stutter read: still a homozygote
    stutter = m.call(frags(("TG11-T7", 19), ("TG11-T6", 1)))
    assert stutter["pair"] == ["TG11-T7", "TG11-T7"] and stutter["second"] == ["TG11-T6", "TG11-T7"]


def test_two_alleles_of_equal_length_are_told_apart():
    # TG11-T7 and TG12-T5 are both 29 bases: the count of TG and T, not the length, separates them
    assert len(tract(11, 7)) == len(tract(12, 5))
    got = m.call(frags(("TG11-T7", 12), ("TG12-T5", 11)))
    assert got["pair"] == ["TG11-T7", "TG12-T5"]
    assert m.call(frags(("TG12-T5", 20)))["pair"] == ["TG12-T5", "TG12-T5"]


def test_alleles_are_sorted_by_their_counts():
    assert m.sort_alleles(["TG13-T5", "TG9-T7", "TG11-T7"]) == ["TG9-T7", "TG11-T7", "TG13-T5"]


def test_too_few_fragments_is_no_call():
    got = m.call(frags(("TG11-T7", 7)))
    assert (got["status"], got["reasons"], got["pair"]) == ("no_call", ["few_fragments"], None)
    assert m.call(frags(("TG11-T7", 8)))["status"] == "called"


def test_many_unparsed_fragments_is_no_call():
    got = m.call(frags(("TG11-T7", 12), (m.OTHER, 4)))  # 4 of 16 = 25%
    assert (got["status"], got["reasons"]) == ("no_call", ["unparsed_fragments"])
    assert m.call(frags(("TG11-T7", 13), (m.OTHER, 4)))["status"] == "called"  # 4 of 17: below 25%
    assert m.call(frags(("TG11-T7", 8), (m.OTHER, 3)))["status"] == "called"  # 3: below 4


def test_a_close_alternative_is_no_call_and_the_margin_is_2():
    # 9 of one allele, 1 of a one-TG neighbour: a homozygote with stutter and a heterozygote are about equally likely
    near = m.call(frags(("TG11-T7", 9), ("TG12-T7", 1)))
    assert (near["status"], near["reasons"], near["pair"]) == ("no_call", ["close_alternative"], None)
    assert 0 < near["lod"] < m.MIN_LOD and near["second"] == ["TG11-T7", "TG12-T7"]
    # an even split of two very different alleles: a wide margin, called
    wide = m.call(frags(("TG11-T7", 10), ("TG13-T5", 10)))
    assert wide["status"] == "called" and wide["lod"] > m.MIN_LOD
    # two fragments of an allele no error explains are enough beside 12 of the other: just above the margin
    edge = m.call(frags(("TG11-T7", 12), ("TG12-T5", 2)))
    assert edge["status"] == "called" and m.MIN_LOD <= edge["lod"] < 2.5


def test_the_margin_itself_decides(monkeypatch):
    counts = frags(("TG11-T7", 10), ("TG12-T5", 10))
    lod = m.call(counts)["lod"]
    monkeypatch.setattr(m, "MIN_LOD", lod)
    assert m.call(counts)["status"] == "called"  # at the margin: called
    monkeypatch.setattr(m, "MIN_LOD", lod + 1e-9)
    assert m.call(counts)["reasons"] == ["close_alternative"]


def test_the_error_model():
    keep = 1 - 0.005 - 0.01 - 0.03
    assert m.p_observed("TG11-T7", "TG11-T7") == pytest.approx(keep)
    assert m.p_observed("TG11-T6", "TG11-T7") == pytest.approx(0.0025)
    assert m.p_observed("TG12-T7", "TG11-T7") == pytest.approx(0.005)
    assert m.p_observed("TG12-T6", "TG11-T7") == pytest.approx(0.0006)
    assert m.p_observed("TG11-T9", "TG11-T7") == pytest.approx(0.0006)


# --- the list's entries ------------------------------------------------------------------------------------------


def test_the_list_s_three_cftr_entries_are_read_from_their_own_forms():
    from genomemo import mild

    got = m.entry_alleles(mild.load_panel(lang="zh"))
    assert sorted(got.values()) == ["TG11-T5", "TG12-T5", "TG13-T5"]
    assert all(e.startswith("cftr_") for e in got)  # no GJB2 entry
    assert m.allele_of_records([("chr7", 117548630, "T", "G")]) == "TG12-T5"
    assert m.allele_of_records([("chr7", 117548629, "T", "TG"), ("chr7", 117548630, "T", "TG")]) == "TG13-T5"
    assert m.allele_of_records([("chr7", 117548628, "GTT", "G")]) == "TG11-T5"
    assert m.allele_of_records([("chr7", 117548629, "T", "TG")]) == "TG12-T6"  # one of the two alone
    assert m.allele_of_records([("chr7", 117548630, "A", "G")]) is None  # REF is not the reference's


# --- the row -----------------------------------------------------------------------------------------------------

BY_ALLELE = {"TG11-T5": "cftr_tg11_5t", "TG12-T5": "cftr_tg12_5t", "TG13-T5": "cftr_tg13_5t"}


def test_a_called_row_names_the_listed_alleles_and_stores_an_unlisted_short_t():
    row = m.assess(frags(("TG11-T7", 10), ("TG12-T5", 9)), {"spanning": 30, "low_mapq": 0}, BY_ALLELE)
    assert set(row) == {c for c, _ in m.SCHEMA} - {"panel_version", "aligner", "method", "method_version"}
    assert (row["status"], row["alleles"], row["five_t_copies"], row["unlisted_short_t"]) == (
        "called", ["TG11-T7", "TG12-T5"], 1, False)
    assert row["listed"] == [{"entry": "cftr_tg12_5t", "allele": "TG12-T5", "copies": 1}]
    assert row["not_assessed"] == list(m.NOT_ASSESSED) and len(row["not_assessed"]) == 4
    two = m.assess(frags(("TG12-T5", 20)), None, BY_ALLELE)
    assert two["listed"] == [{"entry": "cftr_tg12_5t", "allele": "TG12-T5", "copies": 2}] and two["five_t_copies"] == 2
    short = m.assess(frags(("TG10-T5", 10), ("TG11-T7", 10)), None, BY_ALLELE)  # 5T, but no listed entry
    assert (short["listed"], short["five_t_copies"], short["unlisted_short_t"]) == ([], 1, True)


def test_a_no_call_row_carries_no_alleles_and_still_says_what_was_not_assessed():
    row = m.assess(frags(("TG12-T5", 3)), {"spanning": 4, "low_mapq": 2}, BY_ALLELE)
    assert (row["status"], row["reasons"], row["alleles"], row["listed"]) == ("no_call", ["few_fragments"], [], [])
    assert row["five_t_copies"] is None and row["unlisted_short_t"] is None
    assert "low_mapq_reads" in row["flags"] and row["not_assessed"] == list(m.NOT_ASSESSED)
    refused = m.refused("reference_mismatch")
    assert (refused["status"], refused["reasons"], refused["alleles"]) == ("no_call", ["reference_mismatch"], [])


def test_the_row_round_trips_through_the_lake(monkeypatch, tmp_path):
    monkeypatch.setattr(m, "LAKE", tmp_path)
    row = m.assess(frags(("TG11-T7", 10), ("TG12-T5", 9), (m.OTHER, 1)), {"spanning": 25, "low_mapq": 1}, BY_ALLELE)
    row.update(panel_version="v", aligner="synthetic", method=m.METHOD, method_version=m.METHOD_VERSION)
    out = m.write_table("SYNTH", row)
    assert out.parent == tmp_path / m.TABLE / "sample=SYNTH"
    back = duckdb.connect().execute(f"SELECT status, alleles, listed, counts, flags, lod FROM '{out}'").fetchone()
    assert back[0] == "called" and back[1] == ["TG11-T7", "TG12-T5"]
    assert back[2] == [{"entry": "cftr_tg12_5t", "allele": "TG12-T5", "copies": 1}]
    assert back[3] == [{"allele": "TG11-T7", "n": 10}, {"allele": "TG12-T5", "n": 9}]
    assert "other_shapes" in back[4] and "low_mapq_reads" in back[4] and back[5] >= m.MIN_LOD
    no = m.write_table("SYNTH", m.refused("no_chr7") | {"panel_version": "v", "aligner": None, "method": m.METHOD,
                                                        "method_version": m.METHOD_VERSION})  # fmt: skip
    assert duckdb.connect().execute(f"SELECT status, alleles FROM '{no}'").fetchone() == ("no_call", [])


def test_a_sample_without_reads_is_refused(tmp_path):
    from genomemo.config import Sample

    sample = Sample(id="SYNTH", label="synthetic", sex="male", role=None, vcf=tmp_path / "x.vcf.gz",
                    callable_bed=None, mother=None, father=None, notes=None, cram=None)  # fmt: skip
    with pytest.raises(ValueError, match="no `cram`"):
        m.build_cftr_tract(sample)


# --- the variant view --------------------------------------------------------------------------------------------


def test_a_look_up_inside_the_tract_says_what_the_reads_counted():
    con = duckdb.connect()
    assert m.site_note(con, "S", "chr7", 117548630, "T") is None  # the step never ran
    con.execute("CREATE TABLE cftr_tract (sample VARCHAR, status VARCHAR, reasons VARCHAR[], alleles VARCHAR[], n_fragments INTEGER)")
    con.execute("INSERT INTO cftr_tract VALUES ('S', 'called', [], ['TG11-T7', 'TG12-T5'], 20), ('N', 'no_call', ['few_fragments'], [], 4)")
    note = m.site_note(con, "S", "chr7", 117548630, "T")
    assert note["status"] == "called" and "TG11-T7/TG12-T5" in note["text"]
    assert m.site_note(con, "S", "chr7", 117548605, "A") is None  # outside the tract
    assert m.site_note(con, "S", "chr7", 117548606, "AT") is not None  # its REF reaches into it
    missing = m.site_note(con, "N", "chr7", 117548628, "GTT")
    # the reason is said in plain words, never as its code
    assert missing["status"] == "no_call" and "少于 8 个片段" in missing["text"] and "few_fragments" not in missing["text"]
    assert m.site_note(con, "other", "chr7", 117548630, "T") is None


@pytest.mark.skipif(not REF_FASTA.exists() or shutil.which("samtools") is None, reason="needs the GRCh38 FASTA and samtools")
def test_the_variant_view_and_the_site_command_carry_the_note(tmp_path, monkeypatch, capsys):
    import json

    import synthetic_lake
    from fastapi.testclient import TestClient

    from genomemo import api, cli
    from genomemo.genotype import Site

    root = synthetic_lake.use(synthetic_lake.build(tmp_path / "data"), monkeypatch)
    monkeypatch.setattr(m, "LAKE", root / "lake")
    row = m.assess(frags(("TG11-T7", 10), ("TG12-T5", 10)), None, BY_ALLELE)
    m.write_table("S1", {**row, "panel_version": "v", "aligner": "synthetic", "method": m.METHOD,
                         "method_version": m.METHOD_VERSION})  # fmt: skip
    web = TestClient(api.app, base_url="http://127.0.0.1:8765")
    (g,) = web.get("/api/samples/S1/variant?chrom=chr7&pos=117548630&ref=T&alt=G").json()["genotypes"]
    assert g["tract"]["status"] == "called" and "TG11-T7/TG12-T5" in g["tract"]["text"]
    (g,) = web.get("/api/samples/S1/variant?chrom=chr7&pos=117548600&ref=T&alt=C").json()["genotypes"]  # left anchor
    assert g.get("tract") is None
    cli._report_sites([Site("chr7", 117548630, "T", "G")], "S1", True)
    (got,) = json.loads(capsys.readouterr().out)["genotypes"]
    assert got["tract"]["alleles"] == ["TG11-T7", "TG12-T5"] and got["status"] == "unknown"  # the status is untouched
