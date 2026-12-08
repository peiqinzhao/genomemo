"""Whole-gene deletions from the reads (CYP2A6, GSTM1, GSTT1, UGT2B17): reading samtools depth, the
copy-number fit, the structure notes, the read checks and the status rules.
Synthetic depth only; no sample's copy number appears here."""

from __future__ import annotations

import pytest

from genomemo.reads import genedel as m

DEPTH = m.PANEL_DEPTH


def locus(gene: str) -> m.Locus:
    return next(locus for locus in m.LOCI if locus.gene == gene)


def scan_of(copies: dict[str, float] | None = None, depth: float = DEPTH, *, segments: dict | None = None,
            left: dict | None = None, contigs: list[str] | None = None, mapq_share: float = 0.2,
            alt_reads: dict | None = None, aligner: str = "DRAGEN") -> m.Scan:
    """A scan in which every gene has the copy number given (2 unless said otherwise).

    `segments` overrides one segment's copy number ({"cyp2a6_intergenic": 1}); `left` sets the left control
    side of a gene to another depth; `contigs` restricts which contigs the file has; `mapq_share` is the
    share of a paralog segment's depth that comes from well-mapped reads (0.2 by default, as an ordinary
    file that still holds its ambiguous reads).
    """
    copies = copies or {}
    independent = {"gstm2", "ugt2b15", "cyp2a7", "gstt2b"}  # their copy number is not the gene's
    scan = m.Scan(contigs=list(contigs) if contigs is not None else [], aligner=aligner,
                  alt_reads=dict(alt_reads or {}))  # fmt: skip
    for loc in m.LOCI:
        k = copies.get(loc.gene, 2.0)
        for i, (a, b) in enumerate(loc.controls):
            d = (left or {}).get(loc.gene, depth) if i == 0 else depth
            scan.depth[f"{loc.gene}:control{i}"] = d
            scan.depth_mapq[f"{loc.gene}:control{i}"] = d
        for seg in loc.segments:
            if contigs is not None and seg.contig not in contigs:
                continue
            kk = (segments or {}).get(seg.name, 2.0 if seg.name in independent else k)
            for j, _ in enumerate(seg.parts):
                key = f"{loc.gene}:{seg.name}#{j}"
                if seg.ratio_per_copy:
                    scan.depth[key] = depth * seg.ratio_per_copy * (seg.base_copies + kk)
                    scan.depth_mapq[key] = scan.depth[key]
                else:  # a paralog segment: no calibration, and most of its reads are badly mapped
                    scan.depth[key] = depth
                    scan.depth_mapq[key] = depth * mapq_share
    return scan


def rows_of(scan: m.Scan) -> dict[str, dict]:
    return {r["gene"]: r for r in m.assess(scan)}


# --- reading the depth --------------------------------------------------------------------------


def test_depth_of_a_region_counts_missing_positions_as_zero():
    lines = ["chr1\t100\t10", "chr1\t101\t20", "chr1\t102\t30"]
    assert m.parse_depth(lines, 100, 102) == 20.0
    assert m.parse_depth(lines, 100, 105) == pytest.approx(60 / 6)  # three positions with no read at all
    assert m.parse_depth([], 1, 10) == 0.0


def test_depth_of_a_region_ignores_positions_outside_it():
    lines = ["chr1\t99\t100", "chr1\t100\t10", "chr1\t103\t100"]
    assert m.parse_depth(lines, 100, 101) == pytest.approx(5.0)


def test_every_region_is_a_closed_interval_on_the_bin_grid_and_they_do_not_overlap():
    seen: dict[str, list[tuple[int, int]]] = {}
    for _, contig, a, b in m.regions(None):
        assert a % 500 == 1 and b % 500 == 0, (contig, a, b)
        for x, y in seen.setdefault(contig, []):
            assert b < x or a > y, f"{contig}:{a}-{b} overlaps {x}-{y}"
        seen[contig].append((a, b))


def test_a_file_without_the_alt_contig_is_simply_not_asked_for_it():
    with_alt = {c for _, c, _, _ in m.regions(None)}
    without = {c for _, c, _, _ in m.regions(["chr1", "chr4", "chr19", "chr22"])}
    assert m.GSTT1_ALT in with_alt and m.GSTT1_ALT not in without
    assert {"chr1", "chr4", "chr19", "chr22"} <= without


def test_htslib_never_looks_a_reference_up_online(monkeypatch):
    monkeypatch.setenv("REF_PATH", "https://example.org/%s")
    assert "http" not in m._local_env()["REF_PATH"]
    assert "http" not in m._local_env()["REF_CACHE"]


# --- the copy number ----------------------------------------------------------------------------


def test_two_copies_of_every_gene_is_called_with_nothing_held_against_it():
    rows = rows_of(scan_of())
    assert set(rows) == {"CYP2A6", "GSTM1", "GSTT1", "UGT2B17"}
    for gene, row in rows.items():
        assert row["status"] == "called", (gene, row["reasons"])
        assert row["copies"] == 2
        assert row["deletion_state"] == "two_copies"
        assert row["reasons"] == []
        assert row["quality"] >= m.MIN_QUALITY
        assert row["flags"] == []
        assert row["star_alleles"] == ""  # no deletion allele to name
        assert "no sign of" in row["star_meaning"] or "no sign of the deletion" in row["star_meaning"]


def test_a_gene_missing_from_both_chromosomes_is_called_zero_and_never_worded_as_normal():
    row = rows_of(scan_of({"UGT2B17": 0}))["UGT2B17"]
    assert row["status"] == "called" and row["copies"] == 0
    assert row["deletion_state"] == "both_copies_deleted"
    assert row["star_alleles"] == "*2"
    assert "both chromosomes" in row["star_meaning"]


def test_one_copy_is_called_a_deletion_on_one_chromosome():
    for gene in ("CYP2A6", "GSTM1", "GSTT1", "UGT2B17"):
        row = rows_of(scan_of({gene: 1}))[gene]
        assert row["copies"] == 1 and row["deletion_state"] == "one_copy_deleted"
        assert row["star_alleles"] == locus(gene).star_allele


def test_a_copy_number_between_two_integers_is_not_stated_as_either():
    rows = rows_of(scan_of({"UGT2B17": 1.5}))
    row = rows["UGT2B17"]
    assert row["status"] in ("low_confidence", "no_call")
    if row["status"] == "low_confidence":
        assert "another_copy_number_fits_nearly_as_well" in row["reasons"] or "segments_disagree" in row["reasons"]
    else:
        assert row["copies"] is None


def test_more_than_two_copies_is_a_lead_not_a_result():
    row = rows_of(scan_of({"GSTM1": 3}))["GSTM1"]
    assert row["copies"] == 3 and row["status"] == "low_confidence"
    assert "duplication" in row["flags"]
    assert any("without_truth" in r for r in row["reasons"])
    assert row["deletion_state"] == "more_than_two_copies"


def test_shallow_depth_is_a_no_call_and_carries_no_copy_number():
    row = rows_of(scan_of(depth=m.MIN_DEPTH - 1))["GSTM1"]
    assert row["status"] == "no_call"
    assert row["copies"] is None and row["deletion_state"] is None and row["quality"] is None
    assert "low_depth" in row["reasons"]


def test_control_sides_that_disagree_are_a_no_call_because_there_is_no_reference_left():
    row = rows_of(scan_of(left={"GSTM1": DEPTH * 1.6}))["GSTM1"]
    assert row["status"] == "no_call" and row["copies"] is None
    assert "control_regions_unbalanced" in row["reasons"]
    assert row["control_balance"] == pytest.approx(1.6, abs=0.01)


def test_a_segment_that_no_whole_number_explains_is_a_no_call():
    # the 3' half of UGT2B17 is there twice and the gene body not at all: a partial deletion
    row = rows_of(scan_of({"UGT2B17": 0}, segments={"ugt2b17_3p": 2, "ugt2b17_5p": 2}))["UGT2B17"]
    assert row["status"] == "no_call" and row["copies"] is None
    assert "segments_do_not_fit_a_whole_number_of_copies" in row["reasons"]


def test_segments_that_disagree_a_little_keep_the_call_but_lower_its_confidence():
    seg = locus("UGT2B17").segment("ugt2b17_gene")
    off = 2 - (m.MAX_Z + 1) * max(seg.sd / seg.ratio_per_copy, m.MIN_SIGMA)
    row = rows_of(scan_of(segments={"ugt2b17_gene": off}))["UGT2B17"]
    assert row["status"] == "low_confidence" and row["copies"] == 2
    assert "segments_disagree" in row["reasons"]


def test_one_fitted_segment_off_a_whole_number_is_said_as_such():
    seg = locus("GSTM1").segment("gstm1")
    off = 1 + (m.MAX_Z + 1) * max(seg.sd / seg.ratio_per_copy, m.MIN_SIGMA)
    row = rows_of(scan_of({"GSTM1": off}))["GSTM1"]
    assert row["status"] == "low_confidence" and row["copies"] == 1
    assert row["reasons"] == ["depth_between_whole_numbers"]


def test_the_measured_copy_number_of_each_segment_and_its_distance_are_reported():
    row = rows_of(scan_of({"GSTM1": 1}))["GSTM1"]
    by = dict(zip(row["segments"], row["segment_copies"], strict=True))
    assert by["gstm1"] == pytest.approx(1.0, abs=0.01)
    assert by["gstm2"] == pytest.approx(2.0, abs=0.01)  # the paralog keeps its two copies
    assert by["gstm1_flank_repeat"] is None  # no calibration: only its ratio is given
    ratios = dict(zip(row["segments"], row["segment_ratios"], strict=True))
    assert ratios["gstm1_flank_repeat"] == pytest.approx(1.0, abs=0.01)
    z = dict(zip(row["segments"], row["segment_z"], strict=True))
    assert abs(z["gstm1"]) < 0.01 and z["gstm2"] is None  # a reported segment is not fitted


# --- what the segments say about the structure ---------------------------------------------------


def test_the_usual_cyp2a6_deletion_is_recognised_by_the_region_downstream_going_with_it():
    row = rows_of(scan_of({"CYP2A6": 1}))["CYP2A6"]
    assert row["status"] == "called" and row["copies"] == 1
    assert "whole_region_deleted" in row["flags"]
    assert "*4" in row["structure"]


def test_a_deletion_that_stops_at_the_gene_is_a_hybrid_and_only_a_lead():
    row = rows_of(scan_of({"CYP2A6": 1}, segments={"cyp2a6_intergenic": 2, "cyp2a7_5p": 2,
                                                   "cyp2a6_promoter": 2, "cyp2a6_exon9": 2}))["CYP2A6"]
    assert row["copies"] == 1 and row["status"] == "low_confidence"
    assert "deletion_limited_to_gene" in row["flags"]
    assert "hybrid" in row["structure"]


def test_the_deletion_on_the_cyp2a7_side_does_not_change_cyp2a6s_copy_number():
    row = rows_of(scan_of(segments={"cyp2a6_promoter": 1, "cyp2a6_intergenic": 1, "cyp2a7_5p": 1,
                                    "cyp2a7": 1}))["CYP2A6"]
    assert row["copies"] == 2 and row["status"] == "called"
    assert "cyp2a7_side_deletion" in row["flags"]
    assert "cyp2a7_copy_change" not in row["flags"]  # the specific flag replaces the general one
    assert "CYP2A7" in row["structure"]


def test_a_paralog_away_from_two_copies_is_flagged_without_touching_the_gene():
    row = rows_of(scan_of(segments={"ugt2b15": 1}))["UGT2B17"]
    assert row["copies"] == 2 and "ugt2b15_copy_change" in row["flags"]


# --- read checks --------------------------------------------------------------------------------


def test_gstt1_read_from_the_flank_alone_when_the_reference_has_no_alt_contig():
    scan = scan_of({"GSTT1": 1}, contigs=["chr1", "chr4", "chr19", "chr22"])
    row = rows_of(scan)["GSTT1"]
    assert row["copies"] == 1, row
    assert row["status"] == "low_confidence"
    assert "gene_not_in_reference" in row["flags"]
    assert "read_from_the_homologous_flank_only" in row["reasons"]
    by = dict(zip(row["segments"], row["segment_copies"], strict=True))
    assert by["gstt1"] is None and by["gstt4_junction"] == pytest.approx(1.0, abs=0.01)
    used = dict(zip(row["segments"], row["segment_fitted"], strict=True))
    assert used == {"gstt1": False, "gstt1_insert_5": False, "gstt4_junction": True, "gstt2b": False}


def test_the_flank_junction_holds_two_copies_even_where_the_gene_is_gone():
    row = rows_of(scan_of({"GSTT1": 0}))["GSTT1"]
    assert row["copies"] == 0 and row["status"] == "called"
    ratios = dict(zip(row["segments"], row["segment_ratios"], strict=True))
    assert ratios["gstt4_junction"] == pytest.approx(2 * 0.5150, abs=0.01)


def test_the_flank_junction_is_only_a_check_while_the_gene_itself_can_be_read():
    # an aligner that keeps the ALT contig takes some flank reads away from chr22 (seen with BWA-MEM)
    row = rows_of(scan_of(segments={"gstt4_junction": 1.55}))["GSTT1"]
    assert row["status"] == "called" and row["copies"] == 2
    z = dict(zip(row["segments"], row["segment_z"], strict=True))
    assert z["gstt4_junction"] is None and z["gstt1"] is not None
    assert "flank_junction_disagrees" not in row["flags"]
    row = rows_of(scan_of({"GSTT1": 1}, segments={"gstt4_junction": 2}))["GSTT1"]
    assert row["copies"] == 1 and "flank_junction_disagrees" in row["flags"]
    assert row["status"] == "low_confidence"
    assert "the_homologous_flank_gives_a_different_count" in row["reasons"]


def test_no_reads_for_the_gene_with_a_flank_that_says_it_is_there_is_never_a_deletion():
    # an aligner that maps to the ALT contig and then drops it would leave the gene's segments at zero
    row = rows_of(scan_of({"GSTT1": 0}, segments={"gstt4_junction": 2}))["GSTT1"]
    assert row["status"] == "no_call"
    assert row["copies"] is None and row["deletion_state"] is None and row["structure"] == ""
    assert "the_gene_has_no_reads_but_its_flank_says_it_is_there" in row["reasons"]
    assert row["star_alleles"] == "" and row["star_meaning"] == ""


def test_reads_the_aligner_put_on_the_ugt2b17_alt_haplotype_are_measured_and_flagged():
    few = scan_of(alt_reads={m.UGT2B17_ALT: 10_000})  # about 0.07 of the control depth per base
    row = rows_of(few)["UGT2B17"]
    assert row["alt_contig_share"] > m.ALT_SHARE_FLAG
    # below the no_call threshold it is a flag, not a lower confidence
    assert "reads_on_alt_contig" in row["flags"] and row["status"] == "called"
    many = scan_of(alt_reads={m.UGT2B17_ALT: 400_000})
    row = rows_of(many)["UGT2B17"]
    assert row["status"] == "no_call" and row["copies"] is None
    assert "reads_on_alt_contig" in row["reasons"]
    none = scan_of(alt_reads={m.UGT2B17_ALT: 0})
    assert rows_of(none)["UGT2B17"]["status"] == "called"


def test_the_gstt1_alt_contig_is_where_that_genes_reads_belong_and_is_never_held_against_it():
    scan = scan_of({"GSTT1": 2}, alt_reads={m.GSTT1_ALT: 20_000})
    row = rows_of(scan)["GSTT1"]
    assert row["status"] == "called" and row["alt_contig_share"] > m.ALT_SHARE_FLAG
    assert "reads_on_alt_contig" not in row["flags"]


def test_a_file_filtered_by_mapping_quality_is_noticed_and_the_call_still_stands():
    scan = scan_of(mapq_share=1.0)  # every read well mapped: the paralog segment lost its ambiguous reads
    row = rows_of(scan)["UGT2B17"]
    assert "mapq_filtered" in row["flags"]
    assert row["copies"] == 2  # the fitted segments are uniquely mappable, so the number does not change
    assert rows_of(scan_of(mapq_share=0.2))["UGT2B17"]["flags"] == []


def test_the_mapping_quality_check_asks_the_file_not_the_gene():
    # every paralog segment well mapped except GSTT2B, which is identical to GSTT2 in everyone
    scan = scan_of(mapq_share=1.0)
    for j, _ in enumerate(locus("GSTT1").segment("gstt2b").parts):
        scan.depth_mapq[f"GSTT1:gstt2b#{j}"] = 0.0
    rows = m.assess(scan)
    assert all("mapq_filtered" not in r["flags"] for r in rows)
    assert {r["mapq0_share"] for r in rows} == {1.0}  # one number for the file, in every row


# --- the table ----------------------------------------------------------------------------------


def test_every_gene_carries_what_it_does_not_cover_and_an_evidence_grade():
    for row in m.assess(scan_of()):
        assert row["evidence"] in ("strong", "moderate", "limited")
        assert "CPIC" in row["guideline"] and "Checked 20" in row["guideline"]  # what was looked up, and when
        assert any("phase" in x for x in row["not_assessed"])
        assert any("SNV" in x for x in row["not_assessed"])
        assert row["star_source"]


def test_the_rows_fill_the_schema_and_round_trip_through_parquet(monkeypatch, tmp_path):
    import duckdb

    monkeypatch.setattr(m, "LAKE", tmp_path)
    rows = m.assess(scan_of({"GSTM1": 0, "UGT2B17": 1})) + m.assess(scan_of(depth=3.0))
    for row in rows:
        assert set(row) == {c for c, _ in m.SCHEMA}
    out = m.write_table("SYNTH", rows)
    back = duckdb.connect().execute(
        f"SELECT gene, status, copies, segments, segment_copies FROM '{out}' ORDER BY gene, status"
    ).fetchall()
    assert len(back) == len(rows)
    assert [r[2] for r in back if r[1] == "no_call"] == [None] * 4  # a no_call is never a number
    by_gene = {r[0]: r for r in back if r[1] != "no_call"}
    assert by_gene["GSTM1"][2] == 0 and by_gene["UGT2B17"][2] == 1
    assert by_gene["GSTT1"][3] == [s.name for s in locus("GSTT1").segments]


def test_a_sample_without_reads_is_refused(tmp_path):
    from genomemo.config import Sample

    sample = Sample(id="SYNTH", label="synthetic", sex="male", role=None, vcf=tmp_path / "x.vcf.gz",
                    callable_bed=None, mother=None, father=None, notes=None, cram=None)  # fmt: skip
    with pytest.raises(ValueError, match="no `cram`"):
        m.build_genedel(sample)


def test_the_calibration_covers_every_fitted_segment_and_nothing_is_more_precise_than_min_sigma():
    for loc in m.LOCI:
        fitted = [s for s in loc.segments if s.fit]
        assert fitted, loc.gene
        for seg in fitted:
            assert seg.ratio_per_copy > 0 and seg.sd > 0, (loc.gene, seg.name)
            assert m._sigma(seg, DEPTH) >= m.MIN_SIGMA
            assert m._sigma(seg, DEPTH / 25) > m._sigma(seg, DEPTH)  # a shallow genome is less certain
