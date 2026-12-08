"""Alpha-globin deletions from the reads: reading SAM records, the copy-number fit and the status rules.
Synthetic reads and depth profiles only; no sample's genotype appears here."""

from __future__ import annotations

import pytest

from genomemo.reads import hba as m

DEPTH = m.PANEL_DEPTH


def genotype(name: str) -> m.Genotype:
    return next(g for g in m.all_genotypes() if g.name == name)


def profile(cn: dict[str, float], depth: float = DEPTH, left: float | None = None) -> list[float]:
    """Depth bins of the window for the given copy number per segment (2, or 4 for the Z boxes, elsewhere)."""
    n = (m.WINDOW[1] - m.WINDOW[0] + 1) // m.BIN
    bins = [depth] * n
    if left is not None:
        a, b = m.FLANKS[0]
        for i in range(m._bin_index(a), m._bin_index(b) + 1):
            bins[i] = left
    for s in m.SEGMENTS:
        c = cn.get(s.name, s.copies)
        for a, b in s.parts:
            for i in range(m._bin_index(a), m._bin_index(b) + 1):
                bins[i] = depth * m.CALIBRATION[s.name][0] * c / s.copies
    return bins


def scan_of(name: str, depth: float = DEPTH, junction: bool = True, **over) -> m.Scan:
    """A scan whose copy numbers are exactly those of genotype `name`, with reads across the breakpoints of
    each two-gene deletion it holds (unless junction=False)."""
    g = genotype(name)
    cn = {s: float(v[0]) for s, v in g.expected.items()}
    cn.update(over)
    pairs, splits = [], []
    if junction:
        for h in g.haps:
            if h.name in m.BREAKPOINTS and h.exact:
                (left, _), (right, _) = m.BREAKPOINTS[h.name]
                pairs += [(left - 400 + i, right + 300 + i, 60, 60) for i in range(5)]
                splits += [(left - 140, left - 1, right, 60) for _ in range(4)]
    return m.Scan(bins=profile(cn, depth), pairs=pairs, splits=splits, reads=10_000, aligner="DRAGEN",
                  z_reads=500, z_mapq0=400)  # fmt: skip


# --- reading the reads --------------------------------------------------------------------------


def sam(flag: int, pos: int, cigar: str, mapq: int = 60, rnext: str = "=", pnext: int = 0, tlen: int = 0,
        tags: str = "") -> str:  # fmt: skip
    fields = ["r", str(flag), "chr16", str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen), "*", "*"]
    return "\t".join(fields + ([tags] if tags else [])) + "\n"


def test_depth_counts_aligned_bases_of_every_primary_read_whatever_its_mapping_quality():
    lines = [
        "@HD\tVN:1.6\n",
        sam(0, 100_001, "100M", mapq=0),  # mapping quality 0 still counts
        sam(0, 100_001, "50M50D50M"),  # a deletion covers no base
        sam(0x400, 100_001, "100M"),  # duplicate
        sam(0x100, 100_001, "100M"),  # secondary
        sam(0x800, 100_001, "100M"),  # supplementary
        sam(0x4, 100_001, "100M"),  # unmapped
    ]
    scan = m.parse_reads(lines)
    assert scan.reads == 2
    assert scan.bins[0] == 1.5  # first bin: 100 bases + 50 bases over 100 positions
    assert scan.bins[1] == 0.5  # second bin: the 50 bases after the deletion
    assert scan.bins[2] == 0


def test_long_pairs_split_reads_and_z_box_reads_are_kept():
    lines = [
        sam(0x1 | 0x20, 165_000, "150M", pnext=184_900, tlen=20_050, tags="MQ:i:55"),
        sam(0x1, 165_000, "150M", pnext=165_300, tlen=450),  # ordinary pair
        sam(0x1, 165_000, "150M", rnext="chr5", pnext=1_000, tlen=0),  # mate elsewhere
        sam(0, 165_250, "100M50S", tags="SA:Z:chr16,184702,+,100S50M,60,0;"),
        sam(0, 172_500, "150M", mapq=0),
        sam(0, 176_300, "150M", mapq=23),
    ]
    scan = m.parse_reads(lines)
    assert scan.pairs == [(165_000, 184_900, 60, 55)]
    assert scan.splits == [(165_250, 165_349, 184_702, 60)]
    assert (scan.z_reads, scan.z_mapq0) == (2, 1)


@pytest.mark.parametrize(("header", "expected"), [
    ("@PG\tID: DRAGEN SW build\tVN: 05.121\tCL: /opt/edico/bin/dragen --ref x\n", "DRAGEN"),
    ("@PG\tID:bwa\tPN:bwa\tVN:0.7.15\tCL:bwa mem -t 8 ref.fa r1.fq r2.fq\n@PG\tID:samtools\tPN:samtools\n",
     "BWA-MEM"),
    ("@PG\tID:minimap2\tPN:minimap2\tVN:2.26\n", "minimap2"),
    ("@PG\tID:samtools\tPN:samtools\tVN:1.25\n", None),
    ("", None),
])  # fmt: skip
def test_aligner_from_the_header(header, expected):
    assert m.aligner_of(header) == expected


def test_htslib_never_looks_a_reference_up_online(monkeypatch):
    monkeypatch.setenv("REF_PATH", "https://example.org/%s")
    env = m._local_env()
    for key in ("REF_PATH", "REF_CACHE"):
        assert "http" not in env[key]
        assert env[key].startswith(str(m.DATA))


# --- segments and arrangements ------------------------------------------------------------------


def _inside(part: tuple[int, int], span: tuple[int, int]) -> bool:
    return span[0] <= part[0] and part[1] <= span[1]


def _outside(part: tuple[int, int], span: tuple[int, int]) -> bool:
    return part[1] < span[0] or part[0] > span[1]


def test_segments_lie_wholly_inside_or_outside_every_deletion_known_to_the_base():
    for h in m.HAPLOTYPES:
        if not h.exact:
            continue
        assert m.BREAKPOINTS[h.name] == ((h.span[0], h.span[0]), (h.span[1], h.span[1]))
        for s in m.SEGMENTS:
            if s.name == "z":
                continue
            for part in s.parts:
                assert _inside(part, h.span) or _outside(part, h.span), (h.name, s.name)
                assert (s.name in h.deleted) == _inside(part, h.span), (h.name, s.name)


def test_segments_never_straddle_the_open_breakpoints_of_the_others():
    for h in m.HAPLOTYPES:
        if h.exact or h.kind != "alpha_zero":
            continue
        (l_lo, l_hi), (r_lo, r_hi) = m.BREAKPOINTS[h.name]
        for s in m.SEGMENTS:
            if s.name == "z":
                continue
            for part in s.parts:
                surely_in = _inside(part, (l_hi + 1, r_lo - 1))
                surely_out = _outside(part, (l_lo, r_hi))
                if surely_in:
                    assert s.name in h.deleted, (h.name, s.name)
                elif surely_out:
                    assert s.name not in h.deleted and s.name not in h.uncertain, (h.name, s.name)
                else:
                    assert s.name in h.uncertain or not s.fit, (h.name, s.name)


def test_genotypes_with_the_same_copy_numbers_are_folded_into_the_simplest():
    gs = m.all_genotypes()
    assert len(gs) == 64
    assert len({tuple(g.expected[s] for s in m.SEGMENT_NAMES) for g in gs}) == len(gs)
    normal = genotype("αα/αα")
    assert set(normal.same_as) == {"-α3.7/αααanti3.7", "-α4.2/αααanti4.2"}
    assert normal.genes == 4
    assert genotype("--SEA/-α3.7").expected["z"] == (1,)


@pytest.mark.parametrize(("names", "genes", "cls", "alpha0"), [
    (["αα", "αα"], 4, "no_deletion_found", 0),
    (["-α3.7", "αα"], 3, "silent_carrier", 0),
    (["-α3.7", "-α4.2"], 2, "trait", 0),
    (["--SEA", "αα"], 2, "trait", 1),
    (["--SEA", "-α3.7"], 1, "hbh_pattern", 1),
    (["--SEA", "--SEA"], 0, "bart_pattern", 2),
    (["αααanti3.7", "αα"], 5, "extra_copies", 0),
    (["--SEA", "αααanti3.7"], 3, "silent_carrier", 1),
])  # fmt: skip
def test_gene_count_and_class(names, genes, cls, alpha0):
    out = m.interpret([m.HAPLOTYPE[n] for n in names])
    assert (out["alpha_genes"], out["clinical_class"], out["alpha0_chromosomes"]) == (genes, cls, alpha0)


# --- the rules ----------------------------------------------------------------------------------


@pytest.mark.parametrize(("name", "cls"), [
    ("αα/αα", "no_deletion_found"),
    ("-α3.7/αα", "silent_carrier"),
    ("-α4.2/αα", "silent_carrier"),
    ("-α3.7/-α3.7", "trait"),
    ("αααanti3.7/αα", "extra_copies"),
    ("αααanti4.2/αα", "extra_copies"),
    ("--SEA/αα", "trait"),
    ("--SEA/-α3.7", "hbh_pattern"),
])  # fmt: skip
def test_clean_profiles_are_called(name, cls):
    row = m.assess(scan_of(name))
    assert row["status"] == "called", row["reasons"]
    assert row["genotype"] == name
    assert row["clinical_class"] == cls
    assert row["reasons"] == []
    assert row["quality"] >= m.MIN_QUALITY


def test_no_deletion_found_lists_what_has_the_same_copy_numbers():
    row = m.assess(scan_of("αα/αα"))
    assert row["changes"] == [] and row["alpha_genes"] == 4
    assert "-α3.7/αααanti3.7" in row["same_copy_numbers_as"]
    assert any("triplication on the other" in x for x in row["not_assessed"])


def test_a_two_gene_deletion_without_junction_reads_is_low_confidence():
    row = m.assess(scan_of("--SEA/αα", junction=False))
    assert row["status"] == "low_confidence"
    assert row["genotype"] == "--SEA/αα"
    assert any("copy numbers alone" in r for r in row["reasons"])


def test_junction_reads_are_counted_for_the_named_deletion():
    row = m.assess(scan_of("--SEA/αα"))
    assert row["junctions"] == ["--SEA: 5 read pairs, 4 split reads"]
    assert row["pair_clusters"][0].endswith("(--SEA)")


def test_a_deletion_with_other_breakpoints_is_reported_as_unnamed():
    scan = scan_of("--FIL/αα", junction=False)
    scan.pairs = [(158_900 + 50 * i, 182_700 + 50 * i, 60, 60) for i in range(6)]
    row = m.assess(scan)
    assert row["status"] == "low_confidence"
    assert row["genotype"] == "--/αα"
    assert row["alpha0_chromosomes"] == 1 and row["clinical_class"] == "trait"
    assert any("none of the named types" in r for r in row["reasons"])


def test_a_pair_cluster_across_both_genes_that_the_copy_numbers_do_not_show_lowers_the_call():
    scan = scan_of("αα/αα")
    scan.pairs = [(165_000 + 50 * i, 184_900 + 50 * i, 60, 60) for i in range(4)]
    row = m.assess(scan)
    assert row["status"] == "low_confidence"
    assert any("do not show" in r for r in row["reasons"])


def test_pairs_inside_the_duplication_hint_at_a_hidden_rearrangement():
    scan = scan_of("αα/αα")
    scan.pairs = [(173_500 + 20 * i, 177_300 + 20 * i, 40, 40) for i in range(5)]
    row = m.assess(scan)
    assert row["status"] == "low_confidence"
    assert any("copy numbers alone cannot show" in r for r in row["reasons"])


def test_pairs_with_a_poorly_placed_mate_form_no_cluster():
    scan = scan_of("αα/αα")
    scan.pairs = [(153_500 + 20 * i, 163_500 + 20 * i, 60, 0) for i in range(8)]  # HBZ to HBZP1
    row = m.assess(scan)
    assert row["status"] == "called" and row["pair_clusters"] == []


def test_a_value_between_two_genotypes_is_low_confidence_with_the_runner_up():
    row = m.assess(scan_of("αα/αα", a37=2.5, z=4.5))
    assert row["status"] == "low_confidence"
    assert row["second_genotype"] in ("αααanti3.7/αα", "αα/αα")
    assert row["quality"] < m.MIN_QUALITY
    assert any("fits nearly as well" in r for r in row["reasons"])


def test_a_segment_far_from_every_arrangement_is_no_call():
    row = m.assess(scan_of("αα/αα", a37=6.0))
    assert row["status"] == "no_call"
    assert row["genotype"] is None and row["alpha_genes"] is None and row["clinical_class"] is None
    assert any("none of the assessed arrangements" in r for r in row["reasons"])
    assert row["copy_numbers"]  # the measurements are kept


def test_shallow_depth_is_no_call_and_never_four_genes():
    row = m.assess(scan_of("αα/αα", depth=10.0))
    assert row["status"] == "no_call"
    assert row["genotype"] is None and row["alpha_genes"] is None
    assert "below" in row["reasons"][0]


def test_uneven_flanks_are_no_call():
    scan = scan_of("αα/αα")
    scan.bins = profile({}, left=DEPTH * 1.45)
    row = m.assess(scan)
    assert row["status"] == "no_call"
    assert "two sides" in row["reasons"][0]


def test_a_file_filtered_by_mapping_quality_is_no_call():
    scan = scan_of("αα/αα")
    scan.z_reads, scan.z_mapq0 = 500, 3
    row = m.assess(scan)
    assert row["status"] == "no_call"
    assert "mapping quality" in row["reasons"][0]


def test_shallower_genomes_get_wider_noise():
    deep = m.assess(scan_of("αα/αα", a37=2.4))
    shallow = m.assess(scan_of("αα/αα", depth=20.0, a37=2.4))
    assert shallow["quality"] < deep["quality"]
    z = m.SEGMENT_NAMES.index("a37")
    assert abs(shallow["z_scores"][z]) < abs(deep["z_scores"][z])


@pytest.mark.parametrize("name", ["--THAI/αα", "--MEDI/αα", "-(α)20.5/αα"])
def test_types_never_seen_in_validation_are_at_most_low_confidence(name):
    row = m.assess(scan_of(name))
    assert row["genotype"] == name
    assert row["status"] == "low_confidence"
    assert any("not among the validation samples" in r for r in row["reasons"])


def test_a_triplication_with_another_change_is_low_confidence():
    row = m.assess(scan_of("-α3.7/αααanti4.2"))
    assert row["genotype"] == "-α3.7/αααanti4.2"
    assert row["status"] == "low_confidence"
    assert any("rare combination" in r for r in row["reasons"])


def test_no_gene_at_all_is_flagged():
    row = m.assess(scan_of("--SEA/--SEA"))
    assert row["alpha_genes"] == 0 and row["clinical_class"] == "bart_pattern"
    assert row["status"] == "low_confidence"
    assert any("Bart" in r for r in row["reasons"])


# --- the table ----------------------------------------------------------------------------------


def test_the_row_fills_the_schema_and_round_trips_through_parquet(monkeypatch, tmp_path):
    import duckdb

    monkeypatch.setattr(m, "LAKE", tmp_path)
    for scan in (scan_of("--SEA/αα"), scan_of("αα/αα", depth=5.0)):
        row = m.assess(scan)
        row.update(method=m.METHOD, method_version=m.METHOD_VERSION, calibration=m.CALIBRATION_PANEL)
        assert set(row) == {c for c, _ in m.SCHEMA}
        out = m.write_table("SYNTH", row)
        back = duckdb.connect().execute(f"SELECT status, genotype, changes, segments FROM '{out}'").fetchone()
        assert back[0] == row["status"] and back[1] == row["genotype"] and back[2] == row["changes"]
        assert back[3] == list(m.SEGMENT_NAMES)


def test_a_sample_without_reads_is_refused(tmp_path):
    from genomemo.config import Sample

    sample = Sample(id="SYNTH", label="synthetic", sex="female", role=None, vcf=tmp_path / "x.vcf.gz",
                    callable_bed=None, mother=None, father=None, notes=None, cram=None)  # fmt: skip
    with pytest.raises(ValueError, match="no `cram`"):
        m.build_hba(sample)


# --- small variants under a deletion

CS = 173_598  # the stop codon of HBA2, where Hb Constant Spring lies


@pytest.mark.parametrize(("pair", "pos", "copies", "over"), [
    (["αα", "αα"], CS, 2, None),
    (["-α3.7", "αα"], CS, 1, "-α3.7"),
    (["-α4.2", "αα"], CS, 1, "-α4.2"),
    (["--SEA", "αα"], CS, 1, "--SEA"),
    (["-α3.7", "--SEA"], CS, 0, None),            # nothing left to genotype
    (["-α3.7", "-α3.7"], 175_000, 0, None),
    (["αααanti3.7", "αα"], CS, 2, None),           # a triplication is not counted as a third copy
    (["-α3.7", "αα"], 172_950, 2, None),           # the first exons of HBA2: not claimed under -α3.7
    (["-α4.2", "αα"], 172_950, 1, "-α4.2"),        # -α4.2 takes all of HBA2
    (["-α4.2", "αα"], 176_800, 2, None),           # and leaves HBA1
    (["--SEA", "αα"], 176_800, 1, "--SEA"),
    (["--SEA", "αα"], 190_000, 2, None),
])  # fmt: skip
def test_how_many_chromosomes_still_have_a_site(pair, pos, copies, over):
    assert m.copies_at(pair, pos) == copies
    found = m.deletion_over(pair, pos)
    assert (found.name if found else None) == over


def test_a_site_counts_as_lost_only_when_all_of_it_is():
    lo, hi = m.LOST["-α3.7"]
    assert m.copies_at(["-α3.7", "αα"], hi - 1, hi) == 1
    assert m.copies_at(["-α3.7", "αα"], hi - 1, hi + 2) == 2  # a deletion allele reaching past the stretch
    assert m.copies_at(["-α3.7", "αα"], lo - 1) == 2


def test_arrangements_that_are_not_two_known_ones_give_no_answer():
    assert m.copies_at([], CS) is None and m.deletion_over([], CS) is None
    assert m.copies_at(["--", "αα"], CS) is None  # an unnamed two-gene deletion: its extent is not known
    assert m.copies_at(["αα"], CS) is None


def test_every_two_gene_deletion_has_a_lost_stretch_inside_the_cluster():
    for h in m.HAPLOTYPES:
        if h.kind == "alpha_zero":
            assert m.LOST[h.name] == h.span
    assert all(m.CLUSTER[0] <= lo < hi <= m.CLUSTER[1] for lo, hi in m.LOST.values())
