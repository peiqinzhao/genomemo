"""Callable regions from read depth: the rules, on made-up depths (no real data)."""

import pytest

from genomemo.reads import callable as rc


def intervals(quantized, chrom="chr1", sex="male", high=()):
    return list(rc.callable_intervals(iter(quantized), chrom, sex, list(high)))


def test_two_copies_need_the_diploid_floor():
    # bins: 0-5, 5-10, 10-100 reads
    q = [(0, 100, 0), (100, 200, 5), (200, 300, 10), (300, 400, 5), (400, 500, 10)]
    assert intervals(q) == [(200, 300), (400, 500)]


def test_adjacent_passing_bins_are_merged():
    q = [(0, 100, 10), (100, 250, 100), (250, 300, 10), (300, 310, 0), (310, 400, 10)]
    assert intervals(q) == [(0, 300), (310, 400)]


def test_one_copy_in_a_man_needs_fewer_reads():
    q = [(5_000_000, 5_000_100, 5), (5_000_100, 5_000_200, 0)]
    assert intervals(q, "chrX", "male") == [(5_000_000, 5_000_100)]
    assert intervals(q, "chrX", "female") == []
    assert intervals(q, "chrX", None) == []  # sex unknown: the stricter floor
    assert intervals(q, "chrY", "male") == [(5_000_000, 5_000_100)]


def test_a_woman_has_no_callable_chrY():
    assert intervals([(5_000_000, 5_000_100, 100)], "chrY", "female") == []


def test_an_interval_across_the_par_boundary_is_split():
    # PAR1 ends at 2,781,479 (1-based): the 5-9 read bin passes only on the one-copy side.
    q = [(2_781_400, 2_781_600, 5)]
    assert intervals(q, "chrX", "male") == [(2_781_479, 2_781_600)]
    q10 = [(2_781_400, 2_781_600, 10)]
    assert intervals(q10, "chrX", "male") == [(2_781_400, 2_781_600)]  # passes on both sides: one interval


def test_mitochondrial_dna_needs_deep_coverage():
    q = [(0, 1000, 10), (1000, 2000, 100)]
    assert intervals(q, "chrM") == [(1000, 2000)]


def test_high_depth_windows_are_cut_out():
    q = [(0, 3000, 10)]
    assert intervals(q, high=[(500, 1000), (2500, 3500)]) == [(0, 500), (1000, 2500)]
    # A window that swallows an interval, and one that touches nothing.
    assert intervals([(600, 900, 10), (1200, 1300, 10)], high=[(500, 1000), (5000, 5500)]) == [(1200, 1300)]
    # Windows before the first interval are skipped.
    assert intervals([(4000, 4100, 10)], high=[(0, 500), (1000, 1500)]) == [(4000, 4100)]


def test_high_windows_follow_the_copy_number(tmp_path):
    import gzip

    def write(chrom, rows):
        with gzip.open(tmp_path / f"{chrom}.regions.bed.gz", "wt") as f:
            for s, e, d in rows:
                f.write(f"{chrom}\t{s}\t{e}\t{d}\n")

    write("chr1", [(0, 500, 30.0), (500, 1000, 61.0), (1000, 1500, 75.0), (1500, 2000, 30.0)])
    assert rc.high_windows(tmp_path, "chr1", "male", 30.0) == [(500, 1500)]
    # One copy: the expected depth is half, so 31 reads is already more than twice it.
    write("chrX", [(5_000_000, 5_000_500, 31.0), (5_000_500, 5_001_000, 29.0)])
    assert rc.high_windows(tmp_path, "chrX", "male", 30.0) == [(5_000_000, 5_000_500)]
    assert rc.high_windows(tmp_path, "chrX", "female", 30.0) == []
    write("chrM", [(0, 500, 9000.0)])
    assert rc.high_windows(tmp_path, "chrM", "male", 30.0) == []


def test_sex_is_read_from_depth():
    assert rc.infer_sex(0.49, 0.48) == "male"
    assert rc.infer_sex(1.0, 0.01) == "female"
    assert rc.infer_sex(1.0, 0.45) is None  # two X and a Y: say nothing
    assert rc.infer_sex(0.5, 0.02) is None  # one X, no Y
    assert rc.infer_sex(None, None) is None  # no chrX in the file


def test_registered_sex_must_agree_with_the_reads():
    assert rc.resolve_sex("male", "male", 0.5, 0.5) == "male"
    assert rc.resolve_sex(None, "female", 1.0, 0.0) == "female"
    assert rc.resolve_sex("Female", None, 0.9, 0.3) == "female"  # reads unclear: the registry stands
    with pytest.raises(rc.SexMismatch, match="registered as female"):
        rc.resolve_sex("female", "male", 0.5, 0.5)


def test_reference_check():
    ref = {"chr1": (1000, "aa"), "chr2": (900, "bb"), "chrM": (16, "mm")}
    # Extra contigs in the file (decoys, HLA) are ignored; chromosomes are returned in order.
    reads = {"chr2": (900, "bb"), "chr1": (1000, "aa"), "chrUn_decoy": (5, "zz")}
    assert rc.check_reference(reads, ref) == ["chr1", "chr2"]
    # A BAM header often carries no checksum: lengths alone are compared.
    assert rc.check_reference({"chr1": (1000, "")}, ref) == ["chr1"]
    with pytest.raises(rc.ReferenceMismatch, match="checksum differs"):
        rc.check_reference({"chr1": (1000, "xx")}, ref)
    with pytest.raises(rc.ReferenceMismatch, match="length 999"):
        rc.check_reference({"chr1": (999, "aa")}, ref)
    with pytest.raises(rc.ReferenceMismatch, match="GRCh37"):
        rc.check_reference({"1": (1000, "aa")}, ref)


def test_the_depth_bins_cover_every_floor():
    assert rc.quantize_spec() == "0:5:10:100:"
    assert rc._parse_sq("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10\tM5:abc\n@SQ\tSN:chrM\tLN:5\n") == {
        "chr1": (10, "abc"), "chrM": (5, "")}  # fmt: skip


# --- alleles the reads show but the VCF does not report ---------------------------------------


def test_pileup_lines_count_only_real_support():
    from genomemo.reads.callable import parse_evidence

    # SNV line: 20 reference reads, 6 with T, none with the placeholder allele.
    assert parse_evidence("chr1\t100\tC\tT,<*>\t20,6,0\n") == ("chr1", 99, 100, "C", "T", 20, 6)
    # Too small a share of the reads, and too few reads.
    assert parse_evidence("chr1\t100\tC\tT,<*>\t60,6,0\n") is None  # 9% of the reads
    assert parse_evidence("chr1\t100\tC\tT,<*>\t5,2,0\n") is None
    # Nothing but the reference was seen: the only ALT is the placeholder.
    assert parse_evidence("chr1\t100\tC\t<*>\t30,0\n") is None
    # Indel lines carry no placeholder; the span left out is the whole REF.
    assert parse_evidence("chr1\t200\tCAAAA\tCAAA\t4,12\n") == ("chr1", 199, 204, "CAAAA", "CAAA", 4, 12)
    # The most supported allele is the one reported.
    assert parse_evidence("chr1\t300\tG\tA,C,<*>\t10,9,1,0\n")[4] == "A"


def test_reads_of_every_read_group_count_as_one_person(tmp_path):
    """A file whose read groups carry two sample names is still one person's: the pileup must add their reads
    up. Counted per name, neither group reaches the threshold and the allele would go unseen."""
    import random
    import shutil
    import subprocess

    from genomemo.reads.callable import EVIDENCE_MIN_READS, _pileup, parse_evidence

    if not (shutil.which("samtools") and shutil.which("bcftools")):
        pytest.skip("samtools and bcftools not on PATH")
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(300))
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\n" + seq + "\n")
    subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    ref_base = seq[99]
    alt_base = "A" if ref_base != "A" else "C"
    read = seq[75:99] + alt_base + seq[100:125]  # 50 bases from position 76, another base at position 100
    per_group = EVIDENCE_MIN_READS - 1  # too few alone, enough together
    lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:300", "@RG\tID:g1\tSM:first", "@RG\tID:g2\tSM:second"]
    for rg in ("g1", "g2"):
        lines += [f"{rg}r{i}\t0\tchr1\t76\t60\t50M\t*\t0\t0\t{read}\t{'I' * 50}\tRG:Z:{rg}" for i in range(per_group)]
    sam = tmp_path / "reads.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "reads.bam"
    subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    rows = _pileup(("chr1", 1, 300), bam, tmp_path, fasta).read_text().splitlines()
    assert len(rows) == 1 and len(rows[0].split("\t")) == 5  # one line, one column of read counts
    assert parse_evidence(rows[0] + "\n") == ("chr1", 99, 100, ref_base, alt_base, 0, 2 * per_group)


def test_a_position_the_vcf_speaks_about_is_not_unreported(tmp_path):
    import numpy as np

    from genomemo.reads.callable import covered, merge_excluded, unreported_sites

    # Records (0-based starts, ends): a long deletion at 100-150 and a SNV at 120-121.
    spans = {"chr1": (np.array([100, 120]), np.maximum.accumulate(np.array([150, 121])))}
    assert covered(spans, "chr1", 130, 131)  # inside the deletion, after the SNV starts
    assert covered(spans, "chr1", 99, 101) and covered(spans, "chr1", 149, 150)
    assert not covered(spans, "chr1", 150, 151) and not covered(spans, "chr1", 50, 100)
    assert not covered(spans, "chr2", 130, 131)

    (tmp_path / "evidence.chr1.1.tsv").write_text(
        "chr1\t131\tC\tT,<*>\t20,6,0\n"  # the VCF has a record over it: reported
        "chr1\t501\tC\tT,<*>\t20,6,0\n"  # no record: unreported
        "chr1\t601\tC\tT,<*>\t90,6,0\n"  # too weak to count
    )
    sites = unreported_sites(tmp_path, [("chr1", 1, 1000)], spans)
    assert sites == {"chr1": [(500, 501, "C", "T", 20, 6)]}
    # Left out together with the high-depth windows, merged and sorted.
    assert merge_excluded([(0, 500), (2000, 2500)], sites["chr1"]) == [(0, 501), (2000, 2500)]


def test_scan_chunks_cover_each_chromosome_once():
    from genomemo.reads.callable import SCAN_CHUNK, scan_chunks

    lengths = {"chr1": 2 * SCAN_CHUNK + 10, "chrM": 16_569}
    chunks = scan_chunks(lengths, ["chr1", "chrM"])
    assert sorted(chunks) == [("chr1", 1, SCAN_CHUNK), ("chr1", SCAN_CHUNK + 1, 2 * SCAN_CHUNK),
                              ("chr1", 2 * SCAN_CHUNK + 1, 2 * SCAN_CHUNK + 10), ("chrM", 1, 16_569)]  # fmt: skip
    assert chunks[-1][0] in ("chrM", "chr1") and chunks[0][2] - chunks[0][1] + 1 == SCAN_CHUNK  # largest first
