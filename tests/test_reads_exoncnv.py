"""Exon-level copy number of the carrier-screening genes (genomemo.reads.exoncnv): reading SAM records, counting
fragments, the panel's statistics, the per-gene caller and the status rules, the lake table and the shipped
calibration file. Synthetic genes and counts only; no sample's copy number appears here."""

from __future__ import annotations

import re
import zlib

import duckdb
import numpy as np
import pytest

from genomemo.reads import exoncnv as m

GENES = [("GA", "chr1", 20), ("GB", "chr1", 20), ("GC", "chr1", 20), ("GD", "chr2", 20), ("GE", "chr2", 20),
         ("GF", "chr3", 20), *[(f"H{k}", f"chr{k}", 20) for k in range(4, 14)], ("GX", "chrX", 20),
         ("GY", "chrX", 12)]  # fmt: skip
BASE = {"GA": 1_000_000, "GB": 2_000_000, "GC": 3_000_000, "GD": 1_000_000, "GE": 2_000_000, "GF": 1_000_000,
        "GX": 5_000_000, "GY": 6_000_000}  # fmt: skip
PER_COPY = 60.0


def catalogue(n_gc_low: float = 0.35, n_gc_high: float = 0.65) -> m.Calibration:
    """Eighteen synthetic genes, exons of 120 coding bases 2 kb apart, windows of 620 bases, GC spread evenly."""
    rows = []
    for g, chrom, n in GENES:
        base = BASE.get(g, 1_000_000)
        for k in range(n):
            s = base + 2000 * k
            rows.append((g, chrom, k + 1, n, s, s + 119, s - 250, s + 369, f"T{g}"))
    n = len(rows)
    gc = np.linspace(n_gc_low, n_gc_high, n)[np.random.default_rng(1).permutation(n)]
    col = list(zip(*rows))
    return m.Calibration(
        header={"pipeline": "synthetic", "reference": "GRCh38", "genomes": "30", "built": "2026-12-09"},
        gene=np.array(col[0]), chrom=np.array(col[1]), rank=np.array(col[2]), n_coding=np.array(col[3]),
        cds_start=np.array(col[4], dtype=np.int64), cds_end=np.array(col[5], dtype=np.int64),
        win_start=np.array(col[6], dtype=np.int64), win_end=np.array(col[7], dtype=np.int64), gc=gc,
        transcript=np.array(col[8]), per_copy=np.zeros(n), extra_var=np.zeros(n), unique_share=np.zeros(n),
        readable=np.zeros(n, bool), why=[""] * n,
    )  # fmt: skip


def counts(cal: m.Calibration, sex: str, rng, *, size: float = 1.0, change: dict | None = None,
           noise: float = 0.0, unique: dict | None = None, gc_slope: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """One person's (fragments at MAPQ >= 20, fragments at any quality). `change` maps an exon index to the copy
    number it has instead of the expected one; `unique` maps an exon index to its MAPQ >= 20 share."""
    cop = cal.copies(sex).copy()
    for i, c in (change or {}).items():
        cop[i] = c
    gc_factor = 1 + gc_slope * (cal.gc - 0.5)
    mean = cop * size * PER_COPY * gc_factor * np.exp(rng.normal(0, noise, cal.n))
    every = rng.poisson(mean).astype(float)
    share = np.full(cal.n, 0.99)
    for i, s in (unique or {}).items():
        share[i] = s
    return np.round(every * share), every


@pytest.fixture(scope="module")
def panel() -> m.Calibration:
    cat = catalogue()
    rng = np.random.default_rng(7)
    sexes = ["male", "female"] * 15
    data = [counts(cat, s, rng, size=rng.uniform(0.8, 1.2), noise=0.02, gc_slope=rng.uniform(-0.6, 0.6),
                   unique={idx(cat, "GF", 3): 0.5}) for s in sexes]  # fmt: skip
    q = np.stack([d[0] for d in data])
    a = np.stack([d[1] for d in data])
    q[:, idx(cat, "GF", 4)] = np.round(q[:, idx(cat, "GF", 4)] * 0.05)  # too few reads for one copy
    a[:, idx(cat, "GF", 4)] = q[:, idx(cat, "GF", 4)]
    return m.build_stats(cat, q, a, sexes)


def idx(cal: m.Calibration, gene: str, rank: int) -> int:
    return int(np.where((cal.gene == gene) & (cal.rank == rank))[0][0])


def run(cal: m.Calibration, sex: str = "female", seed: int = 3, **kw) -> dict[str, dict]:
    q, a = counts(cal, sex, np.random.default_rng(seed), **kw)
    rows, _ = m.call(cal, q, a, sex)
    return {r["gene"]: r for r in rows}


# --- reading the reads ------------------------------------------------------------------------------------------------


def sam(name: str, flag: int, chrom: str, pos: int, mapq: int, cigar: str) -> str:
    return "\t".join([name, str(flag), chrom, str(pos), str(mapq), cigar, "=", "0", "0", "*", "*"])


def test_a_read_is_kept_once_per_window_it_overlaps_and_filtered_reads_are_dropped():
    cal = catalogue()
    a, b = idx(cal, "GA", 1), idx(cal, "GA", 2)
    start = int(cal.win_end[a]) - 10  # spans the end of window 1; a 2 kb deletion in the CIGAR reaches window 2
    lines = ["@HD\tVN:1.6", sam("r1", 99, "chr1", start, 60, "20M2000D30M"), sam("r1", 147, "chr1", start, 60, "50M"),
             sam("r1", 99, "chr1", start, 60, "20M2000D30M"),  # handed over twice by a multi-region query
             sam("dup", 1024 + 99, "chr1", start, 60, "50M"), sam("sec", 256 + 99, "chr1", start, 60, "50M"),
             sam("far", 99, "chr9", 100, 60, "50M")]  # fmt: skip
    t = m.parse_sam(lines, cal)
    assert sorted(t.exon.tolist()) == sorted([a, b, a])
    assert set(t.qhash.tolist()) == {zlib.crc32(b"r1")}


def test_both_reads_of_a_pair_are_one_fragment_and_only_confident_reads_count():
    cal = catalogue()
    i = idx(cal, "GB", 5)
    s = int(cal.cds_start[i])
    t = m.parse_sam([sam("p", 99, "chr1", s, 60, "100M"), sam("p", 147, "chr1", s + 50, 60, "100M"),
                     sam("q", 99, "chr1", s, 3, "100M"), sam("q", 147, "chr1", s + 60, 0, "100M")], cal)  # fmt: skip
    q20, every = m.counts_of(t, cal)
    assert q20[i] == 1 and every[i] == 2 and q20.sum() == 1


def test_a_narrower_window_is_applied_to_the_same_reads():
    cal = catalogue()
    i = idx(cal, "GC", 2)
    t = m.parse_sam([sam("edge", 99, "chr1", int(cal.win_start[i]), 60, "50M")], cal)
    assert m.fragment_counts(t, cal)[i] == 1
    cal.win_start[i] = cal.cds_start[i] - 50
    assert m.fragment_counts(t, cal)[i] == 0


def test_windows_never_overlap_and_shrink_only_where_an_intron_is_short():
    cds = [("chr1", 1000, 1100), ("chr1", 1300, 1400), ("chr1", 5000, 5100), ("chr2", 5200, 5300)]
    assert m.window_of(cds, 0) == (750, 1200) and m.window_of(cds, 1) == (1201, 1650)  # cut at the midpoint
    assert m.window_of(cds, 2) == (4750, 5350)  # the next exon is on another chromosome
    assert m.window_of(cds, 1, shrink=0.25) == (1250, 1650)  # 199 bases to the left: a flank of 50 at least
    assert m.window_of(cds, 2, shrink=0.25) == (4750, 5350)  # long introns keep the full flank


def test_htslib_never_looks_a_reference_up_online():
    env = m._local_env()
    assert "http" not in env["REF_PATH"] and env["REF_PATH"] == env["REF_CACHE"]


# --- the panel ----------------------------------------------------------------------------------------------------------


def test_the_panel_reads_most_exons_and_names_why_it_cannot_read_the_rest(panel):
    assert abs(float(np.median(panel.per_copy[panel.readable])) - PER_COPY) < 6
    assert panel.why[idx(panel, "GF", 3)] == "near_identical_copy"
    assert "too_few_reads" in panel.why[idx(panel, "GF", 4)]
    assert panel.readable.sum() == panel.n - 2
    assert float(np.sqrt(np.median(panel.extra_var[panel.readable]))) < 0.05


def test_the_calibration_round_trips_with_its_header(tmp_path, panel):
    path = tmp_path / "cal.tsv"
    m.write_calibration(path, panel, {"pipeline": "synthetic", "genomes": "30"})
    back = m.read_calibration(path)
    assert back.header == {"pipeline": "synthetic", "genomes": "30"}
    assert back.genes == panel.genes and np.allclose(back.per_copy, panel.per_copy, atol=1e-3)
    assert (back.readable == panel.readable).all() and back.why == panel.why
    path.write_text(path.read_text().replace("#gene\tchrom", "#symbol\tchrom"))
    with pytest.raises(ValueError, match="columns"):
        m.read_calibration(path)


def test_count_tables_round_trip_and_a_missing_exon_is_refused(tmp_path, panel):
    q, a = counts(panel, "male", np.random.default_rng(1))
    path = tmp_path / "c.tsv"
    m.write_counts(path, panel, q, a)
    q2, a2 = m.read_counts(path, panel)
    assert (q2 == q).all() and (a2 == a).all()
    path.write_text("\n".join(path.read_text().splitlines()[:-1]) + "\n")
    with pytest.raises(ValueError, match="missing"):
        m.read_counts(path, panel)


# --- the caller and its rules ---------------------------------------------------------------------------------------------


def test_nothing_changed_is_called_with_no_event_and_never_a_verdict_beyond_the_exons_read(panel):
    rows = run(panel)
    assert {r["status"] for r in rows.values()} == {"called"}
    assert {r["finding"] for r in rows.values()} == {"none"}
    assert rows["GF"]["n_read"] == 18 and rows["GF"]["unread_ranks"] == [3, 4]
    assert rows["GF"]["unread_reasons"] == ["near_identical_copy", "too_few_reads"]
    assert "single_exon_changes" in rows["GA"]["not_assessed"]


def test_one_copy_lost_over_several_exons_is_a_confident_deletion(panel):
    lost = {idx(panel, "GB", k): 1 for k in (6, 7, 8)}
    r = run(panel, change=lost)["GB"]
    assert (r["status"], r["finding"]) == ("called", "deletion")
    (e,) = r["events"]
    assert (e["kind"], e["level"], e["first_rank"], e["last_rank"], e["copies"], e["expected"]) == (
        "deletion", "confident", 6, 8, 1, 2)
    assert e["score"] >= m.SCORE_CONFIDENT and 0.4 < e["ratio"] < 0.6 and not e["whole_gene"]


def test_both_copies_lost_and_a_mans_only_x_copy_lost_are_flagged(panel):
    r = run(panel, change={idx(panel, "GD", k): 0 for k in (2, 3)})["GD"]
    assert r["events"][0]["copies"] == 0 and "both_copies_lost" in r["flags"]
    x = run(panel, sex="male", change={idx(panel, "GX", k): 0 for k in (4, 5, 6)})["GX"]
    assert (x["status"], x["expected_copies"]) == ("called", 1)
    assert x["events"][0]["copies"] == 0 and "only_copy_lost" in x["flags"]


def test_an_extra_copy_is_a_duplication_whose_place_is_unknown(panel):
    r = run(panel, change={idx(panel, "GE", k): 3 for k in range(1, 21)})["GE"]
    assert r["finding"] == "duplication" and r["events"][0]["whole_gene"]
    assert "duplication_position_unknown" in r["flags"] and "whole_gene_event" in r["flags"]


def test_a_single_exon_is_at_most_weak_and_makes_the_row_low_confidence(panel):
    r = run(panel, change={idx(panel, "GA", 10): 0})["GA"]
    assert r["status"] == "low_confidence" and r["events"][0]["level"] == "weak"
    assert r["events"][0]["n_exons"] == 1 and "single_exon_event" in r["reasons"]


def test_a_noisy_sample_is_a_no_call_everywhere_and_carries_no_event(panel):
    rows = run(panel, noise=0.4, change={idx(panel, "GB", k): 1 for k in (6, 7, 8)})
    assert {r["status"] for r in rows.values()} == {"no_call"}
    assert all("noisy_sample" in r["reasons"] and r["finding"] is None and not r["events"] for r in rows.values())


def test_three_genes_of_one_chromosome_changed_one_way_are_a_large_scale_change_not_exon_events(panel):
    gained = {i: 3 for g in ("GA", "GB", "GC") for i in np.where(panel.gene == g)[0]}
    rows = run(panel, change=gained)
    assert all(rows[g]["status"] == "no_call" and "large_scale_change" in rows[g]["reasons"] for g in ("GA", "GB", "GC"))
    assert rows["GD"]["status"] == "called"  # another chromosome is still read


def test_chrx_that_does_not_match_the_registered_sex_and_an_unknown_sex_are_no_calls(panel):
    two = {i: 2 for i in np.where(panel.is_x)[0]}
    rows = run(panel, sex="male", change=two)  # a man whose chrX reads as two copies
    assert rows["GX"]["status"] == "no_call" and "sex_chromosome_mismatch" in rows["GX"]["reasons"]
    assert rows["GA"]["status"] == "called"
    q, a = counts(panel, "female", np.random.default_rng(5))
    unknown = {r["gene"]: r for r in m.call(panel, q, a, None)[0]}
    assert unknown["GX"]["status"] == "no_call" and "sex_unknown" in unknown["GX"]["reasons"]
    assert unknown["GX"]["expected_copies"] is None


def test_an_exon_this_file_maps_badly_is_left_unread_but_a_real_loss_of_reads_is_not_hidden(panel):
    i = idx(panel, "GD", 9)
    r = run(panel, unique={i: 0.3})["GD"]
    assert 9 in r["unread_ranks"] and "exons_unread_in_this_file" in r["flags"] and r["finding"] == "none"
    # few reads of any quality: the own-share check is not applied, so a deletion of both copies stays visible
    lost = {idx(panel, "GD", k): 0 for k in (8, 9, 10)}
    r = run(panel, change=lost, unique={i: 0.3})["GD"]
    assert r["finding"] == "deletion" and 9 in r["events"][0]["ranks"]
    # reads split between the gene and a second copy in the file's reference (CBS in BWA-MEM files): about half the
    # reads of any quality and few placed confidently. Those exons are unread, never "both copies lost".
    split = {idx(panel, "GD", k): 1 for k in range(5, 13)}
    r = run(panel, change=split, unique={idx(panel, "GD", k): 0.2 for k in range(5, 13)})["GD"]
    assert set(range(5, 13)) <= set(r["unread_ranks"]) and r["finding"] == "none" and r["status"] == "called"


# --- the table and the step ---------------------------------------------------------------------------------------------


def test_the_rows_fill_the_schema_and_round_trip_through_parquet(monkeypatch, tmp_path, panel):
    monkeypatch.setattr(m, "LAKE", tmp_path)
    q, a = counts(panel, "female", np.random.default_rng(3), change={idx(panel, "GB", k): 1 for k in (6, 7, 8)})
    rows, _ = m.call(panel, q, a, "female")
    for r in rows:
        r["segments"] = r.pop("events")
        r.update(transcript_id="T", aligner="DRAGEN", method=m.METHOD, method_version=m.METHOD_VERSION,
                 calibration=panel.label())
    path = m.write_table("S1", rows)
    got = duckdb.connect().execute(f"SELECT gene, status, segments FROM '{path}' WHERE gene = 'GB'").fetchone()
    assert got[1] == "called" and got[2][0]["first_rank"] == 6 and got[2][0]["level"] == "confident"


def test_a_sample_without_reads_is_refused(tmp_path):
    from genomemo.config import Sample

    s = Sample(id="S1", label="S1", sex="female", role=None, vcf=tmp_path / "s.vcf.gz", callable_bed=None,
               mother=None, father=None, notes=None)  # fmt: skip
    with pytest.raises(ValueError, match="cram"):
        m.build_exons(s)


def test_the_shipped_calibration_holds_the_108_genes_aggregate_numbers_only_and_says_where_it_came_from():
    cal = m.calibration()
    assert len(cal.genes) == 108 and not set(m.NOT_READ) & set(cal.genes)
    for key in ("pipeline", "reference", "genomes", "women", "men", "built", "window", "rebuild"):
        assert cal.header.get(key), key
    assert int(cal.header["genomes"]) >= 20
    text = m.CALIBRATION_PATH.read_text()
    assert not re.search(r"\b(HG|NA)\d{5}\b", text)  # no sample id
    assert cal.readable.mean() > 0.9
    assert set(cal.chrom.tolist()) <= {f"chr{c}" for c in [*range(1, 23), "X"]}
