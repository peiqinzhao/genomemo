"""CYP21A2 from the reads: reading SAM records, copies from depth, the likelihood fits and every status and finding.
Synthetic reads and synthetic counts only; no sample's genotype appears here."""

from __future__ import annotations

import re
from dataclasses import replace

import pytest

from genomemo.reads import cyp21a2 as m

DEPTH = 30.0
IDX = m.SITE_INDEX


def bins_for(cn: float, depth: float = DEPTH, left: float | None = None, aligner: str = "DRAGEN") -> list[int]:
    """Depth bins of the window: the flanks at `depth`, the CYP21 segment at `cn` copies, the rest of RCCX at 4."""
    n = (m.WINDOW[1] - m.WINDOW[0] + 1) // m.BIN
    bins = [round(depth * m.BIN)] * n
    if left is not None:
        for i in m._bins_of(*m.FLANKS[0]):
            bins[i] = round(left * m.BIN)
    flank = m.flank_depth(bins)[0]
    cal = m.CALIBRATIONS.get(aligner, m.CALIBRATION)
    for name in ("whr1b", "c4", "herv", "tnx", "cyp21"):  # CYP21 last: it wins a bin it shares with a neighbour
        c = cn if name == "cyp21" else 4
        for i in m.SEGMENT_BINS[name]:
            bins[i] = round(c * cal[name] * flank / 8 * m.BIN)
    return bins


def gp(G: int, P: int) -> list[int]:
    """Site counts [gene-locus G, P, O, pseudo-locus G, P, O] with every read at the gene locus."""
    return [G, P, 0, 0, 0, 0]


def at(T: int, k: int, per_copy: int = 30) -> list[int]:
    """Counts at a site where k of T copies carry the gene's base."""
    n = per_copy * T
    G = round(n * k / T)
    return gp(G, n - G)


def feats(T: int = 4, g: int = 2, cn: float | None = None, over: dict[str, list[int]] | None = None,
          frags: tuple[str, ...] = (), mq0: float = 0.3, alt: dict[str, int] | None = None,
          aligner: str | None = "DRAGEN", depth: float = DEPTH, left: float | None = None) -> m.Features:  # fmt: skip
    """Features of a person with T CYP21 copies of which g carry the gene's bases; `over` replaces sites' counts."""
    sites = {}
    for s in m.SITES:
        sites[s.id] = gp(30 * T, 0) if s.kind == "plp" else at(T, g)
    sites.update(over or {})
    q = 400
    mapq = {"gene": [round(q * mq0), 0, q - round(q * mq0)], "pseudo": [round(q * mq0), 0, q - round(q * mq0)]}
    return m.Features(bins=bins_for(T if cn is None else cn, depth, left, aligner or "DRAGEN"), bins_q1=[],
                      sites=sites, frags=list(frags), mapq=mapq, alt=alt or {}, aligner=aligner)  # fmt: skip


def llr(G: int, P: int, k: int, g: int, T: int) -> float:
    return m._ll(G, P, k, T) - m._ll(G, P, g, T)


def pairs(*obs: tuple[str, str], n: int, span: int = 350) -> tuple[str, ...]:
    """n read pairs, each showing the given (site, code) observations."""
    return tuple(",".join(f"{IDX[s]}{c}" for s, c in sorted(obs, key=lambda x: IDX[x[0]])) + f"|{span}" for _ in range(n))


C844, ANCHOR = "psv069", "psv068"  # c.844G>T and a gene-side anchor 97 bases before it


# --- the site table ----------------------------------------------------------------------------------------------


def test_the_site_table_is_aggregate_and_names_every_assessed_variant():
    text = m.SITES_FILE.read_text()
    assert not re.search(r"\b(HG|NA|GM)\d{5}\b", text)  # no sample id
    assert len(m.SITES) == 179 and len({s.id for s in m.SITES}) == 179
    for sid in (*m.PROMOTER, *m.POINT, *m.PLACED):
        s = m.SITE[sid]
        assert s.hgvs_c.startswith("c.") and s.clinvar_id.isdigit(), sid
        assert m.CHROM == "chr6" and m.GENE_WINDOW[0] <= s.gene_pos <= m.GENE_WINDOW[1]
    assert {m.variant_class(m.SITE[s].emqn) for s in m.PROMOTER} == {"non_classic"}
    assert m.variant_class(m.SITE["psv053"].emqn) == "classic"  # c.293-13C>G
    assert m.USED_BLOCKS == ("upstream", "intron2", "exon4_6")


@pytest.mark.parametrize(("emqn", "cls"), [("SW", "classic"), ("SV", "classic"), ("NC", "non_classic"),
                                           ("NC-SV", "mixed"), ("", "not_listed"), ("WT", "not_listed")])  # fmt: skip
def test_the_emqn_label_gives_a_class_of_the_variant(emqn, cls):
    assert m.variant_class(emqn) == cls


def test_disease_sites_are_never_anchors_or_block_sites():
    disease = set(m.PROMOTER) | set(m.POINT) | set(m.PLACED) | set(m.NOT_READ)
    assert not disease & (m.GENE_ANCHORS | m.PSEUDO_ANCHORS)
    assert not disease & {s for ids in m.BLOCK_SITES.values() for s in ids}


# --- reading the reads -------------------------------------------------------------------------------------------


def sam(name: str, flag: int, pos: int, cigar: str, seq: str, mapq: int = 60, chrom: str = "chr6") -> str:
    return "\t".join([name, str(flag), chrom, str(pos), str(mapq), cigar, "=", "0", "0", seq, "I" * len(seq)]) + "\n"


def with_base(length: int, offset: int, base: str) -> str:
    return "A" * offset + base + "A" * (length - offset - 1)


def test_depth_counts_every_primary_read_whatever_its_mapping_quality():
    lo = m.WINDOW[0]
    lines = ["@HD\tVN:1.6\n",
             sam("a", 0, lo, "100M", "A" * 100, mapq=0),
             sam("b", 0x400, lo, "100M", "A" * 100),  # duplicate
             sam("c", 0x100, lo, "100M", "A" * 100),  # secondary
             sam("d", 0x800, lo, "100M", "A" * 100),  # supplementary
             sam("e", 0, 4_000_100, "100M", "A" * 100, chrom="chr6_GL000250v2_alt"),
             sam("f", 0, 100, "100M", "A" * 100, chrom="chr6_GL000250v2_alt_unknown")]  # fmt: skip
    f = m.parse_reads(lines)
    assert f.bins[0] == 100 and f.bins_q1[0] == 0
    assert f.alt == {"chr6_GL000250v2_alt": 1}
    assert f.n_records == 3


def test_a_site_is_read_on_both_copies_and_pairs_keep_their_sites():
    s = m.SITE["psv053"]  # c.293-13: gene C, pseudogene G
    lines = [sam("p1", 0x1, s.gene_pos - 50, "100M", with_base(100, 50, s.gene_allele)),
             sam("p2", 0x1, s.pseudo_pos - 50, "100M", with_base(100, 50, s.pseudo_allele)),
             sam("p3", 0x1, s.gene_pos - 50, "100M", with_base(100, 50, s.pseudo_allele), mapq=0)]  # fmt: skip
    f = m.parse_reads(lines)
    assert f.sites["psv053"] == [1, 1, 0, 0, 1, 0]
    assert f.mapq["gene"] == [1, 0, 1] and f.mapq["pseudo"] == [0, 0, 1]
    obs = [fr.split("|")[0].split(",") for fr in f.frags]
    assert sorted(x for o in obs for x in o if x.startswith(f"{IDX['psv053']}")) == [f"{IDX['psv053']}G", f"{IDX['psv053']}P",
                                                                                   f"{IDX['psv053']}P"]  # fmt: skip


def test_insertions_and_deletions_are_read_as_the_copy_they_match():
    dup = m.SITE["psv070"]  # c.923dup: the pseudogene carries one more base
    d8 = m.SITE["psv056"]  # c.332_339del: the gene carries 8 more bases
    lines = [sam("i1", 0, dup.gene_pos - 50, "50M1I49M", "A" * 100),  # the extra base: pseudogene-like
             sam("i2", 0, dup.gene_pos - 50, "100M", "A" * 100),  # none: the gene's
             sam("d1", 0, d8.gene_pos - 49, "50M8D50M", "A" * 100),  # 8 bases missing: pseudogene-like
             sam("d2", 0, d8.gene_pos - 49, "100M", "A" * 100)]  # fmt: skip
    f = m.parse_reads(lines)
    assert f.sites["psv070"][:2] == [1, 1]
    assert f.sites["psv056"][:2] == [1, 1]


def test_htslib_never_looks_a_reference_up_online(monkeypatch):
    monkeypatch.setenv("REF_PATH", "https://example.org/%s")
    env = m._local_env()
    for key in ("REF_PATH", "REF_CACHE"):
        assert "http" not in env[key] and env[key].startswith(str(m.DATA))


def test_a_missing_samtools_stops_before_anything_is_read(monkeypatch):
    import genomemo.vcftools as vt

    monkeypatch.setattr(vt.shutil, "which", lambda _: None)
    with pytest.raises(RuntimeError, match="samtools not found"):
        m.scan_reads("missing.cram")


# --- copies from depth -------------------------------------------------------------------------------------------


@pytest.mark.parametrize("cn", [2, 3, 4, 5, 6])
def test_copies_from_depth(cn):
    assert m.copy_numbers(bins_for(cn))["cyp21"] == pytest.approx(cn, abs=0.01)


def test_each_validated_aligner_has_its_own_calibration_and_others_get_dragens():
    assert m.calibration_for("BWA-MEM")[0] == "BWA-MEM"
    assert m.calibration_for("minimap2")[0] == "DRAGEN" and m.calibration_for(None)[0] == "DRAGEN"
    row = m.assess(feats(aligner="BWA-MEM"))
    assert row["calibration"] == "BWA-MEM" and row["copies_estimate"] == pytest.approx(4, abs=0.01)
    assert row["status"] == "called"


# --- the likelihood fits -----------------------------------------------------------------------------------------


def test_variant_copies_come_from_a_likelihood_fit_not_from_rounding():
    lls = m.fit_share(27, 9, 2)  # 27 of 36 pairs on gene copies show the variant
    assert round(2 * 27 / 36) == 2  # rounding (rule version 3) said every gene copy
    assert max(range(3), key=lambda v: lls[v]) == 1  # the fit says one
    lls = m.fit_share(20, 0, 2)
    assert max(range(3), key=lambda v: lls[v]) == 2
    with pytest.raises(ValueError):
        m.fit_share(3, 0, 0)


def test_the_promoter_is_counted_once_per_read_pair():
    frs = m._frag_dicts(m.Features(bins=[], bins_q1=[], sites={}, mapq={}, frags=[
        *pairs(("psv018", "G"), ("psv019", "G"), ("psv020", "G"), ("psv021", "G"), n=3),
        *pairs(("psv018", "G"), ("psv019", "P"), ("psv020", "P"), ("psv021", "P"), n=2),
        *pairs(("psv021", "P"), n=1),
        *pairs(("psv053", "G"), n=5),  # no promoter site: not counted
    ]))  # fmt: skip
    assert m.promoter_pairs(frs) == (3, 3)


# --- findings and statuses ---------------------------------------------------------------------------------------


def test_nothing_seen_is_called_and_lists_what_was_not_assessed():
    row = m.assess(feats())
    assert (row["status"], row["finding"], row["copies"], row["gene_like_copies"]) == ("called", "none_seen", 4, 2)
    assert row["reasons"] == [] and row["variants"] == []
    assert set(row["not_assessed"]) == set(m.NOT_ASSESSED)
    assert "two_intact_copies_on_one_chromosome_none_on_the_other" in row["not_assessed"]


def test_a_dip_at_a_point_site_is_a_carrier_pattern():
    row = m.assess(feats(over={"psv053": at(4, 1)}))
    assert (row["status"], row["finding"]) == ("called", "carrier_pattern")
    assert row["variants"] == [m.SITE["psv053"].hgvs_c] and row["variant_copies"] == [1]
    assert row["variant_evidence"] == ["dip"] and row["variant_classes"] == ["classic"]
    assert row["clinvar_ids"] == [m.SITE["psv053"].clinvar_id] and row["legacy_names"] == [m.SITE["psv053"].legacy]
    assert row["gene_like_without_variant"] == 1


def test_the_four_promoter_sites_are_one_change():
    over = {s: at(4, 1) for s in m.PROMOTER}
    over["psv018"] = at(4, 1, per_copy=10)  # one site with fewer reads
    row = m.assess(feats(over=over))
    assert row["variants"] == [m.PROMOTER_NAME] and row["variant_copies"] == [1]
    assert row["variant_classes"] == ["non_classic"] and len(row["clinvar_ids"][0].split(";")) == 4
    assert row["finding"] == "carrier_pattern" and "weak_dip" not in row["reasons"]


def test_the_promoter_read_pairs_can_show_a_conversion_the_sites_show_only_weakly():
    over = {s: gp(20, 30) for s in m.PROMOTER}  # each site alone: below the variant line
    assert all(llr(20, 30, 1, 2, 4) < m.POINT_LLR for _ in m.PROMOTER)
    frags = (*pairs(*((s, "G") for s in m.PROMOTER), n=30), *pairs(*((s, "P") for s in m.PROMOTER), n=90))
    row = m.assess(feats(over=over, frags=frags))
    assert row["variants"] == [m.PROMOTER_NAME] and row["finding"] == "carrier_pattern"


def test_a_weak_dip_is_named_and_never_makes_a_carrier_pattern():
    G, P = 16, 44
    assert m.WEAK_LLR <= llr(G, P, 1, 2, 4) < m.POINT_LLR
    row = m.assess(feats(over={"psv053": gp(G, P)}))
    assert row["finding"] == "none_seen" and row["status"] == "low_confidence"
    assert row["reasons"] == ["weak_dip"] and row["weak_dips"] == [m.SITE["psv053"].hgvs_c]
    assert row["variants"] == []


def test_no_intact_copy_only_without_any_read_of_the_genes_base_and_always_low_confidence():
    row = m.assess(feats(over={"psv053": gp(0, 120)}))
    assert row["finding"] == "no_intact_copy_pattern" and row["status"] == "low_confidence"
    assert "no_intact_copy_pattern" in row["reasons"] and row["gene_like_without_variant"] == 0
    row = m.assess(feats(over={"psv053": gp(2, 118)}))  # the fit says none left, but two reads show the gene base
    assert row["finding"] == "cannot_tell" and "variant_copies_uncertain" in row["reasons"]
    assert row["unplaced_variants"] == [m.SITE["psv053"].hgvs_c]


def test_a_variant_beside_two_or_more_gene_like_copies_cannot_be_told():
    row = m.assess(feats(T=5, g=3, over={"psv053": at(5, 2)}))
    assert row["gene_like_copies"] == 3 and row["finding"] == "cannot_tell"
    assert "variant_beside_two_or_more_gene_like_copies" in row["flags"]


def test_two_variant_tracts_with_two_gene_like_copies_cannot_be_told():
    over = {s: at(4, 1) for s in m.PROMOTER} | {"psv070": at(4, 1)}
    row = m.assess(feats(over=over))
    assert row["finding"] == "cannot_tell" and "variant_tracts_phase_unknown" in row["flags"]
    assert len(row["variants"]) == 2


def test_a_placed_variant_on_one_of_two_gene_copies_is_a_carrier_pattern():
    frags = (*pairs((ANCHOR, "G"), (C844, "G"), n=12), *pairs((ANCHOR, "G"), (C844, "P"), n=12))
    row = m.assess(feats(frags=frags))
    assert row["variants"] == [m.SITE[C844].hgvs_c] and row["variant_evidence"] == ["placed"]
    assert row["variant_copies"] == [1] and row["finding"] == "carrier_pattern"
    assert row["variant_classes"] == ["non_classic"]
    assert row["placement"] == [f"{m.SITE[C844].hgvs_c} gene_ref=12 gene_var=12 pseudo_var=0 unplaced_var=0"]


def test_a_share_between_one_and_two_copies_is_one_copy_with_reads_of_the_genes_base():
    frags = (*pairs((ANCHOR, "G"), (C844, "P"), n=27), *pairs((ANCHOR, "G"), (C844, "G"), n=9))
    row = m.assess(feats(frags=frags))
    assert row["variant_copies"] == [1] and row["finding"] == "carrier_pattern"


def test_a_placed_variant_on_every_gene_copy_needs_no_read_of_the_genes_base():
    row = m.assess(feats(frags=pairs((ANCHOR, "G"), (C844, "P"), n=20)))
    assert row["finding"] == "no_intact_copy_pattern" and row["status"] == "low_confidence"


def test_a_small_share_on_gene_copies_is_weak_and_cannot_be_told():
    frags = (*pairs((ANCHOR, "G"), (C844, "P"), n=3), *pairs((ANCHOR, "G"), (C844, "G"), n=20))
    row = m.assess(feats(frags=frags))
    assert row["finding"] == "cannot_tell" and row["reasons"] == ["variant_placement_weak"]
    assert row["variants"] == []


def test_variant_reads_that_cannot_be_placed_cannot_be_told():
    row = m.assess(feats(frags=pairs((C844, "P"), n=5)))
    assert row["finding"] == "cannot_tell" and row["reasons"] == ["variant_unplaced"]
    assert row["unplaced_variants"] == [m.SITE[C844].hgvs_c]


def test_an_anchor_this_person_does_not_share_is_left_out_and_named():
    row = m.assess(feats(over={ANCHOR: at(4, 4)}))
    assert "anchors_not_used" in row["flags"] and row["anchors_not_used"] == [m.SITE[ANCHOR].c_pos]
    frags = (*pairs((ANCHOR, "G"), (C844, "G"), n=12), *pairs((ANCHOR, "G"), (C844, "P"), n=12))
    row = m.assess(feats(over={ANCHOR: at(4, 4)}, frags=frags))
    assert row["variants"] == [] and row["finding"] == "cannot_tell"  # the pairs could not be placed without it


def test_blocks_that_differ_are_flagged_and_the_highest_counts():
    over = {s: at(5, 3) for s in m.BLOCK_SITES["exon4_6"]}
    row = m.assess(feats(T=5, g=2, over=over))
    assert "blocks_differ" in row["flags"] and row["gene_like_copies"] == 3
    assert dict(zip(row["blocks"], row["block_copies"], strict=True))["upstream"] == 2


@pytest.mark.parametrize(("kw", "reason"), [
    ({"cn": 4.45}, "copy_number_between_integers"),
    ({"T": 1, "g": 1, "cn": 1.2}, "copy_number_below_two"),
    ({"aligner": "minimap2"}, "aligner_not_validated"),
    ({"aligner": None}, "aligner_not_validated"),
    ({"over": {s: gp(1, 1) for b in m.USED_BLOCKS for s in m.BLOCK_SITES[b]}}, "gene_like_copies_uncertain"),
])  # fmt: skip
def test_doubts_make_low_confidence(kw, reason):
    row = m.assess(feats(**kw))
    assert row["status"] == "low_confidence" and reason in row["reasons"]
    assert row["copies"] is not None and row["finding"] is not None


@pytest.mark.parametrize(("kw", "reason"), [
    ({"depth": 10.0}, "flank_depth_low"),
    ({"left": 40.0}, "flank_balance"),
    ({"mq0": 0.01}, "mapq_filtered"),
    ({"alt": {"chr6_GL000250v2_alt": 500}}, "reads_on_alt_contig"),
    ({"over": {s: gp(0, 0) for b in m.USED_BLOCKS for s in m.BLOCK_SITES[b]}}, "no_block"),
])  # fmt: skip
def test_no_call_carries_no_copy_number_and_no_finding(kw, reason):
    kw = {"over": {"psv053": at(4, 1)}} | kw  # a carrier's reads, too: a no_call still says nothing
    row = m.assess(feats(**kw))
    assert row["status"] == "no_call" and reason in row["reasons"]
    assert row["finding"] is None and row["copies"] is None and row["gene_like_copies"] is None
    assert row["variants"] == [] and set(row["not_assessed"]) == set(m.NOT_ASSESSED)


# --- the file and the table --------------------------------------------------------------------------------------


def test_the_alignment_must_have_chr6_and_grch38s_alt_contigs():
    ok = {"chr6": (170_805_979, ""), "chr6_GL000251v2_alt": (4_795_265, "")}
    assert m.check_alignment(ok) == ["chr6_GL000251v2_alt"]
    with pytest.raises(RuntimeError, match="no chr6"):
        m.check_alignment({"chr7": (1, "")})
    with pytest.raises(RuntimeError, match="GRCh38"):
        m.check_alignment({"chr6": (170_805_979, ""), "chr6_GL000251v2_alt": (4_000_000, "")})


def test_a_sample_without_reads_is_refused(tmp_path):
    from genomemo.config import Sample

    sample = Sample(id="SYNTH", label="synthetic", sex="female", role=None, vcf=tmp_path / "x.vcf.gz",
                    callable_bed=None, mother=None, father=None, notes=None, cram=None)  # fmt: skip
    with pytest.raises(ValueError, match="no `cram`"):
        m.build_cyp21a2(sample)
    with pytest.raises(FileNotFoundError):
        m.build_cyp21a2(replace(sample, cram=tmp_path / "missing.cram"))


def test_the_row_fills_the_schema_and_round_trips_through_parquet(monkeypatch, tmp_path):
    import duckdb

    monkeypatch.setattr(m, "LAKE", tmp_path)
    for f in (feats(over={"psv053": at(4, 1)}), feats(depth=10.0)):
        row = m.assess(f)
        row.update(transcript=m.TRANSCRIPT, clinvar_release=m.CLINVAR_RELEASE, method=m.METHOD,
                   method_version=m.METHOD_VERSION)  # fmt: skip
        assert set(row) == {c for c, _ in m.SCHEMA}
        out = m.write_table("SYNTH", row)
        back = duckdb.connect().execute(f"SELECT status, finding, copies, variants, not_assessed FROM '{out}'").fetchone()
        assert back == (row["status"], row["finding"], row["copies"], row["variants"], list(m.NOT_ASSESSED))
    assert sorted(p.name for p in (tmp_path / m.TABLE).iterdir()) == ["sample=SYNTH"]
    assert sorted(p.name for p in (tmp_path / m.TABLE / "sample=SYNTH").iterdir()) == ["cyp21a2.parquet"]
