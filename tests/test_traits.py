"""Unit tests for the traits module: haplotype enumeration and status -> reading mapping.

Synthetic inputs only: genotype dicts are built by hand in the shape genotype_sites returns.
No sample data is read.
"""

from __future__ import annotations

import copy

import pytest

from genomemo.traits.evaluate import (
    CANNOT_READ,
    enumerate_haplotype_pairs,
    evaluate_entry,
    match_diplotypes,
)
from genomemo.traits.panel import PanelError, load_panel, parse_panel


def g(status: str, *, confident: bool | None = None, notes: tuple[str, ...] = ()) -> dict:
    """A genotype_sites-shaped dict. confident defaults to genotype_sites' own rule."""
    if confident is None:
        confident = status != "unknown" and not notes
    return {"status": status, "confident": confident, "notes": list(notes)}


def reading(label: str) -> dict:
    return {"label": label, "text": f"text for {label}"}


def single(
    eid: str,
    chrom: str = "chr1",
    pos: int = 100,
    ref: str = "A",
    alt: str = "G",
    hemi: bool = False,
) -> dict:
    readings = {k: reading(f"{eid}:{k}") for k in ("hom_ref", "het", "hom_alt")}
    if hemi:
        readings["hemi_alt"] = reading(f"{eid}:hemi_alt")
    return {
        "id": eid, "category": "c", "title": eid, "gene": "GENE",
        "sites": [{"rsid": "rs1", "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}],
        "readings": readings, "evidence": "strong", "effect": "e", "population": "p", "pmids": [1],
    }  # fmt: skip


APOE_LIKE = {
    "id": "apoe_like", "category": "c", "title": "t", "gene": "APOE",
    "sites": [
        {"rsid": "rs10", "chrom": "chr19", "pos": 1000, "ref": "T", "alt": "C"},
        {"rsid": "rs11", "chrom": "chr19", "pos": 1138, "ref": "C", "alt": "T"},
    ],
    "haplotypes": {"e1": ["C", "T"], "e2": ["T", "T"], "e3": ["T", "C"], "e4": ["C", "C"]},
    "readings": {
        **{f"{a}/{b}": reading(f"{a}/{b}") for a, b in [
            ("e1", "e1"), ("e1", "e2"), ("e1", "e3"), ("e1", "e4"), ("e2", "e2"),
            ("e2", "e3"), ("e2", "e4"), ("e3", "e3"), ("e3", "e4"), ("e4", "e4")]},
        "e4/e2|e3/e1": reading("ambiguous e2/e4 or e1/e3"),
    },
    "evidence": "strong", "effect": "e", "population": "p", "pmids": [1], "sensitive": True,
}  # fmt: skip

THREE_SITE = {
    "id": "three", "category": "c", "title": "t", "gene": "TAS2R38",
    "sites": [
        {"rsid": "rs20", "chrom": "chr7", "pos": 300, "ref": "C", "alt": "G"},
        {"rsid": "rs21", "chrom": "chr7", "pos": 200, "ref": "G", "alt": "A"},
        {"rsid": "rs22", "chrom": "chr7", "pos": 100, "ref": "T", "alt": "C"},
    ],
    "haplotypes": {"PAV": ["G", "G", "C"], "AVI": ["C", "A", "T"]},
    "readings": {"PAV/PAV": reading("PAV/PAV"), "PAV/AVI": reading("PAV/AVI"), "AVI/AVI": reading("AVI/AVI")},
    "evidence": "strong", "effect": "e", "population": "p", "pmids": [1],
}  # fmt: skip

# Two named pairs fit a double heterozygote and no ambiguity text is given.
NO_AMBIG_TEXT = {
    "id": "noambig", "category": "c", "title": "t", "gene": "G",
    "sites": [
        {"rsid": "rs30", "chrom": "chr2", "pos": 10, "ref": "A", "alt": "G"},
        {"rsid": "rs31", "chrom": "chr2", "pos": 20, "ref": "C", "alt": "T"},
    ],
    "haplotypes": {"a": ["A", "C"], "b": ["G", "T"], "c": ["A", "T"], "d": ["G", "C"]},
    "readings": {f"{x}/{y}": reading(f"{x}/{y}") for x, y in [
        ("a", "a"), ("a", "b"), ("a", "c"), ("a", "d"), ("b", "b"),
        ("b", "c"), ("b", "d"), ("c", "c"), ("c", "d"), ("d", "d")]},
    "evidence": "limited", "effect": "e", "population": "p", "pmids": [1],
}  # fmt: skip


def make_panel(*entries: dict):
    return parse_panel({
        "panel": {"id": "test", "version": "0", "title": "t"},
        "evidence_grades": {"strong": "s", "moderate": "m", "limited": "l"},
        "categories": {"c": "category"},
        "entries": [copy.deepcopy(e) for e in entries],
    })  # fmt: skip


@pytest.fixture(scope="module")
def panel():
    return make_panel(
        single("auto"),
        single("xlinked", chrom="chrX", pos=154_532_269, ref="C", alt="A", hemi=True),
        single("mito", chrom="chrM", pos=1555),
        APOE_LIKE,
        THREE_SITE,
        NO_AMBIG_TEXT,
    )


# ---------------------------------------------------------------- haplotype enumeration


@pytest.mark.parametrize(
    "genotypes, n_pairs",
    [
        ([("A", "A"), ("C", "C")], 1),
        ([("A", "G"), ("C", "C")], 1),
        ([("A", "G"), ("C", "T")], 2),
        ([("A", "G"), ("C", "T"), ("G", "T")], 4),
        ([("A", "G"), ("C", "T"), ("G", "T"), ("A", "C")], 8),
    ],
)
def test_pair_count_is_two_to_the_hets_minus_one(genotypes, n_pairs):
    assert len(enumerate_haplotype_pairs(genotypes)) == n_pairs


def test_double_het_pairs_are_the_two_phasings():
    pairs = enumerate_haplotype_pairs([("T", "C"), ("C", "T")])
    assert pairs == {(("C", "C"), ("T", "T")), (("C", "T"), ("T", "C"))}


def test_every_pair_reproduces_the_genotypes():
    genotypes = [("A", "G"), ("C", "C"), ("G", "T")]
    for h1, h2 in enumerate_haplotype_pairs(genotypes):
        for (a, b), x, y in zip(genotypes, h1, h2):
            assert sorted((x, y)) == sorted((a, b))


def test_match_apoe_double_het_gives_both_named_pairs(panel):
    e = panel.entry("apoe_like")
    named, unnamed = match_diplotypes(e, [("T", "C"), ("C", "T")])
    assert named == ["e1/e3", "e2/e4"] and unnamed == 0


def test_match_three_site_triple_het_one_named_three_unnamed(panel):
    e = panel.entry("three")
    named, unnamed = match_diplotypes(e, [("C", "G"), ("G", "A"), ("T", "C")])
    assert named == ["PAV/AVI"] and unnamed == 3


# ---------------------------------------------------------------- haplotype rules


def test_apoe_unambiguous_single_het(panel):
    r = evaluate_entry(panel.entry("apoe_like"), [g("het"), g("hom_ref")])
    assert (r.status, r.diplotype, r.label, r.confident) == ("read", "e3/e4", "e3/e4", True)
    assert r.genotype == "rs10 T/C · rs11 C/C"


def test_apoe_reference_is_e3_e3(panel):
    r = evaluate_entry(panel.entry("apoe_like"), [g("hom_ref"), g("hom_ref")])
    assert (r.status, r.diplotype) == ("read", "e3/e3")


def test_apoe_double_het_is_ambiguous_and_says_so(panel):
    r = evaluate_entry(panel.entry("apoe_like"), [g("het"), g("het")])
    assert r.status == "ambiguous"
    assert r.confident is False
    assert r.diplotype == "e1/e3 | e2/e4"
    assert r.label == "ambiguous e2/e4 or e1/e3"  # the panel's own text for this ambiguity
    assert any("相位未知" in n for n in r.notes)


APOE_SITES = [("chr19", 1000, "T", "C"), ("chr19", 1138, "C", "T")]
THREE_SITES = [("chr7", 300, "C", "G"), ("chr7", 200, "G", "A"), ("chr7", 100, "T", "C")]


def ph(site, *, reads=None, vcf=None) -> dict:
    """One row of `phasing.lookup`: (copy that carries the ALT, phase set) by the reads and by the VCF."""
    chrom, pos, ref, alt = site
    return {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
            "read_hap": reads[0] if reads else None, "read_set": reads[1] if reads else None,
            "vcf_hap": vcf[0] if vcf else None, "vcf_set": vcf[1] if vcf else None}  # fmt: skip


def test_phase_settles_a_double_heterozygote(panel):
    both, (s1, s2) = [g("het"), g("het")], APOE_SITES
    trans = evaluate_entry(panel.entry("apoe_like"), both, phase=[ph(s1, reads=(0, 1000)), ph(s2, reads=(1, 1000))])
    assert (trans.status, trans.diplotype, trans.confident) == ("read", "e2/e4", True)
    assert any("原始测序读段" in n for n in trans.notes)
    cis = evaluate_entry(panel.entry("apoe_like"), both, phase=[ph(s1, vcf=(1, 7)), ph(s2, vcf=(1, 7))])
    assert (cis.status, cis.diplotype) == ("read", "e1/e3") and any("变异列表自带的相位信息" in n for n in cis.notes)
    # both sources, the same answer: read, and credited to the VCF's own phase
    same = evaluate_entry(panel.entry("apoe_like"), both, phase=[ph(s1, vcf=(1, 7), reads=(0, 1000)), ph(s2, vcf=(1, 7), reads=(0, 1000))])  # fmt: skip
    assert (same.status, same.diplotype) == ("read", "e1/e3")


S1, S2 = APOE_SITES


@pytest.mark.parametrize("phase", [
    None,
    [None, None],
    [ph(S1), ph(S2)],                                           # neither source phases them
    [ph(S1, reads=(0, 1000)), ph(S2)],                          # one allele not phased
    [ph(S1, reads=(0, 1000)), ph(S2, reads=(1, 1138))],         # two phase sets
    [ph(S1, reads=(0, 1000)), ph(S2, vcf=(1, 1000))],           # one allele by the reads, the other by the VCF
    [ph(S1, reads=(0, 1000), vcf=(1, 7)), ph(S2, reads=(1, 1000), vcf=(1, 7))],  # the two sources disagree
])  # fmt: skip
def test_phase_that_does_not_cover_every_heterozygous_site_changes_nothing(panel, phase):
    r = evaluate_entry(panel.entry("apoe_like"), [g("het"), g("het")], phase=phase)
    assert (r.status, r.diplotype) == ("ambiguous", "e1/e3 | e2/e4")
    assert not any("没有采用" in n for n in r.notes)


@pytest.mark.parametrize("second", [
    ("chr19", 1500, "C", "T"),   # two SNVs 500 bases apart: beyond where read-backed phase is relied on
    ("chr19", 1138, "CA", "C"),  # a deletion: the reads place it on the wrong copy too often
])  # fmt: skip
def test_read_backed_phase_of_a_pair_it_often_gets_wrong_is_noted_and_not_used(panel, second):
    phase = [ph(S1, reads=(0, 1000)), ph(second, reads=(1, 1000))]
    r = evaluate_entry(panel.entry("apoe_like"), [g("het"), g("het")], phase=phase)
    assert (r.status, r.diplotype, r.confident) == ("ambiguous", "e1/e3 | e2/e4", False)
    assert any("没有采用" in n for n in r.notes)
    # the VCF's own phase of the same pair is used: the caller phased what it assembled together
    vcf = [ph(S1, vcf=(0, 9)), ph(second, vcf=(1, 9))]
    assert evaluate_entry(panel.entry("apoe_like"), [g("het"), g("het")], phase=vcf).status == "read"


def test_phase_replaces_the_assumption_in_a_three_site_rule(panel):
    three = [g("het"), g("het"), g("het")]
    r = evaluate_entry(panel.entry("three"), three, phase=[ph(s, reads=(h, 100)) for s, h in zip(THREE_SITES, (0, 1, 0))])
    assert (r.status, r.diplotype) == ("read", "PAV/AVI") and not any("罕见单倍型" in n for n in r.notes)
    # the reads put all three ALT alleles on one copy: a haplotype the panel does not list, so no reading
    odd = evaluate_entry(panel.entry("three"), three, phase=[ph(s, reads=(0, 100)) for s in THREE_SITES])
    assert (odd.status, odd.confident, odd.diplotype) == ("other_haplotype", False, None)


def test_phase_is_not_needed_and_not_used_with_one_heterozygous_site(panel):
    r = evaluate_entry(panel.entry("apoe_like"), [g("het"), g("hom_ref")], phase=[ph(S1, reads=(0, 1000)), ph(S2)])
    assert r.status == "read" and not any("相位" in n for n in r.notes)


def test_ambiguous_without_panel_text_lists_candidates(panel):
    r = evaluate_entry(panel.entry("noambig"), [g("het"), g("het")])
    assert r.status == "ambiguous" and r.confident is False
    assert r.diplotype == "a/b | c/d"
    assert "a/b" in r.label and "c/d" in r.label and " 或 " in r.label


def test_phase_assumed_when_only_one_pair_uses_listed_haplotypes(panel):
    r = evaluate_entry(panel.entry("three"), [g("het"), g("het"), g("het")])
    assert (r.status, r.diplotype, r.label) == ("phase_assumed", "PAV/AVI", "PAV/AVI")
    assert any("罕见单倍型" in n for n in r.notes)


def test_reference_haplotype_not_in_panel_is_other_haplotype(panel):
    # GRCh38-like C,G,T at all three sites: not a named haplotype -> cannot read, never a default
    r = evaluate_entry(panel.entry("three"), [g("hom_ref"), g("hom_ref"), g("hom_ref")])
    assert r.status == "other_haplotype"
    assert (
        r.label == CANNOT_READ["other_haplotype"] and r.confident is False and r.diplotype is None
    )


def test_rule_with_an_unknown_site_cannot_be_read(panel):
    r = evaluate_entry(panel.entry("apoe_like"), [g("het"), g("unknown", notes=("no record",))])
    assert r.status == "unknown" and r.confident is False and r.diplotype is None
    assert "rs11" in r.text and r.label == CANNOT_READ["unknown"]


def test_rule_reports_most_basic_problem_first(panel):
    gq = g("het", confident=False, notes=("GQ 12 < 20",))
    r = evaluate_entry(panel.entry("apoe_like"), [gq, g("unknown")])
    assert r.status == "unknown"
    assert any("GQ 12" in n for n in r.notes)


# ---------------------------------------------------------------- status -> reading


@pytest.mark.parametrize(
    "status, key, display",
    [("hom_ref", "hom_ref", "A/A"), ("het", "het", "A/G"), ("hom", "hom_alt", "G/G")],
)
def test_single_site_statuses_map_to_readings(panel, status, key, display):
    r = evaluate_entry(panel.entry("auto"), [g(status)])
    assert (r.status, r.label, r.genotype, r.confident) == ("read", f"auto:{key}", display, True)


@pytest.mark.parametrize(
    "geno, status",
    [
        (
            g("unknown", notes=("no record and the site is outside the callable regions",)),
            "unknown",
        ),
        (g("other_allele", notes=("overlapping variant: chr1:100 A>T [0/1]",)), "other_allele"),
        (g("het_alt", confident=True), "other_allele"),
        (g("het", confident=False, notes=("GQ 12 < 20",)), "low_confidence"),
        (g("hom", confident=False, notes=("outside the callable regions",)), "low_confidence"),
        (g("hom_ref", confident=False, notes=("FILTER=LowQual",)), "low_confidence"),
    ],
)
def test_unusable_calls_never_get_a_reading(panel, geno, status):
    e = panel.entry("auto")
    r = evaluate_entry(e, [geno])
    assert r.status == status
    assert r.label == CANNOT_READ[status]
    assert r.confident is False
    assert r.label not in {x.label for x in e.readings.values()}
    assert r.text  # the reason is spelled out


def test_low_confidence_keeps_the_observed_genotype_and_reason(panel):
    r = evaluate_entry(panel.entry("auto"), [g("het", confident=False, notes=("DP 5 < 10",))])
    assert r.genotype == "A/G"
    assert "DP 5 < 10" in r.text and "rs1: DP 5 < 10" in r.notes


def test_unknown_on_a_chromosome_the_sample_lacks(panel):
    r = evaluate_entry(
        panel.entry("xlinked"), [g("unknown")], sex="male", covered_chroms={"chr1", "chr2"}
    )
    assert r.status == "unknown" and "chrX" in r.text


def test_male_x_alt_is_hemizygous(panel):
    for status in ("hom", "hemi"):
        r = evaluate_entry(panel.entry("xlinked"), [g(status)], sex="male")
        assert (r.status, r.label, r.genotype) == ("read", "xlinked:hemi_alt", "A")


def test_male_x_reference_uses_hom_ref_reading(panel):
    r = evaluate_entry(panel.entry("xlinked"), [g("hom_ref")], sex="male")
    assert (r.status, r.label, r.genotype) == ("read", "xlinked:hom_ref", "C")


def test_male_x_heterozygous_call_is_not_read(panel):
    r = evaluate_entry(panel.entry("xlinked"), [g("het")], sex="male")
    assert r.status == "low_confidence" and r.confident is False


def test_female_x_is_diploid(panel):
    assert evaluate_entry(panel.entry("xlinked"), [g("het")], sex="female").label == "xlinked:het"
    r = evaluate_entry(panel.entry("xlinked"), [g("hemi")], sex="female")
    assert r.status == "low_confidence"


def test_hemi_call_on_an_autosome_is_not_read(panel):
    assert evaluate_entry(panel.entry("auto"), [g("hemi")]).status == "low_confidence"


def test_mito_heteroplasmy_is_read_but_not_confident(panel):
    r = evaluate_entry(panel.entry("mito"), [g("het")])
    assert r.status == "read" and r.label == "mito:het" and r.confident is False
    assert evaluate_entry(panel.entry("mito"), [g("hom")]).confident is True


def test_genotype_count_must_match_sites(panel):
    with pytest.raises(ValueError):
        evaluate_entry(panel.entry("apoe_like"), [g("het")])


# ---------------------------------------------------------------- loader / schema


def test_missing_reading_is_a_schema_error():
    bad = single("x")
    del bad["readings"]["het"]
    with pytest.raises(PanelError, match="readings must be exactly"):
        make_panel(bad)


def test_x_entry_needs_a_hemizygous_reading():
    with pytest.raises(PanelError, match="hemi_alt"):
        make_panel(single("x", chrom="chrX", pos=154_532_269))


def test_x_entry_in_par_is_diploid():
    p = make_panel(single("par", chrom="chrX", pos=100_000))
    assert not p.entry("par").sites[0].is_haploid_in_males


def test_haplotype_allele_must_be_ref_or_alt():
    bad = copy.deepcopy(APOE_LIKE)
    bad["haplotypes"]["e1"] = ["G", "T"]
    with pytest.raises(PanelError, match="neither REF nor ALT"):
        make_panel(bad)


def test_every_diplotype_needs_a_reading():
    bad = copy.deepcopy(APOE_LIKE)
    del bad["readings"]["e1/e1"]
    with pytest.raises(PanelError, match="no reading for diplotype"):
        make_panel(bad)


def test_reading_keys_are_canonicalised(panel):
    e = panel.entry("apoe_like")
    assert frozenset({"e1/e3", "e2/e4"}) in e.ambiguous  # written as "e4/e2|e3/e1"
    assert e.diplotype_key("e4", "e2") == "e2/e4"


def test_bad_evidence_grade_and_unknown_field_rejected():
    bad = single("x")
    bad["evidence"] = "very strong"
    with pytest.raises(PanelError, match="evidence"):
        make_panel(bad)
    bad = single("x")
    bad["interpretation"] = "free text"
    with pytest.raises(PanelError, match="unknown field"):
        make_panel(bad)


def test_clean_text_joins_folded_chinese_without_spaces():
    from genomemo.traits.panel import clean_text

    assert (
        clean_text("个体差异\n较大。 两份 ALDH2 都是“活性型”。\n  约 16%")
        == "个体差异较大。两份 ALDH2 都是“活性型”。约 16%"
    )


def test_shipped_panel_loads():
    p = load_panel()
    assert 30 <= len(p.entries) <= 45
    assert p.entry("apoe").sensitive is True
    assert {"aldh2_rs671", "adh1b_rs1229984", "abcc11_rs17822931", "edar_rs3827760", "lct_rs4988235",
            "tas2r38", "actn3_rs1815739", "cyp1a2_rs762551", "apoe"} <= {e.id for e in p.entries}  # fmt: skip
    for e in p.entries:
        assert all(r.label and r.text for r in e.readings.values())


def test_mito_heteroplasmy_note_gives_the_share_when_known(panel):
    r = evaluate_entry(panel.entry("mito"), [{**g("het"), "vaf": 0.31}])
    assert r.confident is False and any("31%" in n for n in r.notes)
    r = evaluate_entry(panel.entry("mito"), [g("het")])
    assert any("无法可靠给出比例" in n for n in r.notes)
