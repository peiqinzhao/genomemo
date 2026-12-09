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
    assert 50 <= len(p.entries) <= 70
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


# ---------------------------------------------------------------- two languages
#
# A small panel written in Chinese with its English file, so the English wording can be checked whatever state
# panels/en/traits.yaml is in. Synthetic text only.

ZH_PANEL = {
    "panel": {"id": "test", "version": "0", "title": "测试面板"},
    "evidence_grades": {"strong": "证据强", "moderate": "证据中等", "limited": "证据有限"},
    "categories": {"c": "测试类别"},
    "entries": [
        {"id": "auto", "category": "c", "title": "常染色体位点", "gene": "GENE",
         "sites": [{"rsid": "rs1", "chrom": "chr1", "pos": 100, "ref": "A", "alt": "G"}],
         "readings": {"hom_ref": {"label": "两份参考", "text": "参考型的说明。"},
                      "het": {"label": "一份变异", "text": "杂合的说明。"},
                      "hom_alt": {"label": "两份变异", "text": "纯合的说明。"}},
         "evidence": "strong", "effect": "效应说明", "population": "人群说明", "caveat": "注意事项", "pmids": [1]},
        {"id": "xlinked", "category": "c", "title": "X 连锁位点", "gene": "GENEX",
         "sites": [{"rsid": "rs2", "chrom": "chrX", "pos": 154_532_269, "ref": "C", "alt": "A"}],
         "readings": {"hom_ref": {"label": "参考", "text": "参考型。"}, "het": {"label": "杂合", "text": "杂合。"},
                      "hom_alt": {"label": "纯合", "text": "纯合。"}, "hemi_alt": {"label": "半合", "text": "半合。"}},
         "evidence": "moderate", "effect": "效应", "population": "人群", "pmids": [2]},
        {"id": "mito", "category": "c", "title": "线粒体位点", "gene": "MT-RNR1",
         "sites": [{"rsid": "rs3", "chrom": "chrM", "pos": 1555, "ref": "A", "alt": "G"}],
         "readings": {"hom_ref": {"label": "参考", "text": "参考型。"}, "het": {"label": "部分", "text": "部分拷贝。"},
                      "hom_alt": {"label": "全部", "text": "全部拷贝。"}},
         "evidence": "limited", "effect": "效应", "population": "人群", "pmids": [3]},
        {**copy.deepcopy(APOE_LIKE), "title": "两位点组合", "effect": "效应", "population": "人群",
         "readings": {k: {"label": f"{k} 型", "text": f"{k} 的说明。"} for k in APOE_LIKE["readings"]}},
        {**copy.deepcopy(THREE_SITE), "title": "三位点组合", "effect": "效应", "population": "人群",
         "readings": {k: {"label": f"{k} 型", "text": f"{k} 的说明。"} for k in THREE_SITE["readings"]}},
        {**copy.deepcopy(NO_AMBIG_TEXT), "title": "没有歧义说明的组合", "effect": "效应", "population": "人群",
         "readings": {k: {"label": f"{k} 型", "text": f"{k} 的说明。"} for k in NO_AMBIG_TEXT["readings"]}},
    ],
}  # fmt: skip


def _english_of(zh: dict) -> dict:
    """The English file for ZH_PANEL: the same shape, text fields only, entries by id."""
    def entry(e: dict) -> dict:
        out = {"id": e["id"], "title": f"English title of {e['id']}",
               "readings": {k: {"label": f"{k} (English)", "text": f"English text for {k}."} for k in e["readings"]},
               "effect": "English effect", "population": "English population"}  # fmt: skip
        if "caveat" in e:
            out["caveat"] = "English caveat"
        return out

    return {"panel": {"title": "Test panel"},
            "evidence_grades": {"strong": "Strong evidence", "moderate": "Moderate evidence", "limited": "Limited"},
            "categories": {"c": "Test category"}, "entries": [entry(e) for e in reversed(zh["entries"])]}  # fmt: skip


def _write_panels(tmp_path, zh: dict | None = None, en: dict | None = None):
    import yaml

    zh = zh or ZH_PANEL
    path = tmp_path / "traits.yaml"
    path.write_text(yaml.safe_dump(zh, allow_unicode=True), encoding="utf-8")
    if en is not False:
        (tmp_path / "en").mkdir(exist_ok=True)
        (tmp_path / "en" / "traits.yaml").write_text(
            yaml.safe_dump(en if en is not None else _english_of(zh), allow_unicode=True), encoding="utf-8")
    return path


AUTO, APOE_S, THREE_S = ("chr1", 100, "A", "G"), APOE_SITES, THREE_SITES


def _cases():
    """(entry id, genotypes, keyword arguments) reaching every branch of evaluate.py that writes text."""
    het, hom_ref = g("het"), g("hom_ref")
    return [
        ("auto", [hom_ref], {}), ("auto", [het], {}), ("auto", [g("hom")], {}),
        ("auto", [g("unknown")], {}), ("xlinked", [g("unknown")], {"sex": "male", "covered_chroms": {"chr1"}}),
        ("auto", [g("other_allele")], {}), ("auto", [g("het_alt", confident=True)], {}),
        ("auto", [g("strange", confident=True)], {}),
        ("auto", [g("het", confident=False, notes=("GQ 12 < 20", "DP 5 < 10"))], {}),
        ("auto", [g("het", confident=False)], {}), ("auto", [g("hemi")], {}),
        ("xlinked", [het], {"sex": "male"}), ("xlinked", [g("hom")], {"sex": "male"}),
        ("xlinked", [hom_ref], {"sex": "male"}), ("xlinked", [g("hemi")], {"sex": "female"}),
        ("xlinked", [g("hemi")], {}),
        ("mito", [het], {}), ("mito", [{**het, "vaf": 0.31}], {}),
        ("apoe_like", [het, hom_ref], {}), ("apoe_like", [het, het], {}),
        ("apoe_like", [het, g("unknown")], {}),
        ("apoe_like", [g("het", confident=False, notes=("GQ 12 < 20",)), g("unknown")], {}),
        ("apoe_like", [het, het], {"phase": [ph(APOE_S[0], reads=(0, 1000)), ph(APOE_S[1], reads=(1, 1000))]}),
        ("apoe_like", [het, het], {"phase": [ph(APOE_S[0], vcf=(1, 7)), ph(APOE_S[1], vcf=(1, 7))]}),
        ("apoe_like", [het, het], {"phase": [ph(APOE_S[0], reads=(0, 1000)), ph(("chr19", 1138, "CA", "C"), reads=(1, 1000))]}),
        ("three", [het, het, het], {}), ("three", [hom_ref, hom_ref, hom_ref], {}),
        ("three", [het, het, het], {"phase": [ph(s, reads=(0, 100)) for s in THREE_S]}),
        ("three", [het, het, het], {"phase": [ph(s, reads=(h, 100)) for s, h in zip(THREE_S, (0, 1, 0))]}),
        ("noambig", [het, het], {}),
    ]  # fmt: skip


def _evaluate_all(panel, lang=None):
    from genomemo.i18n import use_lang

    out = []
    for eid, genos, kw in _cases():
        if lang is None:
            out.append(evaluate_entry(panel.entry(eid), copy.deepcopy(genos), **copy.deepcopy(kw)))
        else:
            with use_lang(lang):
                out.append(evaluate_entry(panel.entry(eid), copy.deepcopy(genos), **copy.deepcopy(kw)))
    return out


def _strings(x):
    """Every string inside a nested structure (dataclasses, dicts, lists)."""
    import dataclasses

    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        x = dataclasses.asdict(x)
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield from _strings(k)
            yield from _strings(v)
    elif isinstance(x, list | tuple | set | frozenset):
        for v in x:
            yield from _strings(v)


def test_chinese_wording_is_the_same_with_and_without_a_language_set(tmp_path, monkeypatch):
    monkeypatch.delenv("GENOMEMO_LANG", raising=False)
    p = load_panel(_write_panels(tmp_path))  # no language set: Chinese
    assert p.title == "测试面板" and p.entry("auto").readings["het"].label == "一份变异"
    plain, zh = _evaluate_all(p), _evaluate_all(p, "zh")
    assert plain == zh
    assert any("无法判读：该位点没有可信数据" == r.label for r in zh)
    assert any("个杂合位点的相位由原始测序读段确定。" in n for r in zh for n in r.notes)
    assert dict(CANNOT_READ) == {"unknown": "无法判读：该位点没有可信数据", "other_allele": "无法判读：检测到其他等位基因",
                                 "low_confidence": "无法判读：检测质量不足",
                                 "other_haplotype": "无法判读：不符合已知单倍型组合"}  # fmt: skip


def test_english_evaluation_has_no_chinese_and_the_same_logic(tmp_path):
    from genomemo.i18n import has_cjk

    path = _write_panels(tmp_path)
    zh, en = _evaluate_all(load_panel(path, lang="zh"), "zh"), _evaluate_all(load_panel(path, lang="en"), "en")
    cjk = [s for r in en for s in _strings(r) if has_cjk(s)]
    assert cjk == []
    for a, b in zip(zh, en, strict=True):
        assert (a.status, a.genotype, a.diplotype, a.confident, len(a.notes)) == (
            b.status, b.genotype, b.diplotype, b.confident, len(b.notes))
    texts = [s for r in en for s in _strings(r)]
    assert "Cannot read: no reliable data at this site" in texts
    assert any("2 heterozygous sites, phase unknown: e1/e3 and e2/e4 both fit the genotypes." == s for s in texts)
    assert any(s.startswith("3 heterozygous sites, phase unknown: only ") and "is made of known haplotypes" in s
               and "the other 3 arrangements" in s and "they cannot be ruled out" in s for s in texts)  # fmt: skip
    assert "The phase of the 2 heterozygous sites was determined from the raw sequencing reads." in texts
    assert any("about 31% of the reads" in s for s in texts)
    assert any(" or " in r.label and "a/b (a/b (English))" in r.label for r in en)


def test_cannot_read_labels_follow_the_language():
    from genomemo.i18n import use_lang

    assert CANNOT_READ["unknown"] == "无法判读：该位点没有可信数据" and len(CANNOT_READ) == 4
    with use_lang("en"):
        assert CANNOT_READ["unknown"] == "Cannot read: no reliable data at this site"
        assert set(CANNOT_READ) == {"unknown", "other_allele", "low_confidence", "other_haplotype"}


def test_english_panel_is_laid_over_the_chinese(tmp_path):
    from genomemo.i18n import use_lang

    en = _english_of(ZH_PANEL)
    auto = next(e for e in en["entries"] if e["id"] == "auto")
    del auto["caveat"]  # missing: the Chinese stands
    auto["readings"]["het"]["text"] = "   "  # empty: the Chinese stands
    path = _write_panels(tmp_path, en=en)
    p = load_panel(path, lang="en")
    e = p.entry("auto")
    assert (p.title, p.categories["c"], p.evidence_grades["strong"]) == ("Test panel", "Test category", "Strong evidence")
    assert (e.title, e.readings["het"].label, e.effect) == ("English title of auto", "het (English)", "English effect")
    assert e.caveat == "注意事项" and e.readings["het"].text == "杂合的说明。"
    assert e.sites == load_panel(path, lang="zh").entry("auto").sites and e.evidence == "strong"
    assert p.sha256 == load_panel(path, lang="zh").sha256
    # the default is the language of the request, read afresh every time (nothing cached across languages)
    assert load_panel(path).title == "测试面板"
    with use_lang("en"):
        assert load_panel(path).title == "Test panel"
    assert load_panel(path).title == "测试面板"


def test_without_an_english_file_the_chinese_stands(tmp_path):
    path = _write_panels(tmp_path, en=False)
    p = load_panel(path, lang="en")
    assert p.title == "测试面板" and p.entry("auto").readings["het"].label == "一份变异"


@pytest.mark.parametrize("change, match", [
    (lambda en: en["entries"].append({"id": "extra", "title": "Extra"}), r"\[extra\]: not in the Chinese file"),
    (lambda en: en["entries"][0].update({"interpretation": "x"}), "interpretation: not in the Chinese file"),
    (lambda en: en["entries"][0]["readings"].update({"x/y": {"label": "l", "text": "t"}}), "x/y: not in the Chinese file"),
    (lambda en: en["entries"][0].pop("id"), "needs `id`"),
    (lambda en: en["entries"][-1].update({"sites": [{"rsid": "rs1"}, {"rsid": "rs2"}]}), r"1 item\(s\) in Chinese, 2"),
    (lambda en: en.update({"categories": ["not", "a", "mapping"]}), "expected a mapping"),
])  # fmt: skip
def test_english_file_may_change_the_words_only(tmp_path, change, match):
    en = _english_of(ZH_PANEL)
    change(en)
    path = _write_panels(tmp_path, en=en)
    with pytest.raises(PanelError, match=match):
        load_panel(path, lang="en")
    assert load_panel(path, lang="zh").title == "测试面板"  # Chinese readers are not affected


def test_english_file_never_changes_what_is_not_chinese_text(tmp_path):
    en = _english_of(ZH_PANEL)
    auto = next(e for e in en["entries"] if e["id"] == "auto")
    auto |= {"evidence": "limited", "gene": "OTHER", "pmids": [9],
             "sites": [{"rsid": "rs9", "chrom": "chr2", "pos": 101, "ref": "C", "alt": "T"}]}
    apoe = next(e for e in en["entries"] if e["id"] == "apoe_like")
    apoe |= {"haplotypes": {"e1": ["T", "T"]}, "sensitive": False}
    path = _write_panels(tmp_path, en=en)
    zh, eng = load_panel(path, lang="zh"), load_panel(path, lang="en")
    for eid in ("auto", "apoe_like"):
        a, b = zh.entry(eid), eng.entry(eid)
        assert (a.sites, a.evidence, a.gene, a.pmids, a.haplotypes, a.sensitive) == (
            b.sites, b.evidence, b.gene, b.pmids, b.haplotypes, b.sensitive)
    assert eng.entry("auto").title == "English title of auto"


def test_the_chinese_file_is_checked_in_english_too(tmp_path):
    bad = copy.deepcopy(ZH_PANEL)
    del bad["entries"][0]["readings"]["het"]
    path = _write_panels(tmp_path, zh=bad, en=_english_of(ZH_PANEL) | {"entries": []})
    for lang in ("zh", "en"):
        with pytest.raises(PanelError, match="readings must be exactly"):
            load_panel(path, lang=lang)


def test_english_findings_of_traits_validate(tmp_path):
    from genomemo.traits.checks import english_findings

    missing = english_findings(_write_panels(tmp_path / "a", en=False) if (tmp_path / "a").mkdir() is None else None)
    assert [(f.level, f.check) for f in missing] == [("info", "english")] and "does not exist" in missing[0].message
    assert english_findings(_write_panels(tmp_path)) == []
    en = _english_of(ZH_PANEL)
    by_id = {e["id"]: e for e in en["entries"]}
    by_id["auto"]["title"] = "仍是中文"  # still Chinese
    by_id["xlinked"]["readings"]["het"]["text"] = "Has 2 numbers 3"  # figures that the Chinese lacks
    by_id["mito"].pop("effect")
    by_id["three"]["evidence"] = "limited"
    en["entries"].append({"id": "extra", "title": "Extra"})
    (tmp_path / "b").mkdir()
    found = english_findings(_write_panels(tmp_path / "b", en=en))
    assert {f.level for f in found} == {"fail"} and {f.check for f in found} == {"english"}
    text = "\n".join(f.message for f in found)
    for part in ("Chinese in the English text", "numbers", "no English text", "[extra]: not in the Chinese file",
                 "not text"):
        assert part in text, part


def test_traits_validate_reports_the_english_file(tmp_path, monkeypatch):
    from typer.testing import CliRunner

    from genomemo.traits import checks, cli

    monkeypatch.setattr(checks, "validate_panel", lambda con, p, offline=False: [])
    monkeypatch.setattr(cli.db, "connect", lambda: None)
    runner = CliRunner()
    (tmp_path / "none").mkdir()
    out = runner.invoke(cli.app, ["validate", "--panel", str(_write_panels(tmp_path / "none", en=False)), "--json"])
    assert out.exit_code == 0 and '"level": "info"' in out.output and "does not exist" in out.output
    (tmp_path / "ok").mkdir()
    out = runner.invoke(cli.app, ["validate", "--panel", str(_write_panels(tmp_path / "ok")), "--json"])
    assert out.exit_code == 0 and out.output.strip() == "[]"
    en = _english_of(ZH_PANEL)
    en["entries"][0]["title"] = "仍是中文"
    (tmp_path / "bad").mkdir()
    out = runner.invoke(cli.app, ["validate", "--panel", str(_write_panels(tmp_path / "bad", en=en)), "--json"])
    assert out.exit_code == 1 and "Chinese in the English text" in out.output


def test_shipped_english_traits_panel_is_complete():
    """Every text of panels/traits.yaml has an English counterpart in panels/en/traits.yaml (genomemo.i18n)."""
    from genomemo.i18n import panel_problems
    from genomemo.traits.panel import PANEL_PATH

    assert panel_problems(PANEL_PATH) == []


# ---------------------------------------------------------------- the stored table in two languages


def _stub_lake(monkeypatch, genos_by_site: dict, sex: str | None = "female"):
    from types import SimpleNamespace

    from genomemo.traits import run

    def genotype_sites(con, sample, sites):
        return [dict(genos_by_site.get((s.chrom, s.pos, s.ref, s.alt), g("hom_ref"))) for s in sites]

    monkeypatch.setattr(run, "genotype_sites", genotype_sites)
    monkeypatch.setattr(run, "get_sample", lambda sample: SimpleNamespace(sex=sex))
    monkeypatch.setattr(run, "covered_chroms", lambda con, sample: {"chr1", "chr7", "chr19", "chr2", "chrX", "chrM"})
    monkeypatch.setattr(run.phasing, "lookup", lambda con, sample, keys: {})
    return run


def test_one_run_stores_both_languages(tmp_path, monkeypatch):
    from genomemo.i18n import has_cjk, use_lang

    run = _stub_lake(monkeypatch, {AUTO: g("het"), APOE_S[0]: g("het"), APOE_S[1]: g("het"),
                                   ("chrX", 154_532_269, "C", "A"): g("unknown")})  # fmt: skip
    path = _write_panels(tmp_path)
    zh, en = load_panel(path, lang="zh"), load_panel(path, lang="en")
    with use_lang("en"):  # the request's language does not matter: Chinese columns stay Chinese
        rows = run.evaluate_sample(None, "S", zh, en)
    by_id = {r["entry_id"]: r for r in rows}
    auto = by_id["auto"]
    assert (auto["title"], auto["result_label"], auto["category_title"]) == ("常染色体位点", "一份变异", "测试类别")
    assert (auto["title_en"], auto["result_label_en"], auto["category_title_en"]) == (
        "English title of auto", "het (English)", "Test category")
    assert auto["explanation_en"] == "English text for het." and auto["caveat_en"] == "English caveat"
    assert by_id["xlinked"]["result_label"] == "无法判读：该位点没有可信数据"
    assert by_id["xlinked"]["result_label_en"] == "Cannot read: no reliable data at this site"
    assert by_id["apoe_like"]["status"] == "ambiguous" and by_id["apoe_like"]["notes_en"]
    for r in rows:
        assert not any(has_cjk(s) for c in run.EN_COLUMNS for s in _strings(r[c]))
        assert set(run.SCHEMA.names) == set(r)
    # the Chinese columns are what a run without the English panel gives
    plain = run.evaluate_sample(None, "S", zh)
    strip = run.localise_rows
    assert [{k: v for k, v in r.items() if k != "evaluated_at"} for r in strip(plain, "zh")] == \
           [{k: v for k, v in r.items() if k != "evaluated_at"} for r in strip(rows, "zh")]  # fmt: skip


def test_the_two_languages_must_read_the_same_sites(tmp_path, monkeypatch):
    run = _stub_lake(monkeypatch, {})
    zh = load_panel(_write_panels(tmp_path), lang="zh")
    other = copy.deepcopy(ZH_PANEL)
    other["entries"][0]["sites"][0]["pos"] = 101
    (tmp_path / "x").mkdir()
    en = load_panel(_write_panels(tmp_path / "x", zh=other), lang="en")
    with pytest.raises(RuntimeError, match="other sites"):
        run.evaluate_sample(None, "S", zh, en)


def test_written_rows_keep_the_schema_and_read_back_in_either_language(tmp_path, monkeypatch):
    import duckdb

    from genomemo.traits import localise_rows

    run = _stub_lake(monkeypatch, {AUTO: g("hom")})
    monkeypatch.setattr(run, "LAKE", tmp_path / "lake")
    path = _write_panels(tmp_path)
    rows = run.evaluate_sample(None, "S", load_panel(path, lang="zh"), load_panel(path, lang="en"))
    out = run.write_rows("S", rows)
    con = duckdb.connect()
    cur = con.execute(f"SELECT * FROM read_parquet('{out}') ORDER BY entry_id")
    names = [d[0] for d in cur.description]
    back = [dict(zip(names, r)) for r in cur.fetchall()]
    types = dict(con.execute(f"SELECT column_name, column_type FROM (DESCRIBE SELECT * FROM read_parquet('{out}'))").fetchall())
    for c in run.TEXT_COLUMNS:
        assert types[f"{c}_en"] == types[c]
    auto = next(r for r in localise_rows(back, "en") if r["entry_id"] == "auto")
    assert auto["result_label"] == "hom_alt (English)" and "result_label_en" not in auto
    auto = next(r for r in localise_rows(back, "zh") if r["entry_id"] == "auto")
    assert auto["result_label"] == "两份变异" and not any(k.endswith("_en") for k in auto)


def test_localise_rows():
    from genomemo.i18n import use_lang
    from genomemo.traits import localise_rows

    row = {"entry_id": "e", "status": "read", "title": "标题", "title_en": "Title", "category_title": "类别",
           "category_title_en": "", "result_label": "结果", "result_label_en": None, "explanation": "说明",
           "explanation_en": "Text.", "effect_note": None, "effect_note_en": "Effect", "population_note": "人群",
           "population_note_en": "  ", "caveat": None, "caveat_en": None, "notes": ["备注"], "notes_en": ["Note"]}  # fmt: skip
    en = localise_rows([row], "en")[0]
    assert en == {"entry_id": "e", "status": "read", "title": "Title", "category_title": "类别", "result_label": "结果",
                  "explanation": "Text.", "effect_note": "Effect", "population_note": "人群", "caveat": None,
                  "notes": ["Note"]}  # fmt: skip
    zh = localise_rows([row], "zh")[0]
    assert zh == {k: v for k, v in row.items() if not k.endswith("_en")}
    assert localise_rows([row | {"notes_en": []}], "en")[0]["notes"] == ["备注"]  # an empty list is no English
    with use_lang("en"):
        assert localise_rows([row])[0]["title"] == "Title"
    assert localise_rows([row])[0]["title"] == "标题"
    old = {"entry_id": "e", "title": "标题", "notes": ["备注"]}  # a table written before the _en columns
    assert localise_rows([old], "en") == [old] and localise_rows([old], "zh") == [old]
    assert row["title_en"] == "Title"  # the input is not changed


def test_shipped_panel_reads_in_english_without_chinese():
    """Every entry of the shipped panel, in English, for a few genotypes: no Chinese left anywhere."""
    from genomemo.i18n import has_cjk, use_lang

    p = load_panel(lang="en")
    found = []
    with use_lang("en"):
        assert not has_cjk(p.title) and not any(has_cjk(v) for v in p.categories.values())
        for e in p.entries:
            assert not any(has_cjk(s) for s in _strings([e.title, e.effect, e.population, e.caveat,
                                                         [(r.label, r.text) for r in e.readings.values()]]))  # fmt: skip
            for status in ("hom_ref", "het", "hom", "unknown"):
                for sex in ("female", "male"):
                    r = evaluate_entry(e, [g(status) for _ in e.sites], sex=sex)
                    found += [s for s in _strings(r) if has_cjk(s)]
    assert found == []
