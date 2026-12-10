"""The list of known mild alleles (panels/mild_alleles.yaml): loader, English text, matching, cases, wording.

The screen's rule is tested in test_screen.py, the report's wording in test_report.py, the carrier screen in
test_carrier.py. Everything here is the published list or made-up records: no genotype of anyone.
"""

from __future__ import annotations

import re
import shutil

import pytest
import yaml

from genomemo import i18n, mild, tools
from genomemo.config import REF_FASTA

CJK = re.compile("[一-鿿]")
V37I = ("chr13", 20189473, "C", "T")
TG12 = ("chr7", 117548630, "T", "G")
TG13_HELPER = ("chr7", 117548629, "T", "TG")
TG13_STANDS = ("chr7", 117548630, "T", "TG")
TG13_OWN = ("chr7", 117548630, "T", "GTG")


def test_the_list_loads_with_its_five_alleles_and_every_text_in_both_languages():
    zh, en = mild.load_panel(lang="zh"), mild.load_panel(lang="en")
    assert [a.id for a in zh.alleles] == ["gjb2_v37i", "gjb2_m34t", "cftr_tg12_5t", "cftr_tg13_5t", "cftr_tg11_5t"]
    assert {a.gene for a in zh.alleles} == {"GJB2", "CFTR"} and all(a.inheritance == "AR" for a in zh.alleles)
    assert [a.in_repeat for a in zh.alleles] == [False, False, True, True, True]
    for a, b in zip(zh.alleles, en.alleles, strict=True):
        # the English file changes words and nothing else
        assert (a.id, a.gene, a.name, a.clinvar, a.forms, a.evidence, a.in_repeat) == (b.id, b.gene, b.name, b.clinvar, b.forms, b.evidence, b.in_repeat)
        for k in mild.TEXT_FIELDS:
            assert CJK.search(a.text[k]) and not CJK.search(b.text[k]), (a.id, k)
            assert "  " not in a.text[k] and not re.search("[，。；：、] ", a.text[k]), (a.id, k)  # line folding leaves no gap
        assert all(s["read"] in mild.READ and isinstance(s["pmid"], int) for s in a.sources)


def test_no_sentence_of_the_list_calls_one_copy_plain_carrier_status_of_the_classic_disease():
    for lang, never in (("zh", ("囊性纤维化的携带者", "囊性纤维化携带者")), ("en", ("carrier of cystic fibrosis", "cystic fibrosis carrier"))):
        for a in mild.load_panel(lang=lang).alleles:
            assert not any(n in a.text["one_copy"] for n in never), (a.id, lang)


def _raw() -> dict:
    return yaml.safe_load(mild.PANEL_PATH.read_text(encoding="utf-8"))


@pytest.mark.parametrize("change,message", [
    (lambda a: a.pop("frequency"), "lacks frequency"),
    (lambda a: a.update(inheritance="AD"), "recessive alleles only"),
    (lambda a: a.update(evidence="certain"), "evidence"),
    (lambda a: a["forms"][0]["records"][0].update(ref="T", alt="T"), "alleles"),
    (lambda a: a["forms"][0].pop("seen"), "how it was seen"),
    (lambda a: a["sources"][0].update(read="skimmed"), "a source needs"),
    (lambda a: a["sources"][0].pop("pmid"), "a source needs"),
])  # fmt: skip
def test_the_loader_refuses_an_entry_without_its_fields_or_its_source(tmp_path, change, message):
    raw = _raw()
    change(raw["alleles"][0])
    path = tmp_path / "mild_alleles.yaml"
    path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
    with pytest.raises(mild.PanelError, match=message):
        mild.load_panel(path, lang="zh")


def test_two_entries_cannot_share_the_record_that_stands_for_them(tmp_path):
    raw = _raw()
    raw["alleles"][1]["forms"] = raw["alleles"][0]["forms"]
    path = tmp_path / "mild_alleles.yaml"
    path.write_text(yaml.safe_dump(raw, allow_unicode=True), encoding="utf-8")
    with pytest.raises(mild.PanelError, match="same record"):
        mild.load_panel(path, lang="zh")


def test_an_allele_is_matched_only_when_every_record_of_one_of_its_forms_is_carried():
    panel = mild.load_panel(lang="zh")
    (m,) = mild.match(panel, {V37I: 1})
    assert (m.allele.id, m.standing, m.helpers, m.copies) == ("gjb2_v37i", V37I, (), 1)
    assert mild.match(panel, {TG13_HELPER: 1}) == []  # one of the two insertions alone is another sequence
    (m,) = mild.match(panel, {TG13_HELPER: 1, TG13_STANDS: 2})
    assert (m.allele.id, m.standing, m.helpers, m.copies) == ("cftr_tg13_5t", TG13_STANDS, (TG13_HELPER,), 1)
    (m,) = mild.match(panel, {TG13_OWN: 2})  # ClinVar's own spelling of the same allele
    assert (m.allele.id, m.standing, m.copies) == ("cftr_tg13_5t", TG13_OWN, 2)
    assert {m.allele.id for m in mild.match(panel, {V37I: 1, TG12: 1})} == {"gjb2_v37i", "cftr_tg12_5t"}
    assert mild.match(panel, {("chr1", 100, "A", "G"): 2}) == []


def test_the_case_of_a_gene_follows_the_copies_and_the_other_variants():
    assert mild.gene_case([1], 0) == "one_copy"
    assert mild.gene_case([2], 0) == "two_copies"
    assert mild.gene_case([1], 1) == "with_another"
    assert mild.gene_case([1, 1], 0) == "with_mild"
    assert mild.gene_case([1, 1], 1) == "with_another"


@pytest.mark.parametrize("lang", ["zh", "en"])
def test_the_wording_gives_every_case_of_every_entry_with_its_sources(lang):
    with i18n.use_lang(lang):
        for a in mild.load_panel().alleles:
            for case in mild.CASES:
                w = mild.wording(a.id, case, other="p.Other")
                assert w["name"] == a.name and w["case"] == case and w["meaning"] and w["todo"] and w["frequency"]
                assert bool(CJK.search(w["meaning"])) == (lang == "zh")
                assert [s["pmid"] for s in w["sources"]] == [s["pmid"] for s in a.sources]
            assert "p.Other" in mild.wording(a.id, "with_mild", other="p.Other")["meaning"]
            # two versions of one repeat are on different copies by nature: no "if they are on the same copy"
            same = mild.wording(a.id, "with_mild", other="p.Other", same_repeat=True)["meaning"]
            assert "p.Other" in same and ("同一段重复的两种版本" in same or "two versions of the same repeat" in same)
            assert "相当于只带一份" not in same and "amounts to carrying one copy" not in same
            assert mild.wording(a.id, "one_copy")["meaning"] == a.text["one_copy"]
    assert mild.wording("no_such_entry", "one_copy") is None and mild.wording("gjb2_v37i", "three_copies") is None


def test_a_findings_row_is_worded_from_the_entry_it_stands_for_or_stands_beside():
    rows = [{"gene": "GJB2", "mild_allele": "gjb2_v37i", "mild_case": "with_mild"},
            {"gene": "GJB2", "mild_allele": "gjb2_m34t", "mild_case": "with_mild"},
            {"gene": "CFTR", "mild_partner": "cftr_tg12_5t", "mild_case": "with_another"},
            {"gene": "GENE1"}]  # fmt: skip
    with i18n.use_lang("en"):
        w = mild.row_wording(rows[0], rows)
        assert w["id"] == "gjb2_v37i" and "p.Val37Ile and p.Met34Thr" in w["meaning"]
        assert mild.row_wording(rows[2], rows)["name"] == "TG12-5T"  # the severe variant's row speaks of its partner
        assert mild.row_wording(rows[3], rows) is None


def test_the_two_sources_that_differ_on_tg11_5t_are_both_named():
    for lang, words in (("zh", ("很少增加风险", "35%–55%")), ("en", ("rarely raises the risk", "35%–55%"))):
        a = mild.load_panel(lang=lang).by_id()["cftr_tg11_5t"]
        for field in ("one_copy", "with_another"):
            assert all(w in a.text[field] for w in words), (lang, field)


def test_the_query_tool_hands_a_model_the_list_text_without_page_marks():
    row = {"tier": "carrier", "gene": "GJB2", "mild_allele": "gjb2_v37i", "mild_case": "one_copy", "conditions": "x"}
    with i18n.use_lang("en"):
        out = tools._finding_row(row, [row])
    assert out["mild_allele"] == "gjb2_v37i" and out["mild"]["name"] == "p.Val37Ile"
    assert "[[" not in json_text(out["mild"]) and "carrier" in out["mild"]["this_genotype"]
    assert any(s.startswith("PMID 31160754") for s in out["mild"]["sources"])
    assert "mild" not in tools._finding_row({"tier": "carrier", "gene": "GENE1"}, [])


def json_text(value) -> str:
    import json

    return json.dumps(value, ensure_ascii=False)


@pytest.mark.skipif(not REF_FASTA.exists() or shutil.which("samtools") is None, reason="needs the GRCh38 FASTA and samtools")
def test_every_record_of_the_list_has_the_reference_base_of_grch38():
    assert mild.check_reference(mild.load_panel(lang="zh")) == []


def test_a_5t_row_says_where_its_allele_was_read_and_never_calls_two_readings_a_confirmation():
    base = {"gene": "CFTR", "mild_allele": "cftr_tg12_5t", "mild_case": "one_copy", "tract_fragments": 22,
            "tract_allele_fragments": 11}  # fmt: skip
    with i18n.use_lang("en"):
        assert mild.row_wording(base)["found_by"] is None  # a row written before the second route existed
        got = {how: mild.row_wording({**base, "mild_evidence": how}) for how in mild.EVIDENCE_ROUTES}
        plain = mild.wording("cftr_tg12_5t", "one_copy")["caveat"]
    assert {how: w["found_by"]["route"] for how, w in got.items()} == {h: h for h in mild.EVIDENCE_ROUTES}
    assert "11 of 22 fragments" in got["reads"]["found_by"]["text"] and "same as the reference" in got["reads"]["found_by"]["text"]
    assert "not a second, independent test" in got["vcf+reads"]["found_by"]["text"]
    assert "cannot tell" in got["differ"]["found_by"]["text"]
    assert got["vcf"]["found_by"]["fragments"] is None and got["reads"]["found_by"]["of"] == 22
    assert "DRAGEN 4.2.7" not in got["reads"]["caveat"] and "152 got a result" in got["reads"]["caveat"]
    assert "DRAGEN 4.2.7" in got["vcf+reads"]["caveat"] and "152 got a result" in got["vcf+reads"]["caveat"]
    assert got["vcf"]["caveat"] == got["differ"]["caveat"] == plain
    assert not any("confirm" in w["found_by"]["text"] for w in got.values())
    # the partner of a 5T allele, and a GJB2 entry, carry no route
    assert mild.row_wording({"gene": "CFTR", "mild_partner": "cftr_tg12_5t", "mild_case": "with_another",
                             "mild_evidence": "reads"})["found_by"] is None  # fmt: skip
    with i18n.use_lang("zh"):
        zh = mild.row_wording({**base, "mild_evidence": "reads"})
    assert "22 个片段里有 11 个带它" in zh["found_by"]["text"] and "152 人得到结果" in zh["caveat"]


def test_the_query_tool_shows_no_vcf_fields_for_a_5t_allele_counted_in_the_reads_alone():
    row = {"tier": "carrier", "gene": "CFTR", "mild_allele": "cftr_tg12_5t", "mild_case": "one_copy", "gt": None,
           "dp": 22, "gq": None, "filter": None, "in_callable": None, "mild_evidence": "reads", "tract_fragments": 22,
           "tract_allele_fragments": 11}  # fmt: skip
    with i18n.use_lang("en"):
        out = tools._finding_row(row, [row])
        both = tools._finding_row({**row, "mild_evidence": "vcf+reads", "gq": 99, "filter": "PASS"}, [row])
    assert out["mild"]["found_by"] == "reads" and "11 of 22 fragments" in out["mild"]["found_by_text"]
    assert not {"gt", "dp", "gq", "filter", "in_callable"} & set(out)
    assert both["mild"]["found_by"] == "vcf+reads" and (both["gq"], both["filter"]) == (99, "PASS")
