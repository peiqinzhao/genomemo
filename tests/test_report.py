"""Plain-language report (genomemo.report) on synthetic tables only."""

from __future__ import annotations

import json
import re

import duckdb
import pytest

from genomemo.report import TERM_RE, build_report, drug_zh, glossary, load_plain_language

S = "S1"


def _table(con, name: str, rows: list[dict]) -> None:
    """Create table `name` from dicts (all rows share the same keys)."""
    cols = list(rows[0])
    values = ", ".join("(" + ", ".join("?" for _ in cols) + ")" for _ in rows)
    types = {c: _type(rows, c) for c in cols}
    con.execute(f'CREATE TABLE "{name}" ({", ".join(f"{c} {t}" for c, t in types.items())})')
    con.execute(f'INSERT INTO "{name}" VALUES {values}', [r[c] for r in rows for c in cols])


def _type(rows: list[dict], col: str) -> str:
    v = next((r[col] for r in rows if r[col] is not None), "")
    if isinstance(v, bool):
        return "BOOLEAN"
    if isinstance(v, int):
        return "BIGINT"
    if isinstance(v, float):
        return "DOUBLE"
    if isinstance(v, list):
        return "VARCHAR[]"
    return "VARCHAR"


def _base(con, chroms=("chr1", "chr2")) -> None:
    _table(con, "calls", [{"sample": S, "chrom": c, "pos": 100, "ref": "A", "alt": "G"} for c in chroms])
    _table(con, "callable", [{"sample": S, "chrom": c, "start_pos": 1, "end_pos": 1_000_000} for c in chroms])


def _sources(con, names: list[str]) -> None:
    _table(con, "sources", [{"name": n, "kind": "analysis", "version": "v1"} for n in names])


def finding(**over) -> dict:
    base = {
        "sample": S, "chrom": "chr1", "pos": 100, "ref": "A", "alt": "G", "zygosity": "het", "gene": "GENE1", "rsid": "rs1",
        "variation_id": 1, "sig": "P", "stars": 2, "conditions": "Example syndrome|not provided", "tier": "carrier",
        "pattern": "carrier", "moi": "AR", "moi_source": "condition", "in_acmg_sf": False, "acmg_rule_met": False,
        "trusted_call": True, "low_penetrance": False, "n_plp_in_gene": 1, "reasons": ["x"],
        "af_gnomad": 0.0001, "af_gnomad_eas": 0.0002, "af_wbbc": None,
    }  # fmt: skip
    return {**base, **over}


def gene(**over) -> dict:
    base = {
        "sample": S, "gene": "CYP2C19", "chrom": "chr10", "status": "called", "not_called_reason": None, "diplotype": "*1/*1",
        "diplotypes": ["*1/*1"], "haplotype1": "*1", "haplotype2": "*1", "phenotype": "Normal Metabolizer",
        "n_positions": 30, "n_missing": 0, "missing_positions": [], "effectively_phased": True, "phased": False,
        "undocumented_positions": [], "undocumented_as_reference": False, "related_drugs": ["clopidogrel"],
        "pharmcat_version": "3.4.0", "definitions_version": "d",
    }  # fmt: skip
    return {**base, **over}


def drug(**over) -> dict:
    base = {
        "sample": S, "drug": "clopidogrel", "source": "CPIC", "source_type": "guideline", "guideline_id": "g1", "url": "u",
        "matched": True, "genes": ["CYP2C19"], "uncalled_genes": [], "recommendation": "Use an alternative agent.",
        "classification": "Strong", "alternate_drug": True, "actionable": True,
    }  # fmt: skip
    return {**base, **over}


def trait(**over) -> dict:
    base = {
        "sample": S, "entry_id": "t1", "category": "taste", "category_title": "味觉", "title": "T1", "rsids": ["rs9"],
        "status": "read", "result_label": "L1", "explanation": "E1", "evidence": "strong", "sensitive": False,
        "confident": True, "caveat": None, "panel_version": "p",
    }  # fmt: skip
    return {**base, **over}


@pytest.fixture
def con():
    c = duckdb.connect()
    _base(c)
    return c


def _all_text(report: dict) -> str:
    return json.dumps(report, ensure_ascii=False)


# --------------------------------------------------------------------------- modules not run


def test_modules_not_run_are_never_reported_as_nothing_found(con):
    r = build_report(con, S)
    for part in ("health", "carrier", "lower", "drugs", "traits"):
        assert r[part]["status"] == "not_run", part
        assert "既不是“正常”" in r[part]["text"]
        assert "items" not in r[part]
    assert any(s["kind"] == "pending" for s in r["next_steps"])
    assert r["summary"]["top"] == []


def test_screen_ran_with_no_findings_says_within_assessable_range(con):
    _sources(con, [f"findings_{S}"])
    r = build_report(con, S)
    assert r["health"]["status"] == "ok" and r["health"]["items"] == []
    assert r["health"]["empty"].startswith("在能评估的范围内")
    assert "不等于没有风险" in r["health"]["empty"]
    assert "拷贝数" in r["carrier"]["empty"]  # what could not be assessed is stated nearby


# --------------------------------------------------------------------------- findings


def test_het_in_recessive_gene_is_carrier_not_diagnosis(con):
    _table(con, "findings", [finding()])
    r = build_report(con, S)
    assert r["health"]["items"] == []
    (item,) = r["carrier"]["items"]
    assert item["confidence"] == "solid"
    assert "通常不影响你自己的健康" in item["what"] and "1/4" in item["what"]
    assert "Example syndrome" in item["what"] and "not provided" not in item["what"]
    assert "伴侣" in item["todo"]
    assert item["id"] in r["summary"]["top"]


def test_look_is_capped_and_single_submitter_is_fairly(con):
    _table(con, "findings", [
        finding(tier="look", pattern="dominant", moi="AD", stars=3, gene="G2"),
        finding(tier="look", pattern="dominant", moi="AD", stars=1, gene="G3", pos=200),
        finding(tier="act", pattern="dominant", moi="AD", stars=2, gene="G4", pos=300),
        finding(tier="weak", pattern="risk", stars=0, gene="G5", pos=400),
    ])  # fmt: skip
    r = build_report(con, S)
    conf = {i["facts"]["gene"]: i["confidence"] for i in r["health"]["items"]}
    assert conf == {"G4": "solid", "G2": "fairly", "G3": "fairly"}
    g3 = next(i for i in r["health"]["items"] if i["facts"]["gene"] == "G3")
    assert "只来自一个提交者" in g3["what"]
    assert r["health"]["items"][0]["facts"]["gene"] == "G4"  # act first
    assert r["lower"]["counts"]["weak"] == 1
    assert r["summary"]["top"][0].startswith("finding:G4")


def test_two_variants_with_unknown_phase_are_one_item_and_not_called_compound(con):
    _table(con, "findings", [
        finding(tier="look", pattern="two_variants_phase_unknown", n_plp_in_gene=2),
        finding(tier="look", pattern="two_variants_phase_unknown", n_plp_in_gene=2, pos=500),
    ])  # fmt: skip
    (item,) = build_report(con, S)["health"]["items"]
    assert "相位" in item["what"] and "分不清" in item["what"]


# --------------------------------------------------------------------------- pharmacogenomics


def test_pgx_default_phenotypes_are_not_findings(con):
    _table(con, "pgx_genes", [
        gene(gene="CFTR", phenotype="ivacaftor non-responsive in CF patients", diplotype="x/x",
             haplotype1="ivacaftor non-responsive CFTR sequence", haplotype2="ivacaftor non-responsive CFTR sequence"),
        gene(gene="RYR1", phenotype="Uncertain Susceptibility", haplotype1="Reference", haplotype2="Reference",
             status="incomplete", n_missing=2),
    ])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="ivacaftor", genes=["CFTR"], actionable=False, alternate_drug=False)])
    d = build_report(con, S)["drugs"]
    assert d["items"] == [] and d["no_change"] == []
    assert set(d["typical"]["genes"]) == {"CFTR", "RYR1"}
    assert "默认结果" in d["typical"]["text"] and "RYR1" in d["typical"]["incomplete"]


def test_no_need_to_avoid_is_never_something_to_act_on(con):
    _table(con, "pgx_genes", [gene(gene="UGT1A1", phenotype="Intermediate Metabolizer", haplotype2="*28")])
    _table(con, "pgx_drugs", [drug(
        drug="atazanavir", genes=["UGT1A1"], alternate_drug=False,
        recommendation="There is no need to avoid prescribing of atazanavir based on UGT1A1 genetic test result.")])  # fmt: skip
    d = build_report(con, S)["drugs"]
    assert d["items"] == []
    (nc,) = d["no_change"]
    assert nc["gene"] == "UGT1A1" and nc["fyi"][0]["rows"][0]["kind"] == "fyi"


def test_poor_metabolizer_item_quotes_the_guideline_in_english(con):
    _table(con, "pgx_genes", [gene(phenotype="Poor Metabolizer", diplotype="*2/*2", haplotype1="*2", haplotype2="*2")])
    _table(con, "pgx_drugs", [drug(), drug(source="FDA", source_type="label", classification=None)])
    r = build_report(con, S)
    (item,) = r["drugs"]["items"]
    assert item["confidence"] == "fairly"  # star-allele call is inferred, never plain fact
    assert item["impact"] == "high" and r["summary"]["top"] == [item["id"]]
    rows = item["drugs"][0]["rows"]
    assert item["drugs"][0]["drug_zh"] == "氯吡格雷"
    assert [x["source_label"] for x in rows] == ["CPIC 指南", "FDA 药品说明书"]
    assert rows[0]["text"] == "Use an alternative agent."
    assert "开药的医生" in item["todo"]


def test_genes_sharing_a_recommendation_are_merged(con):
    _table(con, "pgx_genes", [
        gene(gene="CYP2C9", phenotype="Intermediate Metabolizer", haplotype2="*3", diplotype="*1/*3"),
        gene(gene="VKORC1", phenotype=None, haplotype1="rs9923231 reference (C)", haplotype2="rs9923231 variant (T)",
             n_positions=1, diplotype="ref/var"),
    ])  # fmt: skip
    _table(con, "pgx_drugs", [
        drug(drug="warfarin", genes=["CYP2C9", "VKORC1"], source="FDA", source_type="label", classification=None,
             recommendation="See table.", alternate_drug=False),
        drug(drug="warfarin", genes=["CYP2C9", "VKORC1"], actionable=None, recommendation=None, classification=None),
    ])  # fmt: skip
    (item,) = build_report(con, S)["drugs"]["items"]
    assert item["id"] == "pgx:CYP2C9+VKORC1"
    assert {r["kind"] for r in item["drugs"][0]["rows"]} == {"change", "calc"}
    vk = next(b for b in item["genes"] if b["gene"] == "VKORC1")
    assert "一份 -1639A" in vk["phenotype_text"]  # genotype-only gene worded by copies


def test_incomplete_gene_is_only_a_hint_and_says_why(con):
    _table(con, "pgx_genes", [gene(gene="SLCO1B1", phenotype="Decreased Function", haplotype2="*5",
                                   status="incomplete", n_missing=1)])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="simvastatin", genes=["SLCO1B1"], alternate_drug=False,
                                   recommendation="Prescribe a lower dose or an alternative statin.")])  # fmt: skip
    (item,) = build_report(con, S)["drugs"]["items"]
    assert item["confidence"] == "hint"
    assert any("可评估区域" in c for c in item["caveats"])


def test_single_position_direct_call_with_strong_guideline_is_solid(con):
    _table(con, "pgx_genes", [gene(gene="VKORC1", phenotype=None, n_positions=1, diplotype="v/v",
                                   haplotype1="rs9923231 variant (T)", haplotype2="rs9923231 variant (T)")])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="warfarin", genes=["VKORC1"], alternate_drug=False, recommendation="Lower dose.")])
    (item,) = build_report(con, S)["drugs"]["items"]
    assert item["confidence"] == "solid"


def _hla(gene_name: str, phenotype: str, **over) -> dict:
    return gene(gene=gene_name, chrom="chr6", phenotype=phenotype, diplotype="*01:01/*02:02", haplotype1=None,
                haplotype2=None, n_positions=0, effectively_phased=False, related_drugs=["carbamazepine"],
                call_from="reads", call_tool="T1K 9.9 with IPD-IMGT/HLA 9.99.0 (genomemo reads hla)", call_doubt=False,
                **over)  # fmt: skip


def test_a_gene_typed_from_the_reads_says_so_and_is_never_plain_fact(con):
    _table(con, "pgx_genes", [_hla("HLA-A", "*31:01 negative"),
                              _hla("HLA-B", "*15:02 positive / *57:01 negative / *58:01 negative")])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="carbamazepine", genes=["HLA-A", "HLA-B"],
                                   recommendation="If patient is carbamazepine-naive, do not use carbamazepine."),
                              drug(drug="carbamazepine", genes=["HLA-B"], source="FDA", source_type="label",
                                   classification=None)])  # fmt: skip
    r = build_report(con, S)
    (item,) = r["drugs"]["items"]
    assert item["id"] == "pgx:HLA-B"  # the gene carrying an allele; "negative" is not a finding to act on
    assert item["confidence"] == "fairly" and item["impact"] == "high"
    (block,) = item["genes"]
    assert block["phenotype_short"] == "携带 *15:02 / 未见 *57:01 / 未见 *58:01"
    assert block["phenotype_text"].startswith("携带 HLA-B*15:02")
    assert block["call_from"] == "reads"
    assert any("T1K 9.9" in c and "不是临床 HLA 检测" in c for c in block["caveats"])
    assert not any("相位" in c for c in block["caveats"])  # an outside call is not a phase assumption
    assert "从原始测序读段推断" in item["sure"]
    assert "HLA-A" in r["drugs"]["typical"]["genes"]
    assert "HLA-A（未见 *31:01）" in r["drugs"]["typical"]["text"] and "不代表不会发生药物过敏" in r["drugs"]["typical"]["text"]
    assert r["drugs"]["from_reads"] == ["HLA-A", "HLA-B"] and r["drugs"]["uncalled"] == []
    hla = next(b for b in r["blind_spots"] if "HLA" in b["title"])
    assert "已经用专门工具" in hla["text"] and "不是临床 HLA 检测" in hla["text"]
    assert "HLA 分型" not in r["next_steps"][-1]["text"] and "CYP2D6" in r["next_steps"][-1]["text"]


def test_a_read_based_call_with_an_open_doubt_is_only_a_hint(con):
    _table(con, "pgx_genes", [gene(gene="CYP2D6", chrom="chr22", phenotype="Poor Metabolizer", diplotype="*4/*5",
                                   haplotype1="*4", haplotype2="*5", n_positions=0, effectively_phased=False,
                                   call_from="reads", call_tool="Cyrius 9.9 (genomemo reads cyp2d6)",
                                   call_doubt=True)])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="codeine", genes=["CYP2D6"]),
                              drug(drug="codeine", genes=["CYP2D6"], source="FDA", source_type="label", classification=None)])
    r = build_report(con, S)
    (item,) = r["drugs"]["items"]
    assert item["confidence"] == "hint"
    assert any("两种方法不一致" in c for c in item["caveats"])
    assert any("测序深度" in c for c in item["caveats"])
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "CYP2D6 是例外" in cnv["text"]


def test_a_gene_the_reads_could_not_settle_stays_unknown(con):
    _table(con, "pgx_genes", [gene(gene="HLA-B", chrom="chr6", status="not_called", phenotype=None, diplotype=None,
                                   haplotype1=None, haplotype2=None, call_from=None, call_tool=None, call_doubt=None,
                                   not_called_reason="HLA typing from the reads was low confidence (quality below 10); "
                                                     "nothing was passed to PharmCAT, so carrying a risk allele is "
                                                     "unknown, not ruled out")])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="allopurinol", genes=["HLA-B"], uncalled_genes=["HLA-B"], matched=False,
                                   actionable=False)])  # fmt: skip
    r = build_report(con, S)
    (u,) = r["drugs"]["uncalled"]
    assert u["confidence"] == "unknown" and "不能当作没有" in u["reason"]
    assert r["drugs"]["items"] == [] and r["drugs"]["from_reads"] == []
    hla = next(b for b in r["blind_spots"] if "HLA" in b["title"])
    assert "需要专门工具" in hla["text"]  # nothing was typed: still a blind spot
    assert "HLA 分型" not in r["next_steps"][-1]["text"]  # the reads were tried already


def test_uncalled_gene_on_a_chromosome_without_data_is_unknown(con):
    _table(con, "pgx_genes", [gene(gene="G6PD", chrom="chrX", status="not_called", phenotype=None,
                                   not_called_reason="all 171 defining positions missing from PharmCAT's input",
                                   diplotype=None, haplotype1=None, haplotype2=None)])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="rasburicase", genes=["G6PD"], uncalled_genes=["G6PD"], matched=False,
                                   actionable=False)])  # fmt: skip
    r = build_report(con, S)
    (u,) = r["drugs"]["uncalled"]
    assert u["confidence"] == "unknown" and "X 染色体" in u["reason"]
    assert r["summary"]["counts"]["unknown"] == 1
    assert "G6PD" in r["summary"]["top_unknown"]
    assert r["drugs"]["items"] == []


# --------------------------------------------------------------------------- traits


def test_traits_sensitive_hint_and_unreadable(con):
    _table(con, "traits", [
        trait(),
        trait(entry_id="t2", title="T2", rsids=["rs1", "rs2"], status="phase_assumed", evidence="strong"),
        trait(entry_id="t3", title="T3", sensitive=True),
        trait(entry_id="t4", title="T4", status="unknown", result_label="无法判读：该位点没有可信数据", confident=False),
        trait(entry_id="t5", title="T5", evidence="limited"),
    ])  # fmt: skip
    r = build_report(con, S)
    t = r["traits"]
    assert [i["entry_id"] for i in t["items"]] == ["t1", "t3"]
    assert {i["entry_id"] for i in t["hints"]} == {"t2", "t5"}
    t2 = next(i for i in t["hints"] if i["entry_id"] == "t2")
    assert any("相位" in c for c in t2["caveats"])
    assert t["unreadable"][0]["entry_id"] == "t4" and t["unreadable"][0]["confidence"] == "unknown"
    assert r["summary"]["counts"] == {"solid": 1, "fairly": 0, "hint": 2, "unknown": 1}
    assert r["summary"]["counts_sensitive"]["solid"] == 1
    assert not any(x.startswith("trait:") for x in r["summary"]["top"])


# --------------------------------------------------------------------------- coverage, wording, determinism


def test_blind_spots_name_missing_chromosomes_and_respect_sex(con):
    r = build_report(con, S, {"sex": "female"})
    assert "chrY" not in r["coverage"]["missing_chroms"] and "chrX" in r["coverage"]["missing_chroms"]
    assert "X 染色体" in r["blind_spots"][0]["text"]
    assert "chrY" in build_report(con, S, {"sex": "male"})["coverage"]["missing_chroms"]


def test_every_term_in_the_report_is_in_the_glossary(con):
    _table(con, "findings", [finding(), finding(tier="look", pattern="dominant_or_recessive", moi="AR,SD", pos=9)])
    _table(con, "pgx_genes", [gene(phenotype="Poor Metabolizer", haplotype1="*2", haplotype2="*2", status="incomplete")])
    _table(con, "pgx_drugs", [drug()])
    r = build_report(con, S)
    keys = set(glossary())
    used = {m.group(1) for m in TERM_RE.finditer(_all_text(r))}
    assert used and used <= keys
    assert set(r["terms"]) <= keys


def test_report_is_deterministic(con):
    _table(con, "findings", [finding(), finding(gene="G9", pos=7)])
    assert _all_text(build_report(con, S)) == _all_text(build_report(con, S))


def test_curated_text_is_complete_and_sample_independent():
    pl = load_plain_language()
    for key, entry in pl["glossary"].items():
        assert entry["term"] and entry["text"], key
    for g, info in pl["pgx_genes"].items():
        assert info.get("what") and info.get("drugs"), g
        assert info.get("phenotypes") or info.get("genotypes") or info.get("if_not_called"), g
    text = json.dumps(pl, ensure_ascii=False)
    assert not re.search(r"\bHG00\d\b", text)  # no sample names
    assert not re.search(r"chr[0-9XYM]+:\d+", text)  # no sample coordinates


def test_a_frequency_from_a_few_copies_is_worded_as_a_count_not_a_rate():
    from genomemo.report import _freq_sentence

    # 2 copies among 8,960 chromosomes: "1 in 4,500" would read as far more exact than it is
    few = _freq_sentence({"af_wbbc": 2 / 8960, "an_wbbc": 8960})
    assert "只见到过 2 次" in few and "4,500 人" in few and "1/" not in few
    assert "约为 1.5%" in _freq_sentence({"af_wbbc": 0.015, "an_wbbc": 8960})
    assert "约为 1/1,000" in _freq_sentence({"af_gnomad": 0.001, "an_gnomad": 1_600_000})
    # the closest population that has the allele wins; no allele number known -> the rate, as before
    assert "东亚人群" in _freq_sentence({"af_wbbc": None, "af_gnomad_eas": 0.0004, "af_gnomad": 0.001})
    assert "没有它的记录" in _freq_sentence({"af_wbbc": None, "af_gnomad_eas": 0.0, "af_gnomad": None})


def test_drug_names_fall_back_instead_of_guessing():
    names = {k.lower(): v for k, v in load_plain_language()["drugs"].items()}
    assert drug_zh("Warfarin", names) == "华法林"
    assert drug_zh("sulfamethoxazole / trimethoprim", names) == "磺胺甲噁唑 / 甲氧苄啶"
    assert drug_zh("lidocaine and tetracaine", names) == "利多卡因 / 丁卡因"
    assert drug_zh("moviprep", names) is None
    assert drug_zh("ethinyl estradiol / notadrugname", names) is None  # one part unknown: no partial name
    assert drug_zh("ethinyl estradiol / norelgestromin", names) == "炔雌醇 / 诺孕曲明"


# --------------------------------------------------------------------------- leads beyond ClinVar (candidates)


def cand(**over) -> dict:
    base = {
        "sample": S, "chrom": "chr3", "pos": 100, "ref": "C", "alt": "T", "gene": "GENEL", "rsid": None, "tier": "look",
        "pattern": "dominant", "kind": "lof", "consequence": "stop_gained", "zygosity": "het", "trusted_call": True,
        "am_score": None, "moi": "AD", "diseases": ["Example disease", "Other disease"], "n_diseases": 2,
        "clinvar_sig": None, "reasons": ["lof_constrained_gene:loeuf=0.2"], "af_gnomad": None, "af_gnomad_eas": None,
        "af_wbbc": None, "af_max": 0.0,
    }  # fmt: skip
    return {**base, **over}


def test_leads_not_run_is_not_nothing_found(con):
    r = build_report(con, S)
    assert r["leads"]["status"] == "not_run" and "既不是“正常”" in r["leads"]["text"]
    assert "genomemo candidates run S1" in r["leads"]["command"]
    assert any("罕见变异线索" in s["text"] for s in r["next_steps"] if s["kind"] == "pending")
    assert "从未被报道过的新变异" in r["blind_spots"][-1]["text"]


def test_leads_are_always_hints_and_at_most_three(con):
    _table(con, "candidates", [
        cand(tier="lead", pattern="biallelic", moi="AR", zygosity="hom", gene="GA", reasons=[]),
        cand(tier="look", gene="GB", pos=200),
        cand(tier="look", gene="GC", pos=300, kind="missense", consequence="missense", am_score=0.91),
        cand(tier="look", gene="GD", pos=400, pattern="two_hits_phase_unknown", moi="AR",
             reasons=["second_hit_is_clinvar_plp"]),
        cand(tier="carrier", gene="GE", pos=500, pattern="carrier", moi="AR"),
        cand(tier="weak", gene="GF", pos=600, reasons=["nmd_escape:last_exon"]),
    ])  # fmt: skip
    _sources(con, [f"candidates_{S}"])
    r = build_report(con, S)
    leads = r["leads"]
    assert leads["status"] == "ok" and leads["counts"]["carrier"] == 1 and leads["counts"]["weak"] == 1
    assert [i["facts"]["gene"] for i in leads["items"]] == ["GA", "GB", "GD"]  # by tier, then LoF before missense
    assert {i["confidence"] for i in leads["items"]} == {"hint"}  # never solid or fairly, whatever the tier
    assert "另有 1 条同类线索" in leads["rest"] and "1 条只是隐性遗传病" in leads["rest"]
    assert "不是诊断" in leads["intro"]
    for i in leads["items"]:
        assert "只是预测" in i["what"] and "没有相关的症状" in i["what"]
        assert i["todo"].startswith("不需要因此做任何事")
    ga, gb, _ = leads["items"]
    assert "两份拷贝都带有" in ga["title"] and "前提是预测正确" in ga["what"]
    assert any("人群统计" in c for c in gb["caveats"])
    assert r["summary"]["counts"]["hint"] == 3
    # only tier lead may enter the top list, and only after anything ClinVar or a guideline backs
    assert r["summary"]["top"] == [ga["id"]]
    assert "按计算机预测补充" in r["blind_spots"][-1]["text"]


def test_lead_tier_ranks_after_clinvar_items(con):
    _table(con, "findings", [finding(tier="act", pattern="dominant", moi="AD", stars=2, gene="G4", pos=300)])
    _table(con, "candidates", [cand(tier="lead", gene="GA")])
    _sources(con, [f"findings_{S}", f"candidates_{S}"])
    top = build_report(con, S)["summary"]["top"]
    assert top[0].startswith("finding:G4") and top[1].startswith("candidate:GA")


def test_two_leads_with_unknown_phase_are_not_called_compound(con):
    _table(con, "candidates", [cand(pattern="two_hits_phase_unknown", moi="AR", reasons=["second_hit_is_clinvar_plp"])])
    _sources(con, [f"candidates_{S}"])
    (item,) = build_report(con, S)["leads"]["items"]
    assert "分不清" in item["what"] and "相位" in item["what"] and "ClinVar 已收录的致病变异" in item["what"]


def test_leads_ran_with_nothing_to_show_says_within_assessable_range(con):
    _table(con, "candidates", [cand(tier="carrier", pattern="carrier", moi="AR")])
    _sources(con, [f"candidates_{S}"])
    leads = build_report(con, S)["leads"]
    assert leads["items"] == [] and leads["empty"].startswith("在能评估的范围内") and "不等于没有风险" in leads["empty"]
    assert "1 条只是隐性遗传病" in leads["rest"]


def test_lead_terms_are_in_the_glossary(con):
    _table(con, "candidates", [
        cand(tier="look", kind="missense", consequence="missense", am_score=0.8, clinvar_sig="VUS"),
        cand(tier="look", pattern="two_hits_phase_unknown", moi="AR", pos=9),
        cand(tier="look", pattern="dominant_or_carrier", moi="AD,AR", pos=10, clinvar_sig="conflicting"),
    ])  # fmt: skip
    _sources(con, [f"candidates_{S}"])
    r = build_report(con, S)
    used = {m.group(1) for m in TERM_RE.finditer(_all_text(r["leads"]))}
    assert {"alphamissense", "vus", "phase"} <= used <= set(glossary())
    mis = next(i for i in r["leads"]["items"] if i["facts"]["consequence"] == "missense")
    assert "0.80" in mis["what"] and "意义不明" in mis["what"]
