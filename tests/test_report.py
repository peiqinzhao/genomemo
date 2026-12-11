"""Plain-language report (genomemo.report) on synthetic tables only."""

from __future__ import annotations

import json
import re

import duckdb
import pytest

from genomemo import i18n, report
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
    assert "原始测序读段" in r["carrier"]["empty"]  # what could not be assessed is stated nearby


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


def test_a_call_resting_on_a_reference_read_as_a_hint_is_only_a_hint_and_says_why(con):
    weak = {"n_ref_weak": 1, "weak_positions": ["rs1"]}
    _table(con, "pgx_genes", [
        gene(gene="CYP2C19", phenotype="Intermediate Metabolizer", haplotype2="*2", diplotype="*1/*2", **weak),
        gene(gene="TPMT", **weak),  # a typical result that rests on such a position
        gene(gene="NUDT15", n_ref_weak=0, weak_positions=[]),
    ])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="clopidogrel", genes=["CYP2C19"], alternate_drug=True,
                                   recommendation="Consider an alternative antiplatelet agent.")])  # fmt: skip
    d = build_report(con, S)["drugs"]
    (item,) = d["items"]
    assert item["confidence"] == "hint"  # PharmCAT's status is "called": the doubt comes from the weak position
    assert any("没有把握" in c and "线索" in c for c in item["caveats"])
    assert "TPMT" in d["typical"]["text"] and "只算线索" in d["typical"]["text"]
    assert "NUDT15 有个别位点" not in d["typical"]["text"]
    with i18n.use_lang("en"):
        d = build_report(con, S)["drugs"]
    assert any("a hint only" in c for c in d["items"][0]["caveats"])
    assert "TPMT" in d["typical"]["text"] and "a hint only" in d["typical"]["text"]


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
    assert "CYP2D6（见“用药”一节）是例外" in cnv["text"]
    assert "SMN1" in cnv["text"].split("是例外")[0]  # not checked for this sample: still unseen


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


def smn(**over) -> dict:
    base = {"sample": S, "status": "called", "reasons": ["x"], "flags": ["x"], "smn1_copies": 2, "smn2_copies": 2,
            "tool_filter": "PASS:Majority", "g27134tg_copies": 0, "tool": "SMNCopyNumberCaller", "tool_version": "9.9"}
    return {**base, **over}


def _screened(con) -> None:
    _sources(con, [f"findings_{S}"])


def test_one_smn1_copy_from_the_reads_is_a_carrier_item_and_never_plain_fact(con):
    _screened(con)
    _table(con, "smn", [smn(smn1_copies=1, smn2_copies=3)])
    r = build_report(con, S)
    (item,) = r["carrier"]["items"]
    assert item["kind"] == "reads_carrier" and item["tier"] == "carrier"
    assert item["confidence"] == "fairly"  # an inferred copy number: never solid
    assert "不是临床检测" in item["sure"] and "MLPA" in item["todo"]
    assert any("SMN2" in c and "不改变携带者状态" in c for c in item["caveats"])
    assert r["summary"]["counts"]["fairly"] == 1 and item["id"] in r["summary"]["top"]
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "SMN1 的拷贝数" in cnv["text"].split("是例外")[0].split("。")[-1]  # listed as the exception
    assert "α-地中海贫血" in cnv["text"].split("。")[0]  # the other one is still unseen
    assert not any("SMN1 拷贝数" in s["text"] for s in r["next_steps"])


def test_a_low_confidence_copy_number_is_only_a_hint(con):
    _screened(con)
    _table(con, "smn", [smn(status="low_confidence", smn1_copies=1, flags=["uneven_coverage"])])
    (item,) = build_report(con, S)["carrier"]["items"]
    assert item["confidence"] == "hint"
    assert any("把握不足" in c and "不够均匀" in c for c in item["caveats"])


def test_two_smn1_copies_are_listed_as_checked_with_the_remaining_chance(con):
    _screened(con)
    _table(con, "smn", [smn()])
    r = build_report(con, S)
    assert r["carrier"]["items"] == []
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "clear" and check["confidence"] == "fairly"
    assert "同一条染色体" in check["what"] and "几百分之一" in check["what"]  # two copies do not rule it out
    assert "不是携带者" not in check["title"] + check["what"]
    assert sum(r["summary"]["counts"].values()) == 0  # checked and clear is not counted as a finding
    assert "已经从原始测序读段补查" in r["carrier"]["empty"] and "α-地中海贫血" in r["carrier"]["empty"]


def test_the_silent_carrier_marker_is_a_hint_only_when_present(con):
    _screened(con)
    _table(con, "smn", [smn(g27134tg_copies=1)])
    (check,) = build_report(con, S)["carrier"]["checks"]
    assert any("g.27134T>G" in c and "线索" in c for c in check["caveats"])


def test_an_unsettled_smn1_copy_number_is_unknown_never_two_copies(con):
    _screened(con)
    _table(con, "smn", [smn(status="no_call", smn1_copies=None, smn2_copies=None, tool_filter="SpliceDisagree")])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "unknown" and check["confidence"] == "unknown"
    assert "没能判定" in check["title"] and "只能算不知道" in check["what"] and "融合拷贝" in check["what"]
    assert r["summary"]["counts"]["unknown"] == 1
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "是例外" not in cnv["text"] and "SMN1" in cnv["text"]  # not settled: still a blind spot


def test_no_smn1_copy_asks_for_clinical_confirmation_before_any_conclusion(con):
    _screened(con)
    _table(con, "smn", [smn(smn1_copies=0, smn2_copies=4)])
    r = build_report(con, S)
    (item,) = r["health"]["items"]
    assert item["tier"] == "act" and item["confidence"] == "fairly"
    assert "复核" in item["title"] and "不要据此下任何结论" in item["todo"]
    assert "checks" not in r["carrier"]


def test_a_sample_without_the_read_based_check_says_it_was_not_done(con):
    _screened(con)
    r = build_report(con, S)
    assert "checks" not in r["carrier"]
    assert "SMN1" in r["carrier"]["empty"] and "GBA1" in r["carrier"]["empty"] and "还没有做" in r["carrier"]["empty"]
    assert any("SMN1 拷贝数" in s["text"] and "GBA1（戈谢病）" in s["text"] for s in r["next_steps"])


def test_a_read_based_check_shows_even_when_the_screen_has_not_run(con):
    _table(con, "smn", [smn(smn1_copies=1)])
    r = build_report(con, S)
    assert r["carrier"]["status"] == "not_run"
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "carrier" and r["summary"]["counts"]["fairly"] == 1


def test_the_gene_by_gene_carrier_screen_is_one_line_that_adds_no_item_and_no_count(con):
    """Docstring, "carrier list": a summary line with a link; not run says so; sensitive rows are not counted."""
    _table(con, "findings", [finding()])
    _sources(con, [f"findings_{S}"])
    before = build_report(con, S)
    line = before["carrier"]["screen"]
    assert line["status"] == "not_run" and line["command"] == f"uv run genomemo carrier run {S}"
    assert "不是结果" in line["text"]
    rows = [{"sample": S, "gene": g, "status": st, "sensitive": sens} for g, st, sens in (
        ("GENE1", "carrier", False), ("GENE2", "none_found", False), ("GENE3", "not_assessable", False),
        ("FMR1", "none_found", True))]  # fmt: skip
    _table(con, "carrier_screen", rows)
    con.execute("DROP TABLE sources")
    _table(con, "sources", [{"name": n, "kind": "analysis", "version": "v1", "ingested_at": "2026-01-01",
                             "details": json.dumps({"sex": "female"})} for n in (f"findings_{S}", f"carrier_screen_{S}")])  # fmt: skip
    after = build_report(con, S)
    line = after["carrier"]["screen"]
    assert line["status"] == "ok" and line["link"]["to"] == "/findings#carrier"
    assert "查出是携带者的 1 个" in line["text"] and "在能评估的范围内没有发现的 1 个" in line["text"]
    assert "无法评估的 1 个" in line["text"] and "FMR1" not in line["text"]
    assert "不在这份清单上" not in line["text"]  # GENE1 is on this (synthetic) list
    assert after["summary"]["counts"] == before["summary"]["counts"] and after["summary"]["top"] == before["summary"]["top"]
    assert [i["id"] for i in after["carrier"]["items"]] == [i["id"] for i in before["carrier"]["items"]]
    con.execute("DELETE FROM carrier_screen WHERE gene = 'GENE1'")
    line = build_report(con, S)["carrier"]["screen"]
    assert "上面的 GENE1 不在这份清单上，不计入这些数字" in line["text"]


def hba(**over) -> dict:
    base = {"sample": S, "status": "called", "genotype": "αα/αα", "alpha_genes": 4, "clinical_class": "no_deletion_found",
            "alpha0_chromosomes": 0, "alpha_plus_chromosomes": 0, "triplication_chromosomes": 0, "reasons": ["x"],
            "second_genotype": "αααanti3.7/αα", "method": "genomemo hba", "method_version": "1"}
    return {**base, **over}


def test_no_alpha_deletion_found_is_listed_as_checked_with_what_was_not_assessed(con):
    _screened(con)
    _table(con, "hba", [hba()])
    r = build_report(con, S)
    assert r["carrier"]["items"] == []
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "clear" and check["confidence"] == "fairly"
    assert "没有发现常见的基因缺失" in check["title"] and "点突变" in check["what"]
    assert "不是临床检测" in check["sure"]
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "α-地中海贫血的缺失" in cnv["text"].split("是例外")[0].split("。")[-1]
    assert not any("α-地中海贫血的缺失" in s["text"] for s in r["next_steps"])


def test_an_alpha_zero_chromosome_is_a_carrier_item_that_puts_children_first(con):
    _screened(con)
    _table(con, "hba", [hba(genotype="--SEA/αα", alpha_genes=2, clinical_class="trait", alpha0_chromosomes=1)])
    (item,) = build_report(con, S)["carrier"]["items"]
    assert item["tier"] == "carrier" and item["confidence"] == "fairly"
    assert "--SEA/αα" in item["title"] and "胎儿水肿" in item["what"] and "怀孕之前" in item["todo"]


def test_two_single_gene_deletions_are_not_worded_like_an_alpha_zero_chromosome(con):
    _screened(con)
    _table(con, "hba", [hba(genotype="-α3.7/-α3.7", alpha_genes=2, clinical_class="trait", alpha_plus_chromosomes=2)])
    (item,) = build_report(con, S)["carrier"]["items"]
    assert "每条染色体各少一个" in item["what"] and "胎儿水肿" not in item["what"]


def test_a_single_gene_deletion_is_a_silent_carrier(con):
    _screened(con)
    _table(con, "hba", [hba(genotype="-α3.7/αα", alpha_genes=3, clinical_class="silent_carrier",
                            alpha_plus_chromosomes=1)])
    (item,) = build_report(con, S)["carrier"]["items"]
    assert "静止型" in item["title"] and "基本没有影响" in item["what"]


def test_an_alpha_zero_chromosome_beside_a_triplication_is_still_an_alpha_zero_carrier(con):
    _screened(con)
    _table(con, "hba", [hba(status="low_confidence", genotype="--SEA/αααanti3.7", alpha_genes=3,
                            clinical_class="silent_carrier", alpha0_chromosomes=1, triplication_chromosomes=1,
                            reasons=["a rare combination: the same copy numbers also come from other arrangements"])])
    (item,) = build_report(con, S)["carrier"]["items"]
    assert "两个 α 基因都缺失" in item["title"] and "静止型" not in item["title"]  # by chromosome, not by gene count
    assert item["confidence"] == "hint" and any("少见的组合" in c for c in item["caveats"])


def test_one_alpha_gene_left_is_a_health_item_for_a_doctor(con):
    _screened(con)
    _table(con, "hba", [hba(genotype="--SEA/-α3.7", alpha_genes=1, clinical_class="hbh_pattern", alpha0_chromosomes=1,
                            alpha_plus_chromosomes=1)])
    r = build_report(con, S)
    (item,) = r["health"]["items"]
    assert item["tier"] == "act" and "HbH" in item["title"] and "血液科" in item["todo"]


def _two(pattern: str, tier: str, pos: int, source: str = "reads") -> dict:
    return finding(pos=pos, tier=tier, pattern=pattern, n_plp_in_gene=2, phase=pattern.removeprefix("two_variants_"),
                   phase_partner="chr1:100 A>G", phase_source=source)


def test_two_variants_on_different_copies_are_one_health_item_that_says_how_phase_is_known(con):
    _table(con, "findings", [_two("two_variants_in_trans", "act", 100), _two("two_variants_in_trans", "act", 400)])
    _screened(con)
    r = build_report(con, S)
    (item,) = r["health"]["items"]  # two rows, one item
    assert item["confidence"] == "fairly"  # phase is an inference: never solid
    assert "分别在两份拷贝上" in item["title"] and "原始测序读段" in item["what"] and "符合发病条件" in item["what"]
    assert "不等于一定已经患病" in item["what"] and "检测父母" in item["todo"]
    assert r["carrier"]["items"] == []


def test_two_variants_on_one_copy_are_one_carrier_item(con):
    _table(con, "findings", [_two("two_variants_in_cis", "carrier", 100, "vcf"), _two("two_variants_in_cis", "carrier", 400, "vcf")])
    _screened(con)
    r = build_report(con, S)
    (item,) = r["carrier"]["items"]
    assert item["confidence"] == "fairly" and "同一份拷贝上" in item["title"]
    assert "变异列表里自带的" in item["what"] and "携带者" in item["what"] and "符合发病条件" not in item["what"]
    assert r["health"]["items"] == []


@pytest.mark.parametrize(("hint", "words"), [("trans", "分别在两份拷贝上"), ("cis", "在同一份拷贝上"), (None, None)])
def test_what_the_reads_only_suggest_about_two_variants_is_worded_as_a_clue(con, hint, words):
    """A pair the reads phase but often get wrong (an indel, or far apart): the item stays "unknown"."""
    rows = [{**_two("two_variants_phase_unknown", "look", pos), "phase": "unknown", "phase_hint": hint} for pos in (100, 400)]
    _table(con, "findings", rows)
    _screened(con)
    (item,) = build_report(con, S)["health"]["items"]
    assert "是否在同一份拷贝上未知" in item["title"] and "分不清是哪一种" in item["what"]
    assert ("只把它当作线索" in item["what"]) == bool(hint)
    if hint:
        assert f"原始测序读段提示它们{words}" in item["what"]
    assert "符合发病条件。这不等于" not in item["what"] and "检测父母" in item["todo"]


def _over_deletion(pattern: str, deletion: str, tier: str) -> dict:
    kind = "both alpha-globin genes deleted" if pattern == "over_alpha0_deletion" else "a single-gene deletion"
    return finding(chrom="chr16", pos=173_598, ref="T", alt="C", gene="HBA2", zygosity="hemi", tier=tier, pattern=pattern,
                   moi="AD,AR", conditions="Hemoglobin H disease|not provided",
                   reasons=[(f"read as homozygous, but the other chromosome lacks this stretch ({deletion}, table hba): one "
                            f"copy of the variant opposite {'a chromosome with ' if 'both' in kind else ''}{kind}")])


def test_a_point_variant_opposite_a_two_gene_deletion_is_worded_by_both_chromosomes(con):
    _table(con, "findings", [_over_deletion("over_alpha0_deletion", "--SEA", "act")])
    _screened(con)
    _table(con, "hba", [hba(genotype="--SEA/αα", alpha_genes=2, clinical_class="trait", alpha0_chromosomes=1)])
    r = build_report(con, S)
    (item,) = (i for i in r["health"]["items"] if i["kind"] == "finding")
    assert item["confidence"] == "fairly"  # never solid: it rests on a deletion inferred from the reads
    assert "两个 α 基因都缺失" in item["title"] and "两份拷贝都受影响" not in item["title"]
    assert "其实只有一份" in item["what"] and "--SEA" in item["what"] and "血红蛋白 H 病" in item["what"]
    assert "PMID 20301608" in item["what"] and "不等于一定已经患病" in item["what"]
    assert "血常规" in item["todo"] and "临床实验室" in item["todo"]
    assert any("不是临床检测" in c for c in item["caveats"])
    (carrier,) = (i for i in r["carrier"]["items"] if i["id"] == "reads:hba")
    assert any("HBA2" in c and "合起来看" in c for c in carrier["caveats"])


def test_a_point_variant_opposite_a_single_gene_deletion_is_a_carrier_item_not_a_disease(con):
    _table(con, "findings", [_over_deletion("over_alpha_plus_deletion", "-α3.7", "carrier")])
    _screened(con)
    _table(con, "hba", [hba(genotype="-α3.7/αα", alpha_genes=3, clinical_class="silent_carrier", alpha_plus_chromosomes=1)])
    r = build_report(con, S)
    assert not [i for i in r["health"]["items"] if i["kind"] == "finding"]
    (item,) = (i for i in r["carrier"]["items"] if i["kind"] == "finding")
    assert item["confidence"] == "fairly"
    assert "少一个 α 基因" in item["title"] and "其实只有一份" in item["what"] and "-α3.7" in item["what"]
    assert "四个 α 珠蛋白基因里有两个" in item["what"] and "伴侣" in item["what"]
    assert "符合发病条件" not in item["what"] and "每个孩子有 1/4" not in item["what"]


def test_an_extra_alpha_gene_alone_is_not_a_finding(con):
    _screened(con)
    _table(con, "hba", [hba(genotype="αααanti3.7/αα", alpha_genes=5, clinical_class="extra_copies",
                            triplication_chromosomes=1)])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "clear" and "不是 α-地中海贫血" in check["what"] and "β-地中海贫血" in check["what"]
    assert sum(r["summary"]["counts"].values()) == 0


@pytest.mark.parametrize("over", [
    {"status": "no_call", "genotype": None, "alpha_genes": None, "clinical_class": None, "alpha0_chromosomes": None,
     "reasons": ["the depth on the two sides of the cluster differs (1.4 left over right)"]},
    {"status": "low_confidence", "genotype": "--SEA/--SEA", "alpha_genes": 0, "clinical_class": "bart_pattern",
     "alpha0_chromosomes": 2, "reasons": ["no alpha-globin gene on either chromosome is the pattern of Hb Bart's"]},
])  # fmt: skip
def test_unsettled_or_unbelievable_alpha_results_are_unknown_never_four_genes(con, over):
    _screened(con)
    _table(con, "hba", [hba(**over)])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "unknown" and check["confidence"] == "unknown" and "只能算不知道" in check["what"]
    assert r["summary"]["counts"]["unknown"] == 1 and r["health"]["items"] == []
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "α-地中海贫血常见的大片段缺失" in cnv["text"].split("。")[0]  # still a blind spot


def test_every_read_based_check_done_leaves_nothing_to_add_in_the_next_steps(con):
    _screened(con)
    _table(con, "smn", [smn()])
    _table(con, "hba", [hba()])
    _table(con, "gba1", [gba1()])
    r = build_report(con, S)
    assert [c["id"] for c in r["carrier"]["checks"]] == ["reads:smn", "reads:hba", "reads:gba1"]
    assert "CYP21A2" in r["carrier"]["empty"] and "还没有做" in r["carrier"]["empty"]  # one check is still missing
    assert any("CYP21A2（先天性肾上腺皮质增生症）" in s["text"] for s in r["next_steps"])
    _table(con, "cyp21a2", [cyp21a2()])
    r = build_report(con, S)
    assert [c["id"] for c in r["carrier"]["checks"]] == ["reads:smn", "reads:hba", "reads:gba1", "reads:cyp21a2"]
    assert "四个常见项目" in r["carrier"]["empty"]
    assert not any("SMN1 拷贝数" in s["text"] or "α-地中海贫血的缺失" in s["text"] or "GBA1（戈谢病）" in s["text"]
                   or "CYP21A2（先天性肾上腺皮质增生症）" in s["text"] for s in r["next_steps"])


def cyp21a2(**over) -> dict:
    base = {"sample": S, "status": "called", "finding": "none_seen", "reasons": [], "flags": [], "copies": 4,
            "gene_like_copies": 2, "variants": [], "legacy_names": [], "variant_classes": [],
            "method": "genomemo cyp21a2"}
    return {**base, **over}


def test_cyp21a2_nothing_seen_is_listed_as_checked_and_never_as_not_a_carrier(con):
    _screened(con)
    _table(con, "cyp21a2", [cyp21a2()])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert (check["id"], check["state"], check["confidence"]) == ("reads:cyp21a2", "clear", "fairly")
    assert "不能读成“不是携带者”" in check["what"] and "279" in check["sure"] and "MLPA" in check["todo"]
    assert sum(r["summary"]["counts"].values()) == 0  # checked and clear is not counted
    pseudo = next(b for b in r["blind_spots"] if "假基因" in b["title"])
    assert "CYP21A2 另外从原始测序读段单独分析过" in pseudo["text"] and "例如 GBA1、PMS2、CYP2D6" in pseudo["text"]


def test_a_cyp21a2_carrier_pattern_is_an_item_that_is_only_a_hint_and_stays_out_of_the_top_list(con):
    _screened(con)
    _table(con, "cyp21a2", [cyp21a2(finding="carrier_pattern", variants=["c.518T>A"], legacy_names=["I172N"],
                                    variant_classes=["classic"])])  # fmt: skip
    r = build_report(con, S)
    (item,) = r["carrier"]["items"]
    assert (item["id"], item["state"], item["confidence"]) == ("reads:cyp21a2", "carrier", "hint")  # called, still a hint
    assert "如果属实" in item["what"] and "c.518T>A（旧称 I172N）" in item["what"] and "不是对你的判断" in item["what"]
    assert "只能算线索" in item["sure"] and "MLPA" in item["todo"]
    assert "reads:cyp21a2" not in r["summary"]["top"] and r["summary"]["counts"]["hint"] == 1
    # one gene-like copy and no named variant: a deletion or a fusion with the pseudogene
    one = report._cyp21a2_check(cyp21a2(finding="carrier_pattern", copies=3, gene_like_copies=1))
    assert "只看到 1 份像基因的拷贝" in one["what"]


def test_cyp21a2_without_an_intact_copy_is_a_health_item_that_asks_for_confirmation(con):
    _screened(con)
    _table(con, "cyp21a2", [cyp21a2(status="low_confidence", finding="no_intact_copy_pattern",
                                    reasons=["no_intact_copy_pattern"], variants=["c.844G>T"], legacy_names=["V281L"],
                                    variant_classes=["non_classic"])])  # fmt: skip
    r = build_report(con, S)
    (item,) = r["health"]["items"]
    assert (item["id"], item["confidence"], item["tier"]) == ("reads:cyp21a2", "hint", "weak")
    assert "如果属实" in item["what"] and "方法的假象" in item["what"] and "17-羟孕酮" in item["todo"]
    assert "reads:cyp21a2" not in r["summary"]["top"]


@pytest.mark.parametrize("over", [
    {"status": "low_confidence", "finding": "cannot_tell", "reasons": ["variant_unplaced"]},
    {"status": "low_confidence", "finding": "cannot_tell", "flags": ["variant_beside_two_or_more_gene_like_copies"],
     "copies": 5, "gene_like_copies": 3, "variants": ["c.844G>T"]},
    {"status": "no_call", "finding": None, "copies": None, "gene_like_copies": None, "reasons": ["mapq_filtered"]},
])
def test_cyp21a2_cannot_tell_and_no_call_are_unknown_and_never_a_negative(con, over):
    _screened(con)
    _table(con, "cyp21a2", [cyp21a2(**over)])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "unknown" and check["confidence"] == "unknown" and r["carrier"]["items"] == []
    assert "不是携带者”" in check["what"]  # neither "a carrier" nor "not a carrier"
    assert r["summary"]["counts"]["unknown"] == 1
    assert "CYP21A2 另外从原始测序读段单独分析过" not in next(b for b in r["blind_spots"] if "假基因" in b["title"])["text"]


def test_the_cyp21a2_item_reads_the_same_in_english():
    from genomemo import i18n

    with i18n.use_lang("en"):
        items = [report._cyp21a2_check(cyp21a2(**over)) for over in (
            {}, {"finding": "carrier_pattern", "variants": ["c.518T>A"], "legacy_names": ["I172N"],
                 "variant_classes": ["classic"]},
            {"status": "low_confidence", "finding": "no_intact_copy_pattern", "variants": ["c.844G>T"],
             "variant_classes": ["non_classic"], "reasons": ["no_intact_copy_pattern", "weak_dip"]},
            {"status": "low_confidence", "finding": "cannot_tell", "reasons": ["variant_copies_uncertain"]},
            {"status": "no_call", "finding": None, "reasons": ["flank_balance"]})]
    text = " ".join(str(i[k]) for i in items for k in ("title", "what", "sure", "todo", "caveats"))
    assert not re.search(r"[一-鿿]", text)
    assert "never" not in items[1]["what"] and "If real" in items[1]["what"] and "a hint" in items[1]["sure"]


@pytest.mark.parametrize(("status", "ran"), [(None, False), ("failed", False), ("ok", True), ("partial", True)])
def test_the_blind_spots_say_how_far_phase_reaches_and_whether_the_reads_were_used(con, status, ran):
    _screened(con)
    if status:
        _table(con, "phase_summary", [{"sample": S, "status": status}])
    r = build_report(con, S)
    spot = next(b for b in r["blind_spots"] if "同一份拷贝上" in b["title"])
    assert "500 个碱基" in spot["text"] and "检测父母" in spot["text"]
    assert ("已经用原始测序读段补查过" in spot["text"]) == ran
    assert (f"genomemo reads phase {S}" in spot["text"]) == (not ran)
    assert ("没有覆盖所有染色体" in spot["text"]) == (status == "partial")
    assert any("相距很近的两个变异是否在同一份拷贝上" in s["text"] for s in r["next_steps"]) == (not ran)


def test_two_of_three_read_based_checks_done_names_the_one_that_is_missing(con):
    _screened(con)
    _table(con, "smn", [smn()])
    _table(con, "hba", [hba()])
    r = build_report(con, S)
    assert "GBA1" in r["carrier"]["empty"] and "SMN1" not in r["carrier"]["empty"].split("。")[1]
    assert any("GBA1（戈谢病）" in s["text"] and "SMN1 拷贝数" not in s["text"] for s in r["next_steps"])


# --- GBA1 from the reads (reads/gba1.py)


def gba1(**over) -> dict:
    base = {"sample": S, "status": "called", "reasons": [], "flags": [], "gaucher": "none_found", "gaucher_alleles": 0,
            "pd_risk_variant": False, "variants": [], "legacy_names": [], "variant_classes": [], "total_cn": 4,
            "cnv": "none", "deletion_in_gene": None, "tool": "Gauchian", "tool_version": "9.9"}
    return {**base, **over}


_L483P = {"gaucher": "carrier", "gaucher_alleles": 1, "pd_risk_variant": True, "variants": ["L483P"],
          "legacy_names": ["L444P"], "variant_classes": ["gaucher_pathogenic"]}


def test_no_gba1_variant_found_is_listed_as_checked_with_what_it_covers(con):
    _screened(con)
    _table(con, "gba1", [gba1()])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["id"] == "reads:gba1" and check["state"] == "clear" and check["confidence"] == "fairly"
    assert "没有发现已知的致病变异" in check["title"] and "查不到" in check["what"] and "L444P" in check["what"]
    assert "不是临床检测" in check["sure"] and "Gauchian 9.9" in check["sure"]
    assert r["carrier"]["items"] == [] and r["health"]["items"] == []
    assert sum(r["summary"]["counts"].values()) == 0 and sum(r["summary"]["counts_sensitive"].values()) == 0
    spot = next(b for b in r["blind_spots"] if "假基因" in b["title"])
    assert spot["text"].startswith("例如 PMS2、CYP21A2、CYP2D6") and "只覆盖已知的致病变异" in spot["text"]


def test_one_gaucher_allele_is_a_carrier_item_and_the_parkinson_statement_is_a_separate_sensitive_item(con):
    _screened(con)
    _table(con, "gba1", [gba1(**_L483P)])
    r = build_report(con, S)
    (carrier,) = r["carrier"]["items"]
    assert carrier["id"] == "reads:gba1" and carrier["tier"] == "carrier" and carrier["confidence"] == "fairly"
    assert "L483P，旧称 L444P" in carrier["title"] and "四分之一" in carrier["what"]
    assert "帕金森" not in json.dumps(carrier, ensure_ascii=False)  # the carrier item says nothing unprompted
    (pd,) = r["health"]["items"]
    assert pd["id"] == "reads:gba1_pd" and pd["sensitive"] is True and pd["confidence"] == "fairly"
    assert "比值比约 5.4" in pd["what"] and "多数带有这类变异的人一生不会得帕金森病" in pd["what"]
    assert "不能预测某一个人" in pd["sure"] and "不需要你做什么" in pd["todo"]
    assert r["summary"]["counts"]["fairly"] == 1 and r["summary"]["counts_sensitive"]["fairly"] == 1
    assert r["summary"]["top"] == ["reads:gba1"]  # a sensitive item never enters the top list


def test_a_parkinson_only_variant_is_not_carrier_status_and_gets_no_number(con):
    _screened(con)
    _table(con, "gba1", [gba1(pd_risk_variant=True, variants=["c.1223C>T(p.Thr408Met)"], legacy_names=["p.Thr369Met"],
                              variant_classes=["pd_risk_only"], flags=["pd_risk_only_variant"])])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "clear" and r["carrier"]["items"] == []
    (pd,) = r["health"]["items"]
    assert pd["sensitive"] and "不属于戈谢病的致病变异" in pd["what"] and "p.Thr369Met" in pd["what"]
    assert "比值比" not in pd["what"] and "不给出幅度" in pd["what"]


def test_two_phased_gaucher_alleles_are_a_health_item_that_asks_for_confirmation(con):
    _screened(con)
    _table(con, "gba1", [gba1(gaucher="biallelic", gaucher_alleles=2, pd_risk_variant=True, variants=["L483P", "L483P"],
                              legacy_names=["L444P", "L444P"], variant_classes=["gaucher_pathogenic"] * 2)])
    r = build_report(con, S)
    main = next(i for i in r["health"]["items"] if i["id"] == "reads:gba1")
    assert main["tier"] == "act" and main["confidence"] == "fairly" and "两份" in main["title"]
    assert "需要由医生确认" in main["title"] and "不要据此下结论" in main["todo"]
    assert r["carrier"]["items"] == []


def test_two_unphased_gaucher_alleles_are_never_called_a_diagnosis(con):
    _screened(con)
    _table(con, "gba1", [gba1(gaucher="phase_unknown", gaucher_alleles=2, pd_risk_variant=True,
                              variants=["L483P", "c.1226A>G(p.Asn409Ser)"], legacy_names=["L444P", "p.Asn370Ser"],
                              variant_classes=["gaucher_pathogenic"] * 2)])
    r = build_report(con, S)
    main = next(i for i in r["health"]["items"] if i["id"] == "reads:gba1")
    assert main["tier"] == "look" and "分不清是否在同一条染色体上" in main["title"]
    assert "携带者" in main["what"] and "基因型" in main["what"]


def test_a_gba1_no_call_is_unknown_and_never_no_variant(con):
    _screened(con)
    _table(con, "gba1", [gba1(status="no_call", gaucher=None, gaucher_alleles=None, pd_risk_variant=None, total_cn=None,
                              cnv=None, flags=["read_check_failed"],
                              reasons=[("only 1.0% of the reads over GBA1/GBAP1 exons 9-11 have mapping quality 0 (at "
                                       "least 5% needed): reads that fit both copies seem to have been removed")])])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "unknown" and check["confidence"] == "unknown"
    assert "删掉了同时匹配" in check["what"] and "只能算不知道" in check["what"]
    assert r["summary"]["counts"]["unknown"] == 1
    assert not any("GBA1 已经用专门工具" in b["text"] for b in r["blind_spots"])  # still a blind spot


def test_a_low_confidence_gba1_call_is_a_hint_with_its_reason(con):
    _screened(con)
    _table(con, "gba1", [gba1(**_L483P, status="low_confidence", flags=["uneven_coverage"],
                              reasons=["coverage is uneven (MAD 0.2 > 0.11)"])])
    r = build_report(con, S)
    (carrier,) = r["carrier"]["items"]
    assert carrier["confidence"] == "hint" and any("测序深度不够均匀" in c for c in carrier["caveats"])
    (pd,) = r["health"]["items"]
    assert pd["confidence"] == "hint"


def test_a_copy_gain_is_explained_and_is_not_a_finding(con):
    _screened(con)
    _table(con, "gba1", [gba1(total_cn=7, cnv="gain", flags=["high_copy_gain", "gbap1_like_not_called"])])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "clear"
    text = " ".join(check["caveats"])
    assert "多了 3 份" in text and "按测序深度估计" in text and "没有算作变异" in text
    assert r["health"]["items"] == []


def test_a_gain_with_a_hybrid_stretch_says_what_was_assumed(con):
    _screened(con)
    _table(con, "gba1", [gba1(total_cn=5, cnv="gain", flags=["hybrid_stretch_in_gain"])])
    (check,) = build_report(con, S)["carrier"]["checks"]
    assert check["state"] == "clear" and any("排除不了" in c for c in check["caveats"])


def test_the_same_gba1_variant_from_the_screen_and_from_the_reads_is_not_two_findings(con):
    _sources(con, [f"findings_{S}"])
    _table(con, "findings", [finding(gene="GBA1")])
    _table(con, "gba1", [gba1(**_L483P)])
    r = build_report(con, S)
    ids = [i["id"] for i in r["carrier"]["items"]]
    assert "reads:gba1" in ids and any(i.startswith("finding:GBA1") for i in ids)
    reads = next(i for i in r["carrier"]["items"] if i["id"] == "reads:gba1")
    assert any("不要当成两个" in c for c in reads["caveats"])


def test_every_gba1_result_says_how_the_method_was_checked(con):
    from genomemo import report

    assert "60" in report.GBA1_VALIDATED and "4 人" in report.GBA1_VALIDATED  # the numbers of reads/gba1.py
    _screened(con)
    _table(con, "gba1", [gba1(**_L483P)])
    item = next(i for i in build_report(con, S)["carrier"]["items"] if i["id"] == "reads:gba1")
    assert report.GBA1_VALIDATED in item["sure"]


def test_a_variant_that_sits_on_the_pseudogene_is_explained_and_not_counted(con):
    _screened(con)
    _table(con, "gba1", [gba1(gbap1_variants=["c.1504C>T(p.Arg502Cys)"], flags=["variant_on_gbap1"])])
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "clear" and any("c.1504C>T" in c and "没有计入" in c for c in check["caveats"])
    assert not [i for i in r["health"]["items"] if i["id"] == "reads:gba1_pd"]  # and no Parkinson's item


def test_a_variant_the_reads_cannot_place_is_worded(con):
    _screened(con)
    _table(con, "gba1", [gba1(**_L483P, status="low_confidence", flags=["variant_copy_unplaced"], reasons=[
        ("the tool counts X over GBA1 and GBAP1 together, and the reads do not tell which copy carries it (1 read "
        "pairs with it on GBA1, 1 on GBAP1)")])])
    item = next(i for i in build_report(con, S)["carrier"]["items"] if i["id"] == "reads:gba1")
    assert item["confidence"] == "hint" and "分不清它在哪一份上" in item["sure"] + "".join(item["caveats"])


def copies(gene: str, n: int | None = 2, **over) -> dict:
    base = {"sample": S, "gene": gene, "status": "called", "copies": n, "deletion_state": "x", "quality": 60,
            "reasons": ["x"], "flags": ["x"], "star_alleles": "x", "evidence": "moderate", "method": "genomemo genedel",
            "method_version": "1"}
    return {**base, **over}


ALL_FOUR = ("CYP2A6", "UGT2B17", "GSTM1", "GSTT1")


def test_gene_copies_are_information_outside_the_counts_and_the_top_list(con):
    _screened(con)
    _table(con, "gene_copies", [copies("GSTM1", 0), copies("UGT2B17", 0), copies("CYP2A6", 1), copies("GSTT1", 2)])
    r = build_report(con, S)
    part = r["gene_copies"]
    assert part["status"] == "ok" and "不计入" in part["intro"]
    assert [i["facts"]["gene"] for i in part["items"]] == list(ALL_FOUR)  # a fixed order, whatever the table's
    assert {i["confidence"] for i in part["items"]} == {"fairly"}  # an inferred copy number is never solid
    assert all(i["state"] == "info" and "不是临床检测" in i["sure"] for i in part["items"])
    assert sum(r["summary"]["counts"].values()) == 0 and r["summary"]["top"] == []
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "CYP2A6、GSTM1、GSTT1、UGT2B17 的整基因缺失（见“用药”一节）" in cnv["text"].split("是例外")[0].split("。")[-1]
    assert not any("四个基因" in s["text"] for s in r["next_steps"])


def test_a_gene_deletion_is_never_worded_as_a_disease_and_its_numbers_carry_a_source(con):
    _screened(con)
    _table(con, "gene_copies", [copies(g, 0) for g in ALL_FOUR])
    by_gene = {i["facts"]["gene"]: i for i in build_report(con, S)["gene_copies"]["items"]}
    for gene in ("UGT2B17", "GSTM1", "GSTT1"):
        assert "这不是疾病" in by_gene[gene]["what"]
    assert all("不产生" in i["what"] for i in by_gene.values())  # zero copies: no enzyme
    ugt = by_gene["UGT2B17"]
    assert "belzutifan" in ugt["what"] and "2.5 倍" in ugt["what"] and "告诉医生" in ugt["todo"]
    gstm1 = by_gene["GSTM1"]["what"]
    assert "PMID 16112301" in gstm1 and "不能用来预测个人" in gstm1 and "1.5 到 1.9 倍" in gstm1
    assert by_gene["GSTT1"]["todo"] is None and "不是随机抽样" in by_gene["GSTT1"]["what"]
    assert any("CYP2A7" in c for c in by_gene["CYP2A6"]["caveats"])  # depth cannot tell a hybrid from the deletion


def test_one_copy_is_less_enzyme_not_none_and_two_copies_do_not_cover_small_variants(con):
    _screened(con)
    _table(con, "gene_copies", [copies("CYP2A6", 2), copies("UGT2B17", 1), copies("GSTM1", 1), copies("GSTT1", 1)])
    by_gene = {i["facts"]["gene"]: i for i in build_report(con, S)["gene_copies"]["items"]}
    for gene in ("UGT2B17", "GSTM1", "GSTT1"):
        assert "不是没有" in by_gene[gene]["what"]
    assert "小变异" in by_gene["CYP2A6"]["what"] and by_gene["CYP2A6"]["caveats"] == []
    assert "不在其中" in by_gene["UGT2B17"]["what"]  # the label's poor metabolizer is two deleted copies only


def test_a_gene_copy_no_call_is_unknown_and_never_two_copies(con):
    _screened(con)
    _table(con, "gene_copies", [copies("GSTT1", None, status="no_call", reasons=["segments_do_not_fit_a_whole_number_of_copies"]),
                                copies("GSTM1", 3, status="low_confidence",
                                       reasons=["more_than_two_copies_without_truth_in_the_validation"]),
                                copies("CYP2A6", 1, status="low_confidence", reasons=["segments_disagree"])])  # fmt: skip
    r = build_report(con, S)
    by_gene = {i["facts"]["gene"]: i for i in r["gene_copies"]["items"]}
    gstt1 = by_gene["GSTT1"]
    assert gstt1["state"] == "unknown" and gstt1["confidence"] == "unknown"
    assert "只能算不知道" in gstt1["what"] and "拼不成一个整数" in gstt1["what"]
    assert by_gene["GSTM1"]["confidence"] == "hint" and "可能多于两份" in by_gene["GSTM1"]["title"]
    assert by_gene["CYP2A6"]["confidence"] == "hint"
    assert any("把握不足" in c and "不一致" in c for c in by_gene["CYP2A6"]["caveats"])
    assert sum(r["summary"]["counts"].values()) == 0  # still outside the counts


def test_gene_copies_never_run_are_a_blind_spot_and_a_next_step_not_a_negative(con):
    _screened(con)
    r = build_report(con, S)
    assert r["gene_copies"] == {"status": "not_run"}
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "CYP2A6、GSTM1、GSTT1、UGT2B17 的整基因缺失" in cnv["text"].split("。")[0]  # among what cannot be seen
    assert any("CYP2A6 等四个基因的整基因缺失" in s["text"] for s in r["next_steps"])
    # every gene a no_call: the table exists, but nothing was settled, so the blind spot stays
    _table(con, "gene_copies", [copies(g, None, status="no_call") for g in ALL_FOUR])
    cnv = next(b for b in build_report(con, S)["blind_spots"] if "拷贝数" in b["title"])
    assert "CYP2A6、GSTM1、GSTT1、UGT2B17 的整基因缺失" in cnv["text"].split("。")[0]


def test_gene_copy_reasons_and_genes_in_the_report_match_the_module():
    """A reason the module can give must have plain wording, and every gene and count a text."""
    import inspect
    import re

    from genomemo import report
    from genomemo.reads import genedel as module

    source = inspect.getsource(module)
    for needle, _ in report.GENE_COPIES_DOUBT:
        assert f'"{needle}"' in source, needle
    given = set(re.findall(r'(?:reasons|stop)\.append\("([a-z_0-9]+)"', source))
    given |= set(re.findall(r'"([a-z_0-9]+)" if len\(fitted\) > 1 else "([a-z_0-9]+)"', source)[0])
    assert given <= {k for k, _ in report.GENE_COPIES_DOUBT}, given - {k for k, _ in report.GENE_COPIES_DOUBT}
    genes = {locus.gene for locus in module.LOCI}
    assert genes == set(report.GENE_COPIES_ORDER) == set(report.GENE_COPIES_ROLE) == set(report.GENE_COPIES_COMPARED)
    assert {(g, n) for g in genes for n in (0, 1, 2)} == set(report.GENE_COPIES_TEXT)


def test_gba1_reasons_in_the_report_match_the_module():
    """The report words the module's reasons by a fragment of their text: a reworded reason must not go silent."""
    import inspect

    from genomemo import report
    from genomemo.reads import gba1 as module

    source = inspect.getsource(module)
    for needle, _ in (*report.GBA1_NO_CALL, *report.GBA1_DOUBT):
        assert needle in source, needle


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


@pytest.mark.parametrize(("guard", "words"), [
    ("haploinsufficient", "只剩一份正常拷贝就可能不够"),
    ("dominant_lof_records", "让基因失去功能的变异"),
    ("dominant_other_records", "不让基因失去功能的那一类"),
])
def test_a_recessive_record_that_is_not_read_as_carrier_status_only_says_why(con, guard, words):
    """The screen sets a "carrier only" reading aside where one copy may not be harmless (`findings.moi_guard`): the
    item says so in place of the general sentence about the gene's records."""
    open_ = {"tier": "look", "pattern": "dominant_or_recessive", "moi": "AD,AR", "moi_source": "gene"}
    _table(con, "findings", [finding(**open_, gene="GUARDED", moi_guard=guard),
                             finding(**open_, gene="PLAIN", pos=200, moi_guard=None)])
    items = {i["title"].split(" ")[0]: i for i in build_report(con, S)["health"]["items"]}
    item = items["GUARDED"]
    assert "只是[[carrier|携带者]]" in item["what"]  # the reading stays open, as for every such gene
    assert any("只写了隐性遗传的病" in c and words in c and "没有把它读成“只是携带者”" in c for c in item["caveats"])
    assert not any("按基因的全部记录判断" in c for c in item["caveats"])
    # without the guard: the general sentence
    assert any("按基因的全部记录判断" in c for c in items["PLAIN"]["caveats"])


PANEL = {"moi_source": "expert_panel", "panel": "Synthetic VCEP", "panel_disease": "synthetic deafness"}


def test_a_mode_an_expert_panel_states_is_said_where_the_item_says_what_it_means(con):
    """`findings.moi_source` expert_panel: one sentence names the panel and the disease (quoted in English) and,
    where the gene has diseases of other modes, says that this is why the item reads as it does."""
    _table(con, "gene_moi", [{"gene": "TWO", "moi_set": ["AD", "AR"]}, {"gene": "ONE", "moi_set": ["AR"]}])
    _table(con, "findings", [finding(**PANEL, gene="TWO", moi="AR"), finding(**PANEL, gene="ONE", pos=200, moi="AR"),
                             finding(gene="PLAIN", pos=300, panel=None, panel_disease=None),
                             finding(**PANEL, gene="DOM", pos=400, moi="AD", tier="act", pattern="dominant")])
    for lang in ("zh", "en"):
        with i18n.use_lang(lang):
            r = build_report(con, S)
            items = {i["facts"]["gene"]: i for i in r["carrier"]["items"] + r["health"]["items"]}
            two, one, plain, dom = items["TWO"], items["ONE"], items["PLAIN"], items["DOM"]
            if lang == "zh":
                assert two["what"].endswith("这个基因还有按其他方式遗传的病（显性遗传），但 ClinGen 的专家组（Synthetic VCEP）是针对 "
                                            "synthetic deafness 评定这个变异的，这种病是[[recessive|隐性遗传]]的，所以一份只按"
                                            "[[carrier|携带者]]状态来读。")
                assert one["what"].endswith("ClinGen 的专家组（Synthetic VCEP）是针对 synthetic deafness 评定这个变异的，"
                                            "这种病是[[recessive|隐性遗传]]的。")
                assert "这种病是[[dominant|显性遗传]]的。" in dom["what"]
            else:
                assert two["what"].endswith("This gene also has diseases inherited in other ways (dominant), but "
                                            "ClinGen's expert panel (Synthetic VCEP) classified this variant for synthetic "
                                            "deafness, which is inherited [[recessive|recessively]], so one copy is read as "
                                            "[[carrier|carrier]] status.")
                assert one["what"].endswith("ClinGen's expert panel (Synthetic VCEP) classified this variant for "
                                            "synthetic deafness, which is inherited [[recessive|recessively]].")
                assert "which is inherited [[dominant|dominantly]]." in dom["what"]
            assert "ClinGen" not in plain["what"] and "专家组" not in plain["what"]
            # the statement changes no confidence: the same as an item whose mode came from the record
            assert two["confidence"] == plain["confidence"]
    # the screen's sentence about the gene's records stays for items whose mode was not stated
    assert not any("按基因的全部记录判断" in c for c in items["TWO"]["caveats"])


def test_a_panel_stated_recessive_reading_the_gene_s_score_set_aside_names_both(con):
    open_ = {"tier": "look", "pattern": "dominant_or_recessive", "moi": "AD,AR", "moi_source": "gene",
             "moi_guard": "haploinsufficient", "panel": "Synthetic VCEP", "panel_disease": "synthetic disease"}
    _table(con, "findings", [finding(**open_, gene="GUARDED")])
    for lang, words in (("zh", ("ClinGen 的专家组（Synthetic VCEP）是针对 synthetic disease 评定这个变异的", "只剩一份正常拷贝",
                                "没有把它读成“只是携带者”")),
                        ("en", ("ClinGen's expert panel (Synthetic VCEP) classified this variant for synthetic disease",
                                "one working copy of this gene can be too little", "not read here as carrier status only"))):
        with i18n.use_lang(lang):
            item = build_report(con, S)["health"]["items"][0]
            assert any(all(w in c for w in words) for c in item["caveats"]), item["caveats"]
            assert not any("只写了隐性遗传的病" in c or "names a recessive disease only" in c for c in item["caveats"])
            assert "Synthetic VCEP" not in item["what"]  # the reading is the gene's: no sentence that reads it as recessive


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
    assert leads["rest"].startswith("此外还有 1 条同类线索，") and "1 条只是隐性遗传病" in leads["rest"]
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


def test_a_finding_that_leaves_the_protein_unchanged_says_what_the_splice_prediction_shows(con):
    """A synonymous or intronic pathogenic record: the item says that its consequence does not show why it is
    pathogenic, what the local splice prediction shows, and that this is a prediction; the level stays."""
    dom = {"moi": "AD", "stars": 2, "tier": "act", "pattern": "dominant"}
    _table(con, "findings", [
        finding(**dom, gene="SA", pos=300, splice_score=0.73, splice_change="donor_loss",
                reasons=["x", "protein unchanged, splice prediction 0.73 (donor_loss)"]),
        finding(**dom, gene="SB", pos=400, splice_score=0.03, splice_change="acceptor_gain",
                reasons=["x", "protein unchanged, no predicted splice effect (0.03)"]),
        finding(**dom, gene="SC", pos=500, splice_score=None, splice_change=None,
                reasons=["x", "protein unchanged, no splice prediction"]),
        finding(**dom, gene="SD", pos=600, splice_score=0.55, splice_change="donor_gain", reasons=["x"])])
    _sources(con, [f"findings_{S}"])
    items = {i["facts"]["gene"]: i for i in build_report(con, S)["health"]["items"]}
    hit, low, none, other = (items[g]["what"] for g in ("SA", "SB", "SC", "SD"))
    for text in (hit, low, none):
        assert "本身不改变蛋白质的氨基酸" in text and "提交者依据什么做出判定，这份数据里没有" in text
    assert "可能削弱原有的剪接位点" in hit and "打分 0.73" in hit and "一种可能的解释" in hit and "只是预测" in hit
    assert "没有显示它影响剪接" in low and "打分 0.03" in low and "分数低不等于剪接正常" in low
    assert "没有对它做" in none and "打分" not in none
    assert "氨基酸" not in other and "剪接" not in other          # a row with a score but nothing to explain
    assert {items[g]["tier"] for g in ("SA", "SB", "SC", "SD")} == {"act"}
    assert len({items[g]["confidence"] for g in ("SA", "SB", "SC", "SD")}) == 1


def test_an_x_linked_finding_is_not_worded_as_dominant(con):
    """One copy in a woman: the item leaves open whether she is affected, and says what it means for children. A
    man's only copy and a variant on every copy fit the conditions for the disease. None says "dominant"."""
    xl = {"chrom": "chrX", "moi": "XL", "stars": 2, "tier": "act"}
    _table(con, "findings", [finding(**xl, pattern="x_linked_het", gene="XA", pos=300),
                             finding(**xl, pattern="hemizygous", zygosity="hemi", gene="XB", pos=400),
                             finding(**xl, pattern="x_linked_hom", zygosity="hom", gene="XC", pos=500),
                             finding(**{**xl, "stars": 1, "tier": "look"}, pattern="x_linked_het", gene="XD", pos=600,
                                     reasons=["population frequency 0.002 is high for a fully penetrant X-linked condition"])])
    _sources(con, [f"findings_{S}"])
    items = {i["facts"]["gene"]: i for i in build_report(con, S)["health"]["items"]}
    assert set(items) == {"XA", "XB", "XC", "XD"}
    for i in items.values():
        assert "显性" not in i["title"] + i["what"] and "X 连锁" in i["what"]
    het = items["XA"]
    assert het["title"] == "XA 基因（X 染色体）：两份拷贝中的一份带有致病变异"
    assert "因病而异" in het["what"] and "携带者" in het["what"] and "同样会发病" in het["what"]
    assert "1/2 的可能" in het["what"] and "儿子没有第二份可以替补" in het["what"]
    assert "符合发病条件" not in het["what"]
    assert items["XB"]["title"] == "XB 基因（X 染色体）：唯一的一份拷贝带有致病变异"
    assert "符合发病条件" in items["XB"]["what"] and "不等于一定已经患病" in items["XB"]["what"]
    assert items["XC"]["title"] == "XC 基因（X 染色体）：每一份拷贝都带有致病变异"
    assert "符合发病条件" in items["XC"]["what"]
    weak = items["XD"]["what"]
    assert "目前的证据还不足以下结论" in weak and "只来自一个提交者" in weak and "X 连锁遗传病来说偏高" in weak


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
    assert "轻型致病变异清单" not in item["what"]


def test_a_lead_whose_second_hit_is_a_listed_mild_allele_says_that_this_is_not_the_typical_genotype(con):
    _table(con, "candidates", [cand(pattern="two_hits_phase_unknown", moi="AR",
                                    reasons=["second_hit_is_clinvar_plp", "second_hit_is_mild_allele"])])  # fmt: skip
    _sources(con, [f"candidates_{S}"])
    (item,) = build_report(con, S)["leads"]["items"]
    assert "轻型致病变异清单" in item["what"] and "通常也不是典型的发病基因型" in item["what"]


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


# --- maternal and paternal lines (table `haplogroups`) -----------------------------------------------


def lineage(**over) -> dict:
    base = {"sample": S, "line": "maternal", "status": "called", "reasons": ["x"], "haplogroup": "R1", "marker_form": "",
            "clade": "R", "path": ["N", "R", "R1"], "depth": 3, "subclades_below": 2, "deeper_branch": "", "notes": ["x"],
            "input": "vcf", "tool": "Haplogrep 3", "tool_version": "9.9", "tree": "Test tree 1"}  # fmt: skip
    return {**base, **over}


def paternal(**over) -> dict:
    return lineage(**{"line": "paternal", "haplogroup": "K-X3", "marker_form": "K-X3", "clade": "K", "input": "reads",
                      "tool": "Yleaf", "tree": "Test Y tree 2", **over})  # fmt: skip


def _lineages(con, rows: list[dict]) -> dict:
    _table(con, "haplogroups", [{**r, "reasons": r["reasons"] or ["x"]} for r in rows])
    return build_report(con, S)["ancestry"]["lineages"]


def test_lineages_never_run_read_not_run(con):
    part = build_report(con, S)["ancestry"]["lineages"]
    assert part["status"] == "not_run" and "ancestry haplogroups S1" in part["command"]
    assert "lines" not in part and "没有结果" in part["text"]


def test_called_lineages_are_one_line_of_ancestors_each_and_never_counted(con):
    _screened(con)
    before = build_report(con, S)["summary"]
    part = _lineages(con, [lineage(), paternal()])
    mt, y = part["lines"]
    assert (mt["id"], mt["state"], mt["confidence"], mt["haplogroup"]) == ("maternal", "called", "fairly", "R1")
    assert (y["id"], y["state"], y["confidence"], y["haplogroup"]) == ("paternal", "called", "fairly", "K-X3")
    assert "母亲的母亲的母亲" in mt["text"] and "父亲的父亲的父亲" in y["text"]
    for line in (mt, y):
        assert "成千上万位祖先里的一条线" in line["text"] and "hint" not in line and line["why"] == []
    assert "不是地点" in part["limits"] and "没有经过实验室方法验证" in part["limits"]
    assert mt["facts"]["tool"] == "Haplogrep 3 9.9" and y["facts"]["input"] == "原始测序读段"
    after = build_report(con, S)["summary"]
    assert after["counts"] == before["counts"] and after["top"] == before["top"]  # ancestry is not a health item


def test_a_deeper_branch_is_a_hint_beside_the_call_never_the_call(con):
    part = _lineages(con, [lineage(deeper_branch="R1a"), paternal(deeper_branch="K-X9", input="vcf")])
    mt, y = part["lines"]
    assert mt["haplogroup"] == "R1" and "R1a" in mt["hint"] and "R1a" not in mt["text"]
    assert y["haplogroup"] == "K-X3" and "K-X9" in y["hint"] and "不足两个" in y["hint"]
    assert mt["confidence"] == y["confidence"] == "fairly"
    assert "看不出来" in y["note"] and "note" not in mt  # a VCF hides a two-man mixture


def test_a_low_confidence_lineage_is_a_hint_with_its_reason_in_plain_words(con):
    part = _lineages(con, [
        lineage(status="low_confidence", reasons=["R2 on another branch fits almost as well (quality 0.98 against 0.99)"]),
        paternal(status="low_confidence", reasons=["200 of 100,000 covered marker positions (0.20%) show two bases, more than 0.12%: possibly DNA of two men"]),
    ])  # fmt: skip
    mt, y = part["lines"]
    assert mt["confidence"] == y["confidence"] == "hint" and mt["state"] == "low_confidence"
    assert "分不清是哪一支" in mt["text"] and "只能当作线索" in mt["text"]
    assert "两位男性的 DNA" in y["text"]


@pytest.mark.parametrize(("row", "state", "confidence", "says"), [
    (lineage(status="no_data", haplogroup="", reasons=["the data has no mitochondrial DNA"]), "unknown", "unknown", "无法判断"),
    (lineage(status="no_call", haplogroup="", reasons=["the best haplogroup (R9) fits poorly: quality 0.5, below 0.70"]),
     "unknown", "unknown", "无法判断"),
    (paternal(status="sex_unknown", haplogroup="", marker_form=""), "unknown", "unknown", "无法判断"),
    (paternal(status="not_applicable", haplogroup="", marker_form=""), "not_applicable", None, "没有 Y 染色体"),
    (paternal(status="not_run", haplogroup="", marker_form="", reasons=["Yleaf is not installed"]), "not_run", None, "没有运行"),
])  # fmt: skip
def test_a_lineage_without_a_haplogroup_is_never_a_result(con, row, state, confidence, says):
    (line,) = _lineages(con, [row])["lines"]
    assert (line["state"], line["confidence"], line["haplogroup"]) == (state, confidence, None)
    assert says in line["text"] and "属于" not in line["text"]


def test_lineage_wording_names_no_place_and_its_terms_are_in_the_glossary(con):
    _lineages(con, [lineage(deeper_branch="R1a"), paternal(status="low_confidence", reasons=["x"])])
    r = build_report(con, S)
    text = json.dumps(r["ancestry"]["lineages"], ensure_ascii=False)
    assert not re.search(r"省|籍贯在|来自.{0,6}(地区|一带)|起源于", text)  # a haplogroup is a lineage, not a place
    assert not re.search(r"\d+(\.\d+)?%", text)  # and no frequency is quoted
    used = {m.group(1) for m in TERM_RE.finditer(text)}
    assert "haplogroup" in used and used <= set(glossary()) and "haplogroup" in r["terms"]


def test_every_reason_the_haplogroup_module_writes_has_plain_wording():
    """The plain wording is matched on fragments of the module's English reasons: a fragment that no longer
    occurs there would silently fall back to the generic sentence."""
    import inspect

    from genomemo.ancestry import haplogroups
    from genomemo.report import LINEAGE_REASONS

    source = " ".join(inspect.getsource(haplogroups).split())
    source = re.sub(r'"\s+f?"', "", source)  # join adjacent string literals
    for needle, zh in LINEAGE_REASONS:
        assert needle in source, needle
        assert zh and not zh.endswith("。")


# --------------------------------------------------------------------------- mitochondrial DNA


def mito_row(**over) -> dict:
    base = {"sample": S, "status": "ok", "reasons": ["x"], "input": "reads", "n_calls": 30, "n_homoplasmic": 28,
            "n_heteroplasmy": 0, "n_uncertain": 0, "n_likely_artefact": 1, "n_low_level": 5, "mixture_suspected": False,
            "mt_rnr1_status": "called", "mt_rnr1_allele": "Reference"}  # fmt: skip
    return {**base, **over}


def mito_variant(**over) -> dict:
    base = {"sample": S, "pos": 3243, "ref": "A", "alt": "G", "kinds": ["disease", "heteroplasmy"], "share": 0.37,
            "state": "heteroplasmic", "status": "heteroplasmy", "flags": ["x"], "read_checked": True, "gene": "MT-TL1",
            "rsid": "rs1", "sig": "P", "stars": 3, "conditions": "MELAS syndrome|not provided", "tier": "act",
            "reasons": ["x"], "mt_rnr1_allele": None}  # fmt: skip
    return {**base, **over}


def _mito(con, row: dict, variants: list[dict] | None = None) -> dict:
    _table(con, "mito", [row])
    if variants:
        _table(con, "mito_variants", variants)
    return build_report(con, S)


def test_mitochondria_never_analysed_are_a_blind_spot_never_a_clear_result(con):
    _screened(con)
    r = build_report(con, S)
    assert "checks" not in r["health"]
    spot = next(b for b in r["blind_spots"] if "mito" in b["title"])
    assert "还没有分析" in spot["title"] and "genomemo mito run S1" in spot["text"] and "不是“没有发现”" in spot["text"]


def test_no_mitochondrial_disease_variant_is_listed_as_checked_and_never_counted(con):
    _screened(con)
    before = build_report(con, S)["summary"]["counts"]
    r = _mito(con, mito_row())
    (check,) = r["health"]["checks"]
    assert (check["id"], check["state"], check["confidence"]) == ("mito:check", "clear", "fairly")
    assert "10%" in check["what"] and "MT-RNR1 见“用药”一节" in check["what"]
    assert "细胞系" in check["sure"] and "大片段缺失" in check["sure"]  # what the check rests on, what it cannot see
    assert "血液里查不到，不等于其他组织里没有" in check["todo"]
    assert r["health"]["items"] == [] and r["summary"]["counts"] == before
    spot = next(b for b in r["blind_spots"] if "mito" in b["title"])
    assert "不到 10%" in spot["text"] and "已经分析过" in spot["text"]


def test_a_variant_in_part_of_the_copies_is_an_item_that_neither_confirms_nor_excludes(con):
    _screened(con)
    r = _mito(con, mito_row(n_heteroplasmy=1), [mito_variant()])
    (item,) = r["health"]["items"]
    assert item["kind"] == "mito_finding" and item["tier"] == "act" and item["id"] == "mito:m.3243A>G"
    assert item["confidence"] == "fairly"  # a share from short reads, read-checked: never solid
    assert "约 37%" in item["title"] and "既不能确诊，也不能排除" in item["what"] and "MELAS syndrome" in item["what"]
    assert "临床实验室" in item["todo"] and "母系亲属" in item["todo"]
    text = item["title"] + item["what"] + item["sure"]
    for wrong in ("一份", "两份", "杂合", "纯合", "显性", "隐性遗传", "[[carrier"):
        assert wrong not in text  # a share of reads is never worded as one or two copies
    assert item["id"] in r["summary"]["top"] and r["summary"]["counts"]["fairly"] == 1
    assert "checks" not in r["health"]  # the variant is the entry; no "nothing found" beside it
    vcf_only = _mito(duckdb_con(), mito_row(input="vcf"), [mito_variant(read_checked=False)])["health"]["items"][0]
    assert vcf_only["confidence"] == "hint" and "没有原始读段可以复查" in vcf_only["sure"]


def duckdb_con():
    c = duckdb.connect()
    _base(c)
    _screened(c)
    return c


def test_a_variant_in_nearly_every_copy_is_solid_and_names_the_maternal_relatives(con):
    _screened(con)
    v = mito_variant(pos=11778, ref="G", alt="A", gene="MT-ND4", kinds=["disease"], share=0.999, state="homoplasmic",
                     status=None, conditions="Leber optic atrophy")
    (item,) = _mito(con, mito_row(), [v])["health"]["items"]
    assert item["confidence"] == "solid" and "几乎所有拷贝都带有" in item["title"]
    assert "不等于一定发病" in item["what"] and "母系亲属" in item["what"]
    one_star = _mito(duckdb_con(), mito_row(), [{**v, "stars": 1, "tier": "look"}])["health"]["items"][0]
    assert one_star["confidence"] == "fairly" and one_star["tier"] == "look"  # look is capped


@pytest.mark.parametrize(("status", "words"), [("no_data", "没有"), ("no_callable", "可评估区域"), ("no_chrm_calls", "跳过")])
def test_mitochondria_that_cannot_be_read_are_unknown_and_counted(con, status, words):
    _screened(con)
    r = _mito(con, mito_row(status=status, mt_rnr1_status="no_data"))
    (check,) = r["health"]["checks"]
    assert (check["state"], check["confidence"]) == ("unknown", "unknown") and "无法判断" in check["title"]
    assert words in check["what"] and "这不代表没有" in check["what"]
    assert r["summary"]["counts"]["unknown"] == 1
    assert "读不出来" in next(b for b in r["blind_spots"] if "mito" in b["title"])["title"]


def test_mixed_positions_without_a_disease_record_are_information_never_a_finding(con):
    _screened(con)
    before = build_report(con, S)["summary"]
    mixed = [mito_variant(pos=p, kinds=["heteroplasmy"], share=sh, gene=None, sig=None, stars=None, tier=None, conditions=None)
             for p, sh in ((4386, 0.32), (150, 0.6), (9000, 0.12), (16093, 0.2))]  # fmt: skip
    artefact = mito_variant(pos=310, kinds=["heteroplasmy"], status="likely_artefact", share=0.4, gene=None, sig=None,
                            stars=None, tier=None, conditions=None)  # fmt: skip
    r = _mito(con, mito_row(n_heteroplasmy=4), [*mixed, artefact])
    clear, info = r["health"]["checks"]
    assert clear["state"] == "clear" and (info["id"], info["state"]) == ("mito:heteroplasmy", "info")
    assert "4 个位置" in info["title"] and "m.150A>G（约 60%）" in info["what"] and "等 4 个位置" in info["what"]
    assert "m.310" not in info["what"]  # an artefact is not listed as a mixed position
    assert "不是健康发现" in info["what"] and "不需要做什么" in info["todo"]
    assert r["summary"]["counts"] == before["counts"] and r["summary"]["top"] == before["top"]


def test_a_suspected_mixture_turns_every_mitochondrial_entry_into_a_hint(con):
    _screened(con)
    r = _mito(con, mito_row(mixture_suspected=True), [mito_variant(pos=11778, ref="G", alt="A", kinds=["disease"],
                                                                   share=0.999, state="homoplasmic", status=None)])  # fmt: skip
    (item,) = r["health"]["items"]
    assert item["confidence"] == "hint" and any("混有两个人" in c for c in item["caveats"])


def test_low_share_and_disputed_disease_records_are_counted_never_listed(con):
    _screened(con)
    rows = [mito_variant(pos=3243, share=0.04, state="low_level", status=None, tier="check"),
            mito_variant(pos=3395, share=1.0, state="homoplasmic", status=None, tier="review", stars=1)]
    r = _mito(con, mito_row(), rows)
    (check,) = r["health"]["checks"]
    assert check["state"] == "clear" and r["health"]["items"] == []
    assert "另有 1 条有致病记录的检出占比很低或像是测序假象" in check["what"] and "分不清它们的真假" in check["what"]
    assert "还有 1 条证据不足、有争议或在人群里常见的记录" in check["what"]


def test_mitochondrial_entries_show_when_the_screen_has_not_run(con):
    r = _mito(con, mito_row(n_heteroplasmy=1), [mito_variant()])
    assert r["health"]["status"] == "not_run"
    (item,) = r["health"]["checks"]
    assert item["kind"] == "mito_finding" and r["summary"]["counts"]["fairly"] == 1


def test_mitochondrial_wording_uses_the_glossary_and_states_it_is_not_a_clinical_test(con):
    _screened(con)
    r = _mito(con, mito_row(n_heteroplasmy=1), [mito_variant()])
    terms = set(glossary())
    for entry in [*r["health"]["items"], *r["blind_spots"]]:
        for key in TERM_RE.findall(json.dumps(entry, ensure_ascii=False)):
            assert (key[0] if isinstance(key, tuple) else key) in terms
    assert "heteroplasmy" in r["terms"] and "临床检测" in r["notice"]


def _mt_rnr1(phenotype: str, **over) -> dict:
    base = {"gene": "MT-RNR1", "chrom": "chrM", "phenotype": phenotype, "diplotype": "m.1555A>G", "diplotypes": ["m.1555A>G"],
                "haplotype1": None, "haplotype2": None, "n_positions": 0, "effectively_phased": False, "related_drugs": ["gentamicin"],
                "call_from": "mito", "call_tool": "genomemo mito (chrM calls, read-checked; PharmCAT 3.4.0 MT-RNR1 alleles)",
                "call_doubt": False, "call_note": None}  # fmt: skip
    return gene(**{**base, **over})


def _aminoglycoside_rows(actionable: bool = True) -> list[dict]:
    return [drug(drug="gentamicin", genes=["MT-RNR1"], recommendation="Avoid aminoglycoside antibiotics unless ...",
                 actionable=actionable),
            drug(drug="gentamicin", genes=["MT-RNR1"], source="FDA", source_type="label", classification=None,
                 actionable=actionable)]  # fmt: skip


def test_mt_rnr1_read_from_the_mitochondrial_calls_says_so_and_is_never_plain_fact(con):
    _table(con, "pgx_genes", [_mt_rnr1("increased risk of aminoglycoside-induced hearing loss")])
    _table(con, "pgx_drugs", _aminoglycoside_rows())
    r = build_report(con, S)
    (item,) = r["drugs"]["items"]
    assert item["id"] == "pgx:MT-RNR1" and item["confidence"] == "fairly" and item["impact"] == "high"
    (block,) = item["genes"]
    assert block["call_from"] == "mito" and "避免氨基糖苷类抗生素" in block["phenotype_text"]
    assert any("读段占多少比例" in c and "不是临床检测" in c and "没有被实际检验过" in c for c in block["caveats"])
    assert not any("相位" in c or "原始测序读段推断" in c for c in block["caveats"])
    assert r["drugs"]["from_reads"] == [] and r["drugs"]["uncalled"] == []


def test_mt_rnr1_in_part_of_the_copies_and_with_a_doubt(con):
    note = "heteroplasmic: 31% of the reads carry m.1555A>G; CPIC follows a detected variant as if all copies carried it"
    _table(con, "pgx_genes", [_mt_rnr1("increased risk of aminoglycoside-induced hearing loss", call_note=note,
                                       call_doubt=True)])  # fmt: skip
    _table(con, "pgx_drugs", _aminoglycoside_rows())
    (item,) = build_report(con, S)["drugs"]["items"]
    assert item["confidence"] == "hint"  # a doubt is still open
    caveats = " ".join(item["genes"][0]["caveats"])
    assert "约 31%" in caveats and "异质性" in caveats and "内耳" in caveats and "只能当作线索" in caveats


def test_mt_rnr1_normal_and_uncertain_risk_are_not_findings(con):
    note = "none of CPIC's increased-risk variants found; CPIC: the absence of a variant does not mean no risk"
    for phenotype in ("normal risk of aminoglycoside-induced hearing loss",
                      "uncertain risk of aminoglycoside-induced hearing loss"):
        c = duckdb.connect()
        _base(c)
        _table(c, "pgx_genes", [_mt_rnr1(phenotype, diplotype="Reference", diplotypes=["Reference"], call_note=note)])
        _table(c, "pgx_drugs", _aminoglycoside_rows(actionable=False))
        r = build_report(c, S)
        assert r["drugs"]["items"] == [] and r["drugs"]["typical"]["genes"] == ["MT-RNR1"], phenotype
        text = r["drugs"]["typical"]["text"]
        assert "从[[mito|线粒体 DNA]] 的检出读出来的" in text and "不代表没有耳聋风险" in text and "不是临床检测" in text
        assert "默认结果" not in text  # our own call, not PharmCAT's default


@pytest.mark.parametrize(("why", "words"), [
    ("the data has no mitochondrial DNA (no chrM calls, no callable chrM)", "没有[[mito|线粒体 DNA]]"),
    ("m.1555A>G is seen in 6% of reads, below the 10% at which this module can tell ...", "约 6% 的读段里看到了会增加耳聋风险的 m.1555A>G"),
    ("m.1494C>T is seen (40% of reads) but the call looks like an artefact (strand_bias)", "更像测序假象"),
    ("the position of m.1555A>G could not be read (not callable), so ...", "读不到"),
    ("there are chrM calls but no callable region on chrM, so ...", "可评估区域"),
    ("chrM is callable but the VCF has no chrM call at all: ...", "跳过"),
    ("something new", "没能给出 MT-RNR1 的结果"),
])  # fmt: skip
def test_mt_rnr1_without_a_call_says_why_and_never_no_risk(con, why, words):
    from genomemo import mito

    _table(con, "pgx_genes", [gene(gene="MT-RNR1", chrom="chrM", status="not_called", phenotype=None, diplotype=None,
                                   haplotype1=None, haplotype2=None, call_from=None, call_tool=None, call_doubt=None,
                                   not_called_reason=mito.REASON_PREFIX + why)])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="gentamicin", genes=["MT-RNR1"], uncalled_genes=["MT-RNR1"], matched=False,
                                   actionable=False)])  # fmt: skip
    (u,) = build_report(con, S)["drugs"]["uncalled"]
    assert u["confidence"] == "unknown" and words in u["reason"]
    assert "这不代表没有风险" in u["reason"] and "临床实验室检测 MT-RNR1" in u["reason"]


def test_every_mt_rnr1_reason_the_report_translates_still_occurs_in_the_module():
    from genomemo import mito, report

    source = (report.PANEL_PATH.parents[1] / "src" / "genomemo" / "mito.py").read_text()
    assert report.MITO_REASON_PREFIX == mito.REASON_PREFIX
    for fragment, _ in report.MT_RNR1_REASONS:
        assert fragment in source, fragment
    assert "is seen in" in source and "of reads, below" in source  # the low-share sentence the report parses
    assert set(report.MITO_UNKNOWN) == set(mito.STATUSES) - {"ok"}


# ---- repeat expansions from the reads ------------------------------------------------------------------------

REPEAT_RANGES = "normal <=34 (normal); intermediate 35-49 (mutable normal (premutation)); full >=50 (full penetrance)"


def repeat_row(locus="DMPK", **kw):
    """A made-up `repeats` row: two alleles read across, both normal, unless told otherwise."""
    row = {
        "locus": locus, "gene": locus, "disease": "a disease", "inheritance": "AD", "copies": 2, "status": "called",
        "reasons": [], "flags": [], "sizing": ["exact", "exact"], "repeats": [12, 13], "repeat_min": [12, 13],
        "repeat_max": [12, 13], "allele_class": ["normal", "normal"], "possible_classes": [["normal"], ["normal"]],
        "class_terms": ["normal", "normal"], "finding": "none", "expanded_alleles": 0, "ranges": REPEAT_RANGES,
        "sensitive": False, "evidence": "strong", "tool": "ExpansionHunter", "tool_version": "5.0.0",
    }  # fmt: skip
    return {**row, **kw}


def expanded(locus="DMPK", **kw):
    row = {"status": "low_confidence", "reasons": ["allele_longer_than_reads", "expansion_not_validated"],
           "sizing": ["exact", "at_least"], "repeats": [12, None], "repeat_min": [12, 60], "repeat_max": [12, 90],
           "allele_class": ["normal", "full"], "possible_classes": [["normal"], ["full"]], "finding": "full",
           "expanded_alleles": 1}  # fmt: skip
    return repeat_row(locus, **{**row, **kw})


def test_a_locus_read_as_normal_is_listed_not_carded():
    assert report._repeat_item(repeat_row()) is None


def test_an_expansion_is_a_lead_that_names_the_lab_and_never_a_number_it_did_not_read():
    item = report._repeat_item(expanded())
    assert item["state"] == "finding" and item["confidence"] == "hint" and item["kind"] == "repeat"
    assert "至少 60 次" in item["what"] and "90" not in item["what"]  # the upper end of the interval is no bound
    assert "PCR" in item["todo"] and "心电图" in item["todo"]
    assert "没有任何一例经实验室确认的扩增" in item["sure"]
    assert any("并不少见" in c for c in item["caveats"])
    assert report._rank(item)[0] == 6


def test_an_allele_that_could_not_be_sized_is_unclear_and_lists_only_its_own_possible_classes():
    item = report._repeat_item(repeat_row(
        status="low_confidence", reasons=["allele_not_spanned", "expansion_not_validated"], sizing=["exact", "at_least"],
        repeats=[12, None], repeat_min=[12, 40], repeat_max=[12, 55], allele_class=["normal", "uncertain_size"],
        possible_classes=[["normal"], ["intermediate", "full"]], finding="uncertain_size", expanded_alleles=1))  # fmt: skip
    assert item["state"] == "unclear" and item["confidence"] == "hint"
    assert "可能属于：中间范围、致病范围。" in item["what"]
    assert "没有读段完整跨过" in item["caveats"][0]
    assert report._rank(item)[0] == 9 and item["todo"]


def test_an_intermediate_allele_is_information_with_no_action():
    item = report._repeat_item(repeat_row(
        status="low_confidence", reasons=["expansion_not_validated"], repeats=[12, 37], repeat_min=[12, 37],
        repeat_max=[12, 37], allele_class=["normal", "intermediate"], possible_classes=[["normal"], ["intermediate"]],
        finding="intermediate", expanded_alleles=1))  # fmt: skip
    assert item["state"] == "info" and item["todo"] is None
    assert "本人一般不因此发病" in item["title"] and "正常范围 ≤34；中间范围 35 到 49；致病范围 ≥50" in item["what"]


def test_aff2_names_its_grey_zone_and_premutation_and_says_why_confirming_matters():
    ranges = ("normal <=30 (normal); intermediate 31-60 (intermediate (grey zone)); intermediate 61-200 (premutation); "
              "full >=201 (full mutation)")
    item = report._repeat_item(expanded("AFF2", inheritance="XL", ranges=ranges))
    assert "FRAXE" in item["title"] and not item["sensitive"] and item["confidence"] == "hint"
    assert "正常范围 ≤30；灰区 31 到 60；前突变 61 到 200；全突变 ≥201" in item["what"]
    assert "PCR" in item["todo"] and "生育" in item["todo"]


def test_one_expanded_allele_of_a_recessive_locus_is_possible_carrier_status_and_stays_out_of_the_top_list():
    item = report._repeat_item(expanded("FXN", inheritance="AR"))
    assert "可能是携带者" in item["title"] and "只有一个变长是携带者" in item["what"]
    assert report._rank(item)[0] == 9
    both = report._repeat_item(expanded("FXN", inheritance="AR", expanded_alleles=2))
    assert "两个等位基因" in both["title"] and report._rank(both)[0] == 6


def test_a_repeat_no_call_is_unknown_and_never_normal():
    item = report._repeat_item(repeat_row("FMR1", status="no_call", reasons=["low_coverage"], sizing=None, repeats=None,
                                          finding=None, sensitive=True))
    assert item["state"] == "unknown" and item["confidence"] == "unknown" and item["sensitive"]
    assert "这不是“正常”" in item["what"]


def test_a_sensitive_repeat_suggests_counselling_before_the_confirming_test():
    item = report._repeat_item(expanded("HTT", sensitive=True))
    assert item["sensitive"] and "遗传咨询师" in item["todo"]


def test_the_repeat_block_hides_nothing_in_its_own_text_and_counts_no_sensitive_locus(monkeypatch):
    rows = [repeat_row("DMPK"), expanded("CNBP"), repeat_row("HTT", sensitive=True), expanded("ATXN3", sensitive=True),
            repeat_row("NOTCH2NLC", sensitive=True, status="low_confidence", reasons=["locus_ceiling"])]
    monkeypatch.setattr(report, "has_table", lambda con, name: name == "repeats")
    monkeypatch.setattr(report, "_rows", lambda con, sql, params=None: [dict(r) for r in rows])
    part = report._repeats_part(None, "S")
    assert part["status"] == "ok" and part["n_loci"] == 5 and part["n_sensitive"] == 3
    assert [i["facts"]["locus"] for i in part["items"]] == ["CNBP", "ATXN3"]
    assert [(c["locus"], c["sensitive"], c["confidence"]) for c in part["clear"]] == [
        ("DMPK", False, "fairly"), ("HTT", True, "fairly"), ("NOTCH2NLC", True, "hint")]
    # nothing the page shows before the reader's choice says how the sensitive loci came out
    for text in (part["intro"], part["sensitive_note"], part["clear_note"], part["not_assessed"]):
        assert "ATXN3" not in text and "HTT" not in text
    assert "备孕" in part["sensitive_note"]
    monkeypatch.setattr(report, "_rows", lambda con, sql, params=None: [])
    assert report._repeats_part(None, "S") == {"status": "not_run"}


def test_the_blind_spots_say_whether_repeats_were_sized():
    cov = {"missing_chroms": [], "has_callable": True, "callable_fraction": 0.999}
    spot = next(b for b in report._blind_spots(cov, sample="S") if "repeat" in b["title"])
    assert "genomemo reads repeats S" in spot["text"]
    spot = next(b for b in report._blind_spots(cov, sample="S", repeats=23) if "repeat" in b["title"])
    assert "量了 23 个" in spot["text"] and "RFC1" in spot["text"] and "genomemo reads repeats" not in spot["text"]


# --------------------------------------------------------------------------- structural-variant leads (sv_leads)


def sv_lead(**over) -> dict:
    base = {
        "sample": S, "sv_id": "E1", "chrom": "chr4", "start_pos": 1000, "end_pos": 25999, "svtype": "DEL",
        "svlen": 25000, "zygosity": "het", "copies_lost": "one", "support": "both_callers", "gene": "GENEV",
        "genes": ["GENEV"], "region": None, "effect": "whole_gene", "moi": "AD", "diseases": ["Example disease V"],
        "n_diseases": 1, "pattern": "dominant", "mechanism": "lof_mechanism_established", "tier": "lead",
        "reasons": ["lof_mechanism_established"], "af_max": 0.00002, "freq_basis": "matched",
    }  # fmt: skip
    return {**base, **over}


def _sv_rows(con, rows: list[dict]) -> None:
    _table(con, "sv_leads", rows)
    _sources(con, [f"sv_leads_{S}"])


def test_no_sv_file_leaves_the_block_out_and_the_blind_spot_says_so(con):
    r = build_report(con, S)
    assert r["sv_leads"] is None and not r["modules"]["sv_leads"]["ran"]
    cnv = next(b for b in r["blind_spots"] if "cnv" in b["title"])
    assert "没有登记" in cnv["text"] and "sv_vcf" in cnv["text"]
    assert not any("大片段变化线索" in s["text"] for s in r["next_steps"])


def test_registered_sv_files_not_yet_read_are_not_run_never_nothing_found(con):
    r = build_report(con, S, {"has_sv_files": True})
    assert r["sv_leads"]["status"] == "not_run" and "既不是“正常”" in r["sv_leads"]["text"]
    assert "genomemo ingest sv S1" in r["sv_leads"]["command"] and "genomemo candidates sv S1" in r["sv_leads"]["command"]
    assert any("大片段变化线索" in s["text"] for s in r["next_steps"] if s["kind"] == "pending")
    assert "还没有解读" in next(b for b in r["blind_spots"] if "cnv" in b["title"])["text"]
    _table(con, "sv", [{"sample": S, "sv_id": "E1"}])  # imported, not interpreted
    r = build_report(con, S)
    assert r["sv_leads"]["status"] == "not_run" and "ingest sv" not in r["sv_leads"]["command"]


def test_sv_leads_are_hints_at_most_two_one_per_event_and_only_a_lead_enters_the_top_list(con):
    _sv_rows(con, [
        sv_lead(),
        sv_lead(sv_id="E2", tier="look", gene="GENEW", genes=["GENEW", "GENEX"], pattern="two_hits_phase_unknown",
                moi="AR", mechanism="recessive", reasons=["second_hit:chr4:500 A>G", "second_hit_is_clinvar_plp"],
                svlen=9000),
        sv_lead(sv_id="E3", tier="look", gene=None, genes=[], region="Synthetic 1p36 region", pattern="region_deletion",
                effect="region", mechanism="haploinsufficient_region", moi=None, diseases=[],
                reasons=["clingen_region:ISCA-1:hi=3", "region_cover:90%", "region_seen_in_population:0.30%"],
                svlen=5000),
        sv_lead(sv_id="E4", tier="carrier", pattern="carrier", moi="AR", gene="GENEC", genes=["GENEC"]),
        sv_lead(sv_id="E5", tier="weak", gene="GENEK", genes=["GENEK"], freq_basis="unmatched", af_max=None,
                reasons=["lof_mechanism_not_established", "not_in_population_sets"]),
    ])  # fmt: skip
    r = build_report(con, S)
    p = r["sv_leads"]
    assert p["status"] == "ok" and p["counts"] == {"lead": 1, "look": 2, "carrier": 1, "weak": 1}
    assert [i["id"] for i in p["items"]] == ["sv_lead:E1", "sv_lead:E2"]  # by tier, then size
    assert {i["confidence"] for i in p["items"]} == {"hint"} and {i["kind"] for i in p["items"]} == {"sv_lead"}
    assert p["rest"].startswith("此外还有 1 条同类线索，") and "1 条只是隐性遗传病" in p["rest"] and "1 条证据薄弱" in p["rest"]
    assert "不是诊断" in p["intro"] and "三分之二" in p["scope"]
    lead, two = p["items"]
    assert "一份拷贝缺了一段" in lead["title"] and "两种独立的检测方法" in lead["sure"]
    assert "CMA" in lead["todo"] and lead["todo"].startswith("不需要因此做任何事")
    assert "相位" in two["what"] and "复合杂合" not in _all_text(two) and "GENEX" in two["what"]
    assert r["summary"]["top"] == ["sv_lead:E1"]  # look never enters the top list
    assert r["summary"]["counts"]["hint"] == 2  # the two items shown, like the candidates' items
    assert r["leads"]["status"] == "not_run"  # the block keeps its own counts; nothing is added to `leads`
    cnv = next(b for b in r["blind_spots"] if "cnv" in b["title"])
    assert "已经按规则筛查过" in cnv["text"] and "三分之二" in cnv["text"]
    used = {m.group(1) for m in TERM_RE.finditer(_all_text(p))}
    assert {"cnv", "carrier", "recessive", "phase"} <= used <= set(glossary())


def test_a_region_and_a_duplication_are_worded_by_what_changed(con):
    region = report._sv_lead_item(sv_lead(gene=None, genes=[], region="Synthetic region", pattern="region_deletion",
                                          effect="region", reasons=["region_seen_in_population:0.30%"]))  # fmt: skip
    assert region["title"] == "Synthetic region：这段染色体少了一份" and any("外显率" in c for c in region["caveats"])
    dup = report._sv_lead_item(sv_lead(svtype="DUP", pattern="triplosensitive", effect="whole_gene_duplicated",
                                       copies_lost=None))  # fmt: skip
    assert "整个基因多了一份" in dup["title"] and "插在哪里" in dup["what"]
    unmatched = report._sv_lead_item(sv_lead(freq_basis="unmatched", af_max=None, support="breakpoints_only",
                                             reasons=["not_in_population_sets"]))  # fmt: skip
    assert "不说明它罕见" in unmatched["sure"] and "只有一种检测方法" in unmatched["sure"]
    assert any("3,200" in c for c in unmatched["caveats"])


def test_a_second_hit_inside_the_deletion_is_not_worded_as_phase_unknown_and_chry_is_not_called_x():
    outside = report._sv_lead_item(sv_lead(pattern="two_hits_phase_unknown", moi="AR", tier="look",
                                           reasons=["second_hit:chr4:30000 A>T"]))  # fmt: skip
    assert "未知" in outside["title"] and "分不清" in outside["what"]
    inside = report._sv_lead_item(sv_lead(pattern="two_hits_phase_unknown", moi="AR", tier="look",
                                          reasons=["second_hit:chr4:2000 A>T", "second_hit_inside_deletion:chr4:2000 A>T"]))  # fmt: skip
    assert "剩下的一份上" in inside["title"] and "未知" not in inside["title"] and "分不清" not in inside["what"]
    assert "如果两个调用都正确" in inside["what"] and inside["confidence"] == "hint"
    y = report._sv_lead_item(sv_lead(chrom="chrY", pattern="hemizygous", copies_lost="only", moi="XL"))
    x = report._sv_lead_item(sv_lead(chrom="chrX", pattern="hemizygous", copies_lost="only", moi="XL"))
    assert "Y 染色体" in y["title"] and "X 染色体" not in y["what"] and "X 染色体" in x["title"]


def test_sv_leads_ran_with_nothing_to_show_says_within_what_could_be_assessed(con):
    _sv_rows(con, [sv_lead(tier="carrier", pattern="carrier", moi="AR")])
    p = build_report(con, S)["sv_leads"]
    assert p["items"] == [] and p["empty"].startswith("在能评估的范围内") and "这不等于没有" in p["empty"]
    assert "三分之二" in p["empty"] and "1 条只是隐性遗传病" in p["rest"]


def test_sizes_are_worded_in_chinese_units():
    assert [report._size_text(n) for n in (None, 397, 4000, 25000, 10000, 2_000_000, 1_234_567)] == [
        "长度不明", "约 397 个碱基", "约 4,000 个碱基", "约 2.5 万个碱基", "约 1 万个碱基", "约 200 万个碱基",
        "约 123 万个碱基"]


# --- splice leads (candidates kind splice) -------------------------------------------------------------


def _leads_run(con, splice: dict | None) -> None:
    details = {"splice": splice} if splice is not None else {}
    _table(con, "sources", [{"name": f"candidates_{S}", "kind": "analysis", "version": "v1",
                             "details": json.dumps(details)}])  # fmt: skip


def test_a_splice_lead_is_a_hint_that_only_an_rna_test_can_confirm(con):
    _table(con, "candidates", [
        cand(tier="look", kind="splice", consequence="intron", splice_score=0.62, splice_change="donor_loss",
             splice_region="intron_near", reasons=["lof_mechanism_established", "splice_score:0.62"]),
        cand(tier="look", pos=200, gene="GB", splice_score=None, splice_change=None, splice_region=None),
    ])  # fmt: skip
    _leads_run(con, {"assessed": True, "min_score": 0.2, "max_tier": "look"})
    r = build_report(con, S)
    lof, sp = r["leads"]["items"]  # same tier: the LoF first
    assert sp["facts"]["splice_score"] == 0.62 and sp["confidence"] == "hint"
    assert "可能影响剪接" in sp["title"] and "0.62" in sp["what"] and "剪接预测有漏报也有误报" in sp["what"]
    assert "RNA 检测" in sp["sure"] and "RNA 检测" in sp["todo"] and "RNA" not in lof["todo"]
    used = {m.group(1) for m in TERM_RE.finditer(_all_text(r["leads"]))}
    assert {"splicing", "spliceai"} <= used <= set(glossary())
    assert "SpliceAI" in r["leads"]["scope"] and "不等于剪接一定正常" in r["leads"]["scope"]
    assert "SpliceAI 预测会影响" in r["blind_spots"][-1]["text"]
    assert r["summary"]["top"] == []  # tier look never enters the top list


def test_the_splice_scope_says_what_was_scored_and_what_was_not(con):
    """SpliceAI is run only near exon boundaries: the scope line and the blind spot say so, in both languages, so a
    reader does not take "splice predictions were read" for "every intronic variant was looked at"."""
    _table(con, "candidates", [
        cand(tier="look", kind="splice", consequence="synonymous", splice_score=0.31, splice_change="acceptor_gain",
             splice_region="exon", reasons=["splice_score:0.31"]),
    ])  # fmt: skip
    _leads_run(con, {"assessed": True, "min_score": 0.2, "max_tier": "look"})
    r = build_report(con, S)
    scope, spot = r["leads"]["scope"], r["blind_spots"][-1]["text"]
    assert "50 个碱基以内" in scope and "内含子深处" in scope and "没有评估" in scope
    assert "只看外显子边界附近" in spot and "内含子深处影响剪接的变异没有评估" in spot
    item = r["leads"]["items"][0]
    assert "在外显子中编码蛋白质的部分" in item["what"] and "十来个" in item["what"]
    with i18n.use_lang("en"):
        en = build_report(con, S)
    assert "within 50 bases" in en["leads"]["scope"] and "were not assessed" in en["leads"]["scope"]
    assert "deep inside an intron were not assessed" in en["blind_spots"][-1]["text"]
    assert "protein-coding part of an exon" in en["leads"]["items"][0]["what"]


def test_an_ambiguous_gene_is_never_worded_as_no_variant_found(con):
    """PharmCAT gives several diplotypes and no pair of alleles: the label once read "no variant allele found"."""
    _table(con, "pgx_genes", [gene(gene="DPYD", chrom="chr1", status="ambiguous", phenotype=None, diplotype=None,
                                    diplotypes=["*1/*2A", "*1/*13"], haplotype1=None, haplotype2=None,
                                    related_drugs=["fluorouracil"])])  # fmt: skip
    _table(con, "pgx_drugs", [drug(drug="fluorouracil", genes=["DPYD"], matched=False, recommendation=None,
                                   classification=None, alternate_drug=False, actionable=False)])  # fmt: skip
    for lang, absent, present in (("zh", "未发现变异型", "定不"), ("en", "no variant allele found", "settle")):
        with i18n.use_lang(lang):
            text = _all_text(build_report(con, S)["drugs"])
        assert absent not in text and present in text and "*1/*13" in text


def test_a_whole_percentage_keeps_its_zeros():
    """70% once printed as 7% and 100% as 1%: zeros were trimmed without a decimal point in the number."""
    assert report._pct(0.7, 0) == "70%" and report._pct(1.0, 0) == "100%" and report._pct(0.9, 0) == "90%"
    assert report._pct(0.9) == "90%" and report._pct(0.125) == "12.5%" and report._pct(0.998) == "99.8%"
    assert report._pct(0.1005, 2) == "10.05%" and report._pct(0.0) == "0%"


@pytest.mark.parametrize("splice", [None, {"assessed": False, "reason": "table splice_pred missing"}])
def test_without_splice_predictions_the_page_says_splicing_was_not_assessed(con, splice):
    _table(con, "candidates", [cand(tier="look")])
    _leads_run(con, splice)
    r = build_report(con, S)
    assert "剪接预测没有运行" in r["leads"]["scope"] and r["leads"]["splice"] is None
    assert "剪接预测没有运行" in r["blind_spots"][-1]["text"]


# --- in-frame leads (candidates kind inframe) ----------------------------------------------------------


def _leads_run_details(con, details: dict) -> None:
    _table(con, "sources", [{"name": f"candidates_{S}", "kind": "analysis", "version": "v1",
                             "details": json.dumps(details)}])  # fmt: skip


INFRAME_RUN = {"splice": {"assessed": True, "min_score": 0.2, "max_tier": "look"},
               "inframe": {"assessed": True, "max_tier": "look", "tandem_repeats_present": True}}


def test_an_inframe_lead_says_what_changes_and_never_calls_it_harmful(con):
    _table(con, "candidates", [
        cand(tier="look", kind="inframe", consequence="inframe_deletion", ref="CAGGAGG", alt="C", inframe_change="deletion",
             inframe_aa=2, in_tandem_repeat=False, reasons=["inframe_change:deletion:2"]),
        cand(tier="look", pos=200, gene="GZ", kind="inframe", consequence="stop_lost", inframe_change="stop_lost",
             inframe_aa=None, in_tandem_repeat=None, reasons=["inframe_change:stop_lost"]),
    ])  # fmt: skip
    _leads_run_details(con, INFRAME_RUN)
    r = build_report(con, S)
    dele, stop = r["leads"]["items"]
    assert {i["confidence"] for i in r["leads"]["items"]} == {"hint"} and r["summary"]["top"] == []  # look: no top list
    assert "改变蛋白质长度" in dele["title"] and "少掉 2 个氨基酸" in dele["what"] and "不移码" in dele["what"]
    assert "是否有害没有定论" in dele["what"] and "“有害”只是预测" not in dele["what"]  # nothing predicted it harmful
    assert "ACMG" in dele["what"] and "一到几个" in dele["what"] and "没有可靠的预测" in dele["sure"]
    assert "蛋白质功能实验" in dele["todo"] and "RNA" not in dele["todo"]
    assert dele["facts"]["inframe_change"] == "deletion" and dele["facts"]["inframe_aa"] == 2
    assert "终止密码子" in stop["what"]
    scope, spot = r["leads"]["scope"], r["blind_spots"][-1]["text"]
    assert "改变蛋白质长度、但不打乱读码的插入缺失" in scope and "复杂插入缺失没有评估" in scope
    assert "不改变读码的插入缺失" not in scope and "值得留意的线索" in scope
    assert "改变蛋白质长度、但不打乱读码的插入缺失也列了出来" in spot and r["leads"]["inframe"]["assessed"] is True
    used = {m.group(1) for m in TERM_RE.finditer(_all_text(r["leads"]))}
    assert used <= set(glossary())
    with i18n.use_lang("en"):
        en = build_report(con, S)
    d_en = en["leads"]["items"][0]
    assert "would remove 2 amino acids" in d_en["what"] and "whether it is harmful is not settled" in d_en["what"]
    assert "changes the protein's length" in d_en["title"] and "laboratory test of the protein's function" in d_en["todo"]
    assert "were looked at too" in en["leads"]["scope"] and "listed too" in en["blind_spots"][-1]["text"]
    assert [(pth, t[:60]) for pth, t in _strings(en["leads"]) if i18n.has_cjk(t) and tuple(pth) not in DATA_FIELDS] == []


def test_the_inframe_caveats_name_each_demotion():
    item = report._lead_item(cand(tier="weak", kind="inframe", consequence="inframe_insertion", ref="C", alt="CAGG",
                                  inframe_change="insertion", inframe_aa=1, in_tandem_repeat=True,
                                  reasons=["inframe_change:insertion:1", "inframe_repeat", "inframe_terminal:last_exon",
                                           "inframe_insertion", "inframe_non_canonical_only:1/3"]))  # fmt: skip
    caveats = " ".join(item["caveats"])
    assert "十个里有九个被判为良性" in caveats and "最后一个[[exon|外显子]]" in caveats
    assert "插入被判为良性的比例比缺失高" in caveats and "次要版本" in caveats
    assert "多加 1 个氨基酸" in item["what"]
    unknown = report._lead_item(cand(tier="weak", kind="inframe", inframe_change="deletion", inframe_aa=1,
                                     reasons=["inframe_repeat_unknown"]))  # fmt: skip
    assert any("没有重复序列的数据" in c for c in unknown["caveats"])
    with i18n.use_lang("en"):
        en = report._lead_item(cand(tier="weak", kind="inframe", inframe_change="deletion", inframe_aa=1,
                                    reasons=["inframe_repeat"]))  # fmt: skip
    assert "nine in ten of those in repeated sequence" in en["caveats"][0] and "1 amino acid " in en["what"]


def test_a_leads_run_from_before_the_inframe_rule_says_inframe_changes_were_not_assessed(con):
    _table(con, "candidates", [cand(tier="look")])
    _leads_run_details(con, {"splice": INFRAME_RUN["splice"]})
    r = build_report(con, S)
    assert "不改变读码的插入缺失和大片段变化都不在其中" in r["leads"]["scope"]
    assert r["leads"]["inframe"] is None and "不改变读码的插入缺失没有评估" in r["blind_spots"][-1]["text"]
    with i18n.use_lang("en"):
        en = build_report(con, S)
    assert "insertions and deletions that keep the reading frame" in en["leads"]["scope"]
    assert "keep the reading frame were not assessed" in en["blind_spots"][-1]["text"]


# --- upstream start signals (candidates kind uorf) -----------------------------------------------------


UORF_RUN = {**INFRAME_RUN, "uorf": {"assessed": True, "max_tier": "look", "kozak_read": ["strong", "moderate"]}}


def uorf_cand(**over) -> dict:
    return cand(**{"tier": "look", "kind": "uorf", "consequence": "5_prime_utr", "uorf_effect": "uaug_oorf",
                   "uorf_kozak": "strong", "uorf_distance": 40,
                   "reasons": ["lof_mechanism_established", "uorf_effect:uaug_oorf", "uorf_kozak:strong",
                               "uorf_distance:40"], **over})  # fmt: skip


def _item_text(item: dict) -> str:
    return " ".join([item["title"], item["what"], item["sure"], item["todo"], *item["caveats"]])


def test_a_uorf_lead_says_where_the_change_lies_and_never_calls_it_harmful(con):
    _table(con, "candidates", [uorf_cand(), uorf_cand(pos=200, gene="GZ", uorf_effect="ustop_extension",
                                                      uorf_kozak="moderate", uorf_distance=12)])  # fmt: skip
    _leads_run_details(con, UORF_RUN)
    r = build_report(con, S)
    gain, stop = r["leads"]["items"]
    assert {i["confidence"] for i in r["leads"]["items"]} == {"hint"} and r["summary"]["top"] == []  # look: no top list
    assert r["summary"]["counts"]["hint"] == 2
    assert "在编码序列之前多出起始信号" in gain["title"]
    assert "去掉上游小阅读框终止信号" in stop["title"] and "多出起始信号" not in stop["title"]  # no start is added there
    w = gain["what"]
    assert w.index("基因编码序列开始之前的一段") < w.index("5′ 非翻译区")  # the plain words come first
    assert "新造出一个起始信号" in w and "核糖体可能从这里开始" in w and "错开原来的读码" in w
    assert "在一些基因里，这样的上游起始会让正常蛋白质的量变少" in w and "只在少数基因中致病" in w
    assert "从数据中看不出来" in w and "对蛋白质有没有影响没有定论" in w
    assert "终止信号" in stop["what"] and "在蛋白质前端多加一段" in stop["what"]
    for item in (gain, stop):
        text = _item_text(item)
        assert "有害" not in text and "降低" not in text and "减少" not in text
        assert "功能实验" in item["todo"] and "家人" in item["todo"] and "临床实验室" in item["todo"]
        assert "核糖体是否真的会从这里开始" in item["sure"]
    assert gain["facts"]["uorf_effect"] == "uaug_oorf" and gain["facts"]["uorf_kozak"] == "strong"
    assert gain["facts"]["uorf_distance"] == 40
    scope, spot = r["leads"]["scope"], r["blind_spots"][-1]["text"]
    assert "新造出上游起始信号" in scope and "其他影响基因调控的变异" in scope and r["leads"]["uorf"]["assessed"] is True
    assert "上游起始信号" in spot and "影响基因调控等其他类型的新变异，这里仍然看不到" in spot
    used = {m.group(1) for m in TERM_RE.finditer(_all_text(r["leads"]))}
    assert "utr5" in used and used <= set(glossary())
    with i18n.use_lang("en"):
        en = build_report(con, S)
    g_en, s_en = en["leads"]["items"]
    assert "adds a start signal before the coding sequence" in g_en["title"]
    assert "removes the stop of a small upstream reading frame" in s_en["title"]
    assert g_en["what"].index("the stretch before the start of the gene's coding sequence") < g_en["what"].index(
        "5′ untranslated region")
    assert "ribosomes may start there" in g_en["what"] and "out of frame" in g_en["what"]
    assert "whether this one does cannot be told from the data" in g_en["what"]
    assert "adding a stretch to the front of the protein" in s_en["what"]
    for item in (g_en, s_en):
        text = _item_text(item).lower()
        assert "harmful" not in text and "reduce" not in text
        assert "functional test" in item["todo"] and "clinical laboratory" in item["todo"]
    assert "create an upstream start signal" in en["leads"]["scope"]
    assert "Other variants that affect gene regulation" in en["leads"]["scope"]
    assert "upstream start signal" in en["blind_spots"][-1]["text"]
    assert [(pth, t[:60]) for pth, t in _strings(en["leads"]) if i18n.has_cjk(t) and tuple(pth) not in DATA_FIELDS] == []


def test_a_uorf_row_takes_the_wording_of_its_pattern():
    two = report._lead_item(uorf_cand(pattern="two_hits_phase_unknown", moi="AR", reasons=["second_hit_is_clinvar_plp"]))
    assert "两个在编码序列之前多出起始信号的罕见变异" in two["title"] and "相位" in two["what"]
    weak = report._lead_item(uorf_cand(tier="weak", uorf_effect=None, reasons=["uorf_n_terminal_extension"]))
    assert "可能改变核糖体开始读的位置" in weak["what"] and weak["confidence"] == "hint"


def test_a_leads_run_from_before_the_uorf_rule_says_the_5utr_class_was_not_assessed(con):
    _table(con, "candidates", [cand(tier="look")])
    _leads_run_details(con, INFRAME_RUN)
    r = build_report(con, S)
    assert r["leads"]["uorf"] is None
    assert "上游起始信号" not in r["leads"]["scope"] and "影响基因调控的变异和大片段变化都不在其中" in r["leads"]["scope"]
    assert "上游起始信号" not in r["blind_spots"][-1]["text"]
    con.execute('DROP TABLE "sources"')
    _leads_run_details(con, {**INFRAME_RUN, "uorf": {"assessed": False, "reason": "reference FASTA missing"}})
    assert build_report(con, S)["leads"]["uorf"] is None
    with i18n.use_lang("en"):
        en = build_report(con, S)
    assert "upstream start" not in en["leads"]["scope"] and "Variants that affect gene regulation" in en["leads"]["scope"]


# --------------------------------------------------------------------------- two languages (Chinese and English)


def _union(rows: list[dict]) -> list[dict]:
    """Rows of one table with the same keys (None where a row has no value), as `_table` needs them."""
    keys = list(dict.fromkeys(k for r in rows for k in r))
    return [{k: r.get(k) for k in keys} for r in rows]


def _repeats_table(con, rows: list[dict]) -> None:
    """`repeats` holds lists of lists (`possible_classes`), which `_table` cannot type."""
    cols = {"sample": "VARCHAR", "locus": "VARCHAR", "gene": "VARCHAR", "disease": "VARCHAR", "inheritance": "VARCHAR",
            "copies": "BIGINT", "status": "VARCHAR", "reasons": "VARCHAR[]", "flags": "VARCHAR[]", "sizing": "VARCHAR[]",
            "repeats": "BIGINT[]", "repeat_min": "BIGINT[]", "repeat_max": "BIGINT[]", "allele_class": "VARCHAR[]",
            "possible_classes": "VARCHAR[][]", "class_terms": "VARCHAR[]", "finding": "VARCHAR",
            "expanded_alleles": "BIGINT", "ranges": "VARCHAR", "sensitive": "BOOLEAN", "evidence": "VARCHAR",
            "tool": "VARCHAR", "tool_version": "VARCHAR"}  # fmt: skip
    con.execute(f"CREATE TABLE repeats ({', '.join(f'{c} {t}' for c, t in cols.items())})")
    for r in rows:
        con.execute(f"INSERT INTO repeats VALUES ({', '.join('?' for _ in cols)})", [{"sample": S, **r}.get(c) for c in cols])


def _rich(con) -> dict:
    """The richest synthetic sample of this file: every section of the report has something to say, in most of its
    branches. Returns the sample information to build the report with."""
    names = [f"findings_{S}", f"pgx_{S}", f"traits_{S}", f"candidates_{S}", f"sv_leads_{S}", "clinvar", "freq", "gencc",
             "acmg_sf", "ensembl_genes"]
    splice = {"splice": {"assessed": True, "min_score": 0.2, "max_tier": "look"}}
    _table(con, "sources", [{"name": n, "kind": "analysis", "version": "v1",
                             "details": json.dumps(splice if n == f"candidates_{S}" else {})} for n in names])
    _table(con, "findings", _union([
        finding(),
        finding(tier="act", pattern="dominant", moi="AD", stars=2, gene="G4", pos=300, in_acmg_sf=True, acmg_rule_met=True),
        finding(tier="look", pattern="dominant", moi="AD", stars=1, gene="G3", pos=200),
        finding(chrom="chrX", pos=900, gene="GX", zygosity="hemi", tier="act", pattern="hemizygous", moi="XL"),
        _two("two_variants_phase_unknown", "look", 1_000) | {"gene": "G5"},
        _two("two_variants_phase_unknown", "look", 1_100) | {"gene": "G5"},
        _two("two_variants_in_trans", "act", 2_000) | {"gene": "G6"},
        _two("two_variants_in_trans", "act", 2_100) | {"gene": "G6"},
        _over_deletion("over_alpha0_deletion", "--SEA", "act"),
        finding(tier="info", pattern="risk", sig="risk", gene="G7", pos=3_000),
        finding(tier="review", pattern="conflicting", sig="conflicting", gene="G8", pos=3_100),
        finding(tier="check", pattern="carrier", gene="G9", pos=3_200, trusted_call=False),
        finding(tier="weak", pattern="risk", stars=0, gene="G10", pos=3_300),
        finding(tier="carrier", pattern="carrier", gene="G11", pos=3_400, af_wbbc=0.0004, af_gnomad_eas=0.00002),
    ]))  # fmt: skip
    reads_cols = {"call_from": None, "call_tool": None, "call_doubt": None, "call_note": None}
    _table(con, "pgx_genes", _union([
        gene(phenotype="Poor Metabolizer", diplotype="*2/*2", haplotype1="*2", haplotype2="*2",
             undocumented_positions=["chr10:1"], undocumented_as_reference=True, **reads_cols),
        gene(gene="CYP2C9", phenotype="Normal Metabolizer", status="incomplete", n_missing=2, related_drugs=["warfarin"]),
        gene(gene="CYP3A5", chrom="chr7", phenotype="Intermediate Metabolizer", diplotype="*1/*3", haplotype1="*1",
             haplotype2="*3", n_positions=3, effectively_phased=False, related_drugs=["tacrolimus"]),
        gene(gene="DPYD", chrom="chr1", status="ambiguous", phenotype=None, diplotype=None, diplotypes=["*1/*2A", "*1/*13"],
             haplotype1=None, haplotype2=None, related_drugs=["fluorouracil"]),
        gene(gene="RYR1", chrom="chr19", phenotype="Uncertain Susceptibility", diplotype="Reference/Reference",
             haplotype1="Reference", haplotype2="Reference", related_drugs=["desflurane"]),
        gene(gene="CYP2D6", chrom="chr22", status="not_called", phenotype=None, diplotype=None, haplotype1=None,
             haplotype2=None, not_called_reason="PharmCAT does not call CYP2D6 from a VCF", related_drugs=["codeine"]),
        gene(gene="G6PD", chrom="chrX", status="not_called", phenotype=None, diplotype=None, haplotype1=None,
             haplotype2=None, not_called_reason="all 171 defining positions missing from PharmCAT's input",
             related_drugs=["rasburicase"]),
        _hla("HLA-A", "*31:01 negative"),
        _hla("HLA-B", "*15:02 positive / *57:01 negative / *58:01 negative") | {"call_doubt": True},
        _mt_rnr1("normal risk of aminoglycoside-induced hearing loss", diplotype="Reference", diplotypes=["Reference"]),
    ]))  # fmt: skip
    _table(con, "pgx_drugs", _union([
        drug(), drug(source="FDA", source_type="label", classification=None, recommendation="Label text."),
        *[drug(drug=d, guideline_id=f"g{d}", classification="Moderate", alternate_drug=False,
               recommendation="Consider an alternative drug.") for d in ("citalopram", "escitalopram", "sertraline")],
        drug(drug="amitriptyline", genes=["CYP2C19", "CYP2D6"], uncalled_genes=["CYP2D6"], classification="Optional",
             alternate_drug=False, recommendation="Consider a lower starting dose."),
        drug(drug="carbamazepine", genes=["HLA-A", "HLA-B"],
             recommendation="If patient is carbamazepine-naive, do not use carbamazepine."),
        drug(drug="codeine", genes=["CYP2D6"], uncalled_genes=["CYP2D6"], matched=False, actionable=False),
        drug(drug="rasburicase", genes=["G6PD"], uncalled_genes=["G6PD"], matched=False, actionable=False),
    ]))  # fmt: skip
    en = {"category_title_en": "Taste", "title_en": "Trait one", "result_label_en": "Reading one",
          "explanation_en": "What it means.", "effect_note_en": None, "population_note_en": None, "caveat_en": None,
          "notes_en": None}  # fmt: skip
    _table(con, "traits", _union([
        trait(**en),
        trait(entry_id="t2", title="T2", rsids=["rs1", "rs2"], status="phase_assumed", **en),
        trait(entry_id="t3", title="T3", sensitive=True, caveat="一条说明", **{**en, "caveat_en": "A caveat."}),
        trait(entry_id="t4", title="T4", status="unknown", result_label="无法判读：该位点没有可信数据", confident=False,
              **{**en, "result_label_en": "Cannot be read: no trustworthy data at this site"}),
        trait(entry_id="t5", title="T5", evidence="limited", **en),
        trait(entry_id="t6", title="T6", status="ambiguous", evidence="moderate", **en),
    ]))  # fmt: skip
    _table(con, "candidates", _union([
        cand(tier="lead", pattern="biallelic", moi="AR", zygosity="hom", gene="GA", reasons=[]),
        cand(tier="look", gene="GC", pos=300, kind="missense", consequence="missense", am_score=0.91),
        cand(tier="look", gene="GD", pos=400, pattern="two_hits_phase_unknown", moi="AR",
             reasons=["second_hit_is_clinvar_plp"]),
        cand(tier="look", gene="GS", pos=450, kind="splice", consequence="intron", splice_score=0.62,
             splice_change="donor_loss", splice_region="intron_near", reasons=["lof_mechanism_established"]),
        cand(tier="carrier", gene="GE", pos=500, pattern="carrier", moi="AR"),
        cand(tier="weak", gene="GF", pos=600, reasons=["nmd_escape:last_exon"]),
    ]))  # fmt: skip
    _table(con, "sv_leads", [
        sv_lead(),
        sv_lead(sv_id="E2", tier="look", gene="GENEW", genes=["GENEW", "GENEX"], pattern="two_hits_phase_unknown",
                moi="AR", mechanism="recessive", reasons=["second_hit:chr4:500 A>G", "second_hit_is_clinvar_plp"],
                svlen=9000),
        sv_lead(sv_id="E4", tier="carrier", pattern="carrier", moi="AR", gene="GENEC", genes=["GENEC"]),
        sv_lead(sv_id="E5", tier="weak", gene="GENEK", genes=["GENEK"], freq_basis="unmatched", af_max=None,
                reasons=["lof_mechanism_not_established", "not_in_population_sets"]),
    ])  # fmt: skip
    _table(con, "smn", [smn(smn1_copies=1)])
    _table(con, "hba", [hba(genotype="--SEA/αα", alpha_genes=2, clinical_class="alpha_thal_trait", alpha0_chromosomes=1)])
    _table(con, "gba1", [gba1(**_L483P)])
    _table(con, "gene_copies", [
        copies("CYP2A6", 1), copies("UGT2B17", 0),
        copies("GSTM1", 3, status="low_confidence", reasons=["more_than_two_copies_without_truth_in_the_validation"]),
        copies("GSTT1", None, status="no_call", reasons=["low_depth"]),
    ])  # fmt: skip
    _repeats_table(con, [
        repeat_row("DMPK"), expanded("CNBP"),
        expanded("FXN", inheritance="AR", sizing=["exact", "weak"], repeats=[10, None], repeat_min=[10, 70],
                 repeat_max=[10, 900], reasons=["few_spanning_reads"]),
        repeat_row("PABPN1", finding="intermediate", allele_class=["normal", "intermediate"],
                   possible_classes=[["normal"], ["intermediate"]], repeats=[10, 40], repeat_min=[10, 40],
                   repeat_max=[10, 40]),
        repeat_row("TCF4", finding="uncertain_size", status="low_confidence", sizing=["exact", "at_least"],
                   repeats=[12, None], repeat_min=[12, 45], repeat_max=[12, 80],
                   allele_class=["normal", "uncertain_size"], possible_classes=[["normal"], ["intermediate", "full"]],
                   reasons=["allele_not_spanned"]),
        repeat_row("PHOX2B", status="no_call", sizing=[], repeats=[], repeat_min=[], repeat_max=[], allele_class=[],
                   possible_classes=[], reasons=["tool_gave_no_genotype"]),
        repeat_row("AR", inheritance="XR", copies=1, sizing=["exact"], repeats=[20], repeat_min=[20], repeat_max=[20],
                   allele_class=["normal"], possible_classes=[["normal"]]),
        repeat_row("HTT", sensitive=True), expanded("ATXN3", sensitive=True),
        repeat_row("FMR1", sensitive=True, status="no_call", sizing=[], reasons=["low_coverage"]),
    ])  # fmt: skip
    _table(con, "mito", [mito_row(n_heteroplasmy=2)])
    _table(con, "mito_variants", [
        mito_variant(),
        mito_variant(pos=4386, kinds=["heteroplasmy"], share=0.32, gene=None, sig=None, stars=None, tier=None,
                     conditions=None),
    ])  # fmt: skip
    _table(con, "haplogroups", [
        lineage(),
        paternal(status="low_confidence", deeper_branch="K-Y9",
                 reasons=[("200 of 100,000 covered marker positions (0.20%) show two bases, more than 0.12%: possibly "
                           "DNA of two men")]),
    ])  # fmt: skip
    _table(con, "phase_summary", [{"sample": S, "status": "partial"}])
    return {"label": "测试样本", "sex": "male", "role": None, "has_sv_files": True}


def _strings(x, path=()):
    """(path, text) of every string in a nested structure, keys included."""
    if isinstance(x, dict):
        for k, v in x.items():
            yield (*path, k), str(k)
            yield from _strings(v, (*path, k))
    elif isinstance(x, (list, tuple)):
        for i, v in enumerate(x):
            yield from _strings(v, (*path, i))
    elif isinstance(x, str):
        yield path, x


# Fields of the English report that hold Chinese by design, with the reason.
DATA_FIELDS = {
    ("sample", "label"): "the sample's label, as the owner wrote it in data/samples.toml: data, never translated",
}


def test_the_chinese_report_is_the_same_with_and_without_a_language_set(con, monkeypatch):
    from genomemo import i18n

    monkeypatch.delenv("GENOMEMO_LANG", raising=False)
    info = _rich(con)
    plain = build_report(con, S, info)
    with i18n.use_lang("zh"):
        chinese = build_report(con, S, info)
    assert json.dumps(plain, ensure_ascii=False, sort_keys=True) == json.dumps(chinese, ensure_ascii=False, sort_keys=True)
    assert i18n.has_cjk(plain["notice"]) and i18n.has_cjk(plain["summary"]["group_labels"]["solid"])


def test_the_english_report_holds_no_chinese(con):
    from genomemo import i18n

    info = _rich(con)
    with i18n.use_lang("en"):
        r = build_report(con, S, info)
    # every section had something to say (so the walk below covers them)
    assert r["health"]["items"] and r["carrier"]["items"] and r["drugs"]["items"] and r["drugs"]["uncalled"]
    assert r["gene_copies"]["status"] == r["repeats"]["status"] == r["sv_leads"]["status"] == "ok"
    assert r["traits"]["items"] and r["leads"]["items"] and r["ancestry"]["lineages"]["lines"]
    chinese = [(p, s[:80]) for p, s in _strings(r) if i18n.has_cjk(s) and tuple(p) not in DATA_FIELDS]
    assert chinese == []
    assert r["notice"].startswith("This is not a clinical test.")
    # no drug name in Chinese: the page shows the English name
    assert all(d["drug_zh"] is None for i in r["drugs"]["items"] for d in [*i["drugs"], *i["fyi"]])
    assert "clopidogrel" in r["drugs"]["items"][0]["title"] or any("clopidogrel" in i["title"] for i in r["drugs"]["items"])
    # the four confidence words, by the page's labels
    assert r["summary"]["group_labels"] == {"solid": "Certain", "fairly": "Fairly certain", "hint": "A hint only",
                                            "unknown": "Cannot tell"}
    # sentences: no abbreviation with a full stop inside a sentence (the page splits at ". ")
    text = json.dumps(r, ensure_ascii=False)
    for abbreviation in ("e.g.", "i.e.", "approx.", "vs.", "etc."):
        assert abbreviation not in text, abbreviation
    # the same items and the same confidence in both languages: only the words differ
    zh = build_report(con, S, info)

    def shape(rep):
        return [(i["id"], i["confidence"]) for part in ("health", "carrier", "drugs", "traits", "leads")
                for i in rep[part].get("items") or []], rep["summary"]["counts"], rep["summary"]["top"]

    assert shape(r) == shape(zh)
    # glossary marks keep their keys
    assert [m.group(1) for m in TERM_RE.finditer(text)] and {m.group(1) for m in TERM_RE.finditer(text)} == {
        m.group(1) for m in TERM_RE.finditer(json.dumps(zh, ensure_ascii=False))}


def test_the_english_report_keeps_what_each_answer_must_say(con):
    from genomemo import i18n

    info = _rich(con)
    with i18n.use_lang("en"):
        r = build_report(con, S, info)
    text = json.dumps(r, ensure_ascii=False)
    carrier = next(i for i in r["carrier"]["items"] if i["facts"].get("gene") == "GENE1")
    assert "does not affect you" in carrier["what"] and "children" in carrier["what"]
    pd = next(i for i in r["health"]["items"] if i["id"] == "reads:gba1_pd")
    assert pd["sensitive"] and "never get Parkinson's disease" in pd["what"] and "needs nothing from you" in pd["todo"]
    cnbp = next(i for i in r["repeats"]["items"] if i["facts"]["locus"] == "CNBP")
    assert "at least 60 repeats" in cnbp["what"] and "90" not in cnbp["what"].replace("9,652", "")
    assert "clinical laboratory" in cnbp["todo"]
    assert "compound heterozygous" not in text.lower()
    assert "province" not in json.dumps(r["ancestry"]).lower()  # the ancestry wording names no province
    blind = {b["title"]: b["text"] for b in r["blind_spots"]}
    assert any("cannot tell" in t for t in blind.values())
    assert any("Some analyses" not in s["text"] and s["text"].startswith("This is not a clinical test.")
               for s in r["next_steps"])
    copies_ = {i["facts"]["gene"]: i for i in r["gene_copies"]["items"]}
    assert copies_["GSTT1"]["confidence"] == "unknown" and "not known" in copies_["GSTT1"]["what"]
    assert "not a disease" in copies_["UGT2B17"]["what"]


def test_glossary_and_curated_text_follow_the_language():
    from genomemo import i18n

    with i18n.use_lang("en"):
        terms = glossary()
        names = load_plain_language().get("drugs") or {}
        assert terms and not any(i18n.has_cjk(json.dumps(v, ensure_ascii=False)) for v in terms.values())
        assert drug_zh("Warfarin", {k.lower(): v for k, v in names.items()}) is None
        assert report._size_text(25_000) and not i18n.has_cjk(report._size_text(25_000))
    with i18n.use_lang("zh"):
        assert glossary() == glossary() and any(i18n.has_cjk(v["term"]) for v in glossary().values())
        zh_names = {k.lower(): v for k, v in (load_plain_language().get("drugs") or {}).items()}
        assert drug_zh("Warfarin", zh_names) == "华法林"


def test_trait_rows_are_read_in_the_readers_language(con):
    from genomemo import i18n

    _table(con, "traits", [trait(category_title="味觉", title="苦味", result_label="能尝出", explanation="说明",
                                 category_title_en="Taste", title_en="Bitter taste", result_label_en="Can taste it",
                                 explanation_en="What it means.", effect_note_en=None, population_note_en=None,
                                 caveat_en=None, notes_en=None)])  # fmt: skip
    with i18n.use_lang("en"):
        (item,) = build_report(con, S)["traits"]["items"]
    assert (item["title"], item["category_title"], item["result"], item["what"]) == (
        "Bitter taste", "Taste", "Can taste it", "What it means.")
    with i18n.use_lang("zh"):
        (item,) = build_report(con, S)["traits"]["items"]
    assert (item["title"], item["category_title"], item["result"]) == ("苦味", "味觉", "能尝出")


# --------------------------------------------------------------------------- exon-level copy number (exon_copies)

_SEG = ("STRUCT(kind VARCHAR, level VARCHAR, first_rank INTEGER, last_rank INTEGER, n_exons INTEGER, ranks INTEGER[], "
        "copies INTEGER, expected INTEGER, score DOUBLE, ratio DOUBLE, whole_gene BOOLEAN, start_pos BIGINT, end_pos BIGINT)")


def _seg(kind="deletion", level="confident", first=3, last=5, copies=1, expected=2, start=1000, end=5000) -> dict:
    return {"kind": kind, "level": level, "first_rank": first, "last_rank": last, "n_exons": last - first + 1,
            "ranks": list(range(first, last + 1)), "copies": copies, "expected": expected, "score": 12.0,
            "ratio": 0.5, "whole_gene": False, "start_pos": start, "end_pos": end}  # fmt: skip


def _exon_copies(con, rows: list[tuple]) -> None:
    """(gene, chrom, status, segments) rows of `exon_copies` and its `sources` row."""
    con.execute(f"CREATE TABLE exon_copies (sample VARCHAR, gene VARCHAR, chrom VARCHAR, status VARCHAR, n_read INTEGER, "
                f"n_exons INTEGER, segments {_SEG}[])")
    for gene, chrom, status, segs in rows:
        con.execute("INSERT INTO exon_copies VALUES (?, ?, ?, ?, ?, ?, ?)",
                    [S, gene, chrom, status, 0 if status == "no_call" else 20, 20, segs])
    con.execute("INSERT INTO sources (name, kind, version) VALUES (?, 'exon_copies', 'v1')", [f"exon_copies_{S}"])


def test_exon_copies_not_run_is_absent_and_named_in_the_blind_spots_and_next_steps(con):
    _screened(con)
    r = build_report(con, S, {"has_cram": True})
    assert "exons" not in r["carrier"]
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert f"genomemo reads exons {S}" in cnv["text"]
    assert any("整段外显子缺失和重复" in s["text"] for s in r["next_steps"])
    no_reads = build_report(con, S)
    assert f"genomemo reads exons {S}" not in json.dumps(no_reads["blind_spots"], ensure_ascii=False)


def test_exon_copies_with_nothing_seen_is_one_checked_line_that_counts_nothing(con):
    _screened(con)
    before = build_report(con, S, {"has_cram": True})
    _exon_copies(con, [("CFTR", "chr7", "called", []), ("DMD", "chrX", "called", []), ("GJB2", "chr13", "no_call", []),
                       ("FMR1", "chrX", "called", [_seg()])])
    r = build_report(con, S, {"has_cram": True})
    e = r["carrier"]["exons"]
    assert e["items"] == [] and e["pointers"] == [] and "info" not in e
    assert "2 个基因" in e["line"] and "40/40" in e["line"] and "没有看到拷贝数变化" in e["line"] and "单个外显子" in e["line"]
    assert "FMR1" not in json.dumps(e, ensure_ascii=False)  # a sensitive gene leaks through nothing
    assert r["summary"]["counts"] == before["summary"]["counts"] and r["summary"]["top"] == before["summary"]["top"]
    cnv = next(b for b in r["blind_spots"] if "拷贝数" in b["title"])
    assert "已经从测序深度读过" in cnv["text"] and f"genomemo reads exons {S}" not in cnv["text"]
    assert not any("整段外显子缺失和重复" in s["text"] for s in r["next_steps"])


def test_a_confident_exon_deletion_is_a_counted_hint_never_in_the_top_list_and_a_duplication_only_information(con):
    _screened(con)
    before = build_report(con, S, {"has_cram": True})
    _exon_copies(con, [("CFTR", "chr7", "called", [_seg()]),
                       ("DMD", "chrX", "called", [_seg("duplication", copies=3, first=45, last=50)]),
                       ("GJB2", "chr13", "low_confidence", [_seg(level="weak", first=2, last=2)])])
    r = build_report(con, S, {"has_cram": True, "sex": "female"})
    (item,) = r["carrier"]["exons"]["items"]
    assert item["kind"] == "exon_cnv" and item["confidence"] == "hint" and item["id"] == "exons:CFTR:3-5"
    assert "一份 CFTR 少了第 3-5 个编码外显子" in item["title"] and "携带者的样子" in item["what"]
    assert "MLPA" in item["todo"] and "仅是线索" not in item["title"]
    assert item["id"] not in r["summary"]["top"]
    assert r["summary"]["counts"]["hint"] == before["summary"]["counts"]["hint"] + 1
    assert "2 处只能算线索的变化" in r["carrier"]["exons"]["info"]
    both = report._exons_part(con, S, "female", [])
    assert both["items"][0]["tier"] == "carrier"


def test_no_copy_left_says_it_may_affect_the_person(con):
    _screened(con)
    _exon_copies(con, [("CFTR", "chr7", "called", [_seg(copies=0)])])
    (item,) = build_report(con, S, {"has_cram": True})["carrier"]["exons"]["items"]
    assert "影响你本人" in item["what"] and item["tier"] == "look"


def test_one_event_is_one_item_when_the_structural_variant_leads_already_show_it(con):
    _screened(con)
    _exon_copies(con, [("CFTR", "chr7", "called", [_seg(start=1000, end=5000)])])
    _table(con, "sv_leads", [{"sample": S, "sv_id": "sv9", "chrom": "chr7", "start_pos": 900, "end_pos": 6000, "svtype": "DEL"}])
    got = report._exons_part(con, S, "female", [{"id": "sv_lead:sv9"}])
    assert got["items"] == [] and got["pointers"][0]["to"] == "sv_lead:sv9" and "同一处变化" in got["pointers"][0]["text"]
    other = report._exons_part(con, S, "female", [])  # the SV row exists but is not shown in the leads part
    assert [i["id"] for i in other["items"]] == ["exons:CFTR:3-5"]


def test_the_exon_block_in_english_has_no_chinese(con):
    _screened(con)
    _exon_copies(con, [("CFTR", "chr7", "called", [_seg()]), ("DMD", "chrX", "called", [_seg("duplication", copies=3)]),
                       ("GJB2", "chr13", "called", [_seg(copies=0)])])
    _table(con, "sv_leads", [{"sample": S, "sv_id": "sv9", "chrom": "chr13", "start_pos": 900, "end_pos": 6000, "svtype": "DEL"}])
    with i18n.use_lang("en"):
        got = report._exons_part(con, S, "female", [{"id": "sv_lead:sv9"}])
        cov = {"missing_chroms": [], "has_callable": True, "callable_fraction": 0.999}
        spots = report._blind_spots(cov, sample=S, exons="ok") + report._blind_spots(cov, sample=S, exons="not_run")
    text = json.dumps([got, spots], ensure_ascii=False)
    assert not re.search(r"[一-鿿]", text)
    assert "coding exons 3-5" in text and "MLPA" in text


# --------------------------------------------------------------------------- listed mild alleles


def _mild(**over) -> dict:
    """A findings row as the screen writes it for a listed mild allele (panels/mild_alleles.yaml)."""
    base = finding(gene="GJB2", chrom="chr13", pos=20189473, ref="C", alt="T", rsid="rs72474224", variation_id=17023, stars=3,
                   conditions="Autosomal recessive nonsyndromic hearing loss 1A", moi_source="mild_allele_list",
                   af_gnomad=0.006, af_gnomad_eas=0.08)  # fmt: skip
    return {**base, "mild_allele": "gjb2_v37i", "mild_case": "one_copy", "mild_partner": None, **over}


def test_one_copy_of_a_listed_mild_allele_is_worded_from_the_list_and_not_as_an_ordinary_carrier(con):
    _table(con, "findings", [_mild()])
    r = build_report(con, S)
    assert r["health"]["items"] == []
    (item,) = r["carrier"]["items"]
    assert item["title"] == "GJB2 基因：带一份轻型致病变异 p.Val37Ile" and item["confidence"] == "solid"
    assert "轻型的致病变异" in item["what"] and "带一份不会引起听力损失" in item["what"]
    assert "通常不影响你自己的健康" not in item["what"]  # the general carrier sentence is not used
    assert "PMID 31160754（全文）" in item["sure"] and "摘要" in item["sure"]  # how much of each source was read
    assert "纯音测听" in item["todo"] and item["facts"]["mild_allele"] == "gjb2_v37i"
    with i18n.use_lang("en"):
        (item,) = build_report(con, S)["carrier"]["items"]
    assert item["title"] == "GJB2: one copy of the mild pathogenic variant p.Val37Ile"
    assert "PMID 31160754 (full text)" in item["sure"] and not re.search("[一-鿿]", item["what"] + item["sure"] + item["todo"])


def test_both_copies_of_a_listed_mild_allele_are_a_health_item_that_is_never_certain_and_never_the_classic_disease(con):
    _table(con, "findings", [_mild(tier="look", pattern="biallelic", zygosity="hom", mild_case="two_copies")])
    r = build_report(con, S)
    assert r["carrier"]["items"] == []
    (item,) = r["health"]["items"]
    assert item["title"] == "GJB2 基因：两份拷贝都带有轻型致病变异 p.Val37Ile" and item["confidence"] == "fairly"
    assert "84%" in item["what"] and "17%" in item["what"] and "确认正常" in item["what"]
    assert "符合发病条件" not in item["what"]  # never the sentence for two copies of an ordinary pathogenic variant


def test_a_listed_allele_inside_a_repeat_is_fairly_certain_at_most_and_says_which_caller_it_was_checked_on(con):
    row = _mild(gene="CFTR", chrom="chr7", pos=117548630, ref="T", alt="G", rsid=None, variation_id=178713, stars=2,
                conditions="Cystic fibrosis", mild_allele="cftr_tg12_5t")  # fmt: skip
    _table(con, "findings", [row])
    (item,) = build_report(con, S)["carrier"]["items"]
    assert item["title"] == "CFTR 基因：带一份轻型致病变异 TG12-5T" and item["confidence"] == "fairly"
    assert any("DRAGEN 4.2.7" in c for c in item["caveats"])
    assert "ACMG" in item["what"] and "囊性纤维化的携带者" not in item["what"]


def test_a_listed_allele_beside_another_pathogenic_variant_is_one_item_worded_from_the_list(con):
    own = {"gene": "CFTR", "chrom": "chr7", "rsid": None, "stars": 2, "conditions": "Cystic fibrosis", "tier": "look",
           "pattern": "two_variants_phase_unknown", "n_plp_in_gene": 2, "mild_case": "with_another"}  # fmt: skip
    _table(con, "findings", [
        _mild(**own, pos=117548630, ref="T", alt="TG", variation_id=818605, mild_allele="cftr_tg13_5t"),
        _mild(**own, pos=117559590, ref="ATCT", alt="A", variation_id=7105, mild_allele=None, mild_partner="cftr_tg13_5t",
              moi_source="condition"),
    ])  # fmt: skip
    r = build_report(con, S)
    (item,) = r["health"]["items"]
    assert item["id"] == "finding:CFTR:two" and item["confidence"] == "fairly"
    assert item["title"] == "CFTR 基因：轻型变异 TG13-5T 和另一个致病变异，是否在同一份拷贝上未知"
    assert "78.8" in item["what"] and "581.7" in item["what"] and "相位" in item["what"]
    assert "符合发病条件" not in item["what"]


# --------------------------------------------------------------------------- CFTR's 5T tract counted in the reads

TG12_ROW = {"gene": "CFTR", "chrom": "chr7", "pos": 117548630, "ref": "T", "alt": "G", "rsid": None, "variation_id": 178713,
            "stars": 2, "conditions": "Cystic fibrosis", "mild_allele": "cftr_tg12_5t"}  # fmt: skip


def _tract_row(status="called", alleles=("TG11-T7", "TG12-T7"), listed=(), reasons=(), unlisted_short_t=False) -> dict:
    return {"sample": S, "status": status, "reasons": list(reasons), "alleles": list(alleles) if status == "called" else [],
            "listed": list(listed), "unlisted_short_t": unlisted_short_t if status == "called" else None,
            "n_fragments": 20 if status == "called" else 3}  # fmt: skip


def _tract_table(con, row: dict) -> None:
    con.execute("""CREATE TABLE cftr_tract (sample VARCHAR, status VARCHAR, reasons VARCHAR[], alleles VARCHAR[],
                   listed STRUCT(entry VARCHAR, allele VARCHAR, copies INTEGER)[], unlisted_short_t BOOLEAN,
                   n_fragments INTEGER)""")
    con.execute("INSERT INTO cftr_tract VALUES (?, ?, ?, ?, ?, ?, ?)", [row[k] for k in (
        "sample", "status", "reasons", "alleles", "listed", "unlisted_short_t", "n_fragments")])


def test_no_listed_5t_in_the_reads_is_one_checked_line_that_counts_nothing(con):
    _screened(con)
    before = build_report(con, S, {"has_cram": True})
    _tract_table(con, _tract_row())
    r = build_report(con, S, {"has_cram": True})
    (check,) = r["carrier"]["checks"]
    assert (check["id"], check["state"], check["confidence"]) == ("reads:cftr_tract", "clear", "fairly")
    assert "没有看到清单上的 5T" in check["title"] and "TG11-T7/TG12-T7" in check["what"]
    assert "分不清两个等位基因各在哪一条染色体上" in check["what"] and "不是临床检测" in check["sure"]
    assert "不是携带者" not in check["title"] + check["what"] and "不在清单上" not in check["what"]
    assert r["summary"]["counts"] == before["summary"]["counts"]
    assert not any("cftr-tract" in s["text"] for s in r["next_steps"] + r["blind_spots"])
    with i18n.use_lang("en"):
        (check,) = build_report(con, S, {"has_cram": True})["carrier"]["checks"]
    assert "no listed 5T allele seen in the reads" in check["title"]
    assert not re.search("[一-鿿]", check["title"] + check["what"] + check["sure"] + check["todo"])


def test_a_short_t_tract_outside_the_list_is_said_to_be_seen_and_not_interpreted(con):
    _screened(con)
    _tract_table(con, _tract_row(alleles=("TG10-T5", "TG11-T7"), unlisted_short_t=True))
    (check,) = build_report(con, S)["carrier"]["checks"]
    assert check["state"] == "clear" and "不在清单上" in check["what"] and "这里不解读" in check["what"]


def test_a_count_in_the_reads_without_a_result_is_cannot_tell_in_plain_words(con):
    _screened(con)
    before = build_report(con, S)
    _tract_table(con, _tract_row(status="no_call", reasons=["few_fragments"]))
    r = build_report(con, S)
    (check,) = r["carrier"]["checks"]
    assert (check["state"], check["confidence"]) == ("unknown", "unknown")
    assert "读段太少" in check["what"] and "不是“没有 5T”" in check["what"]
    assert r["summary"]["counts"]["unknown"] == before["summary"]["counts"]["unknown"] + 1


def test_a_listed_5t_in_the_reads_is_carried_by_the_finding_s_own_item(con):
    _screened(con)
    _table(con, "findings", [_mild(**TG12_ROW, mild_evidence="reads", tract_fragments=22, tract_allele_fragments=11,
                                   gq=None, filter=None)])  # fmt: skip
    _tract_table(con, _tract_row(alleles=("TG11-T7", "TG12-T5"),
                                 listed=[{"entry": "cftr_tg12_5t", "allele": "TG12-T5", "copies": 1}]))
    r = build_report(con, S, {"has_cram": True})
    assert r["carrier"].get("checks") in (None, [])  # no second item
    (item,) = r["carrier"]["items"]
    assert item["confidence"] == "fairly"  # never more, whatever the evidence
    assert "22 个片段里有 11 个带它" in item["sure"] and "变异列表（VCF）里没有它的记录" in item["sure"]
    assert any("152 人得到结果" in c for c in item["caveats"]) and not any("DRAGEN 4.2.7" in c for c in item["caveats"])
    assert "确认" not in item["sure"].split("。")[0] and "证实" not in item["sure"]


def test_two_routes_that_agree_are_a_second_reading_never_a_confirmation(con):
    _screened(con)
    _table(con, "findings", [_mild(**TG12_ROW, mild_evidence="vcf+reads", tract_fragments=20, tract_allele_fragments=9)])
    _tract_table(con, _tract_row(alleles=("TG11-T7", "TG12-T5"),
                                 listed=[{"entry": "cftr_tg12_5t", "allele": "TG12-T5", "copies": 1}]))
    (item,) = build_report(con, S)["carrier"]["items"]
    assert item["confidence"] == "fairly" and "不是独立的第二次检测" in item["sure"]
    assert any("DRAGEN 4.2.7" in c and "152 人得到结果" in c for c in item["caveats"])
    with i18n.use_lang("en"):
        (item,) = build_report(con, S)["carrier"]["items"]
    assert "not a second, independent test" in item["sure"] and "confirmed" not in item["sure"]


def test_two_routes_that_differ_are_cannot_tell(con):
    _screened(con)
    _table(con, "findings", [_mild(**TG12_ROW, tier="check", trusted_call=False, mild_evidence="differ",
                                   tract_fragments=20, tract_allele_fragments=0)])  # fmt: skip
    _tract_table(con, _tract_row(alleles=("TG11-T7", "TG11-T7")))
    r = build_report(con, S)
    assert r["carrier"]["items"] == []
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "unknown" and "两者都不采信" in check["what"] and "TG11-T7/TG11-T7" in check["what"]


def test_a_listed_5t_the_screen_has_not_read_yet_asks_for_the_screen_again(con):
    _screened(con)
    _tract_table(con, _tract_row(alleles=("TG11-T7", "TG12-T5"),
                                 listed=[{"entry": "cftr_tg12_5t", "allele": "TG12-T5", "copies": 1}]))
    (check,) = build_report(con, S)["carrier"]["checks"]
    assert check["state"] == "unknown" and "genomemo screen" in check["what"]


def test_the_5t_count_not_run_is_named_only_where_there_are_reads(con):
    _screened(con)
    r = build_report(con, S, {"has_cram": True})
    spot = next(b for b in r["blind_spots"] if "5T" in b["title"])
    assert f"genomemo reads cftr-tract {S}" in spot["text"] and "DRAGEN 4.2.7" in spot["text"]
    assert any("cftr-tract" in s["text"] for s in r["next_steps"])
    assert not any("5T" in b["title"] for b in build_report(con, S)["blind_spots"])


def test_a_panel_stated_semidominant_item_says_where_the_mode_comes_from(con):
    """A semidominant mode stated by a panel is read at the level of a dominant one (screen.py); the item words it
    as semidominant and names the statement, in a gene that also has a recessive disease."""
    _table(con, "gene_moi", [{"gene": "SEMI", "moi_set": ["AD", "AR", "SD"]}])
    _table(con, "findings", [finding(**PANEL, gene="SEMI", moi="SD", tier="act", pattern="semidominant")])
    for lang, words in (("zh", ("一份可能表现为较轻的形式", "这个基因还有按其他方式遗传的病（隐性遗传）",
                                "这种病是[[semidominant|半显性]]遗传的，所以这里按这种遗传方式来读。")),
                        ("en", ("one copy may show as a milder form", "inherited in other ways (recessive)",
                                ("which is inherited [[semidominant|semidominantly]], so it is read here by that mode "
                                 "of inheritance.")))):
        with i18n.use_lang(lang):
            item = build_report(con, S)["health"]["items"][0]
            assert all(w in item["what"] for w in words), item["what"]
