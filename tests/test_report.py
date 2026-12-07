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
    assert "SMN1" in r["carrier"]["empty"] and "做不到" in r["carrier"]["empty"]
    assert any("SMN1 拷贝数" in s["text"] for s in r["next_steps"])


def test_a_read_based_check_shows_even_when_the_screen_has_not_run(con):
    _table(con, "smn", [smn(smn1_copies=1)])
    r = build_report(con, S)
    assert r["carrier"]["status"] == "not_run"
    (check,) = r["carrier"]["checks"]
    assert check["state"] == "carrier" and r["summary"]["counts"]["fairly"] == 1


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


def test_both_read_based_checks_done_leaves_nothing_to_add_in_the_next_steps(con):
    _screened(con)
    _table(con, "smn", [smn()])
    _table(con, "hba", [hba()])
    r = build_report(con, S)
    assert [c["id"] for c in r["carrier"]["checks"]] == ["reads:smn", "reads:hba"]
    assert "两个常见项目" in r["carrier"]["empty"]
    assert not any("SMN1 拷贝数" in s["text"] or "α-地中海贫血的缺失" in s["text"] for s in r["next_steps"])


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
