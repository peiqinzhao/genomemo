"""Plain-language report: one page that says, in plain Chinese, what the results mean.

    build_report(con, sample, sample_info=None) -> dict

Rule-built and deterministic: the same lake gives the same JSON (no timestamps, no network, no
LLM). It only composes what other modules already wrote: `findings`, `pgx_genes`, `pgx_drugs`,
`traits`, `candidates`, `ancestry`, `prs`, `calls` / `callable` and `sources`. Curated wording the lake lacks (glossary, what a
pharmacogene does, Chinese drug names) lives in `panels/plain_language.yaml`.

Rules (the project's core, see CLAUDE.md "How to write the answer")
  missing      a module that has not run for the sample is reported as `not_run`, never as
               "nothing found". An empty group says "在能评估的范围内没有发现" and the blind
               spots are stated next to it.
  confidence   every item gets one of three groups from two levels, each 0..3:
                 genotype  3 direct call / callable reference (trusted quality)
                           2 inferred: star-allele call, multi-site haplotype rule
                           1 partial: phase assumed, PGx gene `incomplete` / `ambiguous` /
                             not effectively phased
                           a pharmacogene called from the reads by another tool (`call_from =
                           'reads'`: CYP2D6, HLA-A, HLA-B) is 2, or 1 when it was passed on with
                           a doubt still open (`call_doubt`); never 3
                           0 low-quality call
                 evidence  3 strong: ClinVar >= 2 stars; CPIC "Strong", or a guideline and an
                             FDA label both asking for a change; trait panel "strong"
                           2 moderate: ClinVar 1 star; any other guideline or FDA label
                           1 limited: FDA PGx association table only, CPIC "Optional", 0 stars
               group = min(genotype, evidence): 3 solid (确定), 2 fairly (比较确定), <= 1 hint
               (仅是线索). `look` findings are capped at fairly. Only `solid` is worded as plain
               fact; the others as a tendency or possibility.
  health       findings tiers act and look; carrier = tier carrier (a het P/LP in a recessive
               gene is carrier status, not a diagnosis). Lower tiers get one line with counts.
  drugs        starts from `pgx_drugs.actionable` (a heuristic, not a judgement). Rows whose text
               says no change is needed ("no need to avoid", "no action is needed") are kept as
               "知道即可", never as something to act on. Rows are grouped by the gene(s) whose
               result is not PharmCAT's default phenotype; genes sharing a recommendation are
               merged (e.g. NUDT15 + TPMT). Default phenotypes (CFTR "ivacaftor non-responsive",
               RYR1/CACNA1S "Uncertain Susceptibility") are never findings. Recommendation text
               is quoted in the original English. An HLA result reads "*15:02 positive / *57:01
               negative": a gene is notable when it carries one of the alleles, and "negative"
               is a typed result (shown as 未见), which exists only when the gene was typed from
               the reads; an untyped gene stays 没能判定. A call from the reads says so, names
               the tool and says it is not a clinical test.
  traits       readings from `traits`; `sensitive` rows are flagged so the page can hide them
               (browser setting `lg.traits.revealSensitive`) and are never in the top list or
               in the main counts.
  top          up to five items, by how much they could matter for a decision: act findings,
               drug genes whose advice is to avoid or drastically change, look findings,
               carrier status, other drug genes, then drug genes that could not be called, then
               candidates of tier lead (never look or lower).
  leads        rows of `candidates` (`genomemo candidates run`): rare variants predicted to damage a
               protein that ClinVar does not classify. Always 仅是线索 (hint), whatever the tier:
               the damage is a prediction and no lab or expert panel has classified the variant.
               At most three items, from tiers lead and look; carrier / check / weak are only
               counted in one line. Each item says the variant is a lead for a clinical
               geneticist, not a diagnosis, and that without matching symptoms in the person or
               the family it usually means little.

  frequency    findings and leads quote the allele's frequency in the closest population that has
               it (WBBC, then gnomAD East Asian, then gnomAD all). When it rests on five or fewer
               observed copies it is worded as that count among N people, never as "1 in N".

  ancestry     the stored result of `genomemo ancestry run`, as up to three sentences, each with its own
               group: the continental share is solid when the top group is above 90% (fairly above
               60%, else hint); the nearest East Asian reference group is fairly at best; the
               position on the Han north-south direction is fairly when the nearest group is a Han
               one, else hint. No sentence names a province. Ancestry is not a health item: it is
               left out of the summary counts and of the top list. A sample that could not be
               estimated (too few assessable sites, no callable regions) reads 无法判断.

  prs          the stored result of `genomemo prs run`, worded by `prs.plain.prs_plain` (shared with the 多基因评分
               page). Every placed score is hint (仅是线索): a percentile among the reference people plus the
               published effect per standard deviation with the cohort it was measured in. Absolute risk
               only from the panel's `context` (lifetime risk by score fifth in the validation study),
               otherwise the item says none is given and why; where that context exists it also says how
               many people in the top fifth did not get the disease. A score that cannot be placed
               (too_few_sites, reference_mismatch, sex_unknown, no_callable) reads 无法判断 with the
               reason; a score for the other sex is listed as not applicable. Like ancestry, polygenic
               scores are left out of the summary counts and the top list.

Text may carry glossary markup `[[key|shown text]]`; the web UI turns it into a <Term>.
"""

from __future__ import annotations

import re
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

from .config import CHROMS, ROOT
from .pgx.parse import DEFAULT_PHENOTYPES
from .queries import _rows, has_table

PANEL_PATH = ROOT / "panels" / "plain_language.yaml"
TRAITS_PANEL_PATH = ROOT / "panels" / "traits.yaml"
GENOME_BP = 3_099_734_149  # GRCh38 primary assembly incl. N gaps, X, Y, MT (same as the summary API)
TOP_N = 5

GROUPS = ("solid", "fairly", "hint")
GROUP_LABEL = {"solid": "确定", "fairly": "比较确定", "hint": "仅是线索", "unknown": "无法判断"}
TIER_ORDER = ["act", "look", "carrier", "info", "review", "check", "weak"]
_DEFAULT_PHENOS = {p.lower() for p in DEFAULT_PHENOTYPES}
# Recommendation texts that PharmCAT's `actionable` heuristic flags but that change nothing.
NO_CHANGE = re.compile(
    r"no need to avoid|no action is (needed|required)|no indication to change|"
    r"no (dose|dosing) (adjustment|change)s? (is|are) (needed|required|necessary)",
    re.IGNORECASE,
)
HIGH_IMPACT = re.compile(r"\bavoid|alternative|contraindicated|10-fold|10% of", re.IGNORECASE)
TERM_RE = re.compile(r"\[\[([a-z0-9_]+)\|([^\]]+)\]\]")

SOURCE_LABEL = {
    ("CPIC", "guideline"): "CPIC 指南",
    ("DPWG", "guideline"): "DPWG 指南",
    ("FDA", "label"): "FDA 药品说明书",
    ("FDA", "pgx_association"): "FDA 药物基因组关联表",
}
SOURCE_ORDER = [("CPIC", "guideline"), ("DPWG", "guideline"), ("FDA", "label"), ("FDA", "pgx_association")]
CLASS_LABEL = {"Strong": "强推荐", "Moderate": "中等推荐", "Optional": "可选"}
PHENO_SHORT = {
    "normal metabolizer": "正常代谢型", "intermediate metabolizer": "中间代谢型",
    "likely intermediate metabolizer": "可能为中间代谢型", "poor metabolizer": "慢代谢型",
    "likely poor metabolizer": "可能为慢代谢型", "rapid metabolizer": "快代谢型",
    "ultrarapid metabolizer": "超快代谢型", "normal function": "功能正常",
    "decreased function": "功能降低", "possible decreased function": "可能功能降低",
    "poor function": "功能很低", "increased function": "功能增强", "indeterminate": "无法确定",
    "uncertain susceptibility": "未发现已知易感变异（默认结果）",
    "malignant hyperthermia susceptibility": "恶性高热易感",
    "ivacaftor non-responsive in cf patients": "无 ivacaftor 适用变异（默认结果）",
    "ivacaftor responsive in cf patients": "有 ivacaftor 适用变异",
    "normal": "正常", "deficient": "缺乏", "variable": "可能正常也可能偏低（要靠酶活性检测确定）",
    "deficient with cnsha": "缺乏，并伴慢性非球形红细胞溶血性贫血",
}  # fmt: skip
SIG_TEXT = {"P": "致病", "LP": "可能致病", "P/LP": "致病或可能致病"}
MOI_TEXT = {"AR": "隐性遗传", "AD": "显性遗传", "SD": "半显性", "XL": "X 连锁", "MT": "线粒体遗传"}
GENERIC_CONDITIONS = {"not provided", "not specified", "inborn genetic diseases", "see cases",
                      "hereditary disease", "none provided"}  # fmt: skip
CHROM_NAME = {"chrX": "X 染色体", "chrY": "Y 染色体", "chrM": "线粒体 DNA"}

NOTICE = (
    "这不是临床检测。结果来自研究级的测序数据和公开数据库，没有经过临床实验室的验证，"
    "不能作为诊断依据。任何可能影响医疗决定的结果，都要先在有资质的临床实验室复核，"
    "再与医生或遗传咨询师讨论；不要据此自行开始、停止或调整任何药物。"
)
ACT_TODO = "带着这份报告咨询医生或遗传咨询师。采取任何措施之前，先请临床实验室用独立的方法复核这个变异。"
LOOK_TODO = ("了解即可，不宜单凭它做医疗决定。如果你或家人有相关症状，或者有生育计划，"
             "可以带着它咨询医生或遗传咨询师。")
DRUG_TODO = ("以后需要用到这些药时，把这一部分给开药的医生看。不要自己开始、停止或调整任何药物；"
             "医生可能会先安排临床检测确认。")
NOT_RUN = "这项分析还没有为这个样本运行，所以这里没有任何结果：这既不是“正常”，也不是“异常”。"


# --------------------------------------------------------------------------- curated text


@lru_cache(maxsize=4)
def _load(path: str, mtime: float) -> dict[str, Any]:
    return yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}


def load_plain_language(path: Path = PANEL_PATH) -> dict[str, Any]:
    """The curated wording (re-read when the file changes)."""
    return _load(str(path), path.stat().st_mtime)


def glossary(path: Path = PANEL_PATH) -> dict[str, dict[str, str]]:
    return dict(load_plain_language(path).get("glossary") or {})


def drug_zh(name: str, drugs: dict[str, str]) -> str | None:
    """Chinese generic name; combinations are translated part by part, or not at all."""
    key = name.strip().lower()
    if key in drugs:
        return drugs[key]
    parts = [p.strip() for p in re.split(r"\s+/\s+|\s+and\s+", key) if p.strip()]
    if len(parts) > 1 and all(p in drugs for p in parts):
        return " / ".join(drugs[p] for p in parts)
    return None


def _traits_order() -> dict[str, tuple[int, int]]:
    """(category position, entry position) from panels/traits.yaml, for a stable order."""
    try:
        panel = _load(str(TRAITS_PANEL_PATH), TRAITS_PANEL_PATH.stat().st_mtime)
    except OSError:
        return {}
    cats = list((panel.get("categories") or {}).keys())
    out = {}
    for i, e in enumerate(panel.get("entries") or []):
        c = e.get("category")
        out[e.get("id")] = (cats.index(c) if c in cats else len(cats), i)
    return out


# --------------------------------------------------------------------------- small helpers


def _group(level: int) -> str:
    return "solid" if level >= 3 else "fairly" if level == 2 else "hint"


def _one_in(x: float) -> str:
    n = 1 / x
    digits = len(str(int(n))) - 2
    rounded = int(round(n, -digits)) if digits > 0 else round(n)
    return f"{rounded:,}"


def _af_text(x: float | None) -> str | None:
    if x is None or x <= 0:
        return None
    if x >= 0.01:
        return f"{x * 100:.1f}%"
    return f"1/{_one_in(x)}"


FEW_OBSERVATIONS = 5  # at or below this many copies seen, a frequency is a count, not a rate


def _freq_sentence(f: dict[str, Any]) -> str:
    """The frequency in the closest population that has the allele. A frequency resting on a
    handful of observed copies is worded as that count ("seen twice among N people"): a "1 in
    45,000" computed from one or two copies reads as far more exact than it is."""
    for col, an_col, pop in (("af_wbbc", "an_wbbc", "中国人群（WBBC）"), ("af_gnomad_eas", "an_gnomad_eas", "东亚人群（gnomAD）"),
                             ("af_gnomad", "an_gnomad", "全球人群（gnomAD）")):  # fmt: skip
        af, an = f.get(col), f.get(an_col)
        t = _af_text(af)
        if not t:
            continue
        copies = round(af * an) if an else None
        if copies is not None and copies <= FEW_OBSERVATIONS:
            return (f"它在{pop}的约 {_round_people(an / 2)} 人中只见到过 {max(copies, 1)} 次："
                    "非常罕见，但次数太少，算不出可靠的[[frequency|人群频率]]。")
        return f"它在{pop}中的[[frequency|人群频率]]约为 {t}。"
    return "人群频率数据库里没有它的记录（非常罕见，或尚未被收录）。"


def _round_people(n: float) -> str:
    """4,480 -> "4,500"; 22,345 -> "22,000": two significant digits, enough for "among N people"."""
    digits = max(len(str(int(n))) - 2, 0)
    return f"{int(round(n, -digits)):,}"


def _with_allele_numbers(con, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Add how many chromosomes each frequency was measured on (`freq`), for `_freq_sentence`."""
    if not rows or not has_table(con, "freq"):
        return rows
    if not {"an_wbbc", "an_eas", "an"} <= {c[0] for c in con.execute("DESCRIBE freq").fetchall()}:
        return rows  # a lake built before the allele numbers were kept: frequencies read as rates
    con.execute("CREATE OR REPLACE TEMP TABLE _report_alleles (chrom VARCHAR, pos BIGINT, ref VARCHAR, alt VARCHAR)")
    con.executemany("INSERT INTO _report_alleles VALUES (?, ?, ?, ?)", [[r["chrom"], r["pos"], r["ref"], r["alt"]] for r in rows])
    numbers = {tuple(x[:4]): x[4:] for x in con.execute(
        "SELECT f.chrom, f.pos, f.ref, f.alt, f.an_wbbc, f.an_eas, f.an FROM freq f "
        "SEMI JOIN _report_alleles a USING (chrom, pos, ref, alt)").fetchall()}  # fmt: skip
    con.execute("DROP TABLE _report_alleles")
    for r in rows:
        an_wbbc, an_eas, an = numbers.get((r["chrom"], r["pos"], r["ref"], r["alt"]), (None, None, None))
        r.update(an_wbbc=an_wbbc, an_gnomad_eas=an_eas, an_gnomad=an)
    return rows


def _condition(raw: str | None, gene: str | None) -> tuple[str | None, list[str]]:
    """Most specific ClinVar condition name, and the full cleaned list."""
    names = [c.strip().replace("_", " ") for c in re.split(r"[|;]", raw or "") if c.strip()]
    keep = [c for c in names if c.lower() not in GENERIC_CONDITIONS]
    specific = [c for c in keep if not (gene and c.lower() == f"{gene.lower()}-related disorder")]
    best = (specific or keep or [None])[0]
    return best, keep


def _terms_in(obj: Any, out: list[str]) -> None:
    if isinstance(obj, str):
        for m in TERM_RE.finditer(obj):
            if m.group(1) not in out:
                out.append(m.group(1))
    elif isinstance(obj, dict):
        for v in obj.values():
            _terms_in(v, out)
    elif isinstance(obj, list):
        for v in obj:
            _terms_in(v, out)


def _module(con, table: str, source: str, sample: str, sources: dict[str, dict]) -> dict[str, Any]:
    n = 0
    if has_table(con, table):
        cols = [r[0] for r in con.execute(f'DESCRIBE "{table}"').fetchall()]
        if "sample" in cols:
            n = con.execute(f'SELECT count(*) FROM "{table}" WHERE sample = ?', [sample]).fetchone()[0]
    src = sources.get(source)
    return {"ran": bool(n) or src is not None, "n_rows": n, "version": (src or {}).get("version")}


def _sp(text: str) -> str:
    """Pad Latin text that sits between Chinese characters with spaces ("没有 X 染色体的")."""
    if not text:
        return text
    return (" " if text[0].isascii() else "") + text + (" " if text[-1].isascii() else "")


def _link(to: str, label: str) -> dict[str, str]:
    return {"to": to, "label": label}


# --------------------------------------------------------------------------- findings


def _finding_item(f: dict[str, Any], n_in_gene: int) -> dict[str, Any]:
    gene = f.get("gene") or "未注明基因"
    tier, pattern = f["tier"], f.get("pattern")
    cond, conds = _condition(f.get("conditions"), f.get("gene"))
    c_of = f"与 {cond} 相关的" if cond else ""
    c_it = cond or "相关疾病"
    sig = SIG_TEXT.get(f.get("sig") or "", "致病")
    stars = int(f.get("stars") or 0)
    trusted = f.get("trusted_call") is not False
    zyg = f.get("zygosity")
    copies = {"het": "一份", "hom": "两份", "hemi": "一份（该区域只有一份拷贝）"}.get(zyg, "")
    moi = [m for m in (f.get("moi") or "").split(",") if m]
    reasons = f.get("reasons") or []

    level = min(3 if trusted else 0, 3 if stars >= 2 else 2 if stars == 1 else 1)
    if tier == "look":
        level = min(level, 2)
    todo = ACT_TODO if tier == "act" else LOOK_TODO
    caveats: list[str] = []

    if tier == "carrier":
        title = f"{gene} 基因：携带者"
        what = (f"你携带一份{c_of}[[pathogenic|{sig}]]变异。这种病是[[recessive|隐性遗传]]的，"
                "两份拷贝都有致病变异才会发病，所以它通常不影响你自己的健康。它和生育有关："
                f"如果伴侣也携带 {gene} 基因的致病变异，每个孩子有 1/4 的概率患病。")
        todo = (f"如有生育计划，可以告诉医生或遗传咨询师，考虑让伴侣做 {gene} 基因的携带者检测。"
                "这个结果本身也需要先在临床实验室确认。")
    elif pattern == "biallelic":
        how = {"hom": "两份拷贝都带有同一个[[pathogenic|致病]]变异",
               "hemi": "只有一份拷贝，而它带有[[pathogenic|致病]]变异"}.get(zyg, "两份拷贝都受影响")
        title = f"{gene} 基因：{'两份拷贝都受影响' if zyg != 'hemi' else '唯一的一份拷贝受影响'}"
        what = (f"你在 {gene} 基因上{how}。{c_it}是[[recessive|隐性遗传]]的，这样的基因型符合发病条件。"
                "这不等于一定已经患病或会发病：是否发病、轻重如何，需要医生结合症状和检查判断。")
        if tier == "look":
            todo = ACT_TODO
    elif pattern == "dominant":
        title = f"{gene} 基因：一份{sig}变异（显性遗传）"
        what = (f"你携带一份 {gene} 基因中被报告为[[pathogenic|{sig}]]的变异。{c_it}是[[dominant|显性遗传]]的，"
                "一份就可能发病；但这类变异的[[penetrance|外显率]]通常不是 100%，是否发病、何时发病和轻重因人而异。")
        if tier == "look":
            why = []
            if f.get("low_penetrance"):
                why.append("ClinVar 标注它为低外显，多数携带者不会发病")
            if stars < 2:
                why.append("这个分类只来自一个提交者")
            if any(r.startswith("population frequency") and "dominant" in r for r in reasons):
                why.append("它在人群中的频率对一种高外显的显性遗传病来说偏高")
            if why:
                what += f"目前的证据还不足以下结论：{'；'.join(why)}。"
    elif pattern == "dominant_or_recessive":
        modes = "、".join(MOI_TEXT.get(m, m) for m in moi) or "多种"
        title = f"{gene} 基因：一份{sig}变异，含义取决于具体疾病"
        what = (f"你携带一份 {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}）。"
                f"这个基因相关的疾病有不同的遗传方式（{modes}）：如果这个变异对应的是[[recessive|隐性遗传]]的疾病，"
                "你只是[[carrier|携带者]]，通常不受影响；如果对应的是一份就可能有影响的类型，可能有较轻的表现。"
                "需要专业人员确认它对应的是哪一种。")
    elif pattern == "semidominant":
        title = f"{gene} 基因：一份{sig}变异（半显性）"
        what = (f"你携带一份 {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}）。这个基因是[[semidominant|半显性]]的："
                "一份可能表现为较轻的形式，两份才是完整的形式。")
    elif pattern == "two_variants_phase_unknown":
        title = f"{gene} 基因：两个{sig}变异，是否在同一份拷贝上未知"
        what = (f"你在 {gene} 基因中有 {n_in_gene} 个被报告为[[pathogenic|{sig}]]的变异。{c_it}是[[recessive|隐性遗传]]的："
                "如果这些变异分别在两份拷贝上，就符合发病条件；如果在同一份拷贝上，你只是[[carrier|携带者]]。"
                "这份数据分不清是哪一种（[[phase|相位]]未知）。")
        todo = "咨询医生或遗传咨询师。检测父母，或用能读出相位的测序方法，可以分清这两种情况。"
    elif tier == "act" and f.get("acmg_rule_met"):
        title = f"{gene} 基因：符合 ACMG 主动报告条件的{sig}变异"
        what = (f"你携带{copies} {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}），"
                "符合[[acmg_sf|ACMG 主动报告基因]]对这个基因的报告条件。")
    else:
        title = f"{gene} 基因：一份{sig}变异，遗传方式未知"
        what = (f"你携带{copies} {gene} 基因中被报告为[[pathogenic|{sig}]]的变异（{c_it}）。"
                "这个基因没有经过整理的遗传方式，所以无法判断它对你意味着什么。")
    if f.get("in_acmg_sf") and tier == "act":
        what += f" {gene} 在[[acmg_sf|ACMG 主动报告基因]]名单上，意味着有明确的预防或监测手段。"
    if f.get("moi_source") == "gene" and tier in ("act", "look"):
        caveats.append("这个基因的遗传方式是按基因的全部记录判断的，没能确认这个变异对应的具体疾病。")

    gk = "这个变异是直接测到的，检测质量达标" if trusted else "这个变异的检测质量不足，需要复核"
    if stars >= 3:
        ev = f"[[clinvar|ClinVar]] 中由专家组审核认定它{sig}（{stars} [[stars|星]]）"
    elif stars == 2:
        ev = f"[[clinvar|ClinVar]] 中多个来源一致认为它{sig}（2 [[stars|星]]）"
    elif stars == 1:
        ev = "[[clinvar|ClinVar]] 中只有一个来源给出这个分类（1 [[stars|星]]）"
    else:
        ev = "[[clinvar|ClinVar]] 中这个分类没有说明依据（0 [[stars|星]]）"
    variant = f"{f['chrom']}:{f['pos']} {f['ref']}>{f['alt']}"
    q = f"/variant?chrom={f['chrom']}&pos={f['pos']}&ref={f['ref']}&alt={f['alt']}"
    return {
        "id": f"finding:{gene}:{variant}" if pattern != "two_variants_phase_unknown" else f"finding:{gene}:two",
        "kind": "finding",
        "section": "carrier" if tier == "carrier" else "health",
        "tier": tier,
        "title": title,
        "what": what,
        "sure": f"{gk}；{ev}。{_freq_sentence(f)}",
        "confidence": _group(level),
        "todo": todo,
        "caveats": caveats,
        "sensitive": False,
        "facts": {
            "gene": f.get("gene"), "condition": cond, "conditions": conds, "copies": copies or None,
            "sig": f.get("sig"), "stars": stars, "rsid": f.get("rsid"), "variant": variant,
        },
        "links": [_link(f"/findings#tier-{tier}", "临床发现页"),
                  *([_link(f"/gene/{f['gene']}", f"{f['gene']} 基因页")] if f.get("gene") else []),
                  _link(q, "位点详情")],
    }  # fmt: skip


def _findings_part(con, sample: str, module: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {"health": {"status": "not_run"}, "carrier": {"status": "not_run"},
                           "lower": {"status": "not_run"}}  # fmt: skip
    if not module["ran"]:
        for part in out.values():
            part["text"] = NOT_RUN
            part["command"] = f"uv run genomemo screen -s {sample}"
        return out
    rows = _rows(con, "SELECT * FROM findings WHERE sample = ?", [sample]) if module["n_rows"] else []
    rows = _with_allele_numbers(con, rows)
    rows = [r for r in rows if r.get("tier")]
    rows.sort(key=lambda r: (TIER_ORDER.index(r["tier"]) if r["tier"] in TIER_ORDER else 99,
                             -(r.get("stars") or 0), r.get("gene") or "", CHROMS.index(r["chrom"])
                             if r.get("chrom") in CHROMS else 99, r.get("pos") or 0))  # fmt: skip
    per_gene: dict[str, int] = {}
    for r in rows:
        if r["tier"] in ("act", "look", "carrier"):
            per_gene[r.get("gene") or ""] = per_gene.get(r.get("gene") or "", 0) + 1
    health, carrier, seen = [], [], set()
    for r in rows:
        if r["tier"] not in ("act", "look", "carrier"):
            continue
        item = _finding_item(r, r.get("n_plp_in_gene") or per_gene.get(r.get("gene") or "", 1))
        if item["id"] in seen:
            continue
        seen.add(item["id"])
        (carrier if r["tier"] == "carrier" else health).append(item)
    scope = ("这里只覆盖 [[clinvar|ClinVar]] 已收录、而且位于[[callable|可评估区域]]内的变异。"
             "ClinVar 还没有收录的新变异，以及这份数据看不到的类型（见“这份数据回答不了什么”），都不在其中。")
    out["health"] = {
        "status": "ok", "items": health, "scope": scope,
        "empty": "在能评估的范围内，没有发现需要与医生讨论或值得留意的致病变异。这不等于没有风险。",
    }
    out["carrier"] = {
        "status": "ok", "items": carrier, "scope": scope,
        "empty": ("在能评估的范围内，没有发现隐性遗传病的致病变异。很多常见的携带者检测项目"
                  "（例如脊髓性肌萎缩症 SMN1、α-地中海贫血的大片段缺失）需要看拷贝数，这份数据做不到。"),
    }
    counts = {t: sum(r["tier"] == t for r in rows) for t in ("info", "review", "check", "weak")}
    parts = []
    if counts["info"]:
        parts.append(f"{counts['info']} 条常见的风险、保护或药物反应位点（单个影响通常很小）")
    if counts["review"]:
        parts.append(f"{counts['review']} 条证据有争议或在人群中太常见的条目")
    if counts["check"]:
        parts.append(f"{counts['check']} 条检测质量不足、需要复核才能解读的条目")
    if counts["weak"]:
        parts.append(f"{counts['weak']} 条证据薄弱（0 [[stars|星]]）的条目")
    text = ("临床筛查还列出了 " + "，".join(parts) + "。它们单个的意义很小或还不可靠，所以这里不逐条列出。"
            if parts else "临床筛查没有其他级别的条目。")
    labels = {"info": "风险与药物反应位点", "review": "证据有争议", "check": "检测质量待确认", "weak": "证据薄弱"}
    out["lower"] = {"status": "ok", "counts": counts, "text": text,
                    "links": [_link(f"/findings#tier-{t}", labels[t]) for t in counts if counts[t]]}
    return out


# --------------------------------------------------------------------------- leads beyond ClinVar

LEADS_TOP_N = 3
LEAD_TODO = ("不需要因此做任何事。如果你或家人有与这些疾病相符的症状，或者正在做遗传咨询，可以把这一条给"
             "临床遗传科医生看；在那之前不要据此下任何结论。")
LOF_EFFECT = {
    "stop_gained": "会让蛋白质在中途提前终止", "frameshift": "会打乱其后的遗传密码（移码）",
    "splice_acceptor": "破坏了外显子边界上的剪接位点", "splice_donor": "破坏了外显子边界上的剪接位点",
    "start_lost": "破坏了蛋白质的起始密码子",
}  # fmt: skip
LEAD_CAVEATS = (  # (reason code prefix, plain wording); one line per prefix found in reasons[]
    ("nmd_escape", "变异靠近基因的末端，细胞可能仍然能做出大部分蛋白质，影响可能比预测的小。"),
    ("late_truncation", "变异靠近基因的末端，细胞可能仍然能做出大部分蛋白质，影响可能比预测的小。"),
    ("lof_non_canonical_only", "它只在这个基因的次要版本（转录本）上造成截断，主要版本不受影响。"),
    ("start_lost", "它破坏的是起始密码子；细胞有时会从下游另一个位置开始，影响可能比预测的小。"),
    ("gnomad_homozygotes", "人群数据库里有人两份拷贝都带有它，说明它未必致病。"),
    ("gnomad_site_filtered", "人群数据库认为这个位置的检测容易出错。"),
    ("pseudogene_or_cnv_gene", "这个基因有几乎相同的“复制品”或常见的拷贝数变化，短读长测序在这里容易出错。"),
    ("clinvar_benign_no_criteria", "[[clinvar|ClinVar]] 中有人把它报为良性，但没有说明依据。"),
    ("lof_constrained_gene", "支持“少一份就可能致病”的主要是人群统计（这个基因的失效变异在人群中明显偏少），而不是病例证据。"),
    ("clingen_hi_little_or_no_evidence", "ClinGen 评估过这个基因：少一份正常拷贝就致病的证据很少或没有。"),
)  # fmt: skip


def _lead_item(c: dict[str, Any]) -> dict[str, Any]:
    gene = c.get("gene") or "未注明基因"
    pattern, reasons = c.get("pattern"), c.get("reasons") or []
    terms = set((c.get("consequence") or "").split("&"))
    lof = c.get("kind") == "lof"
    if lof:
        effect = next((LOF_EFFECT[t] for t in LOF_EFFECT if t in terms), "预计会使这一份基因失去功能")
        effect = f"{effect}，预计会使这一份基因失去功能" if "失去功能" not in effect else effect
        short = "可能使基因失效"
    else:
        score = c.get("am_score")
        effect = ("会改变蛋白质中的一个氨基酸，[[alphamissense|AlphaMissense]] 预测这种改变可能有害"
                  + (f"（打分 {score:.2f}，满分 1）" if isinstance(score, (int, float)) else ""))
        short = "预测有害"
    diseases = c.get("diseases") or []
    n_dis = c.get("n_diseases") or len(diseases)
    dis = diseases[0] if diseases else None
    dis_text = (f"{dis}" + (f" 等 {n_dis} 种疾病" if n_dis > 1 else "")) if dis else "已知的遗传病"
    moi = [m for m in (c.get("moi") or "").split(",") if m]
    moi_text = "、".join(MOI_TEXT.get(m, m) for m in moi)
    sig = c.get("clinvar_sig")
    cv = ("[[clinvar|ClinVar]] 中有人提交过它，结论是[[vus|意义不明]]" if sig == "VUS"
          else "[[clinvar|ClinVar]] 中对它的分类有分歧" if sig == "conflicting"
          else "[[clinvar|ClinVar]] 中没有它的致病分类")  # fmt: skip
    copies = {"het": "一份", "hom": "两份", "hemi": "一份（该区域只有一份拷贝）", "het_alt": "一份"}.get(
        c.get("zygosity") or "", "")

    if pattern == "biallelic":
        title = f"{gene} 基因：两份拷贝都带有{short}的罕见变异"
        mean = ("这种病是[[recessive|隐性遗传]]的，两份拷贝都受影响符合发病的条件，前提是预测正确。")
    elif pattern == "two_hits_phase_unknown":
        title = f"{gene} 基因：两个{short}的罕见变异，是否在同一份拷贝上未知"
        mean = ("这种病是[[recessive|隐性遗传]]的：如果两个变异分别在两份拷贝上，就符合发病条件；如果在同一份拷贝上，"
                "你只是[[carrier|携带者]]。这份数据分不清是哪一种（[[phase|相位]]未知）。")
        if "second_hit_is_clinvar_plp" in reasons:
            mean += "另一个变异是 ClinVar 已收录的致病变异，见临床筛查的结果。"
    elif pattern == "dominant_or_carrier":
        title = f"{gene} 基因：一个{short}的罕见变异，含义取决于具体疾病"
        mean = ("这个基因相关的疾病有[[dominant|显性]]和[[recessive|隐性]]两种遗传方式：如果对应的是隐性的那种，"
                "你只是[[carrier|携带者]]，通常不受影响。")
    else:
        title = f"{gene} 基因：一个{short}的罕见变异"
        if lof and "lof_mechanism_established" in reasons:
            mean = "已知这个基因少一份正常拷贝就可能致病，所以这类变异值得专业人员看一看。"
        elif lof:
            mean = "有一些证据表明这个基因少一份正常拷贝可能致病，但还没有定论。"
        else:
            mean = "单个氨基酸的改变是否致病，计算机预测的准确度有限。"
    what = (f"你携带{copies} {gene} 基因中的一个罕见变异，它{effect}。{gene} 与{_sp(dis_text)}有关"
            + (f"（{moi_text}）" if moi_text else "") + f"。{cv}，所以“有害”只是预测，"
            f"没有实验室或专家给它下过结论。{mean}如果你和家人都没有相关的症状，这条线索的实际意义通常很小。")
    trusted = c.get("trusted_call") is not False
    gk = "这个变异是直接测到的，检测质量达标" if trusted else "这个变异的检测质量不足，需要复核"
    caveats: list[str] = []
    for prefix, text in LEAD_CAVEATS:
        if any(r == prefix or r.startswith(prefix + ":") for r in reasons) and text not in caveats:
            caveats.append(text)
    variant = f"{c['chrom']}:{c['pos']} {c['ref']}>{c['alt']}"
    q = f"/variant?chrom={c['chrom']}&pos={c['pos']}&ref={c['ref']}&alt={c['alt']}"
    return {
        "id": f"candidate:{gene}:{variant}",
        "kind": "candidate",
        "section": "leads",
        "tier": c.get("tier"),
        "title": title,
        "what": what,
        "sure": f"{gk}；但它是否有害只是计算机预测，所以只算[[confidence_hint|线索]]。{_freq_sentence(c)}",
        "confidence": "hint",
        "todo": LEAD_TODO,
        "caveats": caveats,
        "sensitive": False,
        "facts": {"gene": c.get("gene"), "condition": dis, "variant": variant, "rsid": c.get("rsid"),
                  "consequence": c.get("consequence"), "copies": copies or None, "clinvar_sig": sig},
        "links": [_link("/leads", "罕见变异线索页"),
                  *([_link(f"/gene/{c['gene']}", f"{c['gene']} 基因页")] if c.get("gene") else []),
                  _link(q, "位点详情")],
    }  # fmt: skip


def _leads_part(con, sample: str, module: dict[str, Any]) -> dict[str, Any]:
    if not module["ran"]:
        return {"status": "not_run", "text": NOT_RUN, "command": f"uv run genomemo candidates run {sample}"}
    rows = _rows(con, "SELECT * FROM candidates WHERE sample = ?", [sample]) if module["n_rows"] else []
    rows = _with_allele_numbers(con, rows)
    order = ["lead", "look", "carrier", "check", "weak"]
    rows.sort(key=lambda r: (order.index(r["tier"]) if r.get("tier") in order else 99, r.get("kind") != "lof",
                             r.get("af_max") or 0, r.get("gene") or "", r.get("pos") or 0))  # fmt: skip
    counts = {t: sum(r.get("tier") == t for r in rows) for t in order}
    shown = [r for r in rows if r.get("tier") in ("lead", "look")]
    items = [_lead_item(r) for r in shown[:LEADS_TOP_N]]
    parts = []
    if counts["lead"] + counts["look"] > len(items):
        parts.append(f"另有 {counts['lead'] + counts['look'] - len(items)} 条同类线索")
    if counts["carrier"]:
        parts.append(f"{counts['carrier']} 条只是隐性遗传病的[[carrier|携带者]]状态")
    if counts["check"]:
        parts.append(f"{counts['check']} 条检测质量不足、需要复核")
    if counts["weak"]:
        parts.append(f"{counts['weak']} 条证据薄弱")
    rest = ("此外还有 " + "，".join(parts) + "，见罕见变异线索页。") if parts else ""
    return {
        "status": "ok", "items": items, "counts": counts, "total": len(rows), "rest": rest,
        "intro": ("[[clinvar|ClinVar]] 只收录已经被报道过的变异。这一节按计算机预测，补充列出 ClinVar 没有判定为致病、"
                  "但可能使蛋白质失去功能的罕见变异，而且只看已知与疾病有关的基因。它们是线索，不是诊断："
                  "健康人通常也会带有几个这样的变异。"),
        "scope": ("只看了[[callable|可评估区域]]内的小变异，以及“使基因失效”和 AlphaMissense 认为有害的错义变异两类；"
                  "影响基因调控、不改变读码的插入缺失和大片段变化都不在其中。"),
        "empty": "在能评估的范围内，没有找到值得留意的这类线索。这不等于没有风险。",
        "links": [_link("/leads", "罕见变异线索页")],
    }  # fmt: skip


# --------------------------------------------------------------------------- ancestry

ANCESTRY_GROUP_ZH = {"AFR": "非洲", "AMR": "美洲（混合血统）", "EAS": "东亚", "EUR": "欧洲", "SAS": "南亚"}
ANCESTRY_POP_ZH = {"CHB": "北京汉族", "CHS": "南方汉族", "CDX": "云南西双版纳傣族", "JPT": "东京日本人",
                   "KHV": "越南胡志明市京族"}  # fmt: skip
ANCESTRY_REGION_ZH = {"north": "北方", "central": "中部", "south": "南方", "lingnan": "岭南"}
ANCESTRY_HAN = ("CHB", "CHS")
ANCESTRY_NO_PROVINCE = ("这项分析说不出具体的省份或城市：汉族内部的差别主要是一条从北到南的渐变，"
                        "相邻省份的人群在遗传上大量重叠。")  # fmt: skip


def _pct(x: float, digits: int = 1) -> str:
    return f"{100 * x:.{digits}f}".rstrip("0").rstrip(".") + "%"


def ancestry_plain(a: dict[str, Any]) -> dict[str, Any]:
    """Plain-Chinese sentences for a result of `ancestry.run.summarise` (rules in the module docstring).

    Used by the report and by the 祖源 page, so both say the same thing.
    """
    if not a.get("available"):
        if a.get("reason") == "reference_missing":
            return {"status": "not_run", "text": "祖源分析的参考数据还没有建立，所以没有结果。",
                    "command": "uv run genomemo fetch 1000g && uv run genomemo fetch wbbc && uv run genomemo ancestry build"}  # fmt: skip
        return {"status": "not_run", "text": NOT_RUN, "command": f"uv run genomemo ancestry run {a['sample']}"}
    used = f"{a['n_assessed']:,} / {a['n_panel']:,}"
    if a["status"] != "ok":
        why = ("这个样本没有[[callable|可评估区域]]的信息。只看它携带的变异会让每一项估计都出现偏差，所以没有给出结果。"
               if a["status"] == "no_callable" else
               f"基因型确定的位点太少（{used}），不足以给出可靠的估计。")  # fmt: skip
        return {"status": "unknown", "text": why + "这是“无法判断”，不是一个结果。", "lines": []}
    lines: list[dict[str, Any]] = []
    cont = a["continental"]
    shares = cont["shares"]
    top = cont["top_group"]
    top_share = shares[top]
    others = sorted(((k, v) for k, v in shares.items() if k != top and v >= 0.05), key=lambda kv: -kv[1])
    if top_share >= 0.9:
        text = f"在五个大洲级别的参考人群里，这份基因组约 {_pct(top_share)} 与{ANCESTRY_GROUP_ZH[top]}人群一致。"
        ref = cont.get("reference_like_you")
        if ref and top_share < 0.9995:
            text += (f"剩下的一点不代表有其他血统：{ANCESTRY_POP_ZH[ref['population']]}的参考个体用同样的方法，"
                     f"得到的也是 {_pct(ref['p05'])} 到 {_pct(ref['p95'])}。")  # fmt: skip
        level = 3
    else:
        rest = "、".join(f"{ANCESTRY_GROUP_ZH[k]} {_pct(v, 0)}" for k, v in others)
        text = (f"在五个大洲级别的参考人群里，占比最高的是{ANCESTRY_GROUP_ZH[top]}（约 {_pct(top_share, 0)}）"
                + (f"，其余为{rest}" if rest else "") + "。这样的组合可能来自混合的祖先，也可能来自参考人群里没有的群体。")  # fmt: skip
        level = 2 if top_share >= 0.6 else 1
    lines.append({"id": "continental", "title": "大洲级别", "text": text, "confidence": _group(level)})
    ea = a.get("east_asia")
    if ea is None:
        lines.append({"id": "east_asia", "title": "东亚内部", "confidence": "unknown",
                      "text": "东亚内部的比较和汉族南北位置只对以东亚血统为主的基因组有意义，这里没有计算。"})  # fmt: skip
        return {"status": "ok", "lines": lines, "limits": ANCESTRY_NO_PROVINCE, "used": used}
    near, second = ea["nearest_pop"], ea["second_pop"]
    text = f"在五个东亚参考人群里，最接近{ANCESTRY_POP_ZH[near]}，其次是{ANCESTRY_POP_ZH[second]}。"
    correct = (a.get("validation") or {}).get("nearest_pop_correct") or {}
    if near in ANCESTRY_HAN and correct.get("CHB") is not None and correct.get("CHS") is not None:
        text += (f"北京汉族和南方汉族这两组参考人群本身有重叠：把参考个体当作新样本来判断时，北京汉族有 "
                 f"{_pct(correct['CHB'], 0)} 判回本组，南方汉族有 {_pct(correct['CHS'], 0)}。")  # fmt: skip
        if near == "CHB":
            text += "“北京汉族”指在北京采样的一组人，他们在南北方向上分布很宽，所以最接近这一组不等于祖籍在北京。"
    lines.append({"id": "east_asia", "title": "东亚内部", "text": text, "confidence": _group(2)})
    cline = a["han_cline"]
    if "between" in cline:
        upper, lower = cline["between"]
        text = (f"在汉族内部的南北方向上，位置落在“{ANCESTRY_REGION_ZH[upper]}”和“{ANCESTRY_REGION_ZH[lower]}”"
                f"两个参考标记之间，更靠近“{ANCESTRY_REGION_ZH[cline['nearer']]}”。")  # fmt: skip
    elif cline["at_or_beyond"] == "north":
        text = "在汉族内部的南北方向上，位置在最北的参考标记“北方”附近或更偏北。"
    elif cline["zone"] == "lingnan":
        text = "在汉族内部的南北方向上，位置在最南的参考标记“岭南”附近。"
    else:
        text = "在汉族内部的南北方向上，位置比最南的参考标记“岭南”还要明显偏南。"
    if near in ANCESTRY_HAN:
        text += "父母来自不同地区的人会落在两地之间，所以这是一个大致方向，不是籍贯。"
        level = 2
    else:
        text += "这条方向是用汉族数据定义的；这份基因组最接近的并不是汉族参考人群，所以这个位置只能当作线索。"
        level = 1
    lines.append({"id": "han_cline", "title": "汉族南北方向", "text": text, "confidence": _group(level)})
    return {"status": "ok", "lines": lines, "limits": ANCESTRY_NO_PROVINCE, "used": used}


def _ancestry_part(con, sample: str) -> dict[str, Any]:
    try:
        from .ancestry.run import summarise
    except ModuleNotFoundError:  # numpy missing: the module is optional
        return {"status": "not_run", "text": NOT_RUN, "command": f"uv run genomemo ancestry run {sample}"}
    out = ancestry_plain(summarise(con, sample))
    out["links"] = [_link("/ancestry", "祖源页")]
    return out


def _prs_part(con, sample: str) -> dict[str, Any]:
    try:
        from .prs.plain import prs_plain
        from .prs.run import summarise
    except ModuleNotFoundError:  # numpy / polars missing: the module is optional
        return {"status": "not_run", "text": NOT_RUN, "command": f"uv run genomemo prs run {sample}"}
    out = prs_plain(summarise(con, sample))
    out["links"] = [_link("/prs", "多基因评分页")]
    return out


# --------------------------------------------------------------------------- pharmacogenomics


def _is_ref_hap(h: str | None) -> bool:
    if not h:
        return False
    s = h.strip()
    return bool(re.fullmatch(r"\*1|Reference", s, re.IGNORECASE)) or (
        "reference" in s.lower() and "variant" not in s.lower())


def _phenos(g: dict[str, Any]) -> list[str]:
    return [p.strip() for p in (g.get("phenotype") or "").split(" / ") if p.strip()]


HLA_PHENO = re.compile(r"\*(\d+:\d+) (positive|negative)$")


def _hla_negative(p: str) -> bool:
    m = HLA_PHENO.match(p)
    return bool(m and m.group(2) == "negative")


def _pheno_short(p: str) -> str:
    m = HLA_PHENO.match(p)
    if m:
        return f"{'携带' if m.group(2) == 'positive' else '未见'} *{m.group(1)}"
    return PHENO_SHORT.get(p.lower(), p)


def _from_reads(g: dict[str, Any]) -> bool:
    return g.get("call_from") == "reads"


def _tool_short(g: dict[str, Any]) -> str:
    """"T1K 1.0.10 with IPD-IMGT/HLA 3.66.0 (genomemo reads hla)" -> "T1K 1.0.10"."""
    return " ".join((g.get("call_tool") or "").split()[:2]) or "专门工具"


def _gene_kind(g: dict[str, Any]) -> str:
    if g.get("status") == "not_called":
        return "uncalled"
    ph = _phenos(g)
    if ph:
        return "typical" if all(p.lower() in _DEFAULT_PHENOS or _hla_negative(p) for p in ph) else "notable"
    h1, h2 = g.get("haplotype1"), g.get("haplotype2")
    if h1 and h2:
        return "typical" if _is_ref_hap(h1) and _is_ref_hap(h2) else "notable"
    return "notable" if g.get("status") == "ambiguous" else "typical"


def _gene_genotype_level(g: dict[str, Any]) -> int:
    if g.get("status") in ("incomplete", "ambiguous"):
        return 1
    if _from_reads(g):
        return 1 if g.get("call_doubt") else 2
    if (g.get("n_positions") or 0) == 1:
        return 3
    if g.get("effectively_phased") is False and not g.get("phased"):
        return 1
    return 2


def _pheno_text(g: dict[str, Any], info: dict[str, Any], generic: dict[str, str]) -> tuple[str, str]:
    """(short label, plain sentence) for a gene's result."""
    ph = sorted(_phenos(g), key=_hla_negative)  # what is carried first
    if ph:
        texts = [(info.get("phenotypes") or {}).get(p) or generic.get(p) for p in ph]
        short = " / ".join(_pheno_short(p) for p in ph)
        sentence = " ".join(t for t in texts if t) or f"PharmCAT 给出的结果是“{g.get('phenotype')}”。"
        return short, sentence
    n_var = sum(1 for h in (g.get("haplotype1"), g.get("haplotype2")) if h and not _is_ref_hap(h))
    text = (info.get("genotypes") or {}).get(n_var)
    short = {0: "未发现变异型", 1: "带有一份变异型", 2: "带有两份变异型"}.get(n_var, "")
    return short, text or f"PharmCAT 判定的基因型是 {g.get('diplotype') or '—'}。"


def _not_called_reason(g: dict[str, Any], chroms_with_data: set[str] | None) -> str:
    raw = g.get("not_called_reason") or ""
    gene = g.get("gene") or ""
    chrom = g.get("chrom") or ("chrM" if gene.startswith("MT-") else None)
    if raw.startswith("PharmCAT does not call CYP2D6"):
        return ("CYP2D6 常有整个基因缺失或重复，旁边还有一个非常相似的[[pseudogene|假基因]]，"
                "需要原始测序数据和专门工具才能判定。")
    if raw.startswith("HLA types cannot be called"):
        return "[[hla|HLA 分型]]需要专门的工具从原始测序数据判定，这份数据（小变异列表）做不到。"
    if raw.startswith("CYP2D6 from the reads"):
        return ("已经用专门工具从原始测序读段判定过 CYP2D6，但结果不够可靠（有几种可能、把握不足，或得不出结果），"
                "所以没有采用。这不代表正常，只能算“不知道”。")
    if raw.startswith("HLA typing from the reads"):
        return (f"已经用专门工具从原始测序读段做过 [[hla|HLA 分型]]，但 {gene} 的结果把握不足，没有采用。"
                "是否携带与用药有关的类型仍然未知，不能当作没有。")
    no_data = chroms_with_data is not None and chrom and chrom not in chroms_with_data
    where = CHROM_NAME.get(chrom or "", f"{(chrom or '').replace('chr', '')} 号染色体")
    if raw.startswith("PharmCAT takes MT-RNR1"):
        extra = "；何况这份数据里没有线粒体 DNA" if no_data else ""
        return f"MT-RNR1 在线粒体 DNA 上，用药分析工具不从这类数据判定它，需要单独检测{extra}。"
    if no_data:
        return f"这份数据里没有{_sp(where)}的数据，{gene} 所在的位置完全不知道。"
    if raw.startswith("all ") and "defining positions missing" in raw:
        return f"判定 {gene} 所需的位点都不在[[callable|可评估区域]]内。"
    return "用药分析工具没能为这个基因得到结果。"


def _row_kind(r: dict[str, Any]) -> str | None:
    if not r.get("matched"):
        return None
    if r.get("actionable") is None:
        return "calc"
    if r.get("actionable"):
        return "fyi" if NO_CHANGE.search(r.get("recommendation") or "") else "change"
    return None


def _evidence_level(rows: list[dict[str, Any]]) -> int:
    act = [r for r in rows if r["kind"] in ("change", "calc")]
    if any(r["source"] == "CPIC" and r.get("classification") == "Strong" for r in act):
        return 3
    by_drug: dict[str, set[str]] = {}
    for r in act:
        by_drug.setdefault(r["drug"], set()).add(r.get("source_type") or "")
    if any({"guideline", "label"} <= s for s in by_drug.values()):
        return 3
    if any(r.get("source_type") in ("guideline", "label") and r.get("classification") != "Optional" for r in act):
        return 2
    return 1


def _drug_row(r: dict[str, Any], kind: str) -> dict[str, Any]:
    key = (r.get("source"), r.get("source_type"))
    text = r.get("recommendation")
    if kind == "calc" and not text:
        text = None
    return {
        "source": r.get("source"), "source_type": r.get("source_type"),
        "source_label": SOURCE_LABEL.get(key, " ".join(x for x in key if x)),
        "classification": r.get("classification"),
        "classification_label": CLASS_LABEL.get(r.get("classification") or ""),
        "kind": kind, "text": text, "url": r.get("url"),
        "uncalled_genes": list(r.get("uncalled_genes") or []),
    }  # fmt: skip


def _pgx_part(con, sample: str, module: dict[str, Any], pl: dict[str, Any],
              chroms_with_data: set[str] | None) -> dict[str, Any]:  # fmt: skip
    if not module["ran"] or not module["n_rows"]:
        return {"status": "not_run", "text": NOT_RUN, "command": f"uv run genomemo pgx run {sample}"}
    gene_info: dict[str, Any] = pl.get("pgx_genes") or {}
    generic: dict[str, str] = pl.get("phenotype_generic") or {}
    drug_names: dict[str, str] = {k.lower(): v for k, v in (pl.get("drugs") or {}).items()}
    genes = _rows(con, "SELECT * FROM pgx_genes WHERE sample = ?", [sample])
    genes.sort(key=lambda g: g.get("gene") or "")
    by_gene = {g["gene"]: g for g in genes}
    kind = {g["gene"]: _gene_kind(g) for g in genes}
    notable = {g for g, k in kind.items() if k == "notable"}
    drug_rows = _rows(con, "SELECT * FROM pgx_drugs WHERE sample = ?", [sample]) if has_table(con, "pgx_drugs") else []

    # Attach each relevant recommendation to the non-default gene(s) it depends on.
    attached: list[tuple[list[str], dict[str, Any]]] = []
    for r in drug_rows:
        k = _row_kind(r)
        if not k:
            continue
        rg = list(r.get("genes") or [])
        target = [g for g in rg if g in notable]
        if not target:
            if k != "change":
                continue
            target = [g for g in rg if kind.get(g) != "uncalled"] or rg
        if not target:
            continue
        attached.append((sorted(target), {**r, "kind": k}))

    parent = {g: g for g in by_gene}
    for target, _ in attached:
        for g in target:
            parent.setdefault(g, g)

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for target, _ in attached:
        for g in target[1:]:
            ra, rb = find(target[0]), find(g)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    comps: dict[str, list[dict[str, Any]]] = {}
    comp_genes: dict[str, set[str]] = {}
    for target, r in attached:
        root = find(target[0])
        comps.setdefault(root, []).append(r)
        comp_genes.setdefault(root, set()).update(target)

    items, no_change = [], []
    covered: set[str] = set()
    for root in sorted(comps):
        rows = comps[root]
        members = sorted(g for g in comp_genes[root] if g in by_gene)
        covered |= set(members)
        if not any(r["kind"] in ("change", "calc") for r in rows):
            for g in members:
                no_change.append(_no_change_gene(by_gene[g], gene_info, generic, rows, drug_names))
            continue
        items.append(_drug_item(members, rows, by_gene, gene_info, generic, drug_names))
    for g in sorted(notable - covered):
        no_change.append(_no_change_gene(by_gene[g], gene_info, generic, [], drug_names))
    conf_order = {"solid": 0, "fairly": 1, "hint": 2}
    items.sort(key=lambda i: (i["impact"] != "high", conf_order[i["confidence"]], -i["evidence_level"], i["id"]))

    typical = [g for g in genes if kind[g["gene"]] == "typical"]
    incomplete = [g["gene"] for g in typical if g.get("status") in ("incomplete", "ambiguous")]
    defaults = [g["gene"] for g in typical if any(p.lower() in _DEFAULT_PHENOS and p.lower() not in (
        "normal metabolizer", "normal function", "normal") for p in _phenos(g))]  # fmt: skip
    typical_text = (f"另外 {len(typical)} 个基因在已评估的位点中没有发现影响用药的类型。"
                    "这只代表检测到的位点，不能排除罕见变异或[[cnv|结构变异]]。") if typical else ""
    if incomplete:
        typical_text += f"其中 {'、'.join(incomplete)} 有少数位点没有数据（[[incomplete|部分位点缺失]]），个别类型无法排除。"
    if defaults:
        typical_text += f"{'、'.join(defaults)} 显示的是 PharmCAT 的[[default_phenotype|默认结果]]，不是一项发现。"
    typical_reads = [f"{g['gene']}（{_pheno_text(g, gene_info.get(g['gene']) or {}, generic)[0]}）"
                     for g in typical if _from_reads(g)]  # fmt: skip
    if typical_reads:
        typical_text += (f"{'、'.join(typical_reads)}是用专门工具从原始测序读段判定的：是推断，不是临床检测；"
                         "“未见”某个类型只说明这一项风险没有升高，不代表不会发生药物过敏。")

    uncalled = []
    for g in genes:
        if kind[g["gene"]] != "uncalled":
            continue
        info = gene_info.get(g["gene"]) or {}
        n_drugs = len({r["drug"] for r in drug_rows if g["gene"] in (r.get("genes") or [])
                       and g["gene"] in (r.get("uncalled_genes") or [])} | set(g.get("related_drugs") or []))  # fmt: skip
        uncalled.append({
            "id": f"pgx-uncalled:{g['gene']}", "kind": "uncalled_gene", "gene": g["gene"],
            "title": f"{g['gene']} 基因：没能判定",
            "what": info.get("what"), "drugs_text": info.get("drugs"),
            "reason": _not_called_reason(g, chroms_with_data), "n_drugs": n_drugs,
            "todo": info.get("if_not_called") or "需要用到相关药物时，可以请医生安排这个基因的临床检测。",
            "confidence": "unknown", "sensitive": False,
            "links": [_link(f"/pgx#gene-{g['gene']}", "用药页")],
        })  # fmt: skip
    g0 = genes[0] if genes else {}
    return {
        "status": "ok",
        "pharmcat_version": g0.get("pharmcat_version"), "definitions_version": g0.get("definitions_version"),
        "n_genes": len(genes),
        "intro": ("下面这些药，你的基因型会让常规用法需要调整或特别注意。建议原文是英文，"
                  "来自对应的[[guideline|用药指南]]或药品说明书，中文只是帮助理解。"),
        "items": items,
        "empty": "在能判定的基因中，没有发现需要调整用法的药物。没能判定的基因见下方。",
        "no_change": no_change,
        "typical": {"genes": [g["gene"] for g in typical], "incomplete": incomplete, "text": typical_text},
        "uncalled": uncalled,
        "from_reads": sorted(g["gene"] for g in genes if _from_reads(g)),
        # also the genes a read-based tool looked at without a usable call: the reads were tried
        "reads_tried": sorted(g["gene"] for g in genes if _from_reads(g) or (g.get("not_called_reason") or "").startswith(
            ("CYP2D6 from the reads", "HLA typing from the reads"))),
    }  # fmt: skip


def _gene_block(g: dict[str, Any], gene_info: dict[str, Any], generic: dict[str, str]) -> dict[str, Any]:
    info = gene_info.get(g["gene"]) or {}
    short, sentence = _pheno_text(g, info, generic)
    caveats = []
    if g.get("status") == "incomplete":
        caveats.append(f"{g['gene']} 有 {g.get('n_missing') or '部分'} 个用来判定类型的位点不在[[callable|可评估区域]]内；"
                       "如果那里有变异，结论可能改变。")
    if _from_reads(g):
        caveats += _reads_caveats(g)
    if g.get("status") == "ambiguous":
        caveats.append(f"{g['gene']} 有几种可能的类型（{' 或 '.join(g.get('diplotypes') or [])}），无法唯一确定。")
    elif (not _from_reads(g) and g.get("effectively_phased") is False and not g.get("phased")
          and (g.get("n_positions") or 0) > 1):
        caveats.append(f"{g['gene']} 的类型依赖[[phase|相位]]推定：几个变异是否在同一份拷贝上无法从数据确定，"
                       "这里按最可能的组合判读。")
    if g.get("undocumented_positions"):
        caveats.append(f"{g['gene']} 有 {len(g['undocumented_positions'])} 个位点出现了定义表里没有的变化"
                       f"{'，PharmCAT 按参考序列处理' if g.get('undocumented_as_reference') else ''}。")
    return {
        "gene": g["gene"], "status": g.get("status"), "diplotype": g.get("diplotype"),
        "phenotype": g.get("phenotype"), "phenotype_short": short, "phenotype_text": sentence,
        "what": info.get("what"), "population": info.get("population"),
        "n_positions": g.get("n_positions"), "n_missing": g.get("n_missing"), "caveats": caveats,
        "call_from": g.get("call_from"), "call_tool": g.get("call_tool"),
    }  # fmt: skip


def _reads_caveats(g: dict[str, Any]) -> list[str]:
    """What to say beside a pharmacogene another tool called from the reads."""
    gene, tool = g["gene"], _tool_short(g)
    if gene.startswith("HLA-"):
        out = [(f"{gene} 的类型是用 {tool} 从原始测序读段推断的（[[hla|HLA 分型]]，精确到 *15:02 这样的两段编号），"
                "不是临床 HLA 检测。据此做用药决定之前，需要由临床实验室确认。")]
        if g.get("call_doubt"):
            out.append(f"工具没能在几个非常相似的类型之间定下 {gene} 的确切类型；这几个候选都不是与用药有关的类型，"
                       "所以对用药的结论相同。")
        return out
    out = [(f"{gene} 的类型是用 {tool} 从原始测序读段推断的：有几份拷贝看测序深度，每份是什么类型看读段计数。"
            "这是推断，不是临床检测。")]
    if g.get("call_doubt"):
        out.append(f"另一个工具对 {gene} 给出了不同的结果，两种方法不一致：在临床检测确认之前，这一项只能当作线索。")
    return out


def _drug_groups(rows: list[dict[str, Any]], drug_names: dict[str, str]) -> list[dict[str, Any]]:
    by: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        by.setdefault(r["drug"], []).append(r)
    out = []
    for drug in sorted(by, key=str.lower):
        rs = sorted(by[drug], key=lambda r: (
            SOURCE_ORDER.index((r.get("source"), r.get("source_type")))
            if (r.get("source"), r.get("source_type")) in SOURCE_ORDER else 9, r.get("guideline_id") or ""))
        out.append({"drug": drug, "drug_zh": drug_zh(drug, drug_names),
                    "rows": [_drug_row(r, r["kind"]) for r in rs]})
    return out


def _drug_item(members: list[str], rows: list[dict[str, Any]], by_gene: dict[str, dict], gene_info: dict,
               generic: dict, drug_names: dict[str, str]) -> dict[str, Any]:  # fmt: skip
    blocks = [_gene_block(by_gene[g], gene_info, generic) for g in members]
    act_rows = [r for r in rows if r["kind"] in ("change", "calc")]
    fyi_rows = [r for r in rows if r["kind"] == "fyi"]
    groups = _drug_groups(act_rows, drug_names)
    fyi = _drug_groups([r for r in fyi_rows if r["drug"] not in {x["drug"] for x in groups}], drug_names)
    gk = min(_gene_genotype_level(by_gene[g]) for g in members)
    ev = _evidence_level(rows)
    names = [d["drug_zh"] or d["drug"] for d in groups]
    shown = "、".join(names[:3]) + (f" 等 {len(names)} 种药" if len(names) > 3 else "")
    gene_label = "、".join(members)
    # FDA association texts cover every phenotype in one sentence ("... in poor metabolizers"), so
    # only guideline text, which is specific to this genotype, decides "avoid / drastically change".
    high = any(r["kind"] == "change" and r.get("source_type") == "guideline" and (
        r.get("alternate_drug") or HIGH_IMPACT.search(r.get("recommendation") or "")) for r in rows)  # fmt: skip

    sure_parts = []
    for g in members:
        x = by_gene[g]
        if _from_reads(x):
            sure_parts.append(f"{g} 的类型（{x.get('diplotype')}）是用 {_tool_short(x)} 从原始测序读段推断的，"
                              "不是从变异列表读出来的")
        elif (x.get("n_positions") or 0) == 1:
            sure_parts.append(f"{g} 的这个位点是直接测到的")
        else:
            miss = x.get("n_missing") or 0
            sure_parts.append(f"{g} 的类型（[[diplotype|双倍型]] {x.get('diplotype')}）是由 {x.get('n_positions')} 个位点推断出来的"
                              + ("，所有位点都有数据" if not miss else f"，其中 {miss} 个位点没有数据"))
    by_src: dict[str, list[str]] = {}  # source label -> CPIC strengths, in source order
    for r in sorted(act_rows, key=lambda r: SOURCE_ORDER.index((r.get("source"), r.get("source_type")))
                    if (r.get("source"), r.get("source_type")) in SOURCE_ORDER else 9):  # fmt: skip
        lab = SOURCE_LABEL.get((r.get("source"), r.get("source_type")), r.get("source") or "")
        cl = CLASS_LABEL.get(r.get("classification") or "")
        strengths = by_src.setdefault(lab, [])
        if cl and r.get("source") == "CPIC" and cl not in strengths:
            strengths.append(cl)
    srcs = [f"{lab}（{'、'.join(cls)}）" if cls else lab for lab, cls in by_src.items()]
    sure = "；".join(sure_parts) + f"。{'、'.join(srcs)}对这个类型给出了与常规不同的建议。"
    caveats = [c for b in blocks for c in b["caveats"]]
    partial = sorted({u for r in act_rows for u in (r.get("uncalled_genes") or [])})
    if partial:
        caveats.append(f"部分建议没有考虑 {'、'.join(partial)}（这个基因没能判定）。")
    return {
        "id": f"pgx:{'+'.join(members)}", "kind": "drug_gene", "section": "drugs",
        "title": f"{gene_label} 基因：{shown}的用法需要调整或特别注意",
        "genes": blocks, "drugs": groups, "fyi": fyi,
        "what": " ".join(f"{b['what'] or ''}" for b in blocks).strip(),
        "sure": sure, "confidence": _group(min(gk, ev)), "todo": DRUG_TODO, "caveats": caveats,
        "impact": "high" if high else "medium", "evidence_level": ev, "sensitive": False,
        "links": [_link(f"/pgx#gene-{g}", f"{g}（用药页）") for g in members],
    }  # fmt: skip


def _no_change_gene(g: dict[str, Any], gene_info: dict, generic: dict, rows: list[dict[str, Any]],
                    drug_names: dict[str, str]) -> dict[str, Any]:  # fmt: skip
    b = _gene_block(g, gene_info, generic)
    fyi = _drug_groups([r for r in rows if g["gene"] in (r.get("genes") or [])], drug_names)
    return {**b, "fyi": fyi, "link": _link(f"/pgx#gene-{g['gene']}", "用药页")}


# --------------------------------------------------------------------------- traits


def _traits_part(con, sample: str, module: dict[str, Any]) -> dict[str, Any]:
    if not module["ran"] or not module["n_rows"]:
        return {"status": "not_run", "text": NOT_RUN, "command": f"uv run genomemo traits run {sample}"}
    rows = _rows(con, "SELECT * FROM traits WHERE sample = ?", [sample])
    order = _traits_order()
    rows.sort(key=lambda r: (*order.get(r.get("entry_id"), (999, 999)), r.get("entry_id") or ""))
    readings, hints, unreadable = [], [], []
    for r in rows:
        status = r.get("status")
        cat = r.get("category") or "other"
        base = {
            "id": f"trait:{r.get('entry_id')}", "kind": "trait", "section": "traits",
            "entry_id": r.get("entry_id"), "category": cat, "category_title": r.get("category_title") or cat,
            "title": r.get("title") or r.get("entry_id"), "sensitive": bool(r.get("sensitive")),
            "links": [_link(f"/traits#cat-{cat}", "性状页")],
        }  # fmt: skip
        if status in ("read", "phase_assumed", "ambiguous") and r.get("result_label"):
            n = len(r.get("rsids") or []) or 1
            if r.get("confident") is False:
                gk, gk_text = 0, "检测质量不足"
            elif status == "phase_assumed":
                gk, gk_text = 1, f"由 {n} 个位点组合判读，其中的组合方式是推定的"
            elif status == "ambiguous":
                gk, gk_text = 1, "有几种组合都符合，无法确定是哪一种"
            elif n > 1:
                gk, gk_text = 2, f"由 {n} 个位点组合判读"
            else:
                gk, gk_text = 3, "这个位点是直接测到的"
            evidence = (r.get("evidence") or "").lower()
            ev = {"strong": 3, "moderate": 2, "limited": 1}.get(evidence, 1)
            ev_text = {"strong": "研究证据强", "moderate": "研究证据中等", "limited": "研究证据有限"}.get(evidence, "证据等级未知")
            caveats = []
            if status == "phase_assumed":
                caveats.append("这个结论依赖[[phase|相位]]推定：几个位点按已知最常见的组合判读，"
                               "其他排列需要罕见的组合，不能完全排除。")
            if r.get("caveat"):
                caveats.append(r["caveat"])
            item = {**base, "result": r.get("result_label"), "what": r.get("explanation"),
                    "sure": f"{gk_text}；{ev_text}。", "confidence": _group(min(gk, ev)),
                    "evidence": evidence or None, "caveats": caveats}  # fmt: skip
            (readings if item["confidence"] != "hint" else hints).append(item)
        else:
            unreadable.append({**base, "reason": r.get("result_label") or "无法判读", "confidence": "unknown"})
    return {
        "status": "ok", "panel_version": next((r.get("panel_version") for r in rows if r.get("panel_version")), None),
        "items": readings, "hints": hints, "unreadable": unreadable,
        "intro": ("外貌、代谢、感官和几个研究充分的常见变异。多数性状由许多基因和环境共同决定，"
                  "单个位点只能解释一小部分；风险数字来自研究人群，不是对你个人的预测。"),
    }  # fmt: skip


# --------------------------------------------------------------------------- coverage and blind spots


def _coverage(con, sample: str, sex: str | None) -> dict[str, Any]:
    with_calls: set[str] = set()
    if has_table(con, "calls"):
        with_calls = {r[0] for r in con.execute("SELECT DISTINCT chrom FROM calls WHERE sample = ?", [sample]).fetchall()}
    with_callable: set[str] = set()
    callable_bp = None
    if has_table(con, "callable"):
        with_callable = {r[0] for r in con.execute(
            "SELECT DISTINCT chrom FROM callable WHERE sample = ?", [sample]).fetchall()}  # fmt: skip
        if with_callable:
            callable_bp = con.execute(
                "SELECT sum(end_pos - start_pos + 1) FROM callable WHERE sample = ?", [sample]).fetchone()[0]
    data = with_calls | with_callable
    missing = [c for c in CHROMS if c not in data and not (c == "chrY" and (sex or "").lower() == "female")]
    return {
        "has_calls": bool(with_calls), "has_callable": bool(with_callable),
        "callable_bp": int(callable_bp) if callable_bp is not None else None, "genome_bp": GENOME_BP,
        "callable_fraction": round(callable_bp / GENOME_BP, 4) if callable_bp else None,
        "missing_chroms": missing, "chroms_with_data": sorted(data, key=lambda c: CHROMS.index(c) if c in CHROMS else 99),
    }  # fmt: skip


def _chrom_names(chroms: list[str]) -> str:
    auto = [c.replace("chr", "") for c in chroms if c not in CHROM_NAME]
    named = [CHROM_NAME[c] for c in chroms if c in CHROM_NAME]
    parts = ([f"{'、'.join(auto)} 号染色体"] if auto else []) + named
    return "、".join(parts)


def _blind_spots(cov: dict[str, Any], leads_ran: bool = False, from_reads: frozenset[str] = frozenset()) -> list[dict[str, str]]:
    """`from_reads`: the pharmacogenes of this sample that a read-based tool called (CYP2D6, HLA-A, HLA-B)."""
    cyp2d6 = "CYP2D6" in from_reads
    hla = any(g.startswith("HLA-") for g in from_reads)
    out = []
    if cov["missing_chroms"]:
        out.append({"kind": "sample", "title": "有些染色体完全没有数据",
                    "text": f"{_sp(_chrom_names(cov['missing_chroms']))}在这份数据里没有任何记录。"
                            "那里的一切都只能算“不知道”，例如 X 染色体上的 G6PD（蚕豆病）和线粒体 DNA 上的药物性耳聋位点。"})  # fmt: skip
    if not cov["has_callable"]:
        out.append({"kind": "sample", "title": "这个样本没有可评估区域信息",
                    "text": "因此任何“没有发现变异”的位置都只能算“不知道”，不能读作与参考序列相同。"})  # fmt: skip
    elif cov["callable_fraction"] is not None and cov["callable_fraction"] < 0.995:
        pct = round((1 - cov["callable_fraction"]) * 100)
        out.append({"kind": "sample", "title": f"约 {pct}% 的基因组不在可评估区域内",
                    "text": "多是重复序列和难以比对的区域。在那里没有发现变异，不代表与参考序列相同，只能算“不知道”。"})  # fmt: skip
    out += [
        {"kind": "method", "title": "大片段的缺失和重复（[[cnv|拷贝数与结构变异]]）",
         "text": ("例如整个基因少一份或多一份：脊髓性肌萎缩症（SMN1）携带者筛查、α-地中海贫血常见的大片段缺失，这份数据都看不到。"
                  "CYP2D6 是例外：它已经用专门工具从原始测序读段单独判定，见“用药”一节。") if cyp2d6 else
                 "例如整个基因少一份或多一份：脊髓性肌萎缩症（SMN1）携带者筛查、α-地中海贫血常见的大片段缺失、CYP2D6 的缺失或重复，这份数据都看不到。"},
        {"kind": "method", "title": "[[hla|HLA 分型]]",
         "text": ("与严重药物过敏（如卡马西平、别嘌醇）和器官移植配型有关。这个样本已经用专门工具从原始测序读段做了分型，"
                  "与用药有关的结果见“用药”一节；那是推断，不是临床 HLA 检测，更不能用于移植配型。") if hla else
                 "与严重药物过敏（如卡马西平、别嘌醇）和器官移植配型有关，需要专门工具从原始测序数据判定。"},
        {"kind": "method", "title": "[[repeat|重复扩增]]",
         "text": "亨廷顿病、脆性 X 综合征等由一小段 DNA 重复次数过多导致的疾病，这份数据无法反映重复次数。"},
        {"kind": "method", "title": "有相似[[pseudogene|假基因]]的基因",
         "text": "例如 GBA1、PMS2、CYP21A2：短读长测序难以区分真假基因，这些基因上的结果不可靠或缺失。" if cyp2d6 else
                 "例如 GBA1、PMS2、CYP21A2、CYP2D6：短读长测序难以区分真假基因，这些基因上的结果不可靠或缺失。"},
        {"kind": "method", "title": "[[mito|线粒体 DNA]] 的低比例变异",
         "text": "只存在于部分线粒体中的变异需要专门的分析流程。"},
        {"kind": "method", "title": "还没有被报道过的变异",
         "text": "临床筛查只解读 [[clinvar|ClinVar]] 已经收录的变异。从未被报道过的新变异，即使可能有害，这里也不会列出。"
                 if not leads_ran else
                 "临床筛查只解读 [[clinvar|ClinVar]] 已经收录的变异。“罕见变异线索”一节按计算机预测补充了其中一部分"
                 "（可能使基因失效的变异，和 AlphaMissense 认为有害的错义变异），但预测不能代替证据；"
                 "影响基因调控等其他类型的新变异，这里仍然看不到。"},
    ]  # fmt: skip
    return out


# --------------------------------------------------------------------------- assembly


def _sources(con) -> dict[str, dict[str, Any]]:
    if not has_table(con, "sources"):
        return {}
    return {r["name"]: r for r in _rows(con, "SELECT name, kind, version FROM sources")}


SOURCE_NAMES = {
    "clinvar": "ClinVar", "freq": "人群频率（gnomAD + WBBC）", "gencc": "GenCC 基因-疾病关系",
    "acmg_sf": "ACMG SF 基因列表", "ensembl_genes": "Ensembl 基因注释",
}  # fmt: skip


def _next_steps(health: dict, carrier: dict, drugs: dict, modules: dict, sample: str) -> list[dict[str, str]]:
    steps = []
    h_items = health.get("items") or []
    if any(i["tier"] == "act" for i in h_items):
        steps.append({"kind": "act", "text": ACT_TODO})
    if drugs.get("items"):
        steps.append({"kind": "drugs", "text": "以后看病开药时，把“用药”这一部分给医生看（可以打印本页或存为 PDF）。"
                                               "不要自行开始、停止或调整任何药物。"})
    if carrier.get("items"):
        steps.append({"kind": "carrier", "text": "有生育计划时，把“携带者状态”告诉医生或遗传咨询师；伴侣可以做相应基因的携带者筛查。"})
    if drugs.get("uncalled"):
        genes = "、".join(u["gene"] for u in drugs["uncalled"])
        steps.append({"kind": "unknown", "text": f"{genes} 没能判定。需要用到相关药物时，请医生安排对应的检测，这份数据给不出答案。"})
    pending = [(name, cmd) for name, cmd in (("临床筛查", f"uv run genomemo screen -s {sample}"),
                                              ("药物基因组", f"uv run genomemo pgx run {sample}"),
                                              ("性状", f"uv run genomemo traits run {sample}"),
                                              ("罕见变异线索", f"uv run genomemo candidates run {sample}"))
               if not modules.get({"临床筛查": "findings", "药物基因组": "pgx", "性状": "traits",
                                   "罕见变异线索": "candidates"}[name], {}).get("ran")]  # fmt: skip
    if pending:
        steps.append({"kind": "pending", "text": "还有分析没有运行：" + "；".join(f"{n}（{c}）" for n, c in pending) + "。"})
    done = set(drugs.get("reads_tried") or [])
    missing = [name for name, there in (("CYP2D6", "CYP2D6" in done), ("HLA 分型", any(g.startswith("HLA-") for g in done)))
               if not there]  # fmt: skip
    steps += [
        {"kind": "always", "text": NOTICE},
        {"kind": "always", "text": "“没有发现”不等于“没有风险”。这份数据看不到的部分见上一节" + (
            f"；有原始测序数据（CRAM）时，可以用专门工具补查其中的 {'、'.join(missing)}。" if missing else "。")},
    ]  # fmt: skip
    return steps


def _rank(item: dict[str, Any]) -> tuple[int, int]:
    conf = {"solid": 0, "fairly": 1, "hint": 2, "unknown": 3}.get(item.get("confidence", ""), 3)
    k = item.get("kind")
    if k == "finding":
        r = {"act": 0, "look": 2, "carrier": 3}.get(item.get("tier"), 9)
    elif k == "drug_gene":
        r = 1 if item.get("impact") == "high" else 4
    elif k == "uncalled_gene":
        r = 5
    elif k == "candidate":
        r = 6 if item.get("tier") == "lead" else 9  # predictions: after everything ClinVar or a guideline backs
    else:
        r = 9
    return r, conf


def build_report(con, sample: str, sample_info: dict[str, Any] | None = None) -> dict[str, Any]:
    """Compose the plain-language report for one sample (see the module docstring for the rules)."""
    info = sample_info or {}
    pl = load_plain_language()
    sources = _sources(con)
    modules = {
        "findings": _module(con, "findings", f"findings_{sample}", sample, sources),
        "pgx": _module(con, "pgx_genes", f"pgx_{sample}", sample, sources),
        "traits": _module(con, "traits", f"traits_{sample}", sample, sources),
        "candidates": _module(con, "candidates", f"candidates_{sample}", sample, sources),
    }
    cov = _coverage(con, sample, info.get("sex"))
    data_chroms = set(cov["chroms_with_data"]) if (cov["has_calls"] or cov["has_callable"]) else None
    fparts = _findings_part(con, sample, modules["findings"])
    drugs = _pgx_part(con, sample, modules["pgx"], pl, data_chroms)
    traits = _traits_part(con, sample, modules["traits"])
    leads = _leads_part(con, sample, modules["candidates"])

    all_items = [*(fparts["health"].get("items") or []), *(fparts["carrier"].get("items") or []),
                 *(drugs.get("items") or []), *(traits.get("items") or []), *(traits.get("hints") or []),
                 *(leads.get("items") or [])]
    counts = {g: 0 for g in (*GROUPS, "unknown")}
    counts_sensitive = {g: 0 for g in (*GROUPS, "unknown")}
    for i in all_items:
        (counts_sensitive if i.get("sensitive") else counts)[i["confidence"]] += 1
    for u in [*(drugs.get("uncalled") or []), *(traits.get("unreadable") or [])]:
        (counts_sensitive if u.get("sensitive") else counts)["unknown"] += 1
    candidates = [i for i in all_items if not i.get("sensitive") and i.get("kind") != "trait"]
    top = [i["id"] for i in sorted(candidates, key=_rank) if _rank(i)[0] < 9][:TOP_N]
    uncalled_genes = [u["gene"] for u in drugs.get("uncalled") or []]
    top_unknown = (f"没能判定的用药基因：{'、'.join(uncalled_genes)}。这不是“正常”，而是“不知道”，"
                   "依赖它们的用药建议因此缺失（见“用药”一节）。") if uncalled_genes else None

    report = {
        "sample": {"id": sample, "label": info.get("label") or sample, "sex": info.get("sex"), "role": info.get("role")},
        "notice": NOTICE,
        "modules": modules,
        "coverage": cov,
        "summary": {
            "counts": counts, "counts_sensitive": counts_sensitive,
            "group_labels": GROUP_LABEL, "top": top, "top_unknown": top_unknown,
            "top_empty": "在能评估的范围内，没有需要特别提醒的发现。没能判定和看不到的部分见下文，它们不是“正常”。",
        },
        "health": fparts["health"],
        "carrier": fparts["carrier"],
        "lower": fparts["lower"],
        "drugs": drugs,
        "traits": traits,
        "leads": leads,
        "ancestry": _ancestry_part(con, sample),
        "prs": _prs_part(con, sample),
        "blind_spots": _blind_spots(cov, modules["candidates"]["ran"], frozenset(drugs.get("from_reads") or [])),
        "next_steps": _next_steps(fparts["health"], fparts["carrier"], drugs, modules, sample),
        "sources": [{"name": n, "label": SOURCE_NAMES.get(n, n), "version": sources[n].get("version")}
                    for n in ("clinvar", "freq", "gencc", "acmg_sf", "ensembl_genes") if n in sources],
    }  # fmt: skip
    if not cov["has_calls"]:
        report["warning"] = "这个样本还没有导入变异数据，下面的内容都只能算“不知道”。"
    terms: list[str] = []
    _terms_in(report, terms)
    for g in ("confidence_solid", "confidence_fairly", "confidence_hint", "confidence_unknown"):
        if g not in terms:
            terms.append(g)
    report["terms"] = terms
    return report
