"""Plain-Chinese wording of a polygenic-score result (rules: report.py docstring, `prs`).

    prs_plain(summary) -> dict      summary = prs.run.summarise(...)

Used by the report and the 多基因评分 page, so both say the same thing. Every placed score is
仅是线索 (hint): a percentile among the reference people (about 500), read against an effect size measured in a
population, never a prediction for one person. A score that could not be placed is 无法判断 with
the reason, and a score for the other sex is listed as not applicable, never as a result.
"""

from __future__ import annotations

from typing import Any

NOT_RUN = "这项分析还没有为这个样本运行，所以这里没有任何结果：这既不是“正常”，也不是“异常”。"
INTRO = ("多基因评分把成千上万个常见变异各自很小的作用加在一起，看一个人的“加总”在同祖源的人群里排在哪个位置。"
         "它描述的是人群里的统计倾向：评分高的那群人里，得病的比例高一些；具体到一个人，它说明不了会不会得病。")  # fmt: skip
HINT_REASON = ("多基因评分一律只算“仅是线索”：排位来自 {n} 位参考者，效应大小来自其他人群的研究，"
               "而生活方式、年龄、家族史和体检指标通常比它更重要。")  # fmt: skip
SEX_ZH = {"female": "女性", "male": "男性"}
METRIC_ZH = {"HR": "风险比 HR", "OR": "[[odds_ratio|比值比 OR]]"}
CHANCE_ZH = {"HR": "风险", "OR": "几率"}
NO_ABSOLUTE = ("这里没有给出绝对风险（“几分之几的可能”）：面板里没有这一人群可以引用的基线发病率，"
               "单凭评分换算不出来。")  # fmt: skip
ONE_SD = "1 个标准差大约相当于从人群正中间（第 50 百分位）升到第 84 百分位。"


def _num(x: float) -> str:
    return f"{x:,.0f}" if x >= 100 else f"{x:g}"


def _pct_text(pct: float, n: int | None) -> str:
    """Percentile in words; at the ends, a count of people reads better than "0%" or "100%"."""
    if pct >= 99.95:
        return f"比全部 {n or ''} 位参考者都高"
    if pct <= 0.05:
        return f"比全部 {n or ''} 位参考者都低"
    if n and pct > 99:
        return f"在 {n} 位参考者里，只比其中约 {max(1, round((100 - pct) * n / 100))} 位低"
    if n and pct < 1:
        return f"在 {n} 位参考者里，只比其中约 {max(1, round(pct * n / 100))} 位高"
    return f"高于约 {pct:.0f}% 的参考者"


def band(pct: float) -> str:
    if pct >= 95:
        return "处在参考人群最高的 5% 里"
    if pct >= 80:
        return "偏高"
    if pct > 20:
        return "在中间范围，和多数人差不多"
    if pct > 5:
        return "偏低"
    return "处在参考人群最低的 5% 里"


def _effect_text(s: dict[str, Any]) -> str:
    e = s.get("effect") or {}
    if not e:
        return ""
    who = f"{e.get('population_zh') or e.get('population')}的{e.get('design_zh') or '研究'}"
    size = f"{e['n']:,} 人" + (f"，其中 {e['cases']:,} 位患者" if e.get("cases") else "")
    if e.get("metric") == "R2":
        return (f"在{who}里（{size}），这个评分约能解释 {100 * e['estimate']:.0f}% 的身高差异"
                f"（PGS Catalog {e['ppm']}）。")  # fmt: skip
    ci = f"，95% 置信区间 {_num(e['ci'][0])}–{_num(e['ci'][1])}" if e.get("ci") else "，没有公布置信区间"
    return (f"在{who}里（{size}），评分每高 1 个标准差，得{s['trait_zh']}的{CHANCE_ZH[e['metric']]}约是原来的 {_num(e['estimate'])} 倍"
            f"（{METRIC_ZH[e['metric']]}{ci}；PGS Catalog {e['ppm']}）。{ONE_SD}")  # fmt: skip


LOW_IS_NO_PASS = "评分低不是少做常规体检和筛查的理由。"


def _framing(s: dict[str, Any], short: bool = False, low: bool = False) -> str:
    """What the placement means; for a low disease score it ends by saying screening still applies."""
    text = _framing_body(s, short, low)
    pct = (s.get("result") or {}).get("percentile")
    clearly_low = pct is not None and pct <= 20  # the two lowest bands; mid-range scores are not called low
    return text + (LOW_IS_NO_PASS if clearly_low and s.get("kind") == "disease" else "")


def _framing_body(s: dict[str, Any], short: bool, low: bool) -> str:
    c = s.get("context")
    if c and c.get("kind") == "lifetime_risk_by_quintile":
        return (f"同一项研究里，评分最高的五分之一人群到 {c['to_age']} 岁的终生风险约 {_num(c['top'])}%，"
                f"最低的五分之一约 {_num(c['bottom'])}%：也就是说，即使在评分最高的那群人里，也有约 "
                f"{100 - c['top']:.0f}% 的人到 {c['to_age']} 岁没有得{s['trait_zh']}。"
                "研究人群的分档和这里的参考人群不完全相同，只能大致对照。")  # fmt: skip
    # a low score must not read as reassurance, so that half of the sentence comes first
    first = "评分低的人也可能得这个病，很多评分高的人一辈子也不会得。" if low else "很多评分高的人一辈子也不会得这个病，评分低的人也可能得。"
    return first + ("" if short else NO_ABSOLUTE)


def _unplaced_text(s: dict[str, Any], a: dict[str, Any]) -> str:
    st = s["status"]
    cov = s.get("coverage") or {}
    if st == "no_callable":
        return ("这个样本没有[[callable|可评估区域]]的信息：只看携带的变异会让每个评分都偏高，所以没有计算。"
                "这是“无法判断”，不是一个结果。")  # fmt: skip
    if st == "sex_unknown":
        return f"这个评分只适用于{SEX_ZH.get(s['sex'], s['sex'])}，样本没有登记性别，所以没有计算。"
    if st == "too_few_sites":
        return (f"能确定基因型的位点只占这个评分总权重的 {100 * (cov.get('weight_share_assessed') or 0):.0f}%"
                f"（至少需要 {100 * a['min_weight_share']:.0f}%），用这么少的位点算出的排位不可靠，所以无法判断。")  # fmt: skip
    if st == "reference_mismatch":
        anc = a.get("ancestry") or {}
        if anc.get("status") is None:
            return "祖源分析还没有为这个样本运行。评分要先知道该和哪个人群比较，所以暂时无法判断。"
        if anc.get("share_eas") is not None and anc["share_eas"] < anc.get("threshold", 0.8):
            return (f"祖源分析显示东亚成分约 {100 * anc['share_eas']:.0f}%，低于 {100 * anc.get('threshold', 0.8):.0f}%。"
                    "这里唯一的参考人群是东亚人；拿它比较，会把祖源上的差别误当成风险上的差别，所以无法判断。")  # fmt: skip
        return "祖源分析没能给出可用的结果，评分没法放到合适的人群里比较，所以无法判断。"
    return "无法判断。"


def prs_plain(a: dict[str, Any]) -> dict[str, Any]:
    """Plain-Chinese sentences for a result of `prs.run.summarise`."""
    if not a.get("available"):
        if a.get("reason") == "reference_missing":
            return {"status": "not_run", "text": "多基因评分的参考数据还没有建立，所以没有结果。",
                    "command": "uv run genomemo prs fetch && uv run genomemo prs build"}  # fmt: skip
        return {"status": "not_run", "text": NOT_RUN, "command": f"uv run genomemo prs run {a['sample']}"}
    n = (a.get("reference") or {}).get("n")
    items: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    for s in a["scores"]:
        base = {"id": s["key"], "title": s["trait_zh"], "pgs_id": s["pgs_id"], "status": s["status"],
                "kind": s["kind"], "evidence": s["evidence"]}  # fmt: skip
        if s["status"] == "not_applicable":
            skipped.append(base | {"text": f"只适用于{SEX_ZH.get(s['sex'], s['sex'])}，这个样本不适用，没有计算。"})
            continue
        if s["status"] != "ok":
            why = _unplaced_text(s, a)
            items.append(base | {"confidence": "unknown", "text": why, "short": why})
            continue
        pct = s["result"]["percentile"]
        if s["kind"] == "quantitative":
            head = f"{s['trait_zh'].split('（')[0]}评分{_pct_text(pct, n)}。这一项用来检验流程是否正常，不是健康结论。"
            text = head + _effect_text(s) + "实际身高还取决于营养等环境因素。"
            short = head
        else:
            head = f"{s['trait_zh']}的评分{_pct_text(pct, n)}，{band(pct)}。"
            text = head + _effect_text(s) + _framing(s, low=pct < 50)
            short = head + _framing(s, short=True, low=pct < 50)
        items.append(base | {"confidence": "hint", "text": text, "short": short, "percentile": pct,
                             "z": s["result"]["z"], "band": band(pct)})  # fmt: skip
    anc = a.get("ancestry") or {}
    ref = (f"比较对象：千人基因组计划里 {n} 位东亚人（北京汉族、南方汉族、西双版纳傣族、东京日本人、越南京族），"
           "彼此之间没有近亲：家系记录里的子女不算在内，从基因组看出是近亲（到堂表兄弟姐妹这一层）的，每对只留一人。"
           f"评分按每个人在东亚内部的位置（祖源分析的两个主成分）做了校正。百分位就是在这 {n} 人里的排位，本身有几个百分点的误差。")  # fmt: skip
    if anc.get("share_eas") is not None and anc["share_eas"] >= anc.get("threshold", 0.8):
        ref += f"这份基因组的祖源分析显示东亚成分约 {100 * anc['share_eas']:.0f}%，所以用这组人比较是合适的。"
    placed = [i for i in items if i["confidence"] == "hint"]
    return {
        "status": "ok" if placed else "unknown", "intro": INTRO, "hint_reason": HINT_REASON.format(n=n or "约 500"),
        "reference": ref,
        "items": items, "skipped": skipped,
        "used": f"{len(placed)} / {len(items)}", "no_absolute": NO_ABSOLUTE,
        "limits": ("这些评分不包括罕见的高影响变异（例如 BRCA1/2、LDLR、MLH1），它们由临床筛查部分评估；"
                   "评分低不能排除它们。这不是临床检测。"),
    }  # fmt: skip
