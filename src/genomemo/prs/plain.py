"""Plain-Chinese wording of a polygenic-score result (rules: report.py docstring, `prs`).

    prs_plain(summary) -> dict      summary = prs.run.summarise(...)

Used by the report and the 多基因评分 page, so both say the same thing. Every placed score is
仅是线索 (hint): a percentile among the reference people (about 500), read against an effect size measured in a
population, never a prediction for one person. A score that could not be placed is 无法判断 with
the reason, and a score for the other sex is listed as not applicable, never as a result.

Three kinds of reading. The pipeline check (`group` check: height) says it is a check, not a health conclusion. A
score of something a routine check measures (`measurement` set: blood pressure, body weight, blood lipids, bone
density) says, at every percentile and in the short reading too, that the measurement is the answer and the score only
an inherited tendency, and that a low score is no reason to skip the measurement (MEASURED). Any other disease score
gets the disease framing, and a clearly low one (20th percentile or below) says it is no reason to have fewer check-ups
and screenings (LOW_IS_NO_PASS). A quantitative score other than the check carries no disease framing and says which
way it points (HIGHER_IS_HIGHER: the panel's quantitative scores are scores of the trait's level). A sentence the panel
gives about the study (`caveat_zh`) follows the effect size, whichever metric it is. Every item
carries its `group` (cardiometabolic | cancer | other | check) for the page and the report.

Both languages: every sentence is written in Chinese and in English (`genomemo.i18n.T`). In English the trait,
population and study design are the English text `summarise` puts under the same keys (`trait_zh`,
`population_zh`, `design_zh`); a value that still holds Chinese gives way to the panel's own English field
(`trait_en`, `population`, `design`).
"""

from __future__ import annotations

from typing import Any

from ..i18n import T, has_cjk

# Module-level tables hold (Chinese, English) pairs, resolved with T(*TABLE[key]) when a sentence is built.
NOT_RUN = ("这项分析还没有为这个样本运行，所以这里没有任何结果：这既不是“正常”，也不是“异常”。",
           ("This analysis has not been run for this sample yet, so there are no results here: this is neither "
           "\"normal\" nor \"abnormal\"."))  # fmt: skip
INTRO = (("多基因评分把成千上万个常见变异各自很小的作用加在一起，看一个人的“加总”在同祖源的人群里排在哪个位置。"
          "它描述的是人群里的统计倾向：评分高的那群人里，得病的比例高一些；具体到一个人，它说明不了会不会得病。"),
         ("A polygenic score adds up the small effects of thousands of common variants and looks at where a person's "
          "\"total\" ranks among people of the same ancestry. It describes a statistical tendency in a population: among "
          "people with high scores, a somewhat larger share get the disease; for one person, it cannot say whether they "
          "will get it."))  # fmt: skip
HINT_REASON = (("多基因评分一律只算“仅是线索”：排位来自 {n} 位参考者，效应大小来自其他人群的研究，"
                "而生活方式、年龄、家族史和体检指标通常比它更重要。"),
               ("Every polygenic score counts only as \"a hint only\": the ranking comes from {n} reference people, the "
                "effect sizes come from studies of other populations, and lifestyle, age, family history and health-check "
                "measurements usually matter more."))  # fmt: skip
SEX_ZH = {"female": ("女性", "women"), "male": ("男性", "men")}
METRIC_ZH = {"HR": ("风险比 HR", "hazard ratio HR"), "OR": ("[[odds_ratio|比值比 OR]]", "[[odds_ratio|odds ratio OR]]")}
CHANCE_ZH = {"HR": ("风险", "risk"), "OR": ("几率", "odds")}
NO_ABSOLUTE = (("这里没有给出绝对风险（“几分之几的可能”）：面板里没有这一人群可以引用的基线发病率，"
                "单凭评分换算不出来。"),
               ("No absolute risk (\"a chance of so many in so many\") is given here: the panel has no baseline rate of "
                "the disease for this population that could be cited, and the score alone cannot be converted into "
                "one."))  # fmt: skip
ONE_SD = ("1 个标准差大约相当于从人群正中间（第 50 百分位）升到第 84 百分位。",
          ("1 standard deviation is roughly the step from the middle of the population (the 50th percentile) up to the "
          "84th percentile."))  # fmt: skip
# A score for something a routine check measures directly (blood pressure, blood lipids, body weight, bone density):
# the measurement is the answer, the score only an inherited tendency. Every placed score with `measurement_zh` says
# this, in the long and the short reading, whatever its percentile.
MEASURED = ("{m}可以直接测量，测出来的数值才是答案；这个评分只描述遗传上的倾向。评分低不是不去测量{m}的理由。",
            ("{M} can be measured directly, and the measured value is the answer; this score only describes an inherited "
             "tendency. A low score is no reason to skip having {m} measured."))  # fmt: skip


def _sentences(*parts: str) -> str:
    """Sentences in a row: run together in Chinese, a space between them in English."""
    return T("".join(parts), " ".join(p for p in parts if p))


def _english(value: Any, fallback: Any) -> Any:
    """`value` when it is English text, else `fallback` (the panel's own English field)."""
    return value if isinstance(value, str) and value.strip() and not has_cjk(value) else fallback


def _trait(s: dict[str, Any]) -> str:
    """The score's name. English names are in sentence case ("Atrial fibrillation (AF)"), so the English sentences
    put them first, before a colon, and say "this disease" further on, instead of re-casing them."""
    return T(s["trait_zh"], _english(s.get("trait_zh"), s.get("trait_en")) or s["trait_zh"])


def _short(s: dict[str, Any]) -> str:
    """The score's name without its bracketed part: "身高（检验用）" -> "身高", "Height (as a check)" -> "Height"."""
    return T(s["trait_zh"].split("（")[0], _trait(s).split(" (")[0])


def _mid(name: str) -> str:
    """A sentence-case English name for the middle of a sentence: "Height" -> "height"; "LDL cholesterol" stays."""
    return name[0].lower() + name[1:] if len(name) > 1 and name[1].islower() else name


def _is_check(s: dict[str, Any]) -> bool:
    """The pipeline check (height). A reference built before the panel had groups knows it as the quantitative one."""
    return s.get("group") == "check" or (s.get("group") is None and s.get("kind") == "quantitative")


# A quantitative score in the panel is a score of the trait's level (LDL cholesterol), so a higher score points to a
# higher value. The check (height) does not say it: it is no health item.
HIGHER_IS_HIGHER = ("评分越高，遗传上这项指标越容易偏高。",
                    "A higher score means an inherited tendency towards a higher value.")


MEASURED_EN_GENERIC = ("This can be measured directly, and the measured value is the answer; this score only describes "
                       "an inherited tendency. A low score is no reason to skip the measurement.")  # fmt: skip


def _measured(s: dict[str, Any]) -> str:
    """The MEASURED sentence for a score of something a routine check measures; empty otherwise."""
    m = s.get("measurement")
    if not m:
        return ""
    m_en = _english(m, None)  # a reference built before the English text was stored holds the Chinese only
    return T(MEASURED[0].format(m=m),
             MEASURED[1].format(M=m_en[0].upper() + m_en[1:], m=m_en) if m_en else MEASURED_EN_GENERIC)


def _sex(value: str) -> str:
    return T(*SEX_ZH[value]) if value in SEX_ZH else value


def _num(x: float) -> str:
    return f"{x:,.0f}" if x >= 100 else f"{x:g}"


def _pct_text(pct: float, n: int | None) -> str:
    """Percentile in words; at the ends, a count of people reads better than "0%" or "100%"."""
    if pct >= 99.95:
        return T(f"比全部{f' {n} 位' if n else ''}参考者都高", f"higher than all {f'{n} ' if n else ''}reference people")
    if pct <= 0.05:
        return T(f"比全部{f' {n} 位' if n else ''}参考者都低", f"lower than all {f'{n} ' if n else ''}reference people")
    if n and pct > 99:
        k = max(1, round((100 - pct) * n / 100))
        return T(f"在 {n} 位参考者里，只比其中约 {k} 位低", f"lower than only about {k} of the {n} reference people")
    if n and pct < 1:
        k = max(1, round(pct * n / 100))
        return T(f"在 {n} 位参考者里，只比其中约 {k} 位高", f"higher than only about {k} of the {n} reference people")
    if pct > 99:  # no count of reference people to word it with
        return T("高于 99% 以上的参考者", "higher than more than 99% of the reference people")
    if pct < 1:
        return T("只高于不到 1% 的参考者", "higher than fewer than 1% of the reference people")
    return T(f"高于约 {pct:.0f}% 的参考者", f"higher than about {pct:.0f}% of the reference people")


def band(pct: float) -> str:
    if pct >= 95:
        return T("处在参考人群最高的 5% 里", "in the top 5% of the reference people")
    if pct >= 80:
        return T("偏高", "on the high side")
    if pct > 20:
        return T("在中间范围，和多数人差不多", "in the middle range, about the same as most people")
    if pct > 5:
        return T("偏低", "on the low side")
    return T("处在参考人群最低的 5% 里", "in the bottom 5% of the reference people")


def _effect_text(s: dict[str, Any]) -> str:
    e = s.get("effect") or {}
    if not e:
        return ""
    population = _english(e.get("population_zh"), e.get("population")) or e.get("population_zh")
    design = _english(e.get("design_zh"), e.get("design"))
    size = T(f"{e['n']:,} 人" + (f"，其中 {e['cases']:,} 位患者" if e.get("cases") else ""),
             f"{e['n']:,} people" + (f", including {e['cases']:,} patients" if e.get("cases") else ""))
    # Chinese: who the study was in; English: the opening of the sentence, the design beside the size
    who = T(f"{e.get('population_zh') or e.get('population')}的{e.get('design_zh') or '研究'}",
            f"In a study of {population} ({f'{design}; ' if design else ''}{size})")
    # what about the study makes its number read too large or too well (panel: evaluation.caveat_zh), right after it
    caveat_en = _english(e.get("caveat_zh"), None)
    caveat = T(e.get("caveat_zh") or "", f" {caveat_en}" if caveat_en else "")
    if e.get("metric") == "R2":
        name = _short(s)
        gap = " " if name[:1].isascii() else ""  # "的 LDL 胆固醇差异", "的身高差异"
        return T((f"在{who}里（{size}），这个评分约能解释 {100 * e['estimate']:.0f}% 的{gap}{name}差异"
                  f"（PGS Catalog {e['ppm']}）。{caveat}"),
                 (f"{who}, this score explains about {100 * e['estimate']:.0f}% of the differences in {_mid(name)} "
                  f"(PGS Catalog {e['ppm']}).{caveat}"))  # fmt: skip
    # an interval the catalog lacks and the panel took from the paper's table (ci_source: paper) says so
    src = T("（据原文）", " (from the paper)") if e.get("ci_source") == "paper" else ""
    ci = (T(f"，95% 置信区间 {_num(e['ci'][0])}–{_num(e['ci'][1])}{src}", f", 95% confidence interval {_num(e['ci'][0])}–{_num(e['ci'][1])}{src}")
          if e.get("ci") else T("，PGS Catalog 没有列出置信区间", ", no confidence interval in the PGS Catalog"))  # fmt: skip
    metric, chance = METRIC_ZH[e["metric"]], CHANCE_ZH[e["metric"]]
    return T((f"在{who}里（{size}），评分每高 1 个标准差，得{s['trait_zh']}的{chance[0]}约是原来的 {_num(e['estimate'])} 倍"
              f"（{metric[0]}{ci}；PGS Catalog {e['ppm']}）。{caveat}{ONE_SD[0]}"),
             (f"{who}, for each 1 standard deviation higher score, the {chance[1]} of getting this disease "
              f"{'are' if chance[1] == 'odds' else 'is'} about {_num(e['estimate'])} times as high ({metric[1]}{ci}; "
              f"PGS Catalog {e['ppm']}).{caveat} {ONE_SD[1]}"))  # fmt: skip


LOW_IS_NO_PASS = ("评分低不是少做常规体检和筛查的理由。", "A low score is no reason to have fewer routine check-ups and screenings.")


def _framing(s: dict[str, Any], short: bool = False, low: bool = False) -> str:
    """What the placement means; for a low disease score it ends by saying screening still applies."""
    text = _framing_body(s, short, low)
    pct = (s.get("result") or {}).get("percentile")
    clearly_low = pct is not None and pct <= 20  # the two lowest bands; mid-range scores are not called low
    # a score of something a check measures says it for every percentile (MEASURED), so not twice here
    plain_disease = s.get("kind") == "disease" and not s.get("measurement")
    return _sentences(text, T(*LOW_IS_NO_PASS)) if clearly_low and plain_disease else text


def _framing_body(s: dict[str, Any], short: bool, low: bool) -> str:
    c = s.get("context")
    if c and c.get("kind") == "lifetime_risk_by_quintile":
        return T((f"同一项研究里，评分最高的五分之一人群到 {c['to_age']} 岁的终生风险约 {_num(c['top'])}%，"
                  f"最低的五分之一约 {_num(c['bottom'])}%：也就是说，即使在评分最高的那群人里，也有约 "
                  f"{100 - c['top']:.0f}% 的人到 {c['to_age']} 岁没有得{s['trait_zh']}。"
                  "研究人群的分档和这里的参考人群不完全相同，只能大致对照。"),
                 (f"In the same study, the fifth of people with the highest scores had a lifetime risk of about "
                  f"{_num(c['top'])}% by age {c['to_age']}, and the lowest fifth about {_num(c['bottom'])}%: in other "
                  f"words, even among the people with the highest scores, about {100 - c['top']:.0f}% had not developed "
                  f"this disease by age {c['to_age']}. The study's score groups are not quite the same as the reference "
                  "people here, so the comparison is only rough."))  # fmt: skip
    # a low score must not read as reassurance, so that half of the sentence comes first
    first = (T("评分低的人也可能得这个病，很多评分高的人一辈子也不会得。",
               "People with low scores can also get this disease, and many people with high scores never get it.") if low
             else T("很多评分高的人一辈子也不会得这个病，评分低的人也可能得。",
                    "Many people with high scores never get this disease, and people with low scores can also get it."))  # fmt: skip
    return first if short else _sentences(first, T(*NO_ABSOLUTE))


def _unplaced_text(s: dict[str, Any], a: dict[str, Any]) -> str:
    st = s["status"]
    cov = s.get("coverage") or {}
    if st == "no_callable":
        return T(("这个样本没有[[callable|可评估区域]]的信息：只看携带的变异会让每个评分都偏高，所以没有计算。"
                  "这是“无法判断”，不是一个结果。"),
                 ("This sample has no information on [[callable|callable regions]]: looking only at the variants it "
                  "carries would push every score up, so no score was computed. This is \"cannot tell\", not a "
                  "result."))  # fmt: skip
    if st == "sex_unknown":
        sex = _sex(s["sex"])
        return T(f"这个评分只适用于{sex}，样本没有登记性别，所以没有计算。",
                 f"This score applies only to {sex}; the sample has no registered sex, so it was not computed.")
    if st == "too_few_sites":
        share, need = 100 * (cov.get("weight_share_assessed") or 0), 100 * a["min_weight_share"]
        # one decimal when a whole number would print the threshold itself ("75% (at least 75% needed)")
        shown = f"{min(share, need - 0.1):.1f}" if share < need <= round(share) else f"{share:.0f}"
        return T((f"能确定基因型的位点只占这个评分总权重的 {shown}%"
                  f"（至少需要 {need:.0f}%），用这么少的位点算出的排位不可靠，所以无法判断。"),
                 (f"The sites whose genotype is known carry only {shown}% of this score's total weight (at least "
                  f"{need:.0f}% is needed); a ranking computed from so few sites is not reliable, so we cannot "
                  "tell."))  # fmt: skip
    if st == "reference_mismatch":
        anc = a.get("ancestry") or {}
        if anc.get("status") is None:
            return T("祖源分析还没有为这个样本运行。评分要先知道该和哪个人群比较，所以暂时无法判断。",
                     "The ancestry analysis has not been run for this sample yet. A score first needs to know which "
                     "population to compare with, so for now we cannot tell.")  # fmt: skip
        if anc.get("share_eas") is not None and anc["share_eas"] < anc.get("threshold", 0.8):
            share, need = 100 * anc["share_eas"], 100 * anc.get("threshold", 0.8)
            return T((f"祖源分析显示东亚成分约 {share:.0f}%，低于 {need:.0f}%。"
                      "这里唯一的参考人群是东亚人；拿它比较，会把祖源上的差别误当成风险上的差别，所以无法判断。"),
                     (f"The ancestry analysis shows an East Asian share of about {share:.0f}%, below {need:.0f}%. "
                      "The only reference population here is East Asian; comparing with it would mistake differences "
                      "in ancestry for differences in risk, so we cannot tell."))  # fmt: skip
        return T("祖源分析没能给出可用的结果，评分没法放到合适的人群里比较，所以无法判断。",
                 "The ancestry analysis did not give a usable result, so the score cannot be compared with a suitable "
                 "population, and we cannot tell.")  # fmt: skip
    return T("无法判断。", "Cannot tell.")


def prs_plain(a: dict[str, Any]) -> dict[str, Any]:
    """Plain-Chinese sentences for a result of `prs.run.summarise`."""
    if not a.get("available"):
        if a.get("reason") == "reference_missing":
            return {"status": "not_run", "text": T("多基因评分的参考数据还没有建立，所以没有结果。",
                                                   "The reference data for polygenic scores has not been built yet, "
                                                   "so there are no results."),
                    "command": "uv run genomemo prs fetch && uv run genomemo prs build"}  # fmt: skip
        return {"status": "not_run", "text": T(*NOT_RUN), "command": f"uv run genomemo prs run {a['sample']}"}
    n = (a.get("reference") or {}).get("n")
    items: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    for s in a["scores"]:
        base = {"id": s["key"], "title": _trait(s), "pgs_id": s["pgs_id"], "status": s["status"], "kind": s["kind"],
                "group": s.get("group") or ("check" if _is_check(s) else None), "evidence": s["evidence"]}  # fmt: skip
        if s["status"] == "not_applicable":
            sex = _sex(s["sex"])
            skipped.append(base | {"text": T(f"只适用于{sex}，这个样本不适用，没有计算。",
                                             f"Applies only to {sex}; it does not apply to this sample and was not "
                                             "computed.")})  # fmt: skip
            continue
        if s["status"] != "ok":
            why = _unplaced_text(s, a)
            items.append(base | {"confidence": "unknown", "text": why, "short": why})
            continue
        pct = s["result"]["percentile"]
        if _is_check(s):
            head = T(f"{_short(s)}评分{_pct_text(pct, n)}。这一项用来检验流程是否正常，不是健康结论。",
                     f"{_short(s)}: the score is {_pct_text(pct, n)}. This one is used to check that "
                     "the pipeline works; it is not a health conclusion.")  # fmt: skip
            text = _sentences(head, _effect_text(s), T("实际身高还取决于营养等环境因素。",
                                                       "Actual height also depends on nutrition and other "
                                                       "environmental factors."))  # fmt: skip
            short = head
        else:
            head = T(f"{s['trait_zh']}的评分{_pct_text(pct, n)}，{band(pct)}。",
                     f"{_trait(s)}: the score is {_pct_text(pct, n)}, {band(pct)}.")
            if s["kind"] == "quantitative":  # a measured trait: no disease framing, the measurement is the answer
                text = _sentences(head, T(*HIGHER_IS_HIGHER), _effect_text(s), _measured(s))
                short = _sentences(head, T(*HIGHER_IS_HIGHER), _measured(s))
            else:
                text = _sentences(head, _effect_text(s), _framing(s, low=pct < 50), _measured(s))
                short = _sentences(head, _framing(s, short=True, low=pct < 50), _measured(s))
        items.append(base | {"confidence": "hint", "text": text, "short": short, "percentile": pct,
                             "z": s["result"]["z"], "band": band(pct)})  # fmt: skip
    anc = a.get("ancestry") or {}
    ref = T((f"比较对象：千人基因组计划里 {n} 位东亚人（北京汉族、南方汉族、西双版纳傣族、东京日本人、越南京族），"
             "彼此之间没有近亲：家系记录里的子女不算在内，从基因组看出是近亲（到堂表兄弟姐妹这一层）的，每对只留一人。"
             f"评分按每个人在东亚内部的位置（祖源分析的两个主成分）做了校正。百分位就是在这 {n} 人里的排位，本身有几个百分点的误差。"),
            # numbers=False: the project's English name carries "1000" (千人基因组计划 = the 1000 Genomes Project)
            (f"Compared with: {n} East Asian people from the 1000 Genomes Project (Han Chinese in Beijing, Southern Han "
             "Chinese, Dai in Xishuangbanna, Japanese in Tokyo, Kinh in Vietnam), with no close relatives among them: "
             "children recorded in the family trees are left out, and of each pair the genomes show to be close "
             "relatives (first cousins or closer), only one is kept. The scores were adjusted for each person's position "
             "within East Asia (two principal components of the ancestry analysis). A percentile is the rank among "
             f"these {n} people and itself has an error of a few percentage points."), numbers=False)  # fmt: skip
    if anc.get("share_eas") is not None and anc["share_eas"] >= anc.get("threshold", 0.8):
        share = 100 * anc["share_eas"]
        ref += T(f"这份基因组的祖源分析显示东亚成分约 {share:.0f}%，所以用这组人比较是合适的。",
                 f" The ancestry analysis of this genome shows an East Asian share of about {share:.0f}%, so comparing "
                 "with this group is appropriate.")  # fmt: skip
    placed = [i for i in items if i["confidence"] == "hint"]
    return {
        "status": "ok" if placed else "unknown", "intro": T(*INTRO),
        "hint_reason": T(HINT_REASON[0].format(n=n or "约 500"), HINT_REASON[1].format(n=n or "about 500")),
        "reference": ref,
        "items": items, "skipped": skipped,
        "used": f"{len(placed)} / {len(items)}", "no_absolute": T(*NO_ABSOLUTE),
        "limits": T(("这些评分不包括罕见的高影响变异（例如 BRCA1/2、LDLR、MLH1），它们由临床筛查部分评估；"
                     "评分低不能排除它们。这不是临床检测。"),
                    ("These scores do not include rare high-impact variants (for example in BRCA1/2, LDLR, MLH1); "
                     "those are assessed by the clinical screen. A low score does not rule them out. This is not a "
                     "clinical test.")),
    }  # fmt: skip
