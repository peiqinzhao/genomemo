"""Plain wording of the carrier screen (`carrier.view`), for the 临床发现 page (`#carrier`), the report's summary
line and the tools. Composed when it is read, from the stored `carrier_screen` rows and, for the cards, from the
same report helpers that word the clinical findings and the read-based checks, so the two never disagree.

Rules
  - Conclusion first: what being a carrier means, that it matters only with a partner who carries a variant in
    the same gene (X-linked: for sons), that the partner can be tested, and that this is not a clinical carrier
    screen (copy number, repeat sizing and validated coverage are what a clinical laboratory adds).
  - Cards: every `carrier` gene (one card per variant or read-module result; the two alpha-globin genes share
    theirs), then every `unclear` gene. `see_findings` genes get no card: a line in the table points to where the
    result is worded (the clinical findings, or the report's health section for a read-module result).
  - A heterozygous X-linked variant in a woman is worded here as carrier status with the sons' risk; the clinical
    findings page lists the same variant as a health item (some carriers have symptoms), and the card says so.
  - `sensitive` rows (FMR1 when `repeats` ran) carry `sensitive: true` and are hidden by the page until the reader
    chooses to see sensitive items; they are never counted. Nothing from the GBA1 Parkinson's statement is used.
  - No residual-risk number: "nothing found" lowers the chance and does not remove it, said in words. The paper's
    own carrier frequencies are passed on as the paper's (Tables 1-4: highest gnomAD population; Table 5: the
    population it names), never as this person's chance.
"""

from __future__ import annotations

from typing import Any

from .queries import _rows, has_table

STATUS_ZH = {
    "carrier": "携带者", "see_findings": "不是携带者结果，见临床发现", "unclear": "看到了，但说不清",
    "none_found": "在能评估的范围内没有发现", "not_assessable": "无法评估",
}  # fmt: skip
SENTENCE_ZH = {
    "carrier": "查出是携带者的 {n} 个", "see_findings": "不是携带者结果、要看临床发现的 {n} 个",
    "unclear": "看到了但说不清的 {n} 个", "none_found": "在能评估的范围内没有发现的 {n} 个",
    "not_assessable": "无法评估的 {n} 个",
}  # fmt: skip
GENERAL_NOT_SEEN = ("deep_intronic", "unclassified", "rearrangements")
# Table 5 names the population its published frequency was measured in (footnotes of the table).
PAPER_POPULATION_ZH = {"AJ": "德系犹太人", "PR": "波多黎各人", "SEA and others": "东南亚等人群", "US panethnic": "美国各族裔合计",
                       "Caucasians": "欧洲裔"}  # fmt: skip
NOT_SEEN_ZH = {
    "copy_number": "整个外显子或整个基因的缺失、重复（[[cnv|拷贝数变化]]）：小变异列表看不到",
    "copy_number_partly": ("整个外显子或整个基因的缺失、重复：只能看到 300 个碱基以上的一部分，而且只作为测序服务商结构变异文件里的线索"
                           "（短读长测序大约只能找到一半的真实缺失）；没有记录不等于没有缺失"),
    "exon_cnv_dmd": "DMD 的致病变异很多是整段外显子的缺失或重复，正是这份数据最看不清的一类",
    "copy_number_read": "拷贝数由读段工具判断；SMN1 内部的小变异，以及两份 SMN1 在同一条染色体上的情况，它看不到",
    "rare_deletions": "读段工具评估的几种缺失以外的类型，以及“一条染色体少一个、另一条多一个”的组合",
    "repeat_expansion": ("这种病常见的病因是一段[[repeat|重复序列]]变长，要用读段工具量长度"
                         "（genomemo reads repeats），这个样本还没有量"),
    "repeat_sizing": "很长的[[repeat|重复序列]]从短读长数据量不准（比读段还长的只能说“至少多少次”），也可能整个漏掉",
    "repeat_not_assessed": "与这种病有关的[[repeat|重复序列]]（FRAXE）没有评估：本项目没有整理它的正常和致病长度范围",
    "near_identical_copy": "基因的一部分与另一个几乎相同的拷贝（[[pseudogene|假基因]]）很像，短读长测序不一定分得开",
    "hard_to_map": "编码区有一部分落在短读长难以准确定位的区域",
    "sex_unknown": "没有登记性别：X 染色体上的结果无法解读",
    "deep_intronic": "内含子深处和调控区的变异",
    "unclassified": "[[clinvar|ClinVar]] 还没有判定为致病的变异（最多作为线索，见“罕见变异线索”页）",
    "rearrangements": "倒位等结构重排",
}  # fmt: skip

INTRO = (
    "这一节按一份公开的基因清单逐个回答：你是不是某种[[recessive|隐性遗传]]病或 X 连锁遗传病的[[carrier|携带者]]。"
    "携带者本人通常不受影响，它关系的是孩子：隐性遗传病只有在伴侣的同一个基因也带有致病变异时，孩子才可能患病"
    "（每次怀孕约四分之一）；X 连锁遗传病由母亲携带时，每个儿子有一半的可能受影响。伴侣可以去做同样的检测。"
)
NOT_CLINICAL = (
    "这不是临床的携带者筛查。临床实验室的筛查会查拷贝数、量重复序列的长度，并且在每个基因上验证过检出能力，"
    "这些这份数据做不到。关系到怀孕的决定，需要以临床检测为准。"
)
NEGATIVE = (
    "“没有发现”降低了你是携带者的可能，但不能排除：查不到的变异类型（见每个基因的“看不到的”）仍然可能存在。"
    "降低了多少取决于每个基因的检出率，本项目没有可靠的来源，所以不给数字。"
)
LIST_NOTE = (
    "基因清单是美国医学遗传学与基因组学学会（ACMG）2021 年推荐的第 3 级清单：{ar} 个隐性遗传基因和 {xl} 个 X 连锁基因"
    "（Gregg 等，Genet Med 2021，PMID 34285390）。它是为美国的筛查制定的，主要按 gnomAD 各人群里最高的携带率挑选，不是专为中国人群定的。"
)
FREQ_NOTE = ("“论文列出的携带率”是这篇论文表格里的数字：表 1-4 是 gnomAD 各人群中最高的携带率，不一定是东亚人群的；"
             "表 5 是论文引用的某个人群的数字。它只说明这个基因为什么在清单上，不是你的概率。")
FMR1_PREMUTATION = (  # panels/repeats.yaml, FMR1 notes and sources
    "前突变本人不会得脆性 X 综合征。母亲的每个孩子有一半的可能得到带前突变的那条 X 染色体；传下去时它可能变长成为全突变，"
    "长度越长越可能：超过 100 次的等位基因，传下去时变成全突变的可能在 98% 以上（EMQN 2015，PMID 25227148）。"
    "父亲传下去的前突变不会变成全突变（GeneReviews，PMID 20301558）。"
)
REPORT_LINE ="按 ACMG 推荐的 {n} 个基因逐个看过：{parts}。逐个基因的结果、覆盖程度和看不到的变异类型在“临床发现”页的携带者筛查一节。"


def _pct(x: float | None) -> str:
    return "?" if x is None else f"{x * 100:.0f}%"


def summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Counts per status without the sensitive rows, and the sentence the page and the report use."""
    shown = [r for r in rows if not r.get("sensitive")]
    counts = {s: sum(r["status"] == s for r in shown) for s in STATUS_ZH}
    parts = [SENTENCE_ZH[s].format(n=counts[s]) for s in ("carrier", "see_findings", "unclear", "none_found", "not_assessable")
             if counts[s] or s in ("carrier", "none_found", "not_assessable")]  # fmt: skip
    hidden = [r["gene"] for r in rows if r.get("sensitive")]
    out = {"counts": counts, "n_genes": len(rows), "n_counted": len(shown), "hidden_genes": hidden,
           "sentence": "；".join(parts)}  # fmt: skip
    if hidden:
        out["hidden_note"] = (f"{'、'.join(hidden)}（脆性 X 综合征）已经评估，但它的结果属于敏感条目，默认隐藏，"
                              "也不计入上面的数字。是否查看由你决定；这个选择与报告和“性状”页共用。")
    return out


def report_line(rows: list[dict[str, Any]], other_genes: list[str] | None = None) -> str:
    """The report's line; `other_genes`: genes of the report's carrier items that are not on the list."""
    s = summary(rows)
    listed = {r["gene"] for r in rows}
    outside = sorted({x for x in other_genes or [] if x and x not in listed})
    tail = f"上面的 {'、'.join(outside)} 不在这份清单上，不计入这些数字。" if outside else ""
    return REPORT_LINE.format(n=s["n_genes"], parts=s["sentence"]) + tail


# --------------------------------------------------------------------------- per gene


def gene_note(r: dict[str, Any], command: str) -> str:
    """One sentence for the gene's row in the table: what its status rests on."""
    status, pattern, reasons = r["status"], r.get("pattern"), r.get("reasons") or []
    module = r.get("module")
    if status == "carrier":
        if pattern == "x_linked_carrier":
            return "一条 X 染色体上带有致病变异：携带者，每个儿子有一半的可能受影响。见上面的卡片。"
        if r.get("basis") in ("smn", "hba", "gba1", "repeats"):
            return "从原始测序读段判断为携带者（推断，不是临床检测）。见上面的卡片。"
        return "带有一份被 ClinVar 报告为致病的变异：携带者。见上面的卡片。"
    if status == "see_findings":
        where = "报告的健康部分" if r.get("basis") in ("smn", "hba", "gba1", "repeats") else "这一页上方的临床发现"
        extra = {
            "hemizygous": "男性只有一条 X 染色体，这一份就是全部，所以它不是携带者状态，可能与本人的健康有关。",
            "two_variants_phase_unknown": "有两个致病变异，不知道是否在同一条染色体上：可能只是携带者，也可能符合发病条件。",
            "dominant_or_recessive": "这个基因的疾病有不同的遗传方式：它也可能只是携带者状态，临床发现里有说明。",
            "dominant": "这个变异对应的疾病被记录为显性遗传：一份就可能有影响。",
            "repeat_and_small_variant": "读到一个变长的重复，又有一个致病的小变异，不知道是否在同一条染色体上。",
        }.get(pattern, "这里的发现可能与你本人的健康有关。")
        return f"不是携带者结果。{extra}解读见{where}，这里不重复。"
    if status == "unclear":
        if pattern == "low_quality_call":
            return "读到一个被报告为致病的变异，但检测质量不足，可能是测序假象：既不能说是携带者，也不能说没有。"
        if pattern == "near_identical_copy_call":
            other = next((x.split(":", 1)[1] for x in reasons if x.startswith("near_identical_copy:")), "另一个拷贝")
            return f"读到一个被报告为致病的变异，但它所在的一段与 {other} 几乎相同，读段可能来自那里：需要专门的检测才能确定。"
        if pattern == "sex_unknown":
            return "X 连锁基因上读到致病变异，但没有登记性别，无法判断它意味着携带还是本人受影响。"
        if pattern == "unsized_allele":
            return "有一个等位基因太长，量不出确切的重复次数：可能正常，也可能变长。"
        return "看到了一些东西，但既不能读作携带者，也不能读作没有。"
    if status == "none_found":
        level = r.get("coverage_level")
        base = {
            "smn1_two_or_more": "SMN1 有两份或更多拷贝，没有发现携带的迹象（不能完全排除：两份在同一条染色体上，或 SMN1 内部的小变异，拷贝数都看不出来）。",
            "no_deletion_found": "没有发现评估过的几种 α 基因缺失；α 基因内的点突变由小变异列表负责。",
            "gba1_none_found": "读段工具列出的已知致病变异一个都没有找到（只覆盖它名单上的变异）。",
            "no_expansion_seen": "没有看到重复序列变长（不等于没有：很长的扩增可能整个漏掉）。",
            "intermediate_allele": "重复次数在中间范围：本人一般不因此发病，不算携带者结果。",
        }.get(pattern, "在能评估的范围内，没有发现已知的致病变异。")
        if "small_variants_not_assessed" in reasons:
            base += "基因内的小变异没能评估（可评估区域不足）。"
        elif level == "partial" and pattern == "nothing_found":
            base += "但这个基因只有一部分测得到，所以把握较低。"
        elif level == "partial" and r["gene"] in ("HBA1", "HBA2", "GBA1", "FXN"):
            base += "基因内的小变异只有一部分测得到。"
        if "sex_unknown" in reasons:
            base += "没有登记性别，X 连锁基因的结果只能当作线索。"
        return base
    # not_assessable
    if pattern == "module_not_run":
        return f"这个基因要从原始测序读段判断（{_module_command(module, command)}），这一步还没有运行，需要原始测序读段（CRAM）。不是“没有”。"
    if pattern == "module_no_call":
        return "试过从原始测序读段判断，工具没有给出可靠的结果。不是“没有”。"
    if pattern == "no_caller":
        return ("CYP21A2 与几乎相同的假基因 CYP21A1P 紧挨着，基因转换、融合和拷贝数变化都读不出来，本项目也没有专门的工具。"
                "先天性肾上腺皮质增生症的携带者状态需要临床检测。")
    if pattern == "no_callable":
        return "这个样本没有可评估区域的信息，没有记录不能当作没有变异。"
    if pattern == "no_data_on_chromosome":
        return "这份数据没有覆盖这个基因所在的染色体。"
    if pattern == "low_coverage":
        return f"编码区只有 {_pct(r.get('cds_callable_share'))} 可评估，不足一半，没有发现也说明不了什么。"
    if pattern == "screen_not_run":
        return "临床筛查（genomemo screen）还没有为这个样本运行。"
    return "无法评估。不是“没有”。"


def _module_command(module: str | None, command: str) -> str:
    from .carrier import MODULE_COMMAND

    sample = command.rsplit(" ", 1)[-1]
    return f"uv run {MODULE_COMMAND.get(module or '', 'genomemo reads')} {sample}"


def _paper_frequency(pf: dict[str, Any] | None) -> str | None:
    if not pf or not pf.get("value"):
        return None
    if pf.get("value") == "U":
        return "论文没有给出美国一般人群的数字"
    if pf.get("kind") == "max_gnomad":
        # the paper prints a proportion (0.119837): the same number as "about 1 in N people", which a lay reader can use
        try:
            share = float(pf["value"])
        except (TypeError, ValueError):
            share = 0.0
        if 0 < share < 1:
            return f"约每 {round(1 / share)} 人中 1 人（论文印的是 {pf['value']}；gnomAD 里携带率最高的那个人群，不一定是东亚人）"
        return f"{pf['value']}（gnomAD 中最高的人群）"
    population = PAPER_POPULATION_ZH.get(str(pf.get("population") or ""), pf.get("population") or "论文引用的人群")
    return f"{pf['value']}（{population}）"


# --------------------------------------------------------------------------- cards


def _xl_carrier(item: dict[str, Any], gene: str, condition: str) -> dict[str, Any]:
    """A woman's heterozygous X-linked variant, worded as carrier status (the report words it as a health item)."""
    return {
        **item, "section": "carrier", "tier": "carrier",
        "title": f"{gene} 基因：{condition}的[[carrier|携带者]]（X 连锁）",
        "what": (f"你的一条 X 染色体上带有一份被报告为[[pathogenic|致病]]的变异，另一条是正常的。{condition}是 X 连锁遗传的："
                 "你的每个儿子有一半的可能得到这条 X 染色体而受影响，每个女儿有一半的可能成为携带者。"
                 "有些女性携带者自己也会有症状，通常比男性轻；这个变异在临床发现里也列为与本人健康有关的一条。"),
        "todo": (f"有生育计划时，把这一条告诉医生或遗传咨询师。它需要先在临床实验室确认；{gene} 相关的症状是否需要检查，"
                 "也可以一并咨询。"),
    }  # fmt: skip


def _unclear_card(r: dict[str, Any], command: str) -> dict[str, Any]:
    gene, cond = r["gene"], r["condition_zh"]
    return {
        "id": f"carrier:{gene}:unclear", "kind": "carrier_unclear", "section": "carrier", "tier": "check",
        "title": f"{gene}（{cond}）：看到了，但说不清", "what": gene_note(r, command),
        "sure": "这一条只能算线索：它既不是携带者结果，也不是“没有发现”。",
        "confidence": "hint", "todo": "如果这个基因对你有意义（例如伴侣是这个基因的携带者），请临床实验室专门检测它。",
        "caveats": [], "sensitive": bool(r.get("sensitive")), "facts": {"gene": gene, "status": "unclear"}, "links": [],
    }  # fmt: skip


def cards(con, sample: str, rows: list[dict[str, Any]], command: str) -> list[dict[str, Any]]:
    """Report-style items for the carrier genes (first) and the unclear ones. The wording of a variant or a
    read-module result is the report's own; a woman's X-linked variant is re-worded as carrier status."""
    from . import report

    want = [r for r in rows if r["status"] in ("carrier", "unclear")]
    if not want:
        return []
    genes = sorted({e["gene"] for r in want for e in r.get("evidence") or [] if e["source"] == "findings" and e.get("gene")})
    frows: dict[str, dict[str, Any]] = {}
    if genes and has_table(con, "findings"):
        found = _rows(con, "SELECT * FROM findings WHERE sample = $s AND gene IN (SELECT unnest($g))", {"s": sample, "g": genes})
        for f in report._with_allele_numbers(con, found):
            frows[f"{f['chrom']}:{f['pos']} {f['ref']}>{f['alt']}"] = f
    module_rows: dict[str, Any] = {}
    out: list[dict[str, Any]] = []
    seen: set[str] = set()
    for r in sorted(want, key=lambda x: x["status"] != "carrier"):
        if r["status"] == "unclear" and not any(e["role"] == "unclear" and e["source"] == "repeats" for e in r.get("evidence") or []):
            out.append(_unclear_card(r, command))
            continue
        for e in r.get("evidence") or []:
            # a low-quality call beside a carrier result is said in the table's note, not carded
            if not (e["role"] == "carrier" or (e["role"] == "unclear" and e["source"] == "repeats")):
                continue
            key = f"{e['source']}:{e['ref']}"
            if key in seen:  # HBA1 and HBA2 share the cluster's evidence
                continue
            seen.add(key)
            item = None
            if e["source"] == "findings" and e["ref"] in frows:
                f = frows[e["ref"]]
                item = report._finding_item(dict(f), f.get("n_plp_in_gene") or 1)
                if e.get("pattern") == "x_linked_carrier":
                    item = _xl_carrier(item, r["gene"], r["condition_zh"])
            elif e["source"] in ("smn", "hba", "gba1", "repeats"):
                mrow = module_rows.get(key) or _module_row(con, sample, e["source"], e["ref"])
                if mrow is not None:
                    item = (report._gba1_checks(mrow)[0] if e["source"] == "gba1" else report._smn_check(mrow) if e["source"] == "smn"
                            else report._hba_check(mrow) if e["source"] == "hba" else report._repeat_item(mrow))  # fmt: skip
            if item is None:
                continue
            item = {**item, "id": f"carrier:{key}", "sensitive": bool(item.get("sensitive") or r.get("sensitive")),
                    "caveats": list(item.get("caveats") or [])}  # fmt: skip
            if e.get("pattern") == "premutation":  # FMR1, a woman, an allele sized in 55-200 (panels/repeats.yaml)
                item["title"] = "FMR1：一个等位基因的重复次数在前突变范围：脆性 X 综合征的[[carrier|携带者]]，需要确认"
                item["caveats"].insert(0, FMR1_PREMUTATION)
            if "may_be_same_variant" in (r.get("reasons") or []):
                item["caveats"].append("读段工具和小变异列表都报告了 GBA1 的致病变异，可能是同一个变异，也可能是两个：分不清时按一个计。")
            if "read_together" in (r.get("reasons") or []):
                item["caveats"].append("α 珠蛋白基因上有不止一个结果（缺失和点突变，或几个点突变），要合在一起看：请医生或遗传咨询师一并解读。")
            out.append(item)
    return out


def _module_row(con, sample: str, table: str, ref: str) -> dict[str, Any] | None:
    if not has_table(con, table):
        return None
    if table == "repeats":
        got = _rows(con, "SELECT * FROM repeats WHERE sample = ? AND locus = ?", [sample, ref])
    else:
        got = _rows(con, f'SELECT * FROM "{table}" WHERE sample = ?', [sample])
    return got[0] if got else None


# --------------------------------------------------------------------------- the whole view


def gene_rows(rows: list[dict[str, Any]], command: str, paper: dict[str, Any]) -> list[dict[str, Any]]:
    out = []
    for r in rows:
        specific = [k for k in r.get("not_seen") or [] if k not in GENERAL_NOT_SEEN]
        leads = [e for e in r.get("evidence") or [] if e["role"] == "lead"]
        notes = [e for e in r.get("evidence") or [] if e["role"] == "note"]
        out.append({
            "gene": r["gene"], "paper_symbol": r.get("paper_symbol"), "table_no": r.get("table_no"),
            "inheritance": r["inheritance"], "condition_zh": r["condition_zh"], "conditions": r.get("conditions"),
            "status": r["status"], "pattern": r.get("pattern"), "confidence": r.get("confidence"),
            "reasons": r.get("reasons"), "sensitive": bool(r.get("sensitive")), "module": r.get("module"),
            "basis": r.get("basis"), "note": gene_note(r, command),
            "coverage": {k: r.get(k) for k in ("coverage_level", "cds_bp", "cds_callable_share", "cds_hard_to_map_share",
                                               "plp_sites", "plp_sites_assessable", "plp2_sites", "plp2_sites_assessable")},
            "not_seen": [{"key": k, "text": NOT_SEEN_ZH.get(k, k)} for k in specific],
            "leads": [{"source": e["source"], "ref": e["ref"], "tier": e.get("tier"), "kind": e.get("detail")} for e in leads],
            "lead_note": ("这个基因里有计算机预测的罕见变异线索（ClinVar 没有判定），仅是线索，不改变这里的结果。见“罕见变异线索”页。"
                          if leads else None),
            "review_note": ("这个基因里有一个提交者之间意见不一、或证据不足的致病记录，筛查没有把它算作致病；见临床发现的“证据有争议”一级。"
                            if any(e.get("pattern") == "review" for e in notes) else None),
            "paper_frequency": _paper_frequency(paper.get(r["gene"])),
            "link": _where(r),
        })  # fmt: skip
    return out


def _where(r: dict[str, Any]) -> dict[str, str] | None:
    """Where a result this view does not re-word is worded: the clinical findings tier, or the report."""
    if r["status"] not in ("see_findings", "unclear"):
        return None
    if r.get("basis") == "repeats":
        return {"to": "/#repeats", "label": "报告的“重复序列扩增”一节"}
    if r.get("basis") in ("smn", "hba", "gba1"):
        return {"to": "/#health" if r["status"] == "see_findings" else "/#carrier", "label": "报告里的这一条"}
    tier = next((e.get("tier") for e in r.get("evidence") or [] if e["source"] == "findings" and e["role"] in
                 ("affected", "unclear") and e.get("tier")), None)  # fmt: skip
    return {"to": f"/findings#tier-{tier}", "label": "临床发现里的这一条"} if tier else None


def compose(con, sample: str, rows: list[dict[str, Any]], run: dict[str, Any]) -> dict[str, Any]:
    from .carrier import PanelError, load_panel

    command = f"uv run genomemo carrier run {sample}"
    try:
        panel = load_panel()
        paper, source = {g.symbol: g.paper_frequency for g in panel.genes}, panel.source
    except (OSError, PanelError):
        paper, source = {}, {}
    counts = (run.get("panel") or {}).get("counts") or {}  # the list the run used
    sex = run.get("sex")
    sex_note = None
    if sex not in ("male", "female"):
        sex_note = ("没有登记性别：X 连锁基因上的结果无法解读（男性只有一条 X 染色体）。在 data/samples.toml 里登记 sex 之后，"
                    f"重新运行 {command}。")
    elif sex == "male":
        sex_note = ("你登记的是男性，只有一条 X 染色体：X 连锁基因上的致病变异会影响本人，而不是“携带”；"
                    "它会传给每个女儿（成为携带者），不会传给儿子。")
    inputs = run.get("inputs_present") or {}
    missing = [f"uv run {c} {sample}" for m, c in (("smn", "genomemo reads smn"), ("hba", "genomemo reads hba"),
                                                    ("gba1", "genomemo reads gba1"), ("repeats", "genomemo reads repeats"))
               if not inputs.get(m)]  # fmt: skip
    listed = {r["gene"] for r in rows}
    off_list = []
    if has_table(con, "findings") and "gene" in {c[0] for c in con.execute("DESCRIBE findings").fetchall()}:
        off_list = sorted({r[0] for r in con.execute(
            "SELECT DISTINCT gene FROM findings WHERE sample = ? AND tier = 'carrier' AND gene IS NOT NULL", [sample]
        ).fetchall()} - listed)  # fmt: skip
    return {
        "off_list_note": (f"临床发现里还有 {'、'.join(off_list)} 的携带者条目：这些基因不在这份清单上，所以不在上面的数字里，"
                          "解读见上方“携带者”一级。") if off_list else None,
        "intro": INTRO, "not_clinical": NOT_CLINICAL, "negative": NEGATIVE,
        "list_note": LIST_NOTE.format(ar=counts.get("autosomal_recessive", "?"), xl=counts.get("x_linked", "?")),
        "freq_note": FREQ_NOTE, "sex_note": sex_note,
        "general_not_seen": [{"key": k, "text": NOT_SEEN_ZH[k]} for k in GENERAL_NOT_SEEN],
        "summary": summary(rows), "cards": cards(con, sample, rows, command),
        "genes": gene_rows(rows, command, paper),
        "missing_steps": missing,
        "panel": {"citation": source.get("citation"), "pmid": source.get("pmid"), "read": source.get("read"),
                  "version": (run.get("panel") or {}).get("version"), "counts": counts},
    }  # fmt: skip
