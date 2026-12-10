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
  - Exon-level copy number (`exon_copies`, and `sv_leads` deletions that remove whole coding exons): every gene the
    step reads carries one line (`exon_line`: exons read, nothing seen with the measured detection limits; no_call
    with its reason; not run with the command). A deletion makes the gene unclear and is worded "if real, one copy
    lacks exons a-b: that is how a carrier looks; confirm with MLPA or qPCR", or "may affect you, not only children"
    when no copy is left or a carrier variant sits in the same gene; weak events and duplications are a note
    (`exon_note`; DMD has a sentence of its own). The page's short list of reported events (`exons`) leaves the
    sensitive rows out, like the counts.
  - CFTR's row carries `tract_note`: whether its 5T tract was also counted in the reads (`cftr_tract`): no listed
    5T seen, a listed 5T read (worded in the clinical findings), no result (5T read from the VCF only, never "no
    5T"), or not run (the command). A 5T row whose two readings differ makes CFTR unclear (`tract_routes_differ`):
    neither reading is relied on.
  - No residual-risk number: "nothing found" lowers the chance and does not remove it, said in words. The paper's
    own carrier frequencies are passed on as the paper's (Tables 1-4: highest gnomAD population; Table 5: the
    population it names), never as this person's chance.
"""

from __future__ import annotations

from typing import Any

from .i18n import T, get_lang, has_cjk, plural
from .queries import _rows, has_table

# Module-level tables hold (Chinese, English) pairs, resolved with T(*TABLE[key]) when a sentence is built.
STATUS_ZH = {
    "carrier": ("携带者", "carrier"), "see_findings": ("不是携带者结果，见临床发现", "not a carrier result, see the clinical findings"),
    "unclear": ("看到了，但说不清", "seen, but unclear"),
    "none_found": ("在能评估的范围内没有发现", "nothing found in what could be assessed"),
    "not_assessable": ("无法评估", "could not be assessed"),
}  # fmt: skip
# English: {genes} is the count with its noun ("1 gene", "12 genes").
SENTENCE_ZH = {
    "carrier": ("查出是携带者的 {n} 个", "{genes} in which you were found to be a carrier"),
    "see_findings": ("不是携带者结果、要看临床发现的 {n} 个", "{genes} with a result that is not a carrier result and is read in the clinical findings"),
    "unclear": ("看到了但说不清的 {n} 个", "{genes} in which something was seen but is unclear"),
    "none_found": ("在能评估的范围内没有发现的 {n} 个", "{genes} with nothing found in what could be assessed"),
    "not_assessable": ("无法评估的 {n} 个", "{genes} that could not be assessed"),
}  # fmt: skip
GENERAL_NOT_SEEN = ("deep_intronic", "unclassified", "rearrangements")
# Table 5 names the population its published frequency was measured in (footnotes of the table).
PAPER_POPULATION_ZH = {"AJ": ("德系犹太人", "Ashkenazi Jewish"), "PR": ("波多黎各人", "Puerto Rican"),
                       "SEA and others": ("东南亚等人群", "South-East Asian and other populations"),
                       "US panethnic": ("美国各族裔合计", "all US ethnic groups combined"),
                       "Caucasians": ("欧洲裔", "of European descent")}  # fmt: skip
NOT_SEEN_ZH = {
    "copy_number": ("整个外显子或整个基因的缺失、重复（[[cnv|拷贝数变化]]）：小变异列表看不到",
                    ("Deletions or duplications of whole exons or of the whole gene ([[cnv|copy-number changes]]): the "
                    "small-variant list (VCF) cannot see them")),
    "copy_number_partly": (("整个外显子或整个基因的缺失、重复：只能看到 300 个碱基以上的一部分，而且只作为测序服务商结构变异文件里的线索"
                            "（短读长测序大约只能找到一半的真实缺失）；没有记录不等于没有缺失"),
                           ("Deletions or duplications of whole exons or of the whole gene: only some of those of 300 bases "
                            "or more can be seen, and only as leads in the sequencing provider's structural-variant files "
                            "(short-read sequencing finds only about half of real deletions); no record does not mean no "
                            "deletion")),
    "copy_number_exons": (("整段外显子的缺失和重复已经从测序深度读过：两个以上外显子的变化大多能看到，单个外显子的很少能看到；"
                           "外显子内部的小段变化、读不了的外显子和多出的拷贝在哪里，都看不到"),
                          ("Deletions and duplications of whole exons were read from the read depth: most changes of two "
                           "or more exons are seen, a single exon seldom; changes inside an exon, exons that cannot be "
                           "read and where an extra copy sits are not seen")),
    "exon_cnv_dmd": ("DMD 的致病变异很多是整段外显子的缺失或重复，正是这份数据最看不清的一类",
                     ("Many pathogenic variants in DMD are deletions or duplications of whole exons, exactly the kind this "
                     "data sees least well")),
    "exon_cnv_dmd_read": (("DMD 的致病变异很多是整段外显子的缺失或重复；这些已经从测序深度读过，两个以上外显子的变化大多能看到，"
                           "单个外显子的很少能看到"),
                          ("Many pathogenic variants in DMD are deletions or duplications of whole exons; these were read "
                           "from the read depth, which sees most changes of two or more exons and seldom a single one")),
    "copy_number_read": ("拷贝数由读段工具判断；SMN1 内部的小变异，以及两份 SMN1 在同一条染色体上的情况，它看不到",
                         ("Copy number is judged by the read-based tool; it cannot see small variants inside SMN1, or two "
                         "copies of SMN1 on the same chromosome")),
    "rare_deletions": ("读段工具评估的几种缺失以外的类型，以及“一条染色体少一个、另一条多一个”的组合",
                       ("Deletion types other than the few the read-based tool assesses, and the combination \"one "
                       "chromosome one gene short, the other one gene extra\"")),
    "repeat_expansion": (("这种病常见的病因是一段[[repeat|重复序列]]变长，要用读段工具量长度"
                          "（genomemo reads repeats），这个样本还没有量"),
                         ("A common cause of this condition is a [[repeat|repeat sequence]] that has grown longer; its "
                          "length has to be measured with the read-based tool (genomemo reads repeats), and it has not "
                          "been measured for this sample yet")),
    "repeat_sizing": ("很长的[[repeat|重复序列]]从短读长数据量不准（比读段还长的只能说“至少多少次”），也可能整个漏掉",
                      ("A very long [[repeat|repeat sequence]] cannot be measured accurately from short-read data (one "
                      "longer than a read can only be given as \"at least so many\" repeats), and it can be missed entirely")),
    "repeat_not_assessed": ("与这种病有关的[[repeat|重复序列]]没有评估：本项目没有整理它的正常和致病长度范围",
                            ("The [[repeat|repeat sequence]] linked to this condition was not assessed: this project has "
                            "not compiled its normal and disease-causing length ranges")),
    "near_identical_copy": ("基因的一部分与另一个几乎相同的拷贝（[[pseudogene|假基因]]）很像，短读长测序不一定分得开",
                            ("Part of the gene closely resembles another, almost identical copy (a [[pseudogene|pseudogene]]), "
                            "and short-read sequencing cannot always tell them apart")),
    "f8_inversions": (("F8 最常见的两种致病变异在这里看不到：22 号内含子倒位和 1 号内含子倒位。重型血友病 A 的家系里约 45% 是前一种"
                       "（PMID 8275087；中国 374 例重型患者里 167 例，44.7%，PMID 33245802），后一种在同一批 374 例里有 10 例（2.7%）；"
                       "中型和轻型里少见（同一研究：72 例中型里 3 例，32 例轻型里 0 例）。两种倒位都发生在几乎相同的重复序列之间"
                       "（约 9.5 kb 和 1 kb），一对读段跨不过去，也不改变拷贝数，所以短读长测序看不到；这里的“没有发现”对它们什么也没有说。"
                       "家里有血友病 A 患者的女性，可以在临床实验室专门检测这两种倒位（长片段 PCR、反向 PCR 或长读长测序）"),
                      ("The two most common disease-causing changes in F8 cannot be seen here: the intron 22 inversion and "
                       "the intron 1 inversion. About 45% of families with severe haemophilia A have the first (PMID "
                       "8275087; 167 of 374 Chinese patients with severe disease, 44.7%, PMID 33245802), and 10 of the "
                       "same 374 (2.7%) had the second; both are rare in moderate and mild disease (same study: 3 of 72 "
                       "moderate cases, 0 of 32 mild cases). Both inversions arise between copies of an almost identical "
                       "repeat (about 9.5 kb and 1 kb) that a pair of reads cannot span, and they change no copy number, "
                       "so short-read sequencing does not show them; \"nothing found\" here says nothing about them. A "
                       "woman with a relative who has haemophilia A can be tested for both inversions in a clinical "
                       "laboratory (long-range PCR, inverse PCR or long-read sequencing)")),
    "rpgr_orf15": (("RPGR 的致病变异多数在最后一个外显子 ORF15 里：英国一个大型队列里是 71%（PMID 38219857），中国 41 个家系里有 29 个"
                    "（PMID 36276946），另一项研究的 80 个变异里是 66%（PMID 14564670）。这个外显子的中段是很长的重复序列，短读长测序经常读错："
                    "在 280 位有长读长组装可以对照的公开样本里，变异列表与组装完全一致的是 149 位；其中 159 位在这个外显子里带有长度变化，"
                    "一致的只有 48 位。所以这一段（1,279 个编码碱基）一律算没有评估，“没有记录”不等于没有变异。"
                    "一项研究用长读长测序重查了 194 位第一轮基因检测阴性的视网膜病变患者，在 27 位里找到了 ORF15 的致病变异（PMID 41686256）。"
                    "家里有 X 连锁视网膜色素变性患者的人，应当请临床实验室专门检测 ORF15"),
                   ("Most disease-causing changes in RPGR lie in its last exon, ORF15: 71% in a large UK cohort (PMID "
                    "38219857), 29 of 41 Chinese families (PMID 36276946), and 66% of the 80 variants of another study "
                    "(PMID 14564670). The middle of that exon is a long repetitive stretch that short-read sequencing "
                    "often misreads: among 280 public genomes that have a long-read assembly to compare with, the "
                    "variant list matched the assembly exactly in 149; 159 of these people carry a change of length in "
                    "this exon, and for them it matched in only 48. So this stretch (1,279 coding bases) always counts as "
                    "not assessed, and \"no record\" does not mean no variant. One study used long-read sequencing to "
                    "re-test 194 patients with retinal disease whose first-line gene test was negative, and found a "
                    "disease-causing ORF15 variant in 27 (PMID 41686256). Someone with a relative who has X-linked "
                    "retinitis pigmentosa should ask a clinical laboratory for a dedicated ORF15 test")),
    "cyp21a2_limits": (("CYP21A2 是从原始测序读段读的（拷贝数，以及一份已知变异清单上的线索）。它看不到：两份完好的拷贝在同一条染色体上、"
                        "另一条上一份都没有；清单以外的变异；基因最后三分之一里的变异（那里没有能把基因和[[pseudogene|假基因]]分开的碱基）"),
                       ("CYP21A2 was read from the raw sequencing reads (the copy number, and leads from a list of known "
                        "variants). It cannot see: two intact copies on one chromosome and none on the other; variants "
                        "outside the list; variants in the last third of the gene (where no base tells the gene from the "
                        "[[pseudogene|pseudogene]])")),
    "hard_to_map": ("编码区有一部分落在短读长难以准确定位的区域",
                    "Part of the coding region lies where short reads are hard to place accurately"),
    "sex_unknown": ("没有登记性别：X 染色体上的结果无法解读", "No sex registered: results on the X chromosome cannot be interpreted"),
    "deep_intronic": ("内含子深处和调控区的变异", "Variants deep inside introns and in regulatory regions"),
    "unclassified": ("[[clinvar|ClinVar]] 还没有判定为致病的变异（最多作为线索，见“罕见变异线索”页）",
                     ("Variants that [[clinvar|ClinVar]] has not yet classified as pathogenic (at most as leads; see the "
                     "Rare-variant leads page)")),
    "rearrangements": ("倒位等结构重排", "Inversions and other structural rearrangements"),
}  # fmt: skip

INTRO = (
    ("这一节按一份公开的基因清单逐个回答：你是不是某种[[recessive|隐性遗传]]病或 X 连锁遗传病的[[carrier|携带者]]。"
     "携带者本人通常不受影响，它关系的是孩子：隐性遗传病只有在伴侣的同一个基因也带有致病变异时，孩子才可能患病"
     "（每次怀孕约四分之一）；X 连锁遗传病由母亲携带时，每个儿子有一半的可能受影响。伴侣可以去做同样的检测。"),
    ("This section goes through a published list of genes one by one and answers, for each: are you a "
     "[[carrier|carrier]] of a [[recessive|recessive]] condition or an X-linked condition? A carrier is usually not "
     "affected themselves; what it matters for is children. A child can have a recessive condition only if your partner "
     "also carries a pathogenic variant in the same gene (about one in four for each pregnancy); when the mother carries "
     "an X-linked condition, each son has a one-in-two chance of being affected. Your partner can have the same test."),
)
NOT_CLINICAL = (
    ("这不是临床的携带者筛查。临床实验室的筛查会查拷贝数、量重复序列的长度，并且在每个基因上验证过检出能力，"
     "这些这份数据做不到。关系到怀孕的决定，需要以临床检测为准。"),
    ("This is not a clinical carrier screen. A screen by a clinical laboratory checks copy number, measures the length "
     "of repeat sequences, and has had its detection rate validated in every gene; this data can do none of that. For "
     "decisions about pregnancy, go by a clinical test."),
)
NEGATIVE = (
    ("“没有发现”降低了你是携带者的可能，但不能排除：查不到的变异类型（见每个基因的“看不到的”）仍然可能存在。"
     "降低了多少取决于每个基因的检出率，本项目没有可靠的来源，所以不给数字。"),
    ("\"Nothing found\" lowers the chance that you are a carrier but cannot rule it out: kinds of variant that cannot "
     "be detected (see \"what cannot be seen\" for each gene) may still be present. How much it lowers the chance "
     "depends on each gene's detection rate, for which this project has no reliable source, so no number is given."),
)
# English: {ar} and {xl} are the counts with their nouns ("97 recessive genes").
LIST_NOTE = (
    ("基因清单是美国医学遗传学与基因组学学会（ACMG）2021 年推荐的第 3 级清单：{ar} 个隐性遗传基因和 {xl} 个 X 连锁基因"
     "（Gregg 等，Genet Med 2021，PMID 34285390）。它是为美国的筛查制定的，主要按 gnomAD 各人群里最高的携带率挑选，不是专为中国人群定的。"),
    ("The gene list is the Tier 3 list recommended in 2021 by the American College of Medical Genetics and Genomics "
     "(ACMG): {ar} and {xl} (Gregg et al., Genet Med 2021, PMID 34285390). It was drawn up for screening in the United "
     "States, chosen mainly by the highest carrier frequency among gnomAD's populations, and not specifically for Chinese "
     "populations."),
)
FREQ_NOTE = (("“论文列出的携带率”是这篇论文表格里的数字：表 1-4 是 gnomAD 各人群中最高的携带率，不一定是东亚人群的；"
              "表 5 是论文引用的某个人群的数字。它只说明这个基因为什么在清单上，不是你的概率。"),
             ("\"Carrier frequency listed in the paper\" is the number in this paper's tables: Tables 1-4 give the highest "
              "carrier frequency among gnomAD's populations, not necessarily the East Asian one; Table 5 gives the figure "
              "for a population the paper cites. It only explains why the gene is on the list; it is not your chance."))
FMR1_PREMUTATION = (  # panels/repeats.yaml, FMR1 notes and sources
    ("前突变本人不会得脆性 X 综合征。母亲的每个孩子有一半的可能得到带前突变的那条 X 染色体；传下去时它可能变长成为全突变，"
     "长度越长越可能：超过 100 次的等位基因，传下去时变成全突变的可能在 98% 以上（EMQN 2015，PMID 25227148）。"
     "父亲传下去的前突变不会变成全突变（GeneReviews，PMID 20301558）。"),
    ("A person with a premutation does not get fragile X syndrome themselves. Each of a mother's children has a "
     "one-in-two chance of inheriting the X chromosome that carries the premutation; when it is passed on, it can grow "
     "into a full mutation, and the longer it is, the more likely that is: for an allele of more than 100 repeats, the "
     "chance that it becomes a full mutation when passed on is over 98% (EMQN 2015, PMID 25227148). A premutation passed "
     "on by a father does not become a full mutation (GeneReviews, PMID 20301558)."),
)
AFF2_PREMUTATION = (  # panels/repeats.yaml, AFF2 notes and sources
    ("FRAXE 型智力障碍与全突变（超过 200 次并且甲基化）有关；读过的来源没有描述前突变携带者本人会因此得什么病。"
     "它传给孩子时可能变长也可能变短，母亲和父亲传下去都一样不稳定（Knight 1993，PMID 8334699），这一点与 FMR1 不同；"
     "前突变变成全突变的可能有多大，读过的来源都没有给出数字。"),
    ("FRAXE intellectual disability goes with the full mutation (more than 200 repeats, methylated); the sources "
     "read describe no condition that a premutation causes in the person who carries it. When it is passed on to a "
     "child it may grow or shrink, and it is as unstable from a father as from a mother (Knight 1993, PMID 8334699), "
     "unlike FMR1; none of the sources read gives a number for the chance that a premutation becomes a full mutation."),
)
# Exon-level copy number (reads/exoncnv.py): why a gene could not be read, worded per reason.
EXON_NO_CALL_ZH = {
    "noisy_sample": ("这份数据的测序深度波动太大", "the read depth of this data varies too much"),
    "large_scale_change": ("这条染色体上有大范围的拷贝数变化（细胞系里常见），逐个外显子读不出来",
                           ("this chromosome carries a large-scale copy-number change (common in cell lines), which "
                            "reading exon by exon cannot take apart")),
    "sex_chromosome_mismatch": ("X 染色体的拷贝数与登记的性别不符",
                                "the copy number of the X chromosome does not match the registered sex"),
    "sex_unknown": ("没有登记性别", "no sex is registered"),
    "no_readable_exons": ("这个基因没有一个外显子能可靠地读（与别处几乎相同，或读段太少）",
                          ("none of this gene's exons can be read reliably (nearly identical sequence elsewhere, or "
                           "too few reads)")),
}  # fmt: skip
EXON_LIMITS = (
    ("两个以上外显子的变化大多能看到（在没有参与定规则的公开基因组上模拟少一份：两个外显子 {two}，三到五个 {three}，"
     "整个基因 {whole}），单个外显子的很少能看到，看到了也只算线索（{one}）；外显子内部的小段变化、读不了的外显子和"
     "多出的拷贝在哪里，都看不到。"),
    ("Most changes of two or more exons are seen (one copy taken out in simulation, in public genomes that took no part "
     "in setting the rules: two exons {two}, three to five exons {three}, the whole gene {whole}); a single exon seldom "
     "is, and then only as a hint ({one}); changes inside an exon, exons that cannot be read and where an extra copy "
     "sits are not seen."),
)
EXON_DMD_DUP = (
    ("DMD 里多出一段外显子，是 DMD 致病变异里仅次于缺失的一类大片段变化，约占十分之一（全球数据库 7,149 例中 11.0%，"
     "PMID 25604253；中国 1,051 个家系中 8.3%，PMID 31412794）；这一处多出的拷贝是不是在基因里面，测序深度分不出来。"),
    ("An extra copy of exons inside DMD is, after deletions, the most common large change among DMD mutations, about one "
     "in ten (11.0% of 7,149 in a worldwide database, PMID 25604253; 8.3% of 1,051 Chinese families, PMID 31412794); "
     "whether this extra copy sits inside the gene cannot be told from read depth."),
)
REPORT_LINE = ("按 ACMG 推荐的 {n} 个基因逐个看过：{parts}。逐个基因的结果、覆盖程度和看不到的变异类型在“临床发现”页的携带者筛查一节。",
               ("Each of the {n} genes that ACMG recommends was looked at in turn: {parts}. The result for each gene, how "
               "well it was covered and the kinds of variant that cannot be seen are in the Carrier screening section of "
               "the Clinical findings page."))


def _pct(x: float | None) -> str:
    return "?" if x is None else f"{x * 100:.0f}%"


def _count(n: Any, one: str, many: str) -> str:
    """'1 gene', '97 genes'; a count that is not a number ('?') takes the plural."""
    return plural(n, one, many) if isinstance(n, int) and not isinstance(n, bool) else f"{n} {many}"


def summary(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Counts per status without the sensitive rows, and the sentence the page and the report use."""
    shown = [r for r in rows if not r.get("sensitive")]
    counts = {s: sum(r["status"] == s for r in shown) for s in STATUS_ZH}
    parts = [T(SENTENCE_ZH[s][0].format(n=counts[s]), SENTENCE_ZH[s][1].format(genes=_count(counts[s], "gene", "genes")))
             for s in ("carrier", "see_findings", "unclear", "none_found", "not_assessable")
             if counts[s] or s in ("carrier", "none_found", "not_assessable")]  # fmt: skip
    hidden = [r["gene"] for r in rows if r.get("sensitive")]
    out = {"counts": counts, "n_genes": len(rows), "n_counted": len(shown), "hidden_genes": hidden,
           "sentence": T("；".join(parts), "; ".join(parts))}  # fmt: skip
    if hidden:
        one = len(hidden) == 1
        out["hidden_note"] = T(
            (f"{'、'.join(hidden)}（脆性 X 综合征）已经评估，但它的结果属于敏感条目，默认隐藏，"
             "也不计入上面的数字。是否查看由你决定；这个选择与报告和“性状”页共用。"),
            (f"{', '.join(hidden)} (fragile X syndrome) {'was' if one else 'were'} assessed, but "
             f"{'its result is' if one else 'their results are'} a sensitive item: hidden by default and not counted in "
             "the numbers above. Whether to look is your choice; the choice is shared with the report and the Traits page."),
        )  # fmt: skip
    return out


def report_line(rows: list[dict[str, Any]], other_genes: list[str] | None = None) -> str:
    """The report's line; `other_genes`: genes of the report's carrier items that are not on the list."""
    s = summary(rows)
    listed = {r["gene"] for r in rows}
    outside = sorted({x for x in other_genes or [] if x and x not in listed})
    tail = T(f"上面的 {'、'.join(outside)} 不在这份清单上，不计入这些数字。",
             f" {', '.join(outside)} above {'is' if len(outside) == 1 else 'are'} not on this list and not counted in "
             "these numbers.") if outside else ""  # fmt: skip
    return T(REPORT_LINE[0].format(n=s["n_genes"], parts=s["sentence"]),
             REPORT_LINE[1].format(n=s["n_genes"], parts=s["sentence"])) + tail  # fmt: skip


# --------------------------------------------------------------------------- per gene


def gene_note(r: dict[str, Any], command: str) -> str:
    """One sentence for the gene's row in the table: what its status rests on."""
    status, pattern, reasons = r["status"], r.get("pattern"), r.get("reasons") or []
    module = r.get("module")
    if status == "carrier":
        if pattern == "x_linked_carrier":
            return T("一条 X 染色体上带有致病变异：携带者，每个儿子有一半的可能受影响。见上面的卡片。",
                     "One X chromosome carries a pathogenic variant: carrier; each son has a one-in-two chance of being "
                     "affected. See the card above.")  # fmt: skip
        if r.get("basis") in ("smn", "hba", "gba1", "repeats"):
            return T("从原始测序读段判断为携带者（推断，不是临床检测）。见上面的卡片。",
                     "Judged from the raw sequencing reads to be a carrier (an inference, not a clinical test). See the "
                     "card above.")  # fmt: skip
        if "mild_allele" in reasons:
            return T("带有一份轻型的致病变异：列在携带者一级，但它比这个基因的典型致病变异轻得多，含义不同于通常的携带者结果。见上面的卡片。",
                     "Carries one copy of a mild pathogenic variant: listed at the carrier level, but it is much milder "
                     "than the gene's typical pathogenic variants and does not mean what a carrier result usually "
                     "means. See the card above.")  # fmt: skip
        return T("带有一份被 ClinVar 报告为致病的变异：携带者。见上面的卡片。",
                 "Carries one copy of a variant that ClinVar reports as pathogenic: carrier. See the card above.")
    if status == "see_findings" and "mild_allele" in reasons:
        return T("不是携带者结果。这里涉及一个轻型的致病变异（两份都带有它，或者它和这个基因的另一个致病变异在一起）："
                 "这不是典型的致病基因型，可能有影响，通常较轻。解读见这一页上方的临床发现，这里不重复。",
                 "Not a carrier result. A mild pathogenic variant is involved (both copies carry it, or it is together "
                 "with another pathogenic variant of the gene): this is not the typical disease genotype; it can have "
                 "an effect, usually a mild one. It is explained in the clinical findings at the top of this page; it "
                 "is not repeated here.")  # fmt: skip
    if status == "see_findings":
        where = (T("报告的健康部分", "the health section of the report") if r.get("basis") in ("smn", "hba", "gba1", "repeats")
                 else T("这一页上方的临床发现", "the clinical findings at the top of this page"))  # fmt: skip
        extra = T(*{
            "hemizygous": ("男性只有一条 X 染色体，这一份就是全部，所以它不是携带者状态，可能与本人的健康有关。",
                           ("A man has only one X chromosome, so this one copy is all there is: it is not carrier status "
                           "and may matter for your own health.")),
            "two_variants_phase_unknown": ("有两个致病变异，不知道是否在同一条染色体上：可能只是携带者，也可能符合发病条件。",
                                           ("There are two pathogenic variants and it is not known whether they are on the "
                                           "same chromosome: you may only be a carrier, or the conditions for developing "
                                           "the disease may be met.")),
            "dominant_or_recessive": ("这个基因的疾病有不同的遗传方式：它也可能只是携带者状态。",
                                      ("The conditions of this gene are inherited in different ways: this may also be "
                                      "carrier status only.")),
            "dominant": ("这个变异对应的疾病被记录为显性遗传：一份就可能有影响。",
                         ("The condition linked to this variant is recorded as dominant: one copy may be enough to have an "
                         "effect.")),
            "repeat_and_small_variant": ("读到一个变长的重复，又有一个致病的小变异，不知道是否在同一条染色体上。",
                                         ("An expanded repeat was read, and also a pathogenic small variant; it is not "
                                         "known whether they are on the same chromosome.")),
        }.get(pattern, ("这里的发现可能与你本人的健康有关。", "What was found here may matter for your own health.")))  # fmt: skip
        return T(f"不是携带者结果。{extra}解读见{where}，这里不重复。",
                 f"Not a carrier result. {extra} It is explained in {where}; it is not repeated here.")
    if status == "unclear":
        if pattern in ("exon_deletion_seen", "exon_deletion_and_variant"):
            return exon_unclear_note(r)
        if pattern == "cyp21a2_carrier_pattern":
            return T("原始测序读段里有携带一个致病变异的迹象。如果属实，这就是携带者的样子；但这个方法在这一点上只能给线索，不能算携带者结果。见上面的卡片。",
                     "The raw sequencing reads show a sign of carrying one disease-causing variant. If real, this is how "
                     "a carrier looks; but on this point the method can only give a hint, and it is not counted as a "
                     "carrier result. See the card above.")  # fmt: skip
        if pattern == "cyp21a2_no_intact_copy":
            return T("原始测序读段里没有看到完好的拷贝。如果属实，可能与你本人的健康有关；这种结果的可靠程度没有被检验过，只能算线索。见上面的卡片。",
                     "The raw sequencing reads show no intact copy. If real, this may matter for your own health; how "
                     "reliable this result is has not been tested, so it is only a hint. See the card above.")  # fmt: skip
        if pattern == "tract_routes_differ":
            return T("变异列表（VCF）里读到一个清单上的 5T 等位基因，从原始测序读段直接数这段重复却得到不同的结果：两者都不采信，"
                     "既不能说带有它，也不能说没有。需要临床实验室专门检测这一段。",
                     "The variant list (VCF) shows a listed 5T allele, but counting the repeat directly in the raw "
                     "sequencing reads gives a different result: neither is relied on, so it can be read neither as "
                     "carrying it nor as not. A clinical laboratory test of this stretch is needed.")  # fmt: skip
        if pattern == "low_quality_call":
            return T("读到一个被报告为致病的变异，但检测质量不足，可能是测序假象：既不能说是携带者，也不能说没有。",
                     "A variant reported as pathogenic was read, but the quality of the call is too low and it may be a "
                     "sequencing artefact: it can be read neither as carrier status nor as nothing.")  # fmt: skip
        if pattern == "near_identical_copy_call":
            other = next((x.split(":", 1)[1] for x in reasons if x.startswith("near_identical_copy:")),
                         T("另一个拷贝", "another copy"))  # fmt: skip
            return T(f"读到一个被报告为致病的变异，但它所在的一段与 {other} 几乎相同，读段可能来自那里：需要专门的检测才能确定。",
                     f"A variant reported as pathogenic was read, but the stretch it lies in is almost identical to "
                     f"{other}, and the reads may come from there: a dedicated test is needed to be sure.")  # fmt: skip
        if pattern == "misread_stretch_call":
            return T("读到一个被报告为致病的变异，但它落在 ORF15 外显子的中段：短读长测序在这一段给出的序列经常和本人实际的不一样，"
                     "需要临床实验室专门检测 ORF15 才能确定。",
                     "A variant reported as pathogenic was read, but it lies in the middle of exon ORF15, where "
                     "short-read sequencing often gives another sequence than the person really has: a dedicated ORF15 "
                     "test in a clinical laboratory is needed to be sure.")  # fmt: skip
        if pattern == "sex_unknown":
            return T("X 连锁基因上读到致病变异，但没有登记性别，无法判断它意味着携带还是本人受影响。",
                     "A pathogenic variant was read in an X-linked gene, but no sex is registered, so it cannot be told "
                     "whether it means carrier status or that you are affected yourself.")  # fmt: skip
        if pattern == "unsized_allele":
            return T("有一个等位基因太长，量不出确切的重复次数：可能正常，也可能变长。",
                     "One allele is too long for its exact number of repeats to be measured: it may be normal, or it "
                     "may be expanded.")  # fmt: skip
        return T("看到了一些东西，但既不能读作携带者，也不能读作没有。",
                 "Something was seen, but it can be read neither as carrier status nor as nothing.")
    if status == "none_found":
        level = r.get("coverage_level")
        base = T(*{
            "smn1_two_or_more": ("SMN1 有两份或更多拷贝，没有发现携带的迹象（不能完全排除：两份在同一条染色体上，或 SMN1 内部的小变异，拷贝数都看不出来）。",
                                 ("SMN1 has two or more copies; no sign of carrier status was found (this cannot be "
                                 "ruled out completely: two copies on the same chromosome, or a small variant inside "
                                 "SMN1, do not show in the copy number).")),
            "no_deletion_found": ("没有发现评估过的几种 α 基因缺失；α 基因内的点突变由小变异列表负责。",
                                  ("None of the assessed α-gene deletions was found; point mutations inside the α genes "
                                  "are covered by the small-variant list (VCF).")),
            "cyp21a2_none_seen": ("从原始测序读段读了拷贝数和一份已知变异的清单，没有看到携带的迹象（不等于不是携带者：看不到的情况见“看不到的”一栏）。",
                                  ("The copy number and a list of known variants were read from the raw sequencing reads, "
                                  "and no sign of carrier status was seen (this is not the same as not being a carrier: "
                                  "what cannot be seen is in the \"not seen\" column).")),
            "gba1_none_found": ("读段工具列出的已知致病变异一个都没有找到（只覆盖它名单上的变异）。",
                                ("None of the known pathogenic variants on the read-based tool's list was found (it covers "
                                "only the variants on its list).")),
            "no_expansion_seen": ("没有看到重复序列变长（不等于没有：很长的扩增可能整个漏掉）。",
                                  ("No repeat expansion was seen (this is not the same as none: a very long expansion can "
                                  "be missed entirely).")),
            "intermediate_allele": ("重复次数在中间范围：本人一般不因此发病，不算携带者结果。",
                                    ("The number of repeats is in the intermediate range: it does not usually cause the "
                                    "condition in the person, and it is not counted as a carrier result.")),
        }.get(pattern, ("在能评估的范围内，没有发现已知的致病变异。",
                        "No known pathogenic variant was found in what could be assessed.")))  # fmt: skip
        if "small_variants_not_assessed" in reasons:
            base += T("基因内的小变异没能评估（可评估区域不足）。",
                      " Small variants inside the gene could not be assessed (not enough callable regions).")
        elif level == "partial" and pattern == "nothing_found":
            base += T("但这个基因只有一部分测得到，所以把握较低。",
                      " But only part of this gene could be measured, so the confidence is lower.")
        elif level == "partial" and r["gene"] in _vcf_also_counts():
            base += T("基因内的小变异只有一部分测得到。", " Small variants inside the gene could be measured over only part of it.")
        if "main_cause_not_seen" in reasons:
            base += T("但这种病重型里最常见的病因（两种倒位）这份数据看不到，所以这个“没有发现”只能当作线索。",
                      " But the most common cause of the severe form of this condition (the two inversions) cannot be "
                      "seen in this data, so this \"nothing found\" can only be taken as a hint.")
        if "sex_unknown" in reasons:
            base += T("没有登记性别，X 连锁基因的结果只能当作线索。",
                      " No sex is registered, so the result for an X-linked gene can only be taken as a hint.")
        return base
    # not_assessable
    if pattern == "module_not_run":
        cmd = _module_command(module, command)
        if "locus_not_in_run" in reasons:
            return T(f"这个基因的重复序列要从原始测序读段量（{cmd}），这一步运行时它还不在重复序列目录里：重新运行这一步。不是“没有”。",
                     f"This gene's repeat has to be measured from the raw sequencing reads ({cmd}); when that step ran, "
                     "the repeat was not yet in its catalogue: run the step again. This does not mean \"none\".")  # fmt: skip
        return T(f"这个基因要从原始测序读段判断（{cmd}），这一步还没有运行，需要原始测序读段（CRAM）。不是“没有”。",
                 f"This gene has to be read from the raw sequencing reads ({cmd}); that step has not been run yet and "
                 "needs the raw sequencing reads (CRAM). This does not mean \"none\".")  # fmt: skip
    if pattern == "module_no_call":
        return T("试过从原始测序读段判断，工具没有给出可靠的结果。不是“没有”。",
                 "Reading it from the raw sequencing reads was tried, and the tool gave no reliable result. This does "
                 "not mean \"none\".")  # fmt: skip
    if pattern == "module_cannot_tell":
        return T(("从原始测序读段读到了拷贝数，但是否携带判断不了：带致病碱基的读段说不出来自基因还是假基因，或者变异旁边另有两份以上像基因的拷贝。"
                  "这种结果很常见（公开基因组里大约每 8 人有 1 人），既不是“携带者”，也不是“没有”。"),
                 ("The copy number was read from the raw sequencing reads, but carrier status cannot be told: the reads "
                  "with a disease base cannot be placed on the gene or on the pseudogene, or the variant sits beside two "
                  "or more other copies that look like the gene. This result is common (about 1 in 8 public genomes), "
                  "and it is neither \"a carrier\" nor \"none\"."))  # fmt: skip
    if pattern == "no_caller":  # a row written before `genomemo reads cyp21a2` existed
        cmd = _module_command("cyp21a2", command)
        return T((f"CYP21A2 与几乎相同的假基因 CYP21A1P 紧挨着，小变异列表读不了它，要从原始测序读段判断（{cmd}）。"
                  "这一行是在那一步加入之前生成的：运行那一步，再重新运行携带者筛查。不是“没有”。"),
                 ("CYP21A2 sits right next to the almost identical pseudogene CYP21A1P; the small-variant list (VCF) "
                  f"cannot read it, and it has to be read from the raw sequencing reads ({cmd}). This row was made "
                  "before that step existed: run the step, then run the carrier screen again. This does not mean "
                  "\"none\"."))  # fmt: skip
    if pattern == "no_callable":
        return T("这个样本没有可评估区域的信息，没有记录不能当作没有变异。",
                 "This sample has no information on callable regions, so no record cannot be taken as no variant.")
    if pattern == "no_data_on_chromosome":
        return T("这份数据没有覆盖这个基因所在的染色体。", "This data does not cover the chromosome this gene is on.")
    if pattern == "low_coverage":
        share = _pct(r.get("cds_callable_share"))
        return T(f"编码区只有 {share} 可评估，不足一半，没有发现也说明不了什么。",
                 f"Only {share} of the coding region could be assessed, less than half, so finding nothing tells you "
                 "nothing.")  # fmt: skip
    if pattern == "screen_not_run":
        return T("临床筛查（genomemo screen）还没有为这个样本运行。",
                 "The clinical screen (genomemo screen) has not been run for this sample yet.")
    return T("无法评估。不是“没有”。", "Could not be assessed. This does not mean \"none\".")


def _exon_span(e: dict[str, Any]) -> tuple[str, str]:
    a, b = e.get("first_rank"), e.get("last_rank")
    if e.get("whole_gene"):
        return ("整个基因（全部能读的编码外显子）", "the whole gene (every coding exon that could be read)")
    if a == b:
        return (f"第 {a} 个编码外显子", f"coding exon {a}")
    return (f"第 {a}-{b} 个编码外显子", f"coding exons {a}-{b}")


def exon_event_text(e: dict[str, Any], gene: str) -> str:
    """One reported change in plain words: which copy lacks which exons, or which exons have an extra copy."""
    zh, en = _exon_span(e)
    copies, expected = e.get("copies"), e.get("expected")
    if e.get("kind") == "deletion":
        if copies == 0 and expected == 1:
            return T(f"你唯一的一份 {gene}（男性只有一条 X 染色体）少了{zh}",
                     f"your only copy of {gene} (a man has one X chromosome) lacks {en}")
        if copies == 0:
            return T(f"两份 {gene} 都少了{zh}", f"both copies of {gene} lack {en}")
        return T(f"一份 {gene} 少了{zh}", f"one copy of {gene} lacks {en}")
    extra = max(1, int(copies or 0) - int(expected or 0))
    return T(f"{gene} 的{zh}多了 {extra} 份（多出的拷贝在哪里，测序深度看不出来）",
             f"{gene}: {en} {'is' if e.get('first_rank') == e.get('last_rank') and not e.get('whole_gene') else 'are'} "
             f"present in {plural(extra, 'extra copy', 'extra copies')} (where the extra copy sits cannot be told from "
             "read depth)")  # fmt: skip


def _exon_deletions(r: dict[str, Any]) -> list[dict[str, Any]]:
    """The deletions that set the gene's status: confident ones from depth first, then the SV route's."""
    evs = [e for e in r.get("exon_events") or [] if e.get("kind") == "deletion"
           and (e.get("source") == "sv_leads" or e.get("level") == "confident")]  # fmt: skip
    return sorted(evs, key=lambda e: e.get("source") != "exon_copies")


def exon_unclear_note(r: dict[str, Any]) -> str:
    """The note of a gene made unclear by a deletion of whole exons (carrier.py, "exon copies")."""
    gene, cond, reasons = r["gene"], r["condition_zh"], r.get("reasons") or []
    dels = _exon_deletions(r)
    if not dels:
        return T("看到了整段外显子的缺失，但既不能读作携带者，也不能读作没有。",
                 "A deletion of whole exons was seen, but it can be read neither as carrier status nor as nothing.")
    e = dels[0]
    if "both_routes_agree" in reasons:
        src = ("测序深度和测序服务商的结构变异文件都显示", "Both the read depth and the sequencing provider's structural-variant files show that")
    elif e.get("source") == "exon_copies":
        src = ("从测序深度看", "From the read depth,")
    else:
        src = ("测序服务商的结构变异文件显示", "The sequencing provider's structural-variant files show that")
    what = exon_event_text(e, gene)
    text = T(f"{src[0]}，{what}（从读段推断，不是临床检测结果）。", f"{src[1]} {what} (inferred from the reads, not a clinical test result).")
    if r.get("pattern") == "exon_deletion_and_variant":
        text += T("这个基因里还有一个携带者结果（一份致病变异）。如果两者都是真的、又分别在两条染色体上，可能影响你本人，而不只关系到孩子；"
                  "现在不知道它们是否在同一条染色体上。",
                  " This gene also has a carrier result (one copy of a pathogenic variant). If both are real and sit on "
                  "different chromosomes, it may affect you yourself and not only your children; whether they are on the "
                  "same chromosome is not known.")  # fmt: skip
    elif "may_affect_person" in reasons:
        text += T("如果是真的，这可能影响你本人，而不只关系到孩子。", " If it is real, it may affect you yourself and not only your children.")
    else:
        text += T(f"如果是真的，这就是{cond}携带者的样子。", f" If it is real, this is how a carrier looks ({cond}).")
    if "depth_saw_two_copies" in reasons:
        text += T("不过测序深度读了其中的外显子，看到的是两份：两种方法不一致。",
                  " But the read depth covered some of these exons and saw two copies there: the two methods disagree.")
    return text + T("需要在临床实验室用 MLPA 或 qPCR 确认。", " It needs confirming in a clinical laboratory by MLPA or qPCR.")


def exon_limits() -> str:
    from .reads.exoncnv import DETECTION_ONE_COPY_LOST as d

    vals = {k: _pct(d.get(v)) for k, v in (("one", "1"), ("two", "2"), ("three", "3-5"), ("whole", "whole"))}
    return T(EXON_LIMITS[0].format(**vals), EXON_LIMITS[1].format(**vals))


def exon_line(r: dict[str, Any], sample: str) -> str | None:
    """The gene's exon-level line: what read depth could read and saw, a no_call's reason, or the step not run."""
    status = r.get("exon_status")
    if status in (None, "not_read"):
        return None
    if status == "not_run":
        return T(f"整段外显子的缺失和重复：还没有从原始测序读段读（uv run genomemo reads exons {sample}，需要 CRAM）。",
                 f"Deletions and duplications of whole exons: not yet read from the raw sequencing reads (uv run "
                 f"genomemo reads exons {sample}; needs the CRAM).")  # fmt: skip
    if status == "no_call":
        why = [EXON_NO_CALL_ZH[x] for x in r.get("exon_reasons") or [] if x in EXON_NO_CALL_ZH]
        if not why:
            return T("整段外显子的缺失和重复：无法判断。不是“没有”。",
                     "Deletions and duplications of whole exons: cannot tell. This does not mean \"none\".")
        zh, en = "；".join(w[0] for w in why), "; ".join(w[1] for w in why)
        return T(f"整段外显子的缺失和重复：无法判断（{zh}）。不是“没有”。",
                 f"Deletions and duplications of whole exons: cannot tell ({en}). This does not mean \"none\".")
    n, m = r.get("exons_read"), r.get("exons_total")
    depth = [e for e in r.get("exon_events") or [] if e.get("source") == "exon_copies"]
    if depth:
        return T(f"整段外显子的缺失和重复：从测序深度读了 {n}/{m} 个编码外显子，看到的变化见上面。",
                 f"Deletions and duplications of whole exons: {n} of {m} coding exons were read from the read depth; "
                 "what was seen is described above.")  # fmt: skip
    return T(f"整段外显子的缺失和重复：从测序深度读了 {n}/{m} 个编码外显子，没有看到拷贝数变化（不等于没有：两个以上外显子的"
             "变化大多能看到，单个外显子的常常看不到）。",
             f"Deletions and duplications of whole exons: {n} of {m} coding exons were read from the read depth, and no "
             "copy-number change was seen (which is not \"none\": most changes of two or more exons are seen, a single "
             "exon is often missed).")  # fmt: skip


def exon_note(r: dict[str, Any]) -> str | None:
    """Weak events and duplications from depth: a note that changes no status."""
    notes = [e for e in r.get("exon_events") or [] if e.get("source") == "exon_copies"
             and not (e.get("kind") == "deletion" and e.get("level") == "confident")]  # fmt: skip
    if not notes:
        return None
    zh = "；".join(exon_event_text(e, r["gene"]) for e in notes)
    en = "; ".join(exon_event_text(e, r["gene"]) for e in notes)
    text = T(f"测序深度另外看到：{zh}。仅是线索，不改变这里的结果。",
             f"The read depth also showed: {en}. A hint only; it does not change the result here.")
    if r["gene"] == "DMD" and any(e.get("kind") == "duplication" for e in notes):
        text += T("", " ") + T(*EXON_DMD_DUP)
    return text


def _vcf_also_counts() -> set[str]:
    from .carrier import VCF_ALSO_COUNTS

    return VCF_ALSO_COUNTS


def _module_command(module: str | None, command: str) -> str:
    from .carrier import MODULE_COMMAND

    sample = command.rsplit(" ", 1)[-1]
    return f"uv run {MODULE_COMMAND.get(module or '', 'genomemo reads')} {sample}"


def _paper_frequency(pf: dict[str, Any] | None) -> str | None:
    if not pf or not pf.get("value"):
        return None
    if pf.get("value") == "U":
        return T("论文没有给出美国一般人群的数字", "the paper gives no figure for the general US population")
    if pf.get("kind") == "max_gnomad":
        # the paper prints a proportion (0.119837): the same number as "about 1 in N people", which a lay reader can use
        try:
            share = float(pf["value"])
        except (TypeError, ValueError):
            share = 0.0
        if 0 < share < 1:
            return T(f"约每 {round(1 / share)} 人中 1 人（论文印的是 {pf['value']}；gnomAD 里携带率最高的那个人群，不一定是东亚人）",
                     f"about 1 in {round(1 / share)} people (the paper prints {pf['value']}; in the population with "
                     "the highest carrier frequency in gnomAD, not necessarily East Asian)")  # fmt: skip
        return T(f"{pf['value']}（gnomAD 中最高的人群）", f"{pf['value']} (the highest population in gnomAD)")
    name = str(pf.get("population") or "")
    population = (T(*PAPER_POPULATION_ZH[name]) if name in PAPER_POPULATION_ZH
                  else pf.get("population") or T("论文引用的人群", "the population the paper cites"))  # fmt: skip
    return T(f"{pf['value']}（{population}）", f"{pf['value']} ({population})")


def _condition_en(r: dict[str, Any], names: dict[str, str]) -> str:
    """The condition's English name for a stored row: panels/en/carrier_screening.yaml (through the localised panel,
    whose `condition_zh` then holds English), else the names as the paper prints them, else the stored Chinese."""
    name = names.get(r["gene"])
    if name and not has_cjk(name):
        return name
    return "; ".join(r.get("conditions") or []) or r["condition_zh"]


# --------------------------------------------------------------------------- cards


def _xl_carrier(item: dict[str, Any], gene: str, condition: str) -> dict[str, Any]:
    """A woman's heterozygous X-linked variant, worded as carrier status (the report words it as a health item)."""
    return {
        **item, "section": "carrier", "tier": "carrier",
        "title": T(f"{gene} 基因：{condition}的[[carrier|携带者]]（X 连锁）",
                   # English condition names are in sentence case: they sit in brackets, never mid-sentence
                   f"{gene} gene ({condition}): [[carrier|carrier]], X-linked"),
        "what": T((f"你的一条 X 染色体上带有一份被报告为[[pathogenic|致病]]的变异，另一条没有这个变异。{condition}是 X 连锁遗传的："
                   "你的每个儿子有一半的可能得到这条 X 染色体而受影响，每个女儿有一半的可能成为携带者。"
                   "有些女性携带者自己也会有症状，通常比男性轻；这个变异在临床发现里也列为与本人健康有关的一条。"),
                  (f"One of your X chromosomes carries one copy of a variant reported as [[pathogenic|pathogenic]], and "
                   f"the other does not. This condition ({condition}) is X-linked: each of your sons has a one-in-two "
                   "chance of inheriting this X chromosome and being affected, and each daughter a one-in-two chance of "
                   "being a carrier. Some women who are carriers have symptoms themselves, usually milder than in men; "
                   "the clinical findings also list this variant as an item about your own health.")),
        "todo": T((f"有生育计划时，把这一条告诉医生或遗传咨询师。它需要先在临床实验室确认；{gene} 相关的症状是否需要检查，"
                   "也可以一并咨询。"),
                  (f"If you are planning children, tell a doctor or genetic counsellor about this. It first needs to be "
                   f"confirmed in a clinical laboratory; you can also ask at the same time whether symptoms related to "
                   f"{gene} need to be checked.")),
    }  # fmt: skip


def _unclear_card(r: dict[str, Any], command: str) -> dict[str, Any]:
    gene, cond = r["gene"], r["condition_zh"]
    return {
        "id": f"carrier:{gene}:unclear", "kind": "carrier_unclear", "section": "carrier", "tier": "check",
        "title": T(f"{gene}（{cond}）：看到了，但说不清", f"{gene} ({cond}): seen, but unclear"), "what": gene_note(r, command),
        "sure": T("这一条只能算线索：它既不是携带者结果，也不是“没有发现”。",
                  "This is only a hint: it is neither a carrier result nor \"nothing found\"."),
        "confidence": "hint",
        "todo": T("如果这个基因对你有意义（例如伴侣是这个基因的携带者），请临床实验室专门检测它。",
                  "If this gene matters to you (for example, your partner is a carrier for this gene), ask a clinical "
                  "laboratory to test it specifically."),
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
        found = report._with_allele_numbers(con, found)
        if any(f.get("mild_allele") or f.get("mild_partner") for f in found):
            from . import mild

            for f in found:  # the list's wording needs the gene's other rows (two different listed alleles)
                f["_mild"] = mild.row_wording(f, found)
        for f in found:
            frows[f"{f['chrom']}:{f['pos']} {f['ref']}>{f['alt']}"] = f
    module_rows: dict[str, Any] = {}
    out: list[dict[str, Any]] = []
    seen: set[str] = set()
    for r in sorted(want, key=lambda x: x["status"] != "carrier"):
        if r["status"] == "unclear" and not any(e["role"] == "unclear" and e["source"] in ("repeats", "cyp21a2")
                                                for e in r.get("evidence") or []):
            out.append(_unclear_card(r, command))
            continue
        for e in r.get("evidence") or []:
            # a low-quality call beside a carrier result is said in the table's note, not carded
            if not (e["role"] == "carrier" or (e["role"] == "unclear" and e["source"] in ("repeats", "cyp21a2"))):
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
            elif e["source"] in ("smn", "hba", "gba1", "cyp21a2", "repeats"):
                mrow = module_rows.get(key) or _module_row(con, sample, e["source"], e["ref"])
                if mrow is not None:
                    item = (report._gba1_checks(mrow)[0] if e["source"] == "gba1" else report._smn_check(mrow) if e["source"] == "smn"
                            else report._hba_check(mrow) if e["source"] == "hba"
                            else report._cyp21a2_check(mrow) if e["source"] == "cyp21a2" else report._repeat_item(mrow))  # fmt: skip
            if item is None:
                continue
            item = {**item, "id": f"carrier:{key}", "sensitive": bool(item.get("sensitive") or r.get("sensitive")),
                    "caveats": list(item.get("caveats") or [])}  # fmt: skip
            if e.get("pattern") == "premutation" and r["gene"] == "AFF2":  # a woman, an allele sized in 61-200
                item["title"] = T("AFF2：一个等位基因的重复次数在前突变范围：FRAXE 型智力障碍的[[carrier|携带者]]，需要确认",
                                  "AFF2: one allele's repeat count is in the premutation range: [[carrier|carrier]] of "
                                  "FRAXE intellectual disability, to be confirmed")  # fmt: skip
                item["caveats"].insert(0, T(*AFF2_PREMUTATION))
            elif e.get("pattern") == "premutation":  # FMR1, a woman, an allele sized in 55-200 (panels/repeats.yaml)
                item["title"] = T("FMR1：一个等位基因的重复次数在前突变范围：脆性 X 综合征的[[carrier|携带者]]，需要确认",
                                  "FMR1: one allele's repeat count is in the premutation range: [[carrier|carrier]] of "
                                  "fragile X syndrome, to be confirmed")  # fmt: skip
                item["caveats"].insert(0, T(*FMR1_PREMUTATION))
            if "may_be_same_variant" in (r.get("reasons") or []):
                item["caveats"].append(T("读段工具和小变异列表都报告了 GBA1 的致病变异，可能是同一个变异，也可能是两个：分不清时按一个计。",
                                         "Both the read-based tool and the small-variant list (VCF) report a pathogenic "
                                         "GBA1 variant; it may be the same variant or two different ones: where they "
                                         "cannot be told apart, it is counted as one."))  # fmt: skip
            if "read_together" in (r.get("reasons") or []):
                item["caveats"].append(T("α 珠蛋白基因上有不止一个结果（缺失和点突变，或几个点突变），要合在一起看：请医生或遗传咨询师一并解读。",
                                         "There is more than one result in the α-globin genes (a deletion and a point "
                                         "mutation, or several point mutations), and they have to be read together: ask "
                                         "a doctor or genetic counsellor to interpret them together."))  # fmt: skip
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


def tract_note(r: dict[str, Any], sample: str) -> str | None:
    """CFTR's row: whether its 5T tract was also counted in the reads (`cftr_tract`; carrier.py, "5T tract"). None
    for every other gene."""
    state = next((e["pattern"] for e in r.get("evidence") or [] if e["source"] == "cftr_tract"), None)
    if state is None:
        return None
    return T(*{
        "tract_none_listed": (("内含子 9 的 TG/T 重复另外从原始测序读段直接数过：没有看到清单上的 5T 等位基因"
                               "（推断，不是临床检测；分不清等位基因各在哪一条染色体上）。"),
                              ("The TG/T repeat in intron 9 was also counted directly in the raw sequencing reads: no "
                               "listed 5T allele was seen (an inference, not a clinical test; which chromosome each "
                               "allele is on cannot be told).")),
        "tract_listed": ("内含子 9 的 TG/T 重复另外从原始测序读段直接数过，读到清单上的 5T 等位基因；它的含义见临床发现里的那一条。",
                         ("The TG/T repeat in intron 9 was also counted directly in the raw sequencing reads, and a "
                          "listed 5T allele was read; what it means is in its entry of the clinical findings.")),
        "tract_no_call": ("试过从原始测序读段直接数内含子 9 的 TG/T 重复，没有得到可靠的结果：5T 只按变异列表读，不等于“没有 5T”。",
                          ("Counting the TG/T repeat in intron 9 directly in the raw sequencing reads was tried and gave "
                           "no reliable result: 5T is read from the variant list only, which does not mean \"no 5T\".")),
        "tract_not_run": ((f"内含子 9 的 TG/T 重复只按变异列表读过，清单只认得一种检测程序的写法；可以从原始测序读段直接数"
                           f"（uv run genomemo reads cftr-tract {sample}，需要 CRAM）。"),
                          ("The TG/T repeat in intron 9 was read from the variant list only, and the list knows the "
                           "spelling of one caller only; it can be counted directly in the raw sequencing reads (uv run "
                           f"genomemo reads cftr-tract {sample}, needs the CRAM).")),
    }.get(state, ("", ""))) or None


def gene_rows(rows: list[dict[str, Any]], command: str, paper: dict[str, Any]) -> list[dict[str, Any]]:
    sample = command.rsplit(" ", 1)[-1]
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
            "not_seen": [{"key": k, "text": _not_seen(k)} for k in specific],
            "leads": [{"source": e["source"], "ref": e["ref"], "tier": e.get("tier"), "kind": e.get("detail")} for e in leads],
            "lead_note": (T("这个基因里有计算机预测的罕见变异线索（ClinVar 没有判定），仅是线索，不改变这里的结果。见“罕见变异线索”页。",
                            "This gene has a rare-variant lead predicted by computer (not classified by ClinVar); it is "
                            "a hint only and does not change the result here. See the Rare-variant leads page.")
                          if leads else None),
            "review_note": (T("这个基因里有一个提交者之间意见不一、或证据不足的致病记录，筛查没有把它算作致病；见临床发现的“证据有争议”一级。",
                              "This gene has a pathogenic record on which submitters disagree, or whose evidence is "
                              "insufficient; the screen did not count it as pathogenic. See the \"Disputed evidence\" "
                              "level of the clinical findings.")
                            if any(e.get("pattern") == "review" for e in notes) else None),
            "paper_frequency": _paper_frequency(paper.get(r["gene"])),
            "link": _where(r),
            "exon_status": r.get("exon_status"), "exons_read": r.get("exons_read"), "exons_total": r.get("exons_total"),
            "exon_line": exon_line(r, sample), "exon_note": exon_note(r), "tract_note": tract_note(r, sample),
        })  # fmt: skip
    return out


def exon_block(rows: list[dict[str, Any]], run: dict[str, Any], sample: str) -> dict[str, Any]:
    """The page's exon-level summary: whether the step ran, what it read, and the short list of reported events
    (sensitive rows left out, like the counts)."""
    ran = bool((run.get("inputs_present") or {}).get("exon_copies"))
    command = f"uv run genomemo reads exons {sample}"
    if not ran:
        return {"ran": False, "command": command,
                "line": T(f"整段外显子的缺失和重复还没有从原始测序读段读：{command}（需要 CRAM）。没有运行不是“没有”。",
                          f"Deletions and duplications of whole exons have not been read from the raw sequencing reads "
                          f"yet: {command} (needs the CRAM). Not run does not mean \"none\".")}  # fmt: skip
    shown = [r for r in rows if not r.get("sensitive")]
    read = [r for r in shown if r.get("exon_status") in ("called", "low_confidence")]
    no_call = [r for r in shown if r.get("exon_status") == "no_call"]
    events = []
    for r in shown:
        for e in r.get("exon_events") or []:
            sets = e.get("kind") == "deletion" and (e.get("source") == "sv_leads" or e.get("level") == "confident")
            events.append({
                "gene": r["gene"], "condition": r["condition_zh"], "status": r["status"], "kind": e.get("kind"),
                "level": e.get("level"), "source": e.get("source"), "ref": e.get("ref"),
                "first_rank": e.get("first_rank"), "last_rank": e.get("last_rank"), "copies": e.get("copies"),
                "expected": e.get("expected"), "sets_status": sets, "confidence": "hint",
                "text": exon_event_text(e, r["gene"]),
            })  # fmt: skip
    events.sort(key=lambda x: (not x["sets_status"], x["source"] != "exon_copies", x["gene"]))
    n_ex = sum(r.get("exons_read") or 0 for r in read)
    m_ex = sum(r.get("exons_total") or 0 for r in read)
    line = T(f"整段外显子的缺失和重复：从测序深度读了 {len(read)} 个基因（{n_ex}/{m_ex} 个编码外显子）"
             + (f"，{len(no_call)} 个基因无法判断" if no_call else "")
             + (f"；报告了 {len(events)} 处变化，都仅是线索。" if events else "；没有看到拷贝数变化。"),
             f"Deletions and duplications of whole exons: {plural(len(read), 'gene was', 'genes were')} read from the "
             f"read depth ({n_ex} of {m_ex} coding exons)"
             + (f", {plural(len(no_call), 'gene', 'genes')} could not be told" if no_call else "")
             + (f"; {plural(len(events), 'change was', 'changes were')} reported, each a hint only." if events
                else "; no copy-number change was seen."))  # fmt: skip
    return {"ran": True, "command": command, "line": line, "limits": exon_limits(), "events": events,
            "n_genes_read": len(read), "n_no_call": len(no_call),
            "not_clinical": T("这些都是从测序深度推断的拷贝数，不是临床检测：缺失要在临床实验室用 MLPA 或 qPCR 确认；"
                              "多出的拷贝没有独立的验证，测序深度也看不出它在哪里。",
                              "All of these are copy numbers inferred from read depth, not a clinical test: a deletion "
                              "needs confirming in a clinical laboratory by MLPA or qPCR; an extra copy has no independent "
                              "check, and read depth cannot tell where it sits.")}  # fmt: skip


def _not_seen(key: str) -> str:
    return T(*NOT_SEEN_ZH[key]) if key in NOT_SEEN_ZH else key


def _where(r: dict[str, Any]) -> dict[str, str] | None:
    """Where a result this view does not re-word is worded: the clinical findings tier, or the report."""
    if r["status"] not in ("see_findings", "unclear"):
        return None
    if r.get("basis") == "repeats":
        return {"to": "/#repeats", "label": T("报告的“重复序列扩增”一节", "the Repeat expansions section of the report")}
    if r.get("basis") == "sv_leads":
        return {"to": "/leads#sv", "label": T("“大片段变化”一节里的这一条", "this item in the Large DNA changes section")}
    if r.get("basis") == "cyp21a2":  # the no-intact-copy reading is a health item of the report, the other a carrier item
        return {"to": "/#health" if r.get("pattern") == "cyp21a2_no_intact_copy" else "/#carrier",
                "label": T("报告里的这一条", "this item in the report")}  # fmt: skip
    if r.get("basis") in ("smn", "hba", "gba1"):
        return {"to": "/#health" if r["status"] == "see_findings" else "/#carrier",
                "label": T("报告里的这一条", "this item in the report")}  # fmt: skip
    tier = next((e.get("tier") for e in r.get("evidence") or [] if e["source"] == "findings" and e["role"] in
                 ("affected", "unclear") and e.get("tier")), None)  # fmt: skip
    return {"to": f"/findings#tier-{tier}", "label": T("临床发现里的这一条", "this item in the clinical findings")} if tier else None


def compose(con, sample: str, rows: list[dict[str, Any]], run: dict[str, Any]) -> dict[str, Any]:
    from .carrier import PanelError, load_panel

    command = f"uv run genomemo carrier run {sample}"
    try:
        panel = load_panel()  # in the request's language: in English its `condition_zh` holds the English names
        paper, source = {g.symbol: g.paper_frequency for g in panel.genes}, panel.source
        names = {g.symbol: g.condition_zh for g in panel.genes}
    except (OSError, PanelError):
        paper, source, names = {}, {}, {}
    if get_lang() == "en":  # the stored rows carry the Chinese name; the key stays `condition_zh` for the page
        rows = [{**r, "condition_zh": _condition_en(r, names)} for r in rows]
    counts = (run.get("panel") or {}).get("counts") or {}  # the list the run used
    sex = run.get("sex")
    sex_note = None
    if sex not in ("male", "female"):
        sex_note = T(("没有登记性别：X 连锁基因上的结果无法解读（男性只有一条 X 染色体）。在 data/samples.toml 里登记 sex 之后，"
                      f"重新运行 {command}。"),
                     ("No sex is registered: results in X-linked genes cannot be interpreted (a man has only one X "
                      f"chromosome). After registering sex in data/samples.toml, run {command} again."))  # fmt: skip
    elif sex == "male":
        sex_note = T(("你登记的是男性，只有一条 X 染色体：X 连锁基因上的致病变异会影响本人，而不是“携带”；"
                      "它会传给每个女儿（成为携带者），不会传给儿子。"),
                     ("You are registered as male and have only one X chromosome: a pathogenic variant in an X-linked "
                      "gene would affect you yourself rather than being \"carried\"; it would be passed on to every "
                      "daughter (who would be a carrier) and not to sons."))  # fmt: skip
    inputs = run.get("inputs_present") or {}
    missing = [f"uv run {c} {sample}" for m, c in (("smn", "genomemo reads smn"), ("hba", "genomemo reads hba"),
                                                    ("gba1", "genomemo reads gba1"), ("cyp21a2", "genomemo reads cyp21a2"),
                                                    ("cftr_tract", "genomemo reads cftr-tract"),
                                                    ("repeats", "genomemo reads repeats"),
                                                    ("exon_copies", "genomemo reads exons"))
               if not inputs.get(m)]  # fmt: skip
    listed = {r["gene"] for r in rows}
    off_list = []
    if has_table(con, "findings") and "gene" in {c[0] for c in con.execute("DESCRIBE findings").fetchall()}:
        off_list = sorted({r[0] for r in con.execute(
            "SELECT DISTINCT gene FROM findings WHERE sample = ? AND tier = 'carrier' AND gene IS NOT NULL", [sample]
        ).fetchall()} - listed)  # fmt: skip
    ar, xl = counts.get("autosomal_recessive", "?"), counts.get("x_linked", "?")
    return {
        "off_list_note": T((f"临床发现里还有 {'、'.join(off_list)} 的携带者条目：这些基因不在这份清单上，所以不在上面的数字里，"
                            "解读见上方“携带者”一级。"),
                           (f"The clinical findings also have carrier items for {', '.join(off_list)}: "
                            f"{'this gene is' if len(off_list) == 1 else 'these genes are'} not on this list, so "
                            f"{'it is' if len(off_list) == 1 else 'they are'} not in the numbers above; "
                            "see the \"Carrier\" level above for what they mean.")) if off_list else None,
        "intro": T(*INTRO), "not_clinical": T(*NOT_CLINICAL), "negative": T(*NEGATIVE),
        "list_note": T(LIST_NOTE[0].format(ar=ar, xl=xl),
                       LIST_NOTE[1].format(ar=_count(ar, "recessive gene", "recessive genes"),
                                           xl=_count(xl, "X-linked gene", "X-linked genes"))),
        "freq_note": T(*FREQ_NOTE), "sex_note": sex_note,
        "general_not_seen": [{"key": k, "text": _not_seen(k)} for k in GENERAL_NOT_SEEN],
        "summary": summary(rows), "cards": cards(con, sample, rows, command),
        "genes": gene_rows(rows, command, paper),
        "missing_steps": missing, "exons": exon_block(rows, run, sample),
        "panel": {"citation": source.get("citation"), "pmid": source.get("pmid"), "read": source.get("read"),
                  "version": (run.get("panel") or {}).get("version"), "counts": counts},
    }  # fmt: skip
