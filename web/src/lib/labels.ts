// Chinese and English wording for every controlled vocabulary the API returns.
// Unknown values fall through to a readable form of the raw value, never to blank.
// The translator functions (reasons, notes) turn the backend's English codes and sentences into the reader's
// language; a string they do not recognise is shown as it came.

import type { Tier } from "../api/types";
import { plural, t } from "./i18n";

export function humanize(raw: string | null | undefined): string {
  if (!raw) return "—";
  return raw.replace(/_/g, " ").replace(/\s+/g, " ").trim();
}

// ---------------------------------------------------------------- clinical tiers

export interface TierInfo {
  id: Tier;
  label: string;
  short: string;
  intro: string;
  collapsed: boolean;
}

export const TIERS: TierInfo[] = [
  {
    id: "act",
    label: t("建议与医生讨论", "Discuss with a doctor"),
    short: t("建议就医讨论", "Discuss with a doctor"),
    intro: t(
      "证据较强、而且基因型符合致病条件的变异：值得带着这份结果咨询医生或遗传咨询师，并先在临床实验室复核。",
      "Variants with fairly strong evidence and a genotype that fits the conditions for disease: worth taking this result to a doctor or genetic counsellor, and having it confirmed in a clinical laboratory first.",
    ),
    collapsed: false,
  },
  {
    id: "look",
    label: t("值得留意", "Worth a look"),
    short: t("值得留意", "Worth a look"),
    intro: t(
      "有致病报告，但证据强度或遗传方式还不足以下结论的变异：了解即可，不宜单凭它做医疗决定。",
      "Variants reported as disease-causing, where the strength of the evidence or the inheritance pattern is not yet enough for a conclusion: good to know, but not a basis on its own for a medical decision.",
    ),
    collapsed: false,
  },
  {
    id: "carrier",
    label: t("携带者（通常不影响本人，与生育相关）", "Carrier (usually does not affect you; matters for having children)"),
    short: t("携带者", "Carrier"),
    intro: t(
      "隐性遗传病的一份致病拷贝：通常不影响本人健康；如果伴侣携带同一基因的致病变异，每个孩子有 1/4 的概率受影响。",
      "One disease-causing copy for a recessive condition: usually does not affect your own health; if your partner carries a disease-causing variant in the same gene, each child has a 1 in 4 chance of being affected.",
    ),
    collapsed: false,
  },
  {
    id: "info",
    label: t("用药与风险相关的已知位点", "Known sites linked to drug response and risk"),
    short: t("用药与风险", "Drugs and risk"),
    intro: t(
      "与药物反应、疾病风险或保护作用相关的已知位点（ClinVar 至少一星），多数很常见，单个位点的影响通常较小。",
      "Known sites linked to drug response, disease risk or protection (at least one star in ClinVar). Most are common, and the effect of a single site is usually small.",
    ),
    collapsed: false,
  },
  {
    id: "review",
    label: t("证据有争议", "Disputed evidence"),
    short: t("证据有争议", "Disputed evidence"),
    intro: t(
      "提交者之间分类不一致、缺少评估标准，或在人群中太常见而不太可能是高外显致病的条目。",
      "Entries on which the submitters' classifications disagree, that lack assertion criteria, or that are too common in the population to be likely to cause disease with high penetrance.",
    ),
    collapsed: true,
  },
  {
    id: "check",
    label: t("检测质量待确认", "Call quality to be confirmed"),
    short: t("质量待确认", "Quality to be confirmed"),
    intro: t(
      "这些检测本身的质量不够（未通过过滤、GQ 或测序深度偏低、或位于可评估区域外），或者落在短读长读不准的区段里（与假基因几乎相同的一段、RPGR 的 ORF15 外显子中段）。复核之前不要据此解读。",
      "The quality of these calls themselves is not good enough (they failed the filters, have a low GQ or sequencing depth, or lie outside the callable regions), or they lie in a stretch that short reads cannot be relied on (one nearly identical to a pseudogene, or the middle of RPGR's exon ORF15). Do not interpret them before they are confirmed.",
    ),
    collapsed: true,
  },
  {
    id: "weak",
    label: t("证据薄弱", "Weak evidence"),
    short: t("证据薄弱", "Weak evidence"),
    intro: t(
      "没有评估标准（0 星）的风险或药物反应条目，多来自早期的单项研究，仅为完整而保留。",
      "Risk or drug-response entries without assertion criteria (0 stars), mostly from single early studies, kept only for completeness.",
    ),
    collapsed: true,
  },
];

export const TIER_BY_ID: Record<string, TierInfo> = Object.fromEntries(TIERS.map((x) => [x.id, x]));

/** One line telling why a row sits in its tier, derived from the documented tier rules. */
export function tierBasis(tier: string, pattern: string | null | undefined): string | null {
  switch (tier) {
    case "carrier":
      return t("一份 P/LP 拷贝，且该基因只有隐性遗传的疾病", "One P/LP copy, and the gene's conditions are all recessive");
    case "info":
      return pattern === "protective"
        ? t("ClinVar 归为保护性因素（至少一星）", "ClinVar classes it as a protective factor (at least one star)")
        : pattern === "risk"
          ? t("ClinVar 归为风险因子（至少一星）", "ClinVar classes it as a risk factor (at least one star)")
          : t("ClinVar 归为药物反应（至少一星）", "ClinVar classes it as a drug response (at least one star)");
    case "weak":
      return t("ClinVar 中为 0 星（无评估标准）的风险或药物反应条目", "A risk or drug-response entry with 0 stars in ClinVar (no assertion criteria)");
    default:
      return null;
  }
}

// ---------------------------------------------------------------- inheritance patterns

/**
 * The pattern notes for a row that takes part in the case of a listed mild allele (panels/mild_alleles.yaml):
 * the general notes below say "fits the conditions for disease", which is not what such a genotype means.
 */
export const MILD_PATTERN: Record<string, string> = {
  carrier: t(
    "带一份轻型的致病变异，这个基因里没有发现其他致病变异：不会因此发病。",
    "One copy of a mild pathogenic variant, and no other pathogenic variant found in the gene: this does not cause the disease.",
  ),
  biallelic: t(
    "两份拷贝都带有这个轻型变异：可能有影响，通常较轻，不是典型疾病的基因型。",
    "Both copies carry this mild variant: it can have an effect, usually a mild one; this is not the genotype of the classic disease.",
  ),
  two_variants_phase_unknown: t(
    "这个基因里有两个致病变异，其中有清单上的轻型变异；无法判断它们在同一份还是两份拷贝上（相位未知）。即使分处两份拷贝，通常也不是典型疾病的基因型。",
    "Two pathogenic variants in this gene, a listed mild variant among them; it cannot be told whether they are on the same copy or one on each copy (phase unknown). Even one on each copy is usually not the genotype of the classic disease.",
  ),
  two_variants_in_trans: t(
    "这个基因里有两个致病变异，分别在两份拷贝上，其中有清单上的轻型变异：可能有影响，通常较轻，不是典型疾病的基因型。各在哪一份拷贝上是推断出来的，需要临床确认。",
    "Two pathogenic variants in this gene, one on each copy, a listed mild variant among them: this can have an effect, usually a mild one, and is not the genotype of the classic disease. Which copy each variant is on was inferred and needs clinical confirmation.",
  ),
};

export const PATTERN: Record<string, string> = {
  carrier: t(
    "该基因的相关疾病为隐性遗传，通常两份拷贝都受影响才会发病；只有一份时一般是携带者。",
    "The conditions linked to this gene are recessive: usually both copies must be affected for the disease to appear; with only one copy, a person is generally a carrier.",
  ),
  biallelic: t(
    "两份拷贝都受影响（或该区域只有一份拷贝），符合隐性遗传病的发病条件。",
    "Both copies are affected (or there is only one copy of this region), which fits the conditions for a recessive disease to appear.",
  ),
  over_alpha0_deletion: t(
    "变异只有一份：另一条染色体上两个 α 珠蛋白基因都缺失，所以变异列表把它写成了纯合。四个 α 基因里有三个不能正常工作，是血红蛋白 H 病（非缺失型）的基因型。缺失是从原始测序读段推断的，需要临床确认。",
    "There is only one copy of the variant: both α-globin genes are missing on the other chromosome, so the variant list (VCF) wrote it as homozygous. Three of the four α genes cannot work normally, which is the genotype of haemoglobin H disease (non-deletional). The deletion was inferred from the raw sequencing reads and needs clinical confirmation.",
  ),
  over_alpha_plus_deletion: t(
    "变异只有一份：另一条染色体少了一个 α 珠蛋白基因，所以变异列表把它写成了纯合。四个 α 基因里有两个受影响，分在两条染色体上；对本人通常影响很小，主要和生育有关。",
    "There is only one copy of the variant: the other chromosome is missing one α-globin gene, so the variant list (VCF) wrote it as homozygous. Two of the four α genes are affected, one on each chromosome; this usually has very little effect on you and matters mainly for having children.",
  ),
  two_variants_phase_unknown: t(
    "同一隐性基因中有两个致病变异，但无法判断它们在同一份还是两份拷贝上（相位未知）。若分处两份拷贝，则符合发病条件。",
    "Two disease-causing variants in the same recessive gene, but it cannot be told whether they are on the same copy or one on each copy (phase unknown). If they are one on each copy, this fits the conditions for disease.",
  ),
  two_variants_in_trans: t(
    "同一隐性基因中有两个致病变异，分别在两份拷贝上（复合杂合），符合隐性遗传病的发病条件。两个变异各在哪一份拷贝上是推断出来的，需要临床确认。",
    "Two disease-causing variants in the same recessive gene, one on each copy (compound heterozygous), which fits the conditions for a recessive disease. Which copy each variant is on was inferred and needs clinical confirmation.",
  ),
  two_variants_in_cis: t(
    "同一隐性基因中有两个致病变异，但都在同一份拷贝上，另一份拷贝上没有这两个变异：只是携带者。",
    "Two disease-causing variants in the same recessive gene, but both on the same copy, and the other copy carries neither: carrier only.",
  ),
  dominant: t(
    "该基因的相关疾病为显性遗传，一份拷贝就可能致病（外显率因病而异）。",
    "The conditions linked to this gene are dominant: one copy can be enough to cause disease (penetrance varies by condition).",
  ),
  dominant_or_recessive: t(
    "该基因既有显性也有隐性遗传的疾病。需要确认此变异对应哪一种：若是隐性疾病，一份拷贝只是携带者。",
    "This gene has both dominant and recessive conditions. Which one this variant relates to needs to be confirmed: for a recessive condition, one copy means carrier only.",
  ),
  semidominant: t(
    "半显性：一份拷贝可能表现为较轻的形式，两份拷贝为完整形式。",
    "Semidominant: one copy may show as a milder form, two copies as the full form.",
  ),
  x_linked_het: t(
    "X 连锁遗传的疾病，两份拷贝中的一份带有变异。带一份的女性受不受影响因病而异：有的病通常只是携带者，有的病同样会发病；儿子得到这一份时没有第二份可以替补。",
    "An X-linked condition, with the variant on one of the two copies. Whether a woman with one copy is affected differs between conditions: in some she is usually only a carrier, in others she develops the disease too; a son who receives this copy has no second one to stand in.",
  ),
  x_linked_hom: t(
    "X 连锁遗传的疾病，每一份拷贝都带有变异：没有正常的拷贝可以替补。",
    "An X-linked condition, and every copy carries the variant: there is no normal copy to stand in.",
  ),
  hemizygous: t(
    "X 连锁遗传的疾病，而这里只有一份 X 染色体（男性）：没有第二份可以替补。",
    "An X-linked condition, and there is only one X chromosome here (a man): no second copy to stand in.",
  ),
  unknown_inheritance: t(
    "该基因没有经过策展的遗传方式，因此无法判断一份拷贝意味着什么。",
    "This gene has no curated inheritance pattern, so it cannot be told what one copy means.",
  ),
  conflicting: t("ClinVar 中不同提交者对它是否致病意见不一。", "Submitters in ClinVar disagree on whether it causes disease."),
  risk: t(
    "风险因子：与患病风险升高相关，通常效应较小，不是致病变异。",
    "Risk factor: linked to a higher risk of disease, usually with a small effect; not a disease-causing variant.",
  ),
  protective: t("保护性因素：与患病风险降低相关。", "Protective factor: linked to a lower risk of disease."),
  drug_response: t(
    "药物反应：可能影响某些药物的效果、剂量或副作用。",
    "Drug response: may affect how well some drugs work, their dose or their side effects.",
  ),
};

// ---------------------------------------------------------------- zygosity / genotype

export function copiesText(zygosity: string | null | undefined): string {
  switch (zygosity) {
    case "het":
      return t("携带 1 份（杂合：另一份是参考序列）", "Carries 1 copy (heterozygous: the other copy is the reference sequence)");
    case "hom":
      return t("携带 2 份（纯合：两份拷贝都有）", "Carries 2 copies (homozygous: both copies have it)");
    case "hemi":
      return t("携带（半合子：该区域只有一份拷贝）", "Carried (hemizygous: there is only one copy of this region)");
    case "het_alt":
      return t("携带 1 份，另一份是同位置的另一种变异", "Carries 1 copy; the other copy is a different variant at the same position");
    default:
      return humanize(zygosity);
  }
}

export const ZYGOSITY_SHORT: Record<string, string> = {
  het: t("杂合", "Heterozygous"),
  hom: t("纯合", "Homozygous"),
  hemi: t("半合子", "Hemizygous"),
  het_alt: t("杂合（两种变异）", "Het (two different variants)"),
};

export interface StatusInfo {
  label: string;
  explain: string;
  kind: "carried" | "ref" | "other" | "unknown";
}

export const GENOTYPE_STATUS: Record<string, StatusInfo> = {
  hom_ref: {
    label: t("与参考序列相同", "Same as the reference"),
    explain: t(
      "VCF 中没有记录，而该位点在可评估区域内，因此两份拷贝都是参考碱基。注意：参考碱基不一定是常见型或“正常型”。",
      "The VCF has no record, and the site is inside the callable regions, so both copies carry the reference base. Note: the reference base is not necessarily the common or “normal” form.",
    ),
    kind: "ref",
  },
  het: {
    label: t("携带 1 份", "Carries 1 copy"),
    explain: t(
      "一份拷贝是所查询的变异，另一份是参考碱基（杂合）。",
      "One copy is the variant you looked up; the other is the reference base (heterozygous).",
    ),
    kind: "carried",
  },
  hom: {
    label: t("携带 2 份", "Carries 2 copies"),
    explain: t("两份拷贝都是所查询的变异（纯合）。", "Both copies are the variant you looked up (homozygous)."),
    kind: "carried",
  },
  hemi: {
    label: t("携带（单拷贝）", "Carried (single copy)"),
    explain: t(
      "该区域只有一份拷贝（例如男性的 X 染色体，或另一条染色体上这一段缺失），这份拷贝就是所查询的变异。",
      "There is only one copy of this region (for example a man's X chromosome, or this stretch is missing on the other chromosome), and that copy is the variant you looked up.",
    ),
    kind: "carried",
  },
  het_alt: {
    label: t("携带 1 份 + 另一种变异", "Carries 1 copy + another variant"),
    explain: t(
      "一份拷贝是所查询的变异，另一份是同一位置上的另一种变异，而不是参考碱基。",
      "One copy is the variant you looked up; the other is a different variant at the same position, not the reference base.",
    ),
    kind: "carried",
  },
  other_allele: {
    label: t("此处是另一种变异", "A different variant here"),
    explain: t(
      "该位置有另一个变异重叠，所查询的变异本身不存在。",
      "Another variant overlaps this position; the variant you looked up is not there itself.",
    ),
    kind: "other",
  },
  unknown: {
    label: t("无法判断", "Cannot tell"),
    explain: t(
      "没有变异记录，而且不能把它当作“与参考相同”：位点不在可评估区域内，或者它所在的区段与一个假基因几乎相同、带变异的读段可能被放错位置（原因见下面的说明）。这不是阴性结果。",
      "There is no variant record, and it cannot be taken as “same as the reference”: the site is outside the callable regions, or the stretch it sits in is nearly identical to a pseudogene, so reads that carry a variant may have been placed in the wrong spot (the reason is in the notes below). This is not a negative result.",
    ),
    kind: "unknown",
  },
};

export function statusInfo(status: string): StatusInfo {
  return GENOTYPE_STATUS[status] ?? { label: humanize(status), explain: "", kind: "other" };
}

/** Notes from genomemo.genotype.genotype_sites, in the reader's language. */
export function noteText(note: string): string {
  let m: RegExpMatchArray | null;
  if ((m = note.match(/^FILTER=(.+)$/))) return t(`未通过过滤（FILTER=${m[1]}）`, `Failed the filters (FILTER=${m[1]})`);
  if ((m = note.match(/^GQ (\S+) < (\S+)$/))) return t(`基因型质量偏低（GQ ${m[1]} < ${m[2]}）`, `Low genotype quality (GQ ${m[1]} < ${m[2]})`);
  if ((m = note.match(/^DP (\S+) < (\S+)$/))) return t(`测序深度偏低（DP ${m[1]} < ${m[2]}）`, `Low sequencing depth (DP ${m[1]} < ${m[2]})`);
  if (note === "outside the callable regions") return t("位于可评估区域之外", "Outside the callable regions");
  if ((m = note.match(/^other allele: (.+)$/))) return t(`另一份等位基因：${m[1]}`, `The other allele: ${m[1]}`);
  if ((m = note.match(/^overlapping variant: (.+)$/))) return t(`重叠的变异：${m[1]}`, `Overlapping variant: ${m[1]}`);
  if (note === "no record and the site is outside the callable regions")
    return t("没有记录，且位点在可评估区域之外", "No record, and the site is outside the callable regions");
  if (note.startsWith("no record; outside the callable regions for the variant caller's low genotype quality alone"))
    return t(
      "没有记录。这个位置不在可评估区域内，原因只有一个：检测程序自己给的基因型质量分很低；测序读段里没有看到别的碱基。很可能和参考序列一样，但只算线索，不能当作“没有这个变异”",
      "No record. The site is outside the callable regions for one reason only: the variant caller's own genotype quality is low here; the sequencing reads show no other base. It is probably the same as the reference sequence, but that is a hint only, not “the variant is absent”",
    );
  const hidden = note.match(/^no record, but (\S+) is nearly identical to (\S+) here/);
  if (hidden)
    return t(
      `没有记录，但 ${hidden[1]} 在这里和 ${hidden[2]} 几乎相同：带变异的读段可能被放到另一份上，所以不能当作与参考序列相同` +
        (hidden[1] === "GBA1" ? "。GBA1 的这类变异另有从原始读段做的专项分析，结果在报告的“携带者状态”一节" : ""),
      `No record, but ${hidden[1]} is nearly identical to ${hidden[2]} here: reads that carry a variant may have been placed on the other copy, so this cannot be taken as the same as the reference sequence` +
        (hidden[1] === "GBA1"
          ? ". GBA1 variants of this kind have their own analysis from the raw reads; the result is in the “Carrier status” section of the report"
          : ""),
    );
  const shared = note.match(/^in (\S+) sequence nearly identical to (\S+):/);
  if (shared)
    return t(
      `位于 ${shared[1]} 与 ${shared[2]} 几乎相同的区段：这个检出可能来自另一份拷贝的读段`,
      `In a stretch where ${shared[1]} and ${shared[2]} are nearly identical: this call may come from reads of the other copy`,
    );
  if (note === "no record and this sample has no callable-region information")
    return t("没有记录，且该样本没有可评估区域信息", "No record, and this sample has no callable-region information");
  if ((m = note.match(/^alpha-globin deletion (\S+) on the other chromosome \(table hba\)/)))
    return t(
      `另一条染色体上有 α 珠蛋白基因缺失（${m[1]}，从原始读段推断），这里只有一份拷贝：变异列表里写成纯合的变异其实是一份`,
      `The other chromosome has an α-globin gene deletion (${m[1]}, inferred from the raw reads), so there is only one copy here: a variant written as homozygous in the variant list is really one copy`,
    );
  if (note.startsWith("both chromosomes lack this stretch by the read-based check"))
    return t("从原始读段看，两条染色体都没有这一段", "According to the raw reads, neither chromosome has this stretch");
  if (note === "no record, and there is nothing to genotype")
    return t("没有记录，而这一段在两条染色体上都缺失，无从判断", "No record, and this stretch is missing on both chromosomes, so there is nothing to judge");
  if (note.startsWith("call where the read-based check finds no copy of this stretch"))
    return t(
      "从原始读段看两条染色体都没有这一段，却出现了检出：多半是检测假象",
      "According to the raw reads neither chromosome has this stretch, yet there is a call: most likely an artefact",
    );
  if (note.startsWith("heterozygous call where this sample has one copy"))
    return t(
      "这个位置只有一份拷贝（男性的 X、Y 染色体），却检出了两种碱基：多半是检测假象",
      "There is only one copy at this position (a man's X or Y chromosome), yet two different bases were called: most likely an artefact",
    );
  if (note.startsWith("haploid call where this sample has two copies"))
    return t(
      "这个位置应有两份拷贝，变异列表却只写了一份：需要人工核对",
      "There should be two copies at this position, yet the variant list gives only one: it needs to be checked by hand",
    );
  if (note.startsWith("call on chrY in a female sample"))
    return t("女性样本在 Y 染色体上出现了检出：多半是检测假象", "A call on the Y chromosome in a female sample: most likely an artefact");
  if (note.startsWith("no record, and this sample has no copy of this chromosome"))
    return t(
      "没有记录；这个样本登记为女性，没有 Y 染色体，这里无从判断",
      "No record. The sample is registered as female and has no Y chromosome, so there is nothing to judge here",
    );
  return note;
}

// ---------------------------------------------------------------- ClinVar

export const SIG: Record<string, string> = {
  P: t("致病", "Pathogenic"),
  LP: t("可能致病", "Likely pathogenic"),
  "P/LP": t("致病/可能致病", "Pathogenic/likely pathogenic"),
  VUS: t("意义不明", "Uncertain significance"),
  LB: t("可能良性", "Likely benign"),
  B: t("良性", "Benign"),
  "B/LB": t("良性/可能良性", "Benign/likely benign"),
  conflicting: t("分类有冲突", "Conflicting classifications"),
  drug_response: t("药物反应", "Drug response"),
  risk: t("风险因子", "Risk factor"),
  protective: t("保护性", "Protective"),
  other: t("其他", "Other"),
  none: t("未分类", "Not classified"),
};

export function sigLabel(sig: string | null | undefined): string {
  if (!sig) return t("无 ClinVar 记录", "No ClinVar record");
  return SIG[sig] ?? humanize(sig);
}

/** Visual family of a ClinVar classification (drives the badge style, not the meaning). */
export function sigTone(sig: string | null | undefined): "path" | "vus" | "benign" | "conf" | "info" | "none" {
  switch (sig) {
    case "P":
    case "LP":
    case "P/LP":
      return "path";
    case "VUS":
      return "vus";
    case "B":
    case "LB":
    case "B/LB":
      return "benign";
    case "conflicting":
      return "conf";
    case "drug_response":
    case "risk":
    case "protective":
      return "info";
    default:
      return "none";
  }
}

export const REVIEW_STATUS: Record<string, string> = {
  practice_guideline: t("实践指南", "Practice guideline"),
  reviewed_by_expert_panel: t("专家组审核", "Reviewed by expert panel"),
  "criteria_provided,_multiple_submitters,_no_conflicts": t("多个提交者，无冲突", "Multiple submitters, no conflicts"),
  "criteria_provided,_multiple_submitters": t("多个提交者", "Multiple submitters"),
  "criteria_provided,_single_submitter": t("单一提交者", "Single submitter"),
  "criteria_provided,_conflicting_classifications": t("提交者分类有冲突", "Submitters' classifications conflict"),
  "criteria_provided,_conflicting_interpretations": t("提交者分类有冲突", "Submitters' classifications conflict"),
  no_assertion_criteria_provided: t("未提供评估标准", "No assertion criteria provided"),
  no_assertion_provided: t("未提供分类", "No classification provided"),
  no_classification_provided: t("未提供分类", "No classification provided"),
  no_classification_for_the_single_variant: t("单个变异无分类", "No classification for the single variant"),
  no_classifications_from_unflagged_records: t("无有效分类", "No valid classification"),
};

export function reviewLabel(rs: string | null | undefined): string {
  if (!rs) return "—";
  return REVIEW_STATUS[rs] ?? humanize(rs);
}

const CONF_TERMS: Record<string, string> = {
  pathogenic: t("致病", "Pathogenic"),
  likely_pathogenic: t("可能致病", "Likely pathogenic"),
  "pathogenic/likely_pathogenic": t("致病/可能致病", "Pathogenic/likely pathogenic"),
  uncertain_significance: t("意义不明", "Uncertain significance"),
  likely_benign: t("可能良性", "Likely benign"),
  benign: t("良性", "Benign"),
  "benign/likely_benign": t("良性/可能良性", "Benign/likely benign"),
  likely_risk_allele: t("可能风险等位基因", "Likely risk allele"),
  risk_factor: t("风险因子", "Risk factor"),
  established_risk_allele: t("已确立的风险等位基因", "Established risk allele"),
  uncertain_risk_allele: t("风险不明的等位基因", "Allele of uncertain risk"),
  "pathogenic,_low_penetrance": t("致病（低外显）", "Pathogenic (low penetrance)"),
  "likely_pathogenic,_low_penetrance": t("可能致病（低外显）", "Likely pathogenic (low penetrance)"),
  drug_response: t("药物反应", "Drug response"),
  protective: t("保护性", "Protective"),
  affects: t("有影响", "Affects"),
  association: t("关联", "Association"),
  other: t("其他", "Other"),
};

export interface ConfPart {
  label: string;
  raw: string;
  n: number;
  tone: "path" | "vus" | "benign" | "other";
}

/** "Pathogenic_(2)|Benign_(9)" -> parts with counts. */
export function parseConflicts(raw: string | null | undefined): ConfPart[] {
  if (!raw) return [];
  return raw
    .split("|")
    .map((part) => {
      const m = part.match(/^(.*?)_?\((\d+)\)$/);
      const term = (m ? m[1] : part).replace(/_+$/, "");
      const key = term.toLowerCase();
      const tone: ConfPart["tone"] = /pathogenic/.test(key) ? "path" : /uncertain/.test(key) ? "vus" : /benign/.test(key) ? "benign" : "other";
      return { label: CONF_TERMS[key] ?? humanize(term), raw: term, n: m ? Number(m[2]) : 1, tone };
    })
    .filter((p) => p.label);
}

// ---------------------------------------------------------------- consequences

const CSQ: Record<string, string> = {
  missense: t("错义", "Missense"),
  synonymous: t("同义", "Synonymous"),
  stop_gained: t("无义（提前终止）", "Nonsense (premature stop)"),
  stop_lost: t("终止密码子丢失", "Stop codon lost"),
  stop_retained: t("终止密码子保留", "Stop codon retained"),
  start_lost: t("起始密码子丢失", "Start codon lost"),
  start_retained: t("起始密码子保留", "Start codon retained"),
  frameshift: t("移码", "Frameshift"),
  inframe_deletion: t("框内缺失", "In-frame deletion"),
  inframe_insertion: t("框内插入", "In-frame insertion"),
  inframe_altering: t("框内改变", "In-frame change"),
  splice_acceptor: t("剪接受体", "Splice acceptor"),
  splice_donor: t("剪接供体", "Splice donor"),
  splice_region: t("剪接区域", "Splice region"),
  splice_polypyrimidine_tract: t("剪接多嘧啶区", "Splice polypyrimidine tract"),
  splice_donor_5th_base: t("剪接供体第 5 位", "Splice donor, base 5"),
  splice_donor_region: t("剪接供体区域", "Splice donor region"),
  intron: t("内含子", "Intron"),
  "5_prime_utr": "5′ UTR",
  "3_prime_utr": "3′ UTR",
  non_coding: t("非编码", "Non-coding"),
  non_coding_transcript: t("非编码转录本", "Non-coding transcript"),
  non_coding_transcript_exon: t("非编码外显子", "Non-coding exon"),
  coding_sequence: t("编码序列", "Coding sequence"),
  feature_elongation: t("片段延长", "Feature elongation"),
  feature_truncation: t("片段截短", "Feature truncation"),
  upstream_gene: t("基因上游", "Upstream of a gene"),
  downstream_gene: t("基因下游", "Downstream of a gene"),
  intergenic: t("基因间", "Intergenic"),
  initiator_codon: t("起始密码子", "Initiator codon"),
  nonsense: t("无义", "Nonsense"),
  genic_upstream_transcript: t("转录本上游", "Upstream of a transcript"),
  genic_downstream_transcript: t("转录本下游", "Downstream of a transcript"),
  no_sequence_alteration: t("无序列改变", "No sequence alteration"),
  regulatory_region: t("调控区", "Regulatory region"),
};

/** bcftools csq ("missense&splice_region", "*missense") and SO terms ("missense_variant,intron_variant"). */
export function csqLabel(raw: string | null | undefined): string {
  if (!raw) return "—";
  const parts = raw
    .split(/[&,|]/)
    .map((p) => p.trim().replace(/^\*/, "").replace(/_variant$/, ""))
    .filter(Boolean);
  const out: string[] = [];
  for (const p of parts) {
    const l = CSQ[p.toLowerCase()] ?? humanize(p);
    if (!out.includes(l)) out.push(l);
  }
  return out.join(t("、", ", ")) || "—";
}

export const IMPACT: Record<string, string> = {
  HIGH: t("高", "High"),
  MODERATE: t("中", "Moderate"),
  LOW: t("低", "Low"),
  MODIFIER: t("修饰", "Modifier"),
};

export function impactLabel(i: string | null | undefined): string {
  if (!i) return "—";
  return IMPACT[i] ?? humanize(i);
}

/** bcftools amino-acid change "89R>89*" -> "R89*", "130C>130R" -> "C130R", "1132K" -> "K1132="; others raw. */
export function aaShort(raw: string | null | undefined): string | null {
  if (!raw) return null;
  let m = raw.match(/^(\d+)([A-Z*])>(\d+)([A-Z*])$/);
  if (m && m[1] === m[3]) return `p.${m[2]}${m[1]}${m[4]}`;
  m = raw.match(/^(\d+)([A-Z*])$/);
  if (m) return `p.${m[2]}${m[1]}=`;
  // Frameshifts and long indels print whole peptide stretches; keep the start (full text in a title).
  return raw.length > 22 ? `${raw.slice(0, 20)}…` : raw;
}

// ---------------------------------------------------------------- inheritance (GenCC codes)

export const MOI: Record<string, string> = {
  AD: t("常染色体显性", "Autosomal dominant"),
  AR: t("常染色体隐性", "Autosomal recessive"),
  SD: t("半显性", "Semidominant"),
  XL: t("X 连锁", "X-linked"),
  XLD: t("X 连锁显性", "X-linked dominant"),
  XLR: t("X 连锁隐性", "X-linked recessive"),
  YL: t("Y 连锁", "Y-linked"),
  MT: t("线粒体", "Mitochondrial"),
};

export function moiLabel(code: string | null | undefined): string {
  if (!code) return "—";
  return MOI[code] ?? code;
}

export function moiList(raw: string | string[] | null | undefined): string[] {
  if (!raw) return [];
  const list = Array.isArray(raw) ? raw : raw.split(/[,;|]/);
  return list.map((s) => s.trim()).filter(Boolean);
}

export const MOI_SOURCE: Record<string, string> = {
  mild_allele_list: t(
    "已知轻型致病变异的清单（panels/mild_alleles.yaml）：这个变异按隐性读，不按这个基因的其他遗传方式",
    "The list of known mild pathogenic variants (panels/mild_alleles.yaml): this variant is read as recessive, not by the gene's other inheritance modes",
  ),
  expert_panel: t(
    "ClinGen 专家组：评定这个变异时所针对的疾病的遗传方式（ClinGen Evidence Repository）",
    "A ClinGen expert panel: the mode of inheritance of the disease it classified this variant for (ClinGen Evidence Repository)",
  ),
  condition: t("GenCC：与此变异所对应疾病匹配的基因-疾病记录", "GenCC: the gene-disease records that match the condition of this variant"),
  gene: t(
    "GenCC：该基因的全部策展记录（未能匹配到此变异的具体疾病）",
    "GenCC: all curated records for this gene (the specific condition of this variant could not be matched)",
  ),
};

export const GENCC_CLASS: Record<string, string> = {
  Definitive: t("确定", "Definitive"),
  Strong: t("强", "Strong"),
  Moderate: t("中等", "Moderate"),
  Supportive: t("支持性", "Supportive"),
  Limited: t("有限", "Limited"),
};

export const ACMG_RULE: Record<string, string> = {
  any: t("任何 P/LP 变异即报告", "Any P/LP variant is reported"),
  biallelic: t("需要两份拷贝都受影响", "Both copies must be affected"),
  biallelic_or_hemi: t("需要两份拷贝都受影响（或半合子）", "Both copies must be affected (or hemizygous)"),
  truncating_only: t("仅报告截短型变异", "Only truncating variants are reported"),
  hfe_c282y_hom: t("仅报告 HFE p.C282Y 纯合", "Only homozygous HFE p.C282Y is reported"),
};

// ---------------------------------------------------------------- reasons from screen.py

/** Translate a `reasons` entry of the findings table. The English original stays available. */
export function reasonText(r: string): string {
  let m: RegExpMatchArray | null;
  if ((m = r.match(/^listed mild allele \((.+?)\): pathogenic, with a mild effect/)))
    return t(
      `清单上的轻型致病变异（${m[1]}）：致病，但影响较轻，带着这种基因型的人并不都会受影响；按清单里它自己的条目来读，不按频率规则，也不按这个基因的其他遗传方式`,
      `A listed mild pathogenic variant (${m[1]}): pathogenic, with a mild effect that not everyone with the genotype shows; read by its own entry in the list, not by the frequency rule or the gene's other inheritance modes`,
    );
  if ((m = r.match(/^the caller writes this allele as (.+); the ClinVar fields shown are those of the allele's own record$/)))
    return t(
      `检测程序把这个等位基因写成 ${m[1]}；这里显示的 ClinVar 信息是这个等位基因自己那条记录的`,
      `The caller writes this allele as ${m[1]}; the ClinVar fields shown here are those of the allele's own record`,
    );
  if ((m = r.match(/^the other P\/LP variant of the gene is a listed mild allele \((.+?)\): together they are not read as the genotype of the classic disease$/)))
    return t(
      `这个基因里的另一个致病变异是清单上的轻型变异（${m[1]}）：两者在一起不按典型疾病的基因型来读`,
      `The gene's other pathogenic variant is a listed mild variant (${m[1]}): together they are not read as the genotype of the classic disease`,
    );
  if ((m = r.match(/^one copy of this record is part of the listed mild allele (.+?), which is read at (.+)$/)))
    return t(
      `这条记录的一份属于清单上的轻型变异 ${m[1]}，后者在 ${m[2]} 那一条里读`,
      `One copy of this record is part of the listed mild variant ${m[1]}, which is read at ${m[2]}`,
    );
  if ((m = r.match(/^counted directly in the reads over the repeat \(table cftr_tract\): the same allele in the same number of copies, (\d+) of (\d+) fragments; /)))
    return t(
      `从原始测序读段直接数这段重复（表 cftr_tract）：同一个等位基因、同样的份数，${m[2]} 个片段里有 ${m[1]} 个带它；那是同一批读段的第二种读法，不是第二次检测`,
      `Counted directly in the reads over the repeat (table cftr_tract): the same allele in the same number of copies, ${m[1]} of ${m[2]} fragments; the same reads read a second way, not a second test`,
    );
  if ((m = r.match(/^counted in the reads over the repeat \(table cftr_tract: (\S+), (\d+) of (\d+) fragments\); no VCF record in the list's forms spells it$/)))
    return t(
      `从原始测序读段直接数这段重复得到（表 cftr_tract：${m[1]}，${m[3]} 个片段里有 ${m[2]} 个带它）；变异列表里没有清单所列写法的记录`,
      `Counted in the reads over the repeat (table cftr_tract: ${m[1]}, ${m[2]} of ${m[3]} fragments carry it); no record of the variant list (VCF) spells it in a form the list knows`,
    );
  if (r.startsWith("the site look-up reads the VCF's records only"))
    return t(
      "位点查询页只按变异列表的记录读：在那里这个等位基因可能显示为与参考序列相同",
      "The site look-up reads the variant list's records only: there this allele can show as the same as the reference",
    );
  if ((m = r.match(/^the VCF holds other records in this repeat, which spell no allele of the list: (.+)$/)))
    return t(
      `变异列表在这段重复里还有别的记录，它们拼不出清单上的任何等位基因：${m[1]}`,
      `The variant list (VCF) holds other records in this repeat, which spell no allele of the list: ${m[1]}`,
    );
  if ((m = r.match(/^the VCF's records give (.+) and the reads counted over the repeat give (\S+) \(table cftr_tract\): /)))
    return t(
      `变异列表的记录读出 ${m[1]}，从读段直接数这段重复却得到 ${m[2]}（表 cftr_tract）：两种读法不一致，都不采信`,
      `The variant list's records give ${m[1]}, but counting the repeat in the reads gives ${m[2]} (table cftr_tract): the two readings differ, and neither is relied on`,
    );
  if (r.startsWith("both copies carry it: a genotype that can have an effect, usually a mild one"))
    return t(
      "两份拷贝都带有它：这种基因型可能有影响，通常较轻，不是典型疾病的基因型",
      "Both copies carry it: a genotype that can have an effect, usually a mild one, not the genotype of the classic disease",
    );
  if (r.startsWith("two different listed alleles of the one repeat"))
    return t(
      "清单上同一段重复的两种不同版本：两份拷贝各带一种",
      "Two different listed alleles of the one repeat: each copy of the gene carries one of them",
    );
  if (r.startsWith("two different listed mild alleles in the gene"))
    return t(
      "这个基因里有两个不同的清单上的轻型变异；它们在一起意味着什么，取决于是否分处两份拷贝",
      "Two different listed mild variants in the gene; what they mean together depends on whether they sit on different copies",
    );
  if (r.startsWith("together with another P/LP variant of the gene: on different copies this is a genotype that can have an effect"))
    return t(
      "和这个基因的另一个致病变异在一起：如果分处两份拷贝，这种基因型可能有影响，通常较轻，不是典型疾病的基因型",
      "Together with another pathogenic variant of the gene: on different copies this is a genotype that can have an effect, usually a mild one, not the genotype of the classic disease",
    );
  if (r.startsWith("ACMG rule needs both copies affected"))
    return t(
      "ACMG 规则要求两份拷贝都受影响；发现了两个变异，但无法确定它们是否分处两份拷贝",
      "The ACMG rule needs both copies to be affected; two variants were found, but it cannot be determined whether they are one on each copy",
    );
  if (r.startsWith("heterozygous call where this sample has one copy"))
    return t(
      "这个位置只有一份拷贝（男性的 X、Y 染色体），却检出了两种碱基：多半是检测假象",
      "There is only one copy at this position (a man's X or Y chromosome), yet two different bases were called: most likely an artefact",
    );
  if (r.startsWith("call on chrY in a female sample"))
    return t("女性样本在 Y 染色体上出现了检出：多半是检测假象", "A call on the Y chromosome in a female sample: most likely an artefact");
  if (r.startsWith("call where the read-based check finds no copy of this stretch"))
    return t(
      "从读段看两条染色体都没有这一段，却出现了检出：多半是检测假象",
      "According to the reads neither chromosome has this stretch, yet there is a call: most likely an artefact",
    );
  if ((m = r.match(/^read as homozygous, but the other chromosome lacks this stretch \((\S+), table hba\): one copy of the variant opposite (.*)$/)))
    return t(
      `变异列表写成纯合，但另一条染色体上这一段缺失（${m[1]}）：其实是一份变异，对面是${
        m[2].startsWith("a chromosome with both") ? "两个 α 基因都缺失的染色体" : "少一个 α 基因的染色体"
      }`,
      `The variant list writes it as homozygous, but this stretch is missing on the other chromosome (${m[1]}): it is really one copy of the variant, opposite ${
        m[2].startsWith("a chromosome with both") ? "a chromosome missing both α genes" : "a chromosome missing one α gene"
      }`,
    );
  if ((m = r.match(/^may be one copy, not two: the read-based check hints at (\S+) \(low confidence, table hba\)$/)))
    return t(
      `可能只有一份而不是两份：读段提示有 ${m[1]} 这种缺失，但把握不足`,
      `May be one copy rather than two: the reads hint at a ${m[1]} deletion, but not with enough confidence`,
    );
  if ((m = r.match(/^call where (\S+) is nearly identical to (\S+): a read from one copy can be placed on the other, so the VCF alone does not settle it$/)))
    return t(
      `这个检出落在 ${m[1]} 与 ${m[2]} 几乎相同的一段：一份拷贝的读段可能被放到另一份上，只凭变异列表定不下来`,
      `This call lies where ${m[1]} is nearly identical to ${m[2]}: a read from one copy can be placed on the other, so the variant list alone does not settle it`,
    );
  if ((m = r.match(/^call in the repetitive middle of exon ORF15 of (\S+), where short-read calls often give another sequence than the person has$/)))
    return t(
      `这个检出落在 ${m[1]} 的 ORF15 外显子中段（很长的重复序列）：短读长测序在这一段给出的序列经常和本人实际的不一样`,
      `This call lies in the repetitive middle of exon ORF15 of ${m[1]}, where short-read sequencing often gives another sequence than the person really has`,
    );
  if ((m = r.match(/^call quality: FILTER=(.*), GQ=(.*), DP=(.*), in_callable=(.*)$/)))
    return t(
      `检测质量不足：FILTER=${m[1]}，GQ=${m[2]}，DP=${m[3]}，在可评估区域内=${m[4] === "True" ? "是" : m[4] === "False" ? "否" : "未知"}`,
      `Call quality not sufficient: FILTER=${m[1]}, GQ=${m[2]}, DP=${m[3]}, inside the callable regions: ${m[4] === "True" ? "yes" : m[4] === "False" ? "no" : "unknown"}`,
    );
  if ((m = r.match(/^submitters disagree: (.*)$/))) {
    const parts = parseConflicts(m[1]);
    return t(
      `提交者意见不一：${parts.map((p) => `${p.label} ${p.n}`).join("，")}`,
      `Submitters disagree: ${parts.map((p) => `${p.label} ${p.n}`).join(", ")}`,
    );
  }
  if ((m = r.match(/^population frequency (\S+) is above (\d+)%/)))
    return t(
      `人群频率 ${fmtAf(m[1])} 高于 ${m[2]}%：不太可能是高外显的致病变异`,
      `Population frequency ${fmtAf(m[1])} is above ${m[2]}%: unlikely to be a highly penetrant disease-causing variant`,
    );
  if (r.startsWith("ClinVar entry has no assertion criteria"))
    return t("ClinVar 条目没有评估标准（0 星）", "The ClinVar entry has no assertion criteria (0 stars)");
  if (r.startsWith("meets the ACMG SF")) return t("符合该基因的 ACMG SF v3.3 报告规则", "Meets the ACMG SF v3.3 reporting rule for this gene");
  if (r.startsWith("both copies carry the variant in a recessive gene"))
    return t("隐性遗传基因中，两份拷贝都带有该变异", "In a recessive gene, both copies carry the variant");
  if ((m = r.match(/^two P\/LP variants on (different copies of a recessive gene|the same copy: one affected copy, carrier status) \(phase from (the reads|the VCF's phased genotypes)\); the other is (.+)$/)))
    return t(
      `${m[1].startsWith("different") ? "两个 P/LP 变异分别在两份拷贝上" : "两个 P/LP 变异在同一份拷贝上，只算一份受影响（携带者）"}（${
        m[2] === "the reads" ? "从原始测序读段直接读出" : "来自变异列表自带的相位信息"
      }）；另一个变异是 ${m[3]}`,
      `${m[1].startsWith("different") ? "The two P/LP variants are one on each copy" : "The two P/LP variants are on the same copy, which counts as one affected copy (carrier)"}, as ${
        m[2] === "the reads" ? "read directly from the raw sequencing reads" : "shown by the phase information that comes with the variant list"
      }; the other variant is ${m[3]}`,
    );
  if ((m = r.match(/^the reads suggest the two P\/LP variants are (on different copies|on the same copy), but read-backed phase is often wrong for such a pair \(an insertion or deletion, or (\d+) bases or more apart\): still unknown; the other is (.+)$/)))
    return t(
      `原始测序读段提示两个 P/LP 变异${m[1] === "on different copies" ? "分别在两份拷贝上" : "在同一份拷贝上"}，但这一对变异里有插入或缺失，或者相距 ${m[2]} 个碱基以上，读段定相在这种情况下出错的比例较高，所以仍按“未知”处理；另一个变异是 ${m[3]}`,
      `The raw sequencing reads suggest the two P/LP variants are ${m[1] === "on different copies" ? "one on each copy" : "on the same copy"}, but this pair includes an insertion or deletion, or the two are ${m[2]} bases or more apart, and phase read from the reads is wrong more often in such cases, so it is still treated as “unknown”; the other variant is ${m[3]}`,
    );
  if (r.startsWith("two P/LP variants in a recessive gene"))
    return t(
      "隐性遗传基因中有两个 P/LP 变异；是否分处两份拷贝尚未确定",
      "Two P/LP variants in a recessive gene; whether they are one on each copy is not yet determined",
    );
  if (r.startsWith("ClinVar marks this allele as low penetrance"))
    return t("ClinVar 标注该等位基因为低外显率", "ClinVar marks this allele as low penetrance");
  if (r.startsWith("single-submitter classification"))
    return t("分类只来自单一提交者（1 星）", "The classification comes from a single submitter only (1 star)");
  if ((m = r.match(/^population frequency (\S+) is high for a fully penetrant dominant condition/)))
    return t(
      `人群频率 ${fmtAf(m[1])} 对完全外显的显性疾病来说偏高`,
      `Population frequency ${fmtAf(m[1])} is high for a fully penetrant dominant condition`,
    );
  if ((m = r.match(/^population frequency (\S+) is high for a fully penetrant X-linked condition/)))
    return t(
      `人群频率 ${fmtAf(m[1])} 对完全外显的 X 连锁疾病来说偏高`,
      `Population frequency ${fmtAf(m[1])} is high for a fully penetrant X-linked condition`,
    );
  if ((m = r.match(/^protein unchanged, splice prediction (\S+) \((\w+)\)/)))
    return t(
      `这个变异本身不改变蛋白质的氨基酸；在本机运行的剪接预测（SpliceAI）打分 ${m[1]}（0.2 以上算有预测影响），是它致病的一种可能解释，只是预测`,
      `The variant itself leaves the protein's amino acids as they are; the splice prediction run on this machine (SpliceAI) scores it ${m[1]} (an effect is predicted from 0.2 up): one possible explanation of why it is pathogenic, a prediction only`,
    );
  if ((m = r.match(/^protein unchanged, no predicted splice effect \((\S+)\)/)))
    return t(
      `这个变异本身不改变蛋白质的氨基酸；在本机运行的剪接预测（SpliceAI）没有显示影响（打分 ${m[1]}，0.2 以上才算），分数低不等于剪接正常`,
      `The variant itself leaves the protein's amino acids as they are; the splice prediction run on this machine (SpliceAI) shows no effect (score ${m[1]}; an effect is predicted only from 0.2 up), and a low score does not mean that splicing is normal`,
    );
  if (r.startsWith("protein unchanged, no splice prediction"))
    return t(
      "这个变异本身不改变蛋白质的氨基酸；这份数据没有对它做剪接预测",
      "The variant itself leaves the protein's amino acids as they are; no splice prediction was made for it in these data",
    );
  if (r.startsWith("X-linked condition, one of two copies"))
    return t(
      "X 连锁遗传的疾病，两份拷贝中的一份带有变异：带一份的女性受不受影响因病而异，很多病只是携带者",
      "An X-linked condition, with the variant on one of two copies: whether one copy affects a woman differs between conditions, and for many it is carrier status only",
    );
  if (r.startsWith("X-linked condition, and both copies carry the variant"))
    return t("X 连锁遗传的疾病，两份拷贝都带有变异", "An X-linked condition, and both copies carry the variant");
  if (r.startsWith("X-linked condition, and there is one copy of the X chromosome here"))
    return t(
      "X 连锁遗传的疾病，而这里只有一份 X 染色体：没有第二份可以替补",
      "An X-linked condition, and there is only one copy of the X chromosome here: no second copy to stand in",
    );
  if ((m = r.match(/^inheritance as the expert panel states it for this variant: (.+)$/)))
    return t(
      `遗传方式按 ClinGen 专家组对这个变异本身的说明：${m[1]}`,
      `Inheritance as the ClinGen expert panel states it for this variant: ${m[1]}`,
    );
  if ((m = r.match(/^(one copy found|two variants on the same copy, so one affected copy); the expert panel states recessive inheritance for this variant \((.+)\), but (ClinGen scores this gene as haploinsufficient|this is a loss-of-function variant)/))) {
    const head =
      m[1] === "one copy found"
        ? t("发现一份拷贝", "One copy found")
        : t("两个变异在同一份拷贝上，相当于一份拷贝受影响", "Two variants on the same copy, so one affected copy");
    const why = m[3].startsWith("ClinGen")
      ? t(
          "ClinGen 的评估认为这个基因只剩一份正常拷贝就可能不够",
          "ClinGen scores this gene as haploinsufficient (one working copy can be too little)",
        )
      : t(
          "这是一个让基因失去功能的变异，而 ClinVar 里这个基因另有同类变异只记在显性遗传的病名下",
          "this is a loss-of-function variant, and ClinVar holds another one of this gene under a dominant condition only",
        );
    return t(
      `${head}；ClinGen 专家组说明这个变异是按隐性遗传的病评定的（${m[2]}），但${why}：没有读成“只是携带者”`,
      `${head}; the ClinGen expert panel states recessive inheritance for this variant (${m[2]}), but ${why}: not read as carrier status only`,
    );
  }
  if ((m = r.match(/^an expert panel states recessive inheritance for this variant \((.+)\), but no recessive condition is curated for this gene/)))
    return t(
      `ClinGen 专家组把这个变异记在隐性遗传的病名下（${m[1]}），但这个基因没有已知的隐性遗传病：这条说明没有采用`,
      `A ClinGen expert panel states recessive inheritance for this variant (${m[1]}), but no recessive condition is curated for this gene: the statement is not read`,
    );
  if (r.includes("the record names a recessive condition only, but")) {
    const head = r.startsWith("two variants on the same copy")
      ? t("两个变异在同一份拷贝上，相当于一份拷贝受影响", "Two variants on the same copy, so one affected copy")
      : t("发现一份拷贝", "One copy found");
    const why = r.includes("haploinsufficient")
      ? t(
          "ClinGen 的评估认为这个基因只剩一份正常拷贝就可能不够",
          "ClinGen scores this gene as haploinsufficient (one working copy can be too little)",
        )
      : r.includes("this is a loss-of-function variant")
        ? t(
            "这是一个让基因失去功能的变异，而 ClinVar 里这个基因另有同类变异只记在显性遗传的病名下",
            "this is a loss-of-function variant, and ClinVar holds another one of this gene under a dominant condition only",
          )
        : t(
            "ClinVar 里这个基因另有同类变异（不让基因失去功能的那一类）只记在显性遗传的病名下",
            "ClinVar holds another variant of this gene that is not a loss of function, as this one, under a dominant condition only",
          );
    return t(
      `${head}；ClinVar 的记录只写了隐性遗传的病，但${why}：没有读成“只是携带者”`,
      `${head}; the record names a recessive condition only, but ${why}: not read as carrier status only`,
    );
  }
  if (r.startsWith("one copy found; the gene has both dominant and recessive conditions"))
    return t(
      "发现一份拷贝；该基因既有显性也有隐性遗传的疾病，可能只是携带者——需确认此变异导致的是哪一种疾病",
      "One copy found; the gene has both dominant and recessive conditions, so this may be carrier status only: it needs to be confirmed which condition this variant causes",
    );
  if (r.startsWith("semidominant condition"))
    return t(
      "半显性遗传的病：带一份是较轻的形式，带两份是完整的形式",
      "Semidominant condition: one copy gives a milder form, two copies the full form",
    );
  if (r.startsWith("semidominant gene"))
    return t(
      "半显性基因：一份拷贝可能导致较轻的形式，两份为完整形式",
      "Semidominant gene: one copy may cause a milder form, two copies the full form",
    );
  if (r.startsWith("no curated inheritance mode")) return t("该基因没有经过策展的遗传方式", "This gene has no curated inheritance pattern");
  return r;
}

function fmtAf(s: string): string {
  const x = Number(s);
  if (!Number.isFinite(x)) return s;
  return `${(x * 100).toPrecision(3).replace(/\.?0+$/, "")}%`;
}

// ---------------------------------------------------------------- pharmacogenomics

export const PGX_GENE_STATUS: Record<string, { label: string; explain: string }> = {
  called: {
    label: t("已判定", "Called"),
    explain: t("得到唯一的双倍型，所有定义位点都有数据。", "A single diplotype was obtained, and every defining site has data."),
  },
  incomplete: {
    label: t("部分位点缺失", "Some positions missing"),
    explain: t(
      "得到唯一的双倍型，但有定义位点不在可评估区域内，缺失位点所定义的等位基因无法排除。",
      "A single diplotype was obtained, but some defining sites are outside the callable regions; the alleles that the missing sites define cannot be ruled out.",
    ),
  },
  ambiguous: {
    label: t("多种可能", "Several possible"),
    explain: t("有多个候选双倍型，无法唯一确定。", "There are several candidate diplotypes, and no single one can be settled."),
  },
  not_called: {
    label: t("未能判定", "Could not be called"),
    explain: t("没有得到双倍型。这不是“正常”，而是“不知道”。", "No diplotype was obtained. This is not “normal” but “unknown”."),
  },
};

const PHENO: Record<string, string> = {
  "normal metabolizer": t("正常代谢型", "Normal metabolizer"),
  "intermediate metabolizer": t("中间代谢型", "Intermediate metabolizer"),
  "likely intermediate metabolizer": t("可能为中间代谢型", "Likely intermediate metabolizer"),
  "poor metabolizer": t("慢代谢型", "Poor metabolizer"),
  "likely poor metabolizer": t("可能为慢代谢型", "Likely poor metabolizer"),
  "rapid metabolizer": t("快代谢型", "Rapid metabolizer"),
  "ultrarapid metabolizer": t("超快代谢型", "Ultrarapid metabolizer"),
  "normal function": t("功能正常", "Normal function"),
  "decreased function": t("功能降低", "Decreased function"),
  "possible decreased function": t("可能功能降低", "Possible decreased function"),
  "poor function": t("功能差", "Poor function"),
  "increased function": t("功能增强", "Increased function"),
  "indeterminate": t("无法确定", "Indeterminate"),
  "uncertain susceptibility": t("易感性不确定（未发现已知风险变异）", "Uncertain susceptibility (no known risk variant found)"),
  "malignant hyperthermia susceptibility": t("恶性高热易感", "Malignant hyperthermia susceptible"),
  "malignant hyperthermia susceptible": t("恶性高热易感", "Malignant hyperthermia susceptible"),
  "ivacaftor non-responsive in cf patients": t("无 ivacaftor 适应变异（常规情况）", "No ivacaftor-responsive variant (the usual case)"),
  "ivacaftor responsive in cf patients": t("有 ivacaftor 适应变异", "Has an ivacaftor-responsive variant"),
  normal: t("正常", "Normal"),
  deficient: t("缺乏", "Deficient"),
  variable: t("可能正常也可能偏低（要靠酶活性检测确定）", "May be normal or reduced (only an enzyme activity test can tell)"),
  "deficient with cnsha": t("缺乏，并伴慢性非球形红细胞溶血性贫血", "Deficient, with chronic non-spherocytic haemolytic anaemia"),
  positive: t("阳性", "Positive"),
  negative: t("阴性", "Negative"),
  "increased risk of aminoglycoside-induced hearing loss": t("氨基糖苷类致聋风险升高", "Increased risk of aminoglycoside-induced hearing loss"),
  "normal risk of aminoglycoside-induced hearing loss": t("氨基糖苷类致聋风险正常", "Normal risk of aminoglycoside-induced hearing loss"),
  "uncertain risk of aminoglycoside-induced hearing loss": t("氨基糖苷类致聋风险不明", "Uncertain risk of aminoglycoside-induced hearing loss"),
  "no result": t("无结果", "No result"),
  "n/a": t("不适用", "Not applicable"),
};

export function phenoLabel(raw: string | null | undefined): string | null {
  if (!raw) return null;
  return raw
    .split(" / ")
    .map((p) => {
      // HLA results from PharmCAT: "*15:02 positive", "*57:01 negative".
      const hla = p.trim().match(/^(\*\d+:\d+) (positive|negative)$/);
      if (hla) return t(`${hla[2] === "positive" ? "携带" : "未见"} ${hla[1]}`, hla[2] === "positive" ? `Carries ${hla[1]}` : `${hla[1]} not found`);
      return PHENO[p.trim().toLowerCase()] ?? p.trim();
    })
    .join(" / ");
}

/** How `pgx_genes.not_called_reason` starts when the mitochondrial module looked and gave no call. */
const MT_RNR1_PREFIX = "MT-RNR1 from the mitochondrial calls: ";
const MT_RNR1_REASONS: [string, string][] = [
  ["no mitochondrial DNA", t("这份数据里没有线粒体 DNA", "This data has no mitochondrial DNA")],
  [
    "no chrM call at all",
    t(
      "变异列表里没有任何线粒体 DNA 的记录，看起来检测流程跳过了它",
      "The variant list has no record of mitochondrial DNA at all; the calling pipeline seems to have skipped it",
    ),
  ],
  [
    "looks like an artefact",
    t(
      "读段里看到了会增加耳聋风险的变异，但这条检出更像测序假象，分不清真假",
      "The reads show a variant that increases the risk of hearing loss, but the call looks more like a sequencing artefact, and it cannot be told whether it is real",
    ),
  ],
  [
    "no callable region on chrM",
    t(
      "这份数据没有线粒体 DNA 的可评估区域信息，没看到变异不能当作没有",
      "This data has no callable-region information for mitochondrial DNA, and not seeing a variant cannot be taken as not having it",
    ),
  ],
  [
    "could not be read",
    t(
      "决定用药建议的关键位置不在可评估区域内，读不到",
      "The key positions that decide the prescribing advice are outside the callable regions and cannot be read",
    ),
  ],
  ["allele list is not installed", t("PharmCAT 的 MT-RNR1 位点表没有安装", "PharmCAT's MT-RNR1 site table is not installed")],
];

function mtRnr1Reason(why: string): string {
  const tail = t(
    "这不代表没有风险；将来可能用到氨基糖苷类抗生素时，请先在临床实验室检测 MT-RNR1。",
    "This does not mean there is no risk; if you may need aminoglycoside antibiotics in the future, have MT-RNR1 tested in a clinical laboratory first.",
  );
  const m = why.match(/(m\.\d+[ACGT]>[ACGT]) is seen in ([\d.]+%) of reads, below/);
  if (m)
    return t(
      `在约 ${m[2]} 的读段里看到了会增加耳聋风险的 ${m[1]}。比例这么低时，分不清它是真的少量线粒体变异，还是测序误差或细胞核里与线粒体相似的片段造成的假象，所以没有给出结果。${tail}`,
      `${m[1]}, which increases the risk of hearing loss, was seen in about ${m[2]} of the reads. At so low a share it cannot be told whether it is a real small amount of a mitochondrial variant or an artefact caused by sequencing errors or by stretches in the cell nucleus that resemble mitochondrial DNA, so no result was given. ${tail}`,
    );
  const hit = MT_RNR1_REASONS.find(([fragment]) => why.includes(fragment));
  return hit
    ? t(`${hit[1]}，所以没有给出 MT-RNR1 的结果。${tail}`, `${hit[1]}, so no MT-RNR1 result was given. ${tail}`)
    : t(`线粒体分析没能给出 MT-RNR1 的结果（${why}）。${tail}`, `The mitochondrial analysis could not give an MT-RNR1 result (${why}). ${tail}`);
}

/** MT-RNR1 read by the mitochondrial module (`pgx_genes.call_from = "mito"`). */
export const MITO_ORIGIN = t(
  "PharmCAT 不从变异列表判定 MT-RNR1。这个结果是本项目的线粒体分析读出来的：看带有某个变异的读段占多少比例，只看用药指南列出的位点，占比低于 10% 的不评估。这是推断，不是临床检测；检验这个方法的公开样本里没有人真正携带 m.1555A>G 或 m.1494C>T。",
  "PharmCAT does not call MT-RNR1 from the variant list. This result was read by this project's mitochondrial analysis: it looks at what share of the reads carry a variant, only at the sites the prescribing guidelines list, and does not assess shares below 10%. This is an inference, not a clinical test; none of the public samples used to check this method actually carries m.1555A>G or m.1494C>T.",
);
export const MITO_DOUBT = t(
  "这次判定还有疑点没有解决（见下面的英文说明），在临床检测确认之前只能当作线索。",
  "This call still has an unresolved doubt (see the tool's note below); until a clinical test confirms it, treat it as a hint only.",
);

/** "genomemo mito (chrM calls, read-checked; PharmCAT 3.4.0 MT-RNR1 alleles)" -> plain words. */
export function mitoTool(raw: string | null | undefined): string {
  const version = raw?.match(/PharmCAT ([\d.]+)/)?.[1];
  const checked = raw?.includes("read-checked")
    ? t("已回到原始读段复查", "checked again against the raw reads")
    : t("只用了变异列表，没有原始读段可复查", "from the variant list only, with no raw reads to check against");
  return t(
    `genomemo mito，${checked}${version ? `；位点表来自 PharmCAT ${version}` : ""}`,
    `genomemo mito, ${checked}${version ? `; site table from PharmCAT ${version}` : ""}`,
  );
}

/** `mito_variants.state`: how many of the mitochondrial copies carry the allele. */
export const MITO_STATE: Record<string, string> = {
  homoplasmic: t("几乎全部拷贝", "Nearly all copies"),
  heteroplasmic: t("一部分拷贝", "Some of the copies"),
  low_level: t("不到 10%，不评估", "Under 10%, not assessed"),
  unknown_share: t("比例未知", "Share unknown"),
};
/** `mito_variants.status` of a mixed position. */
export const MITO_STATUS: Record<string, string> = {
  heteroplasmy: t("两种版本并存", "Two versions side by side"),
  uncertain: t("存疑", "Doubtful"),
  likely_artefact: t("更像测序假象", "More like a sequencing artefact"),
};
export const MITO_FLAG: Record<string, string> = {
  length_in_repeat: t("在长度不稳定的重复序列里", "In a repeat whose length is unstable"),
  caller_filter: t("检测流程标为不可靠", "Marked unreliable by the calling pipeline"),
  strand_bias: t("读段几乎都来自同一个方向", "Almost all reads come from one direction"),
  nuclear_copy: t("读段像是来自细胞核里的相似片段", "Reads look as if they come from similar stretches in the cell nucleus"),
  few_reads: t("支持的读段太少", "Too few supporting reads"),
  common_low_level: t("人群里这个位置常有低比例假信号", "This position often shows false low-level signals in the population"),
  outside_callable: t("不在可评估区域内", "Outside the callable regions"),
  mixture_suspected: t("样本像是混有两个人的 DNA", "The sample looks like a mix of two people's DNA"),
};
export const MITO_TIER: Record<string, string> = {
  act: t("值得与医生讨论", "Worth discussing with a doctor"),
  look: t("值得留意", "Worth a look"),
  info: t("风险因素或药物反应记录", "Risk factor or drug-response record"),
  review: t("证据不足、有争议或常见", "Insufficient or disputed evidence, or common"),
  check: t("占比低或像假象，无法判断", "Low share or looks like an artefact: cannot tell"),
};
export const MITO_DATA_STATUS: Record<string, string> = {
  ok: t("已读取", "Read"),
  no_data: t("数据里没有线粒体 DNA", "No mitochondrial DNA in the data"),
  no_callable: t("没有线粒体的可评估区域信息", "No callable-region information for mitochondrial DNA"),
  no_chrm_calls: t("变异列表里没有线粒体的记录", "No mitochondrial records in the variant list"),
};

/** A pharmacogene another tool called from the reads (`pgx_genes.call_from = "reads"`). */
export function readsOrigin(gene: string): string {
  return gene.startsWith("HLA-")
    ? t(
        "用专门工具从原始测序读段推断的 HLA 分型，精确到 *15:02 这样的两段编号。不是临床 HLA 检测；据此做用药决定之前，需要由临床实验室确认。",
        "HLA type inferred from the raw sequencing reads with a dedicated tool, to two-field names such as *15:02. This is not a clinical HLA test; before a prescribing decision is based on it, it needs to be confirmed by a clinical laboratory.",
      )
    : t(
        "用专门工具从原始测序读段推断：有几份拷贝看测序深度，每份是什么类型看读段计数。这是推断，不是临床检测。",
        "Inferred from the raw sequencing reads with a dedicated tool: how many copies there are from the sequencing depth, and the type of each copy from read counts. This is an inference, not a clinical test.",
      );
}

/** "T1K 1.0.10 with IPD-IMGT/HLA 3.66.0 (genomemo reads hla)" -> "T1K 1.0.10，IPD-IMGT/HLA 3.66.0" (English: "... with ..."). */
export function readsTool(raw: string | null | undefined): string {
  if (!raw) return t("工具未记录", "Tool not recorded");
  const tool = raw.replace(/\s*\(genomemo [^)]*\)\s*$/, "");
  return t(tool.replace(" with ", "，"), tool);
}

export function readsDoubt(gene: string): string {
  return gene.startsWith("HLA-")
    ? t(
        "工具没能在几个非常相似的类型之间定下确切类型；这几个候选都不是与用药有关的类型，所以对用药的结论相同。",
        "The tool could not settle the exact type among a few very similar types; none of these candidates is a type that matters for drugs, so the conclusion for drugs is the same.",
      )
    : t(
        "另一个工具给出了不同的结果，两种方法不一致：在临床检测确认之前，这一项只能当作线索。",
        "Another tool gave a different result, and the two methods disagree: until a clinical test confirms it, treat this item as a hint only.",
      );
}

const FUNC: Record<string, string> = {
  "normal function": t("功能正常", "Normal function"),
  "decreased function": t("功能降低", "Decreased function"),
  "no function": t("无功能", "No function"),
  "increased function": t("功能增强", "Increased function"),
  "uncertain function": t("功能不确定", "Uncertain function"),
  "unknown function": t("功能未知", "Unknown function"),
  "possible decreased function": t("可能功能降低", "Possible decreased function"),
};

export function funcLabel(raw: string | null | undefined): string | null {
  if (!raw) return null;
  return FUNC[raw.trim().toLowerCase()] ?? raw;
}

export const PGX_POSITION_STATUS: Record<string, { label: string; kind: "ref" | "carried" | "unknown" | "other" | "weak" }> = {
  ref_callable: { label: t("参考碱基（可评估）", "Reference base (callable)"), kind: "ref" },
  ref_weak: { label: t("按读段读成参考碱基（仅是线索）", "Read as the reference base from the reads (a hint only)"), kind: "weak" },
  carried: { label: t("携带变异", "Carries the variant"), kind: "carried" },
  ref_in_vcf: { label: t("VCF 中为参考", "Reference in the VCF"), kind: "ref" },
  undocumented: { label: t("未定义的等位基因", "Undefined allele"), kind: "other" },
  missing_not_callable: { label: t("缺失：不在可评估区域", "Missing: outside the callable regions"), kind: "unknown" },
  missing_no_callable_data: { label: t("缺失：无可评估区域信息", "Missing: no callable-region information"), kind: "unknown" },
  missing_inconsistent: { label: t("缺失：结果不一致", "Missing: inconsistent results"), kind: "unknown" },
  missing_discarded: { label: t("缺失：被 PharmCAT 舍弃", "Missing: discarded by PharmCAT"), kind: "unknown" },
  missing_overlap: { label: t("缺失：与其他变异重叠", "Missing: overlaps another variant"), kind: "unknown" },
};

export function pgxPositionStatus(s: string) {
  return PGX_POSITION_STATUS[s] ?? { label: humanize(s), kind: s.startsWith("missing") ? ("unknown" as const) : ("other" as const) };
}

export function notCalledReason(raw: string | null | undefined): string | null {
  if (!raw) return null;
  let m: RegExpMatchArray | null;
  if (raw.startsWith("PharmCAT does not call CYP2D6"))
    return t(
      "PharmCAT 不从 VCF 判定 CYP2D6：基因缺失、重复等结构变异和 CYP2D7 假基因要从原始测序读段判定。样本有 CRAM 时运行 genomemo reads cyp2d6，再重新运行用药分析。",
      "PharmCAT does not call CYP2D6 from the VCF: structural variants such as gene deletions and duplications, and the CYP2D7 pseudogene, have to be called from the raw sequencing reads. If the sample has a CRAM, run genomemo reads cyp2d6, then run the drug analysis again.",
    );
  if (raw.startsWith("HLA types cannot be called"))
    return t(
      "HLA 分型无法从小变异 VCF 得到，要用专门工具从原始测序读段判定。样本有 CRAM 时运行 genomemo reads hla，再重新运行用药分析。",
      "HLA types cannot be obtained from a small-variant VCF; they have to be called from the raw sequencing reads with a dedicated tool. If the sample has a CRAM, run genomemo reads hla, then run the drug analysis again.",
    );
  if (raw.startsWith("PharmCAT takes MT-RNR1 only as an outside call"))
    return t(
      "PharmCAT 不从 VCF 匹配线粒体变异，只接受 MT-RNR1 的外部结果。本项目的线粒体分析可以读它：运行 genomemo mito run，再重新运行用药分析。",
      "PharmCAT does not match mitochondrial variants from the VCF and accepts MT-RNR1 only as an outside result. This project's mitochondrial analysis can read it: run genomemo mito run, then run the drug analysis again.",
    );
  if (raw.startsWith(MT_RNR1_PREFIX)) return mtRnr1Reason(raw.slice(MT_RNR1_PREFIX.length));
  if ((m = raw.match(/^CYP2D6 from the reads \(([^)]*)\): (ambiguous|low confidence|no call)/))) {
    const why = t<Record<string, string>>(
      { ambiguous: "有几种可能，定不下来", "low confidence": "把握不足", "no call": "没有得出结果" },
      {
        ambiguous: "there were several possibilities and none could be settled",
        "low confidence": "the call was not confident enough",
        "no call": "no result came out",
      },
    )[m[2]];
    return t(
      `已经用 ${m[1]} 从原始测序读段判定过，但${why}，所以没有采用。这不代表正常，只能算“不知道”。`,
      `This gene was already called from the raw sequencing reads with ${m[1]}, but ${why}, so it was not used. This does not mean normal; it can only count as “unknown”.`,
    );
  }
  if ((m = raw.match(/^CYP2D6 from the reads \(([^)]*)\) called (.+?), but/)))
    return t(
      `${m[1]} 从原始测序读段判定为 ${m[2]}，但 PharmCAT 的定义表里没有这个类型，无法匹配指南。只能算“不知道”。`,
      `${m[1]} called ${m[2]} from the raw sequencing reads, but PharmCAT's definition tables do not have this type, so it cannot be matched to the guidelines. It can only count as “unknown”.`,
    );
  if ((m = raw.match(/^HLA typing from the reads was (low confidence|not possible)/)))
    return t(
      `已经用专门工具从原始测序读段做过 HLA 分型，但这个基因${m[1] === "low confidence" ? "的结果把握不足" : "没有得出结果"}，没有采用。是否携带与用药有关的类型仍然未知，不能当作没有。`,
      `HLA typing from the raw sequencing reads was already done with a dedicated tool, but for this gene ${m[1] === "low confidence" ? "the result was not confident enough" : "it gave no result"}, so it was not used. Whether you carry a type that matters for drugs is still unknown and cannot be taken as not carrying one.`,
    );
  if ((m = raw.match(/^all (\d+) defining positions missing/)))
    return t(
      `全部 ${m[1]} 个定义位点都不在可评估区域内（或无数据），无法判定。`,
      `All ${m[1]} defining sites are outside the callable regions (or have no data), so it could not be called.`,
    );
  if (raw.startsWith("PharmCAT could not match a diplotype")) return t("PharmCAT 无法匹配出双倍型。", "PharmCAT could not match a diplotype.");
  return raw;
}

export const DRUG_CLASS: Record<string, string> = {
  Strong: t("强推荐", "Strong recommendation"),
  Moderate: t("中等推荐", "Moderate recommendation"),
  Optional: t("可选", "Optional"),
  "No recommendation": t("无推荐", "No recommendation"),
  Unspecified: t("未分级", "Not graded"),
};

export const PGX_SOURCE: Record<string, string> = {
  "CPIC:guideline": t("CPIC 指南", "CPIC guideline"),
  "DPWG:guideline": t("DPWG 指南", "DPWG guideline"),
  "FDA:label": t("FDA 药品说明书", "FDA drug label"),
  "FDA:pgx_association": t("FDA 药物基因组关联表", "FDA Table of Pharmacogenetic Associations"),
};

export function pgxSourceLabel(source: string | null | undefined, type: string | null | undefined): string {
  return PGX_SOURCE[`${source}:${type}`] ?? [source, type].filter(Boolean).join(" ");
}

export function drugNoteText(raw: string): string {
  let m: RegExpMatchArray | null;
  if ((m = raw.match(/^no recommendation: (.+) not called$/)))
    return t(`没有建议：${m[1]} 未能判定（不代表没有影响）`, `No recommendation: ${m[1]} could not be called (this does not mean there is no effect)`);
  if (raw === "no recommendation for this genotype in this source")
    return t("该来源对此基因型没有专门建议", "This source has no specific recommendation for this genotype");
  if ((m = raw.match(/^highlighted variants: (.+)$/))) return t(`重点位点：${m[1]}`, `Highlighted sites: ${m[1]}`);
  // "inferred: HLA-B typed from the reads by T1K 1.0.10 ... (genomemo reads hla); not called by PharmCAT from the VCF"
  if ((m = raw.match(/^inferred: (.+); not called by PharmCAT from the VCF$/))) {
    // a tool's own text can hold a semicolon inside brackets, so an entry ends at the command in brackets, at the next gene, or at the end
    const how = "(typed from the reads|read from the mitochondrial calls)";
    const found = [...m[1].matchAll(new RegExp(`(?:^|; )(\\S+) ${how} by (.+?)(?= \\(genomemo reads|; \\S+ ${how} by |$)`, "g"))];
    const genes = found.map((x) => t(`${x[1]}（${x[3].replace(" with ", "，")}）`, `${x[1]} (${x[3]})`));
    const reads = found.some((x) => x[2] === "typed from the reads");
    const mito = found.some((x) => x[2] === "read from the mitochondrial calls");
    // where the inferred type came from: the reads, the mitochondrial calls of the variant list, or both
    const from =
      reads && mito
        ? t("原始测序读段和线粒体变异记录", "the raw sequencing reads and the mitochondrial variant calls")
        : mito
          ? t("线粒体变异记录", "the mitochondrial variant calls")
          : reads
            ? t("原始测序读段", "the raw sequencing reads")
            : t("变异列表以外的工具", "a tool other than the variant list");
    return t(
      `依据从${from}推断的类型：${genes.join("、") || m[1]}。不是 PharmCAT 从 VCF 判定的，也不是临床检测。`,
      `Based on types inferred from ${from}: ${genes.join(", ") || m[1]}. Not called by PharmCAT from the VCF, and not a clinical test.`,
    );
  }
  return raw;
}

export const CONFIDENCE: Record<string, string> = {
  high: t("高", "High"),
  medium: t("中", "Medium"),
  moderate: t("中", "Medium"),
  low: t("低", "Low"),
};

// ------------------------------------------------------------------ chat (提问)

/** Error codes from chat.py (`kind`). */
export const CHAT_ERRORS: Record<string, string> = {
  no_credentials: t(
    "这台电脑上没有可用的 Claude API 凭证。在终端运行 ant auth login，或设置 ANTHROPIC_API_KEY 后重启 genomemo serve。",
    "There are no usable Claude API credentials on this computer. Run ant auth login in a terminal, or set ANTHROPIC_API_KEY and then restart genomemo serve.",
  ),
  auth: t(
    "Claude API 拒绝了当前凭证：登录可能已过期（重新运行 ant auth login），或密钥无效、无权使用这个模型。",
    "The Claude API rejected the current credentials: the login may have expired (run ant auth login again), or the key is invalid or not allowed to use this model.",
  ),
  credit: t(
    "Claude Console 账户余额不足。请在 Console 的 Billing 里充值后再试。",
    "The Claude Console account does not have enough credit. Add credit under Billing in the Console, then try again.",
  ),
  rate_limit: t(
    "请求太频繁，被 Claude API 限流了。等一分钟再试。",
    "Too many requests: the Claude API is rate-limiting them. Wait a minute and try again.",
  ),
  overloaded: t("Claude API 暂时出了问题。稍后再试。", "The Claude API has a temporary problem. Try again later."),
  connection: t("连不上 Claude API。请检查网络。", "Cannot reach the Claude API. Please check the network connection."),
  refusal: t(
    "模型的安全分类器拒绝了这个问题（生物学相关的问题偶尔会被误判）。这一轮没有保存，可以换个问法再试。",
    "The model's safety classifier refused this question (questions about biology are sometimes misjudged). This turn was not saved; you can try again with the question worded differently.",
  ),
  truncated: t(
    "回答在调用查询工具的中途被长度上限截断，这一轮没有保存。可以把问题拆小一点再问。",
    "The answer was cut off by the length limit in the middle of a call to a query tool; this turn was not saved. You can split the question into smaller ones and ask again.",
  ),
  busy: t("这个对话正在回答上一个问题，请等它结束。", "This conversation is still answering the previous question; please wait for it to finish."),
  not_found: t("找不到这个对话，可能已被删除。", "This conversation cannot be found; it may have been deleted."),
  stopped: t("已停止。这一轮没有保存。", "Stopped. This turn was not saved."),
  api: t("Claude API 返回了错误。", "The Claude API returned an error."),
  internal: t("程序内部出错了。", "Something went wrong inside the program."),
};

/** Tool names from tools.py, as shown under an answer. */
export const TOOL_LABELS: Record<string, string> = {
  mitochondrial_dna: t("线粒体 DNA", "Mitochondrial DNA"),
  list_samples: t("样本列表", "Sample list"),
  list_tables: t("数据表列表", "Table list"),
  describe_table: t("数据表结构", "Table structure"),
  genotype_rsid: t("查基因型", "Genotype lookup"),
  genotype_site: t("查基因型", "Genotype lookup"),
  gene_report: t("查基因", "Gene lookup"),
  find_variants: t("筛选变异", "Variant filter"),
  clinical_findings: t("临床发现", "Clinical findings"),
  rare_candidates: t("罕见变异线索", "Rare-variant leads"),
  structural_variant_leads: t("大片段变化", "Large DNA changes"),
  carrier_screening: t("携带者筛查", "Carrier screening"),
  ancestry: t("祖源", "Ancestry"),
  haplogroups: t("母系与父系", "Maternal and paternal lines"),
  polygenic_scores: t("多基因评分", "Polygenic scores"),
  pharmacogenomics_genes: t("用药基因", "Drug-response genes"),
  pharmacogenomics_drugs: t("用药建议", "Prescribing advice"),
  traits: t("性状", "Traits"),
  plain_language_report: t("报告", "Report"),
  notebook_list: t("笔记列表", "Notebook list"),
  notebook_read: t("读笔记", "Read a note"),
  run_sql: t("SQL 查询", "SQL query"),
};

// ------------------------------------------------------------------ leads beyond ClinVar (罕见变异线索)
// Tiers, patterns and reason codes of `candidates` (src/genomemo/candidates.py, docstring rules).

export interface LeadTierInfo {
  id: "lead" | "look" | "carrier" | "check" | "weak";
  label: string;
  short: string;
  intro: string;
  collapsed: boolean;
}

export const LEAD_TIERS: LeadTierInfo[] = [
  {
    id: "lead",
    label: t("值得给临床遗传科医生看的线索", "A lead worth showing a clinical geneticist"),
    short: t("较强的线索", "Stronger lead"),
    intro: t(
      "预测最可能影响健康的一类：隐性基因的两份拷贝都带有可能使基因失效的变异，或在“少一份就会致病”已有定论的基因里有一份。即便如此，它也只是线索，不是诊断。",
      "The kind predicted most likely to affect health: both copies of a recessive gene carry a variant that may disable the gene, or there is one such copy in a gene where it is established that “one missing copy causes disease”. Even so, it is only a lead, not a diagnosis.",
    ),
    collapsed: false,
  },
  {
    id: "look",
    label: t("值得留意的线索", "A lead worth a look"),
    short: t("一般线索", "Ordinary lead"),
    intro: t(
      "证据更弱的一类：AlphaMissense 预测有害的错义变异、SpliceAI 预测会影响剪接的变异（剪接预测单独最多到这一级）、改变蛋白质长度但不打乱读码的变异（同样最多到这一级）、在基因编码序列之前新造出上游起始信号的变异（同样最多到这一级）、同一隐性基因中两个变异但不知道是否分处两份拷贝、或者有一项减弱可信度的因素。了解即可，不宜单凭它做任何决定。",
      "The kind with weaker evidence: missense variants that AlphaMissense predicts to be harmful, variants that SpliceAI predicts to affect splicing (a splice prediction on its own goes no higher than this level), variants that change the protein's length without shifting the reading frame (no higher than this level either), variants that create an upstream start signal before a gene's coding sequence (no higher than this level either), two variants in the same recessive gene where it is not known whether they are one on each copy, or one factor that lowers confidence. Good to know, but do not base any decision on it alone.",
    ),
    collapsed: false,
  },
  {
    id: "carrier",
    label: t("隐性基因中的一份（携带者）", "One copy in a recessive gene (carrier)"),
    short: t("携带者", "Carrier"),
    intro: t(
      "隐性遗传病的基因中只有一份受影响：通常不影响本人健康，只在伴侣也携带同一基因的有害变异时与生育有关。",
      "Only one copy of a gene for a recessive condition is affected: usually this does not affect your own health, and it matters for having children only if your partner also carries a harmful variant in the same gene.",
    ),
    collapsed: true,
  },
  {
    id: "check",
    label: t("检测质量待确认", "Call quality to be confirmed"),
    short: t("质量待确认", "Quality to be confirmed"),
    intro: t(
      "检测本身的质量不够（未通过过滤、GQ 或测序深度偏低、等位基因比例异常、或位于可评估区域外），复核之前不要据此解读。",
      "The quality of the call itself is not good enough (it failed the filters, has a low GQ or sequencing depth or an unusual allele balance, or lies outside the callable regions). Do not interpret it before it is confirmed.",
    ),
    collapsed: true,
  },
  {
    id: "weak",
    label: t("证据薄弱", "Weak evidence"),
    short: t("证据薄弱", "Weak evidence"),
    intro: t(
      "证据反对或很薄弱（例如没有证据表明这个基因少一份会致病，或有多个减弱可信度的因素），仅为完整而保留。",
      "The evidence is against it or very weak (for example, there is no evidence that losing one copy of this gene causes disease, or there are several factors that lower confidence); kept only for completeness.",
    ),
    collapsed: true,
  },
];

export const LEAD_PATTERN: Record<string, string> = {
  biallelic: t(
    "两份拷贝都受影响（同一个变异两份，或已确认分处两份拷贝的两个变异），符合隐性遗传病的发病条件——前提是预测正确。",
    "Both copies are affected (two copies of the same variant, or two variants confirmed to be one on each copy), which fits the conditions for a recessive disease, provided the prediction is right.",
  ),
  two_hits_phase_unknown: t(
    "同一隐性基因中有两个变异，但无法判断它们在同一份还是两份拷贝上（相位未知）。若分处两份拷贝，则符合发病条件；若在同一份上，只是携带者。",
    "Two variants in the same recessive gene, but it cannot be told whether they are on the same copy or one on each copy (phase unknown). If they are one on each copy, this fits the conditions for disease; if they are on the same copy, carrier only.",
  ),
  carrier: t("隐性基因中只有一份受影响：通常只是携带者。", "Only one copy of a recessive gene is affected: usually carrier only."),
  dominant: t(
    "该基因的相关疾病为显性遗传，一份拷贝就可能有影响，但要看变异的作用方式是否与致病机制相符。",
    "The conditions linked to this gene are dominant: one copy may have an effect, but that depends on whether the way the variant acts matches the disease mechanism.",
  ),
  dominant_or_carrier: t(
    "该基因既有显性也有隐性遗传的疾病：如果对应的是隐性的那种，一份拷贝只是携带者。",
    "This gene has both dominant and recessive conditions: if the one concerned is recessive, one copy means carrier only.",
  ),
  semidominant: t("半显性：一份拷贝可能表现为较轻的形式。", "Semidominant: one copy may show as a milder form."),
  hemizygous: t("X 连锁基因，该区域只有一份拷贝，而它受影响。", "An X-linked gene: there is only one copy of this region, and it is affected."),
  x_linked_het: t(
    "X 连锁基因中的一份（女性的两份 X 中的一份）：影响因病而异。",
    "One copy in an X-linked gene (one of a woman's two X chromosomes): the effect varies by condition.",
  ),
};

export const LEAD_KIND: Record<string, string> = {
  lof: t("可能使基因失效", "May disable the gene"),
  missense: t("预测有害的错义变异", "Missense predicted harmful"),
  splice: t("预测影响剪接", "Predicted to affect splicing"),
  inframe: t("改变蛋白质长度", "Changes the protein's length"),
  uorf: t("编码序列之前的起始信号", "Start signal before the coding sequence"),
};

/** `candidates.uorf_effect` (kind uorf, src/genomemo/utr5.py): what the 5' UTR allele does. Never "harmful": ribosomes
 *  *may* start there; in some genes that lowers the amount of normal protein. */
export const UORF_EFFECT: Record<string, string> = {
  uaug_oorf: t(
    "在编码序列之前新造出一个起始信号，从这里开始会错开读码读进编码序列",
    "A new start signal before the coding sequence; starting there would read into the coding sequence out of frame",
  ),
  uaug_extension: t(
    "在编码序列之前新造出一个起始信号，从这里开始会按原读码读进编码序列，在蛋白质前端多加一段",
    "A new start signal before the coding sequence; starting there would read into the coding sequence in frame, adding a stretch to the front of the protein",
  ),
  ustop_oorf: t(
    "去掉了编码序列之前一段上游小阅读框的终止信号，从那里开始会错开读码读进编码序列",
    "The stop of a small upstream reading frame is removed; starting there would read into the coding sequence out of frame",
  ),
  ustop_extension: t(
    "去掉了编码序列之前一段上游小阅读框的终止信号，从那里开始会按原读码读进编码序列，在蛋白质前端多加一段",
    "The stop of a small upstream reading frame is removed; starting there would read into the coding sequence in frame, adding a stretch to the front of the protein",
  ),
};

/** `candidates.uorf_kozak`: the bases around the start signal (Kozak: -3 A or G, +4 G) that make ribosomes start there. */
export const UORF_KOZAK: Record<string, string> = {
  strong: t("强（-3 位是 A 或 G，+4 位是 G）", "strong (A or G at -3, G at +4)"),
  moderate: t("中等（两个关键位置中只有一个符合）", "moderate (only one of the two key positions fits)"),
  weak: t("弱（两个关键位置都不符合）", "weak (neither key position fits)"),
  unknown: t("读不出（起始信号离这一段的开头不到 3 个碱基）", "unreadable (the start signal is within 3 bases of the start of the stretch)"),
};

/** `details.uorf.rare_set_aside` and `rare_not_assessed` of a leads run: why a rare 5' UTR variant was not listed. */
export const UORF_SET_ASIDE: Record<string, string> = {
  stops_in_utr: t("新的或延长的上游小阅读框仍在编码序列之前停下", "the new or longer upstream reading frame still stops before the coding sequence"),
  kozak_weak: t("起始信号周围的序列弱", "the sequence around the start signal is weak"),
  kozak_unknown: t("起始信号周围的序列读不出", "the sequence around the start signal cannot be read"),
  inside_open_orf: t(
    "新的起始信号落在一段已经开始的阅读框里，不是新的起点",
    "the new start signal falls inside a reading frame that has already started, so it is not a new start",
  ),
  crosses_utr_boundary: t("跨过了这一段的边界（进入编码序列或之外）", "crosses the edge of the stretch (into the coding sequence or beyond)"),
  crosses_exon_junction: t("跨过了外显子之间的连接处", "crosses a junction between exons"),
  ref_mismatch: t("参考碱基与参考基因组不符", "the reference base does not match the reference genome"),
  non_acgt_allele: t("等位基因含有不明碱基", "the allele holds unknown bases"),
};

/** `splice_pred.ds_max_kind` / `candidates.splice_change`: which of SpliceAI's four predicted changes is largest. */
export const SPLICE_CHANGE: Record<string, string> = {
  acceptor_gain: t("可能新造出一个剪接受体位点", "may create a new splice acceptor site"),
  acceptor_loss: t("可能削弱原有的剪接受体位点", "may weaken the existing splice acceptor site"),
  donor_gain: t("可能新造出一个剪接供体位点", "may create a new splice donor site"),
  donor_loss: t("可能削弱原有的剪接供体位点", "may weaken the existing splice donor site"),
};

/** `splice_pred.region` / `candidates.splice_region`: where the allele sits relative to the nearest exon boundary.
 *  English: a phrase that follows "The variant is ...". */
export const SPLICE_REGION: Record<string, string> = {
  canonical: t("在外显子边界的两个关键碱基上", "on the two key bases at an exon boundary"),
  donor_region: t(
    "在剪接供体区域（外显子末尾 3 个碱基或内含子第 3–6 个碱基）",
    "in the splice donor region (the last 3 bases of the exon, or bases 3–6 of the intron)",
  ),
  acceptor_region: t(
    "在剪接受体区域（外显子第 1 个碱基或内含子倒数第 3–20 个碱基）",
    "in the splice acceptor region (base 1 of the exon, or bases 3–20 counted from the end of the intron)",
  ),
  exon: t("在外显子中编码蛋白质的部分", "in the protein-coding part of an exon"),
  exon_noncoding: t("在外显子中不编码蛋白质的部分（如 UTR）", "in a part of an exon that does not code for protein (such as a UTR)"),
  intron_near: t("在内含子里、离外显子边界 50 个碱基以内", "in an intron, within 50 bases of the exon boundary"),
  intron_far: t("在内含子里、离外显子边界超过 50 个碱基", "in an intron, more than 50 bases from the exon boundary"),
  single_exon: t("在只有一个外显子的基因里", "in a gene with only one exon"),
  outside_transcript: t("在主要转录本范围之外", "outside the main transcript"),
};

/** `splice_pred.not_scored_reason`: why SpliceAI gave no score (the allele then counts as not assessed). */
export const SPLICE_NOT_SCORED: Record<string, string> = {
  complex_indel: t("复杂的插入缺失（SpliceAI 不支持）", "complex insertion-deletion (not supported by SpliceAI)"),
  deletion_too_long: t("缺失太长，超出 SpliceAI 的窗口", "deletion too long for SpliceAI's window"),
  tool_skipped: t(
    "SpliceAI 跳过（如靠近染色体末端或参考碱基不符）",
    "skipped by SpliceAI (for example near the end of a chromosome, or the reference base does not match)",
  ),
  tool_error: t("SpliceAI 运行出错", "SpliceAI failed to run"),
};

/** Translate a `reasons` code of the candidates table. The code itself stays available as a tooltip. */
export function leadReasonText(r: string): string {
  const [code, arg = ""] = r.split(/:(.*)/s);
  switch (code) {
    case "lof_mechanism_established":
      return t(
        "ClinGen：少一份正常拷贝就会致病，证据充分（单倍剂量不足评分 3）",
        "ClinGen: losing one working copy causes disease, with sufficient evidence (haploinsufficiency score 3)",
      );
    case "splice_score":
      return t(
        `SpliceAI 打分 ${arg}（0 到 1，越高越可能影响剪接）；剪接预测单独最多到“值得留意的线索”一级`,
        `SpliceAI score ${arg} (0 to 1; the higher, the more likely it affects splicing); a splice prediction on its own goes no higher than the “A lead worth a look” level`,
      );
    case "splice_indel":
      return t(
        "插入或缺失：剪接预测对这类变异查到的更少，所以降低一级",
        "An insertion or deletion: the splice prediction finds fewer of the real changes of this kind, so it goes down one level",
      );
    case "splice_change":
      return t(`预测的改变：${SPLICE_CHANGE[arg] ?? arg}`, `Predicted change: ${SPLICE_CHANGE[arg] ?? arg}`);
    case "inframe_change": {
      // deletion:<n> | insertion:<n> | stop_lost (candidates.inframe_reasons)
      const [change, n = ""] = arg.split(":");
      const k = Number(n);
      const cap = t(
        "；这类变异没有可靠的预测工具，单独最多到“值得留意的线索”一级",
        "; there is no reliable prediction tool for this kind, and on its own it goes no higher than the “A lead worth a look” level",
      );
      if (change === "stop_lost")
        return t(`终止密码子丢失，蛋白质会延长${cap}`, `The stop codon is lost, so the protein runs on${cap}`);
      if (change === "deletion")
        return t(`蛋白质少了 ${n} 个氨基酸，读码不变${cap}`, `The protein loses ${plural(k, "amino acid", "amino acids")}, the reading frame is kept${cap}`);
      if (change === "insertion")
        return t(`蛋白质多了 ${n} 个氨基酸，读码不变${cap}`, `The protein gains ${plural(k, "amino acid", "amino acids")}, the reading frame is kept${cap}`);
      return t(`蛋白质长度改变，读码不变${cap}`, `The protein's length changes, the reading frame is kept${cap}`);
    }
    case "uorf_effect":
      return t(
        `${UORF_EFFECT[arg] ?? arg}；这类变异单独最多到“值得留意的线索”一级`,
        `${UORF_EFFECT[arg] ?? arg}; a variant of this kind on its own goes no higher than the “A lead worth a look” level`,
      );
    case "uorf_kozak":
      return t(`起始信号周围的序列（Kozak）：${UORF_KOZAK[arg] ?? arg}`, `The sequence around the start signal (Kozak): ${UORF_KOZAK[arg] ?? arg}`);
    case "uorf_distance":
      return t(`起始信号离编码序列起点 ${arg} 个碱基`, `The start signal is ${plural(Number(arg), "base", "bases")} before the start of the coding sequence`);
    case "uorf_n_terminal_extension":
      return t(
        "与原读码一致：从这里开始会在蛋白质前端多加一段，而不是做不出正常蛋白质；在 ClinVar 中这一类偏向良性（差别没有统计学上的定论）；降一级",
        "In step with the original reading frame: starting there would add a stretch to the front of the protein rather than fail to make the normal protein; in ClinVar this kind leans benign (the difference is not statistically settled); one level lower",
      );
    case "uorf_existing_oorf":
      return t(
        "这个基因编码序列之前本来就有一个会读进编码序列的上游起始信号；Whiffin 等（2020）认为，在这样的基因里再多一个，影响通常较小；降一级",
        "Before this gene's coding sequence there is already an upstream start signal that reads into the coding sequence; Whiffin et al. (2020) argue that in such genes one more usually matters less; one level lower",
      );
    case "uorf_carrier_only":
      return t(
        "隐性基因中只有一份：在 ClinVar 中，这种情况的同类变异和罕见的良性变异看起来差不多；降为证据薄弱",
        "Only one copy in a recessive gene: in ClinVar, variants of this kind in that situation look much like rare benign variants; lowered to weak evidence",
      );
    case "inframe_repeat":
      return t(
        "位于重复序列里（GIAB 串联重复与单碱基重复）：在 ClinVar 有明确结论的罕见同类变异中，这样的十个里有九个是良性的，而且这里的插入缺失更容易测错；降一级",
        "In repeated sequence (GIAB tandem repeats and homopolymers): among the rare variants of this kind that ClinVar has a clear conclusion on, nine in ten such ones are benign, and insertions and deletions here are more often miscalled; one level lower",
      );
    case "inframe_repeat_unknown":
      return t(
        "没有重复序列表，无法排除它落在重复序列里；降一级",
        "There is no repeat table, so it cannot be ruled out that it lies in repeated sequence; one level lower",
      );
    case "inframe_terminal":
      return arg === "last_exon"
        ? t(
            "在最后一个外显子里：在 ClinVar 中，这里的同类变异被判为良性的比例明显更高；降一级",
            "In the last exon: in ClinVar, variants of this kind here are classified as benign clearly more often; one level lower",
          )
        : t(
            `在蛋白质最前端（第 ${arg.replace("start:", "")} 处，前 10% 以内）：在 ClinVar 中，这里的同类变异被判为良性的比例明显更高；降一级`,
            `At the very start of the protein (at ${arg.replace("start:", "")} of its length, within the first 10%): in ClinVar, variants of this kind here are classified as benign clearly more often; one level lower`,
          );
    case "inframe_insertion":
      return t(
        "插入（多出氨基酸）：在 ClinVar 中，插入被判为良性的比例比缺失高；降一级",
        "An insertion (amino acids added): in ClinVar, insertions are classified as benign more often than deletions; one level lower",
      );
    case "inframe_non_canonical_only": {
      const [k, n] = arg.split("/");
      return t(
        `只在次要转录本上改变长度（${k} 个；该处共有 ${n} 个编码转录本），主要转录本不受影响；降一级`,
        `Changes the length of minor transcripts only (${k} of the ${n} coding transcripts at this position); the main transcript is not affected; one level lower`,
      );
    }
    case "splice_region":
      return t(`变异${SPLICE_REGION[arg] ?? arg}`, `The variant is ${SPLICE_REGION[arg] ?? arg}`);
    case "lof_mechanism_some_evidence":
      return t(
        "ClinGen：少一份正常拷贝可能致病，有一些证据（评分 2）",
        "ClinGen: losing one working copy may cause disease, with some evidence (score 2)",
      );
    case "lof_mechanism_unlikely":
      return arg === "hi=30"
        ? t(
            "ClinGen：这个基因的疾病需要两份拷贝都受影响，一份不够（评分 30）",
            "ClinGen: the disease of this gene needs both copies to be affected; one is not enough (score 30)",
          )
        : t(`ClinGen：少一份拷贝不太可能致病（${arg.replace("hi=", "评分 ")}）`, `ClinGen: losing one copy is unlikely to cause disease (${arg.replace("hi=", "score ")})`);
    case "lof_mechanism_not_established":
      return t(
        "没有证据表明这个基因少一份会致病（ClinGen 未评估或证据不足，gnomAD 也不显示明显受限）",
        "No evidence that losing one copy of this gene causes disease (ClinGen has not assessed it or the evidence is insufficient, and gnomAD does not show clear constraint either)",
      );
    case "lof_constrained_gene":
      return t(
        `gnomAD：这个基因的失效变异在人群中明显偏少（LOEUF ${arg.replace("loeuf=", "")}，低于 0.45）；这是人群统计，不是病例证据`,
        `gnomAD: variants that disable this gene are clearly rarer in the population than expected (LOEUF ${arg.replace("loeuf=", "")}, below 0.45); this is a population statistic, not evidence from patients`,
      );
    case "clingen_hi_little_or_no_evidence":
      return t(
        `ClinGen 评估过：少一份拷贝就致病的证据很少或没有（${arg.replace("hi=", "评分 ")}）`,
        `ClinGen has assessed it: there is little or no evidence that losing one copy causes disease (${arg.replace("hi=", "score ")})`,
      );
    case "dominant_reading_not_supported":
      return t(
        "没有证据支持“一份就致病”的解读，只按携带者看待",
        "No evidence supports reading it as “one copy causes disease”; it is treated as carrier status only",
      );
    case "too_common_for_dominant_reading":
      return t(
        "对显性遗传病来说人群频率偏高，只按携带者看待",
        "The population frequency is high for a dominant condition; it is treated as carrier status only",
      );
    case "missense_constrained_gene":
      return t(
        `gnomAD：这个基因的错义变异在人群中偏少（missense Z = ${arg.replace("mis_z=", "")}），仅作背景参考`,
        `gnomAD: missense variants in this gene are rarer in the population than expected (missense Z = ${arg.replace("mis_z=", "")}); background information only`,
      );
    case "am_transcript_not_in_ensembl":
      return t(
        "AlphaMissense 打分用的转录本在 Ensembl 116 中已不存在，采用了这个变异的最高分",
        "The transcript AlphaMissense scored no longer exists in Ensembl 116; the highest score for this variant was used",
      );
    case "nmd_escape":
      return arg === "last_exon"
        ? t(
            "位于最后一个外显子：mRNA 可能不被降解，细胞仍能做出截短的蛋白，影响可能较小",
            "In the last exon: the mRNA may not be broken down, so the cell can still make a shortened protein; the effect may be smaller",
          )
        : t(
            "位于倒数第二个外显子末端 50 bp 内：mRNA 可能不被降解，影响可能较小",
            "Within 50 bp of the end of the second-to-last exon: the mRNA may not be broken down; the effect may be smaller",
          );
    case "late_truncation":
      return t(
        `截断发生在蛋白质的 ${arg} 处，靠近末端，影响可能较小`,
        `The protein is cut short at ${arg} of its length, near the end; the effect may be smaller`,
      );
    case "lof_non_canonical_only": {
      const [k, n] = arg.split("/");
      return t(
        `只在次要转录本上造成失效（${k} 个；该处共有 ${n} 个编码转录本），主要转录本不受影响`,
        `Disables only minor transcripts (${k} of the ${n} coding transcripts at this position); the main transcript is not affected`,
      );
    }
    case "start_lost":
      return t(
        "起始密码子丢失：细胞可能从下游另一个起始位点开始翻译",
        "Start codon lost: the cell may start translating from another start site further downstream",
      );
    case "gnomad_homozygotes":
      return t(
        `gnomAD 中有 ${arg} 人两份拷贝都带有它，说明它未必致病`,
        `${plural(Number(arg), "person", "people")} in gnomAD ${Number(arg) === 1 ? "carries" : "carry"} it on both copies, which suggests it does not necessarily cause disease`,
      );
    case "gnomad_site_filtered":
      return t(
        `gnomAD 对这个位点的质控未通过（${arg}），这里的检测可能容易出错`,
        `This site failed gnomAD's quality control (${arg}); calls here may be error-prone`,
      );
    case "pseudogene_or_cnv_gene":
      return t(
        "基因有高度相似的假基因或常见的拷贝数变化，短读长检测不可靠",
        "The gene has a highly similar pseudogene or common copy-number changes; short-read sequencing is not reliable here",
      );
    case "hard_to_map": {
      const kinds: Record<string, string> = {
        segdup: t("片段重复", "segmental duplication"),
        nonunique_100: t("100 碱基内在别处有近似相同的序列", "a 100-base stretch with a nearly identical sequence elsewhere"),
        nonunique_250: t("250 碱基内在别处有完全相同的序列", "a 250-base stretch with an identical sequence elsewhere"),
      };
      const what = arg.split("+").map((k) => kinds[k] ?? k).join(t("、", ", "));
      return t(
        `位于读段难以准确定位的区域（${what}）：读段可能来自基因组里另一处几乎相同的序列，这类位置的罕见变异多数是假象`,
        `In a region where reads are hard to place accurately (${what}): the reads may come from a nearly identical sequence elsewhere in the genome, and most rare variants at such positions are artefacts`,
      );
    }
    case "clinvar_benign_no_criteria":
      return t(
        "ClinVar 中有良性 / 可能良性的记录，但没有评估标准（0 星）",
        "ClinVar has a benign / likely benign record, but without assertion criteria (0 stars)",
      );
    case "clinvar_vus":
      return t("ClinVar：意义不明（VUS）", "ClinVar: uncertain significance (VUS)");
    case "clinvar_conflicting":
      return t("ClinVar：提交者之间意见不一", "ClinVar: submitters disagree");
    case "not_in_population_databases":
      return t(
        "人群数据库中没有记录：可能非常罕见，也可能那里没有覆盖到这个位置",
        "No record in the population databases: it may be very rare, or they may not cover this position",
      );
    case "in_trans":
      return t(`与 ${arg} 分处两份拷贝（由相位信息确定）`, `It and ${arg} are one on each copy (established from phase information)`);
    case "phase_from_reads":
      return t(
        "两个变异在不在同一份拷贝上，是从原始测序读段直接读出来的（WhatsHap）",
        "Whether the two variants are on the same copy was read directly from the raw sequencing reads (WhatsHap)",
      );
    case "reads_suggest_trans":
      return t(
        `原始测序读段提示它和 ${arg} 分处两份拷贝，但这一对变异里有插入或缺失，或者相距较远，读段定相出错的比例较高：仍按“相位未知”处理`,
        `The raw sequencing reads suggest it and ${arg} are one on each copy, but this pair includes an insertion or deletion, or the two are far apart, and phase read from the reads is wrong more often then: still treated as “phase unknown”`,
      );
    case "reads_suggest_cis":
      return t(
        "原始测序读段提示这些变异在同一份拷贝上，但其中有插入或缺失，或者相距较远，读段定相出错的比例较高：仍按“相位未知”处理",
        "The raw sequencing reads suggest these variants are on the same copy, but they include an insertion or deletion, or they are far apart, and phase read from the reads is wrong more often then: still treated as “phase unknown”",
      );
    case "second_hit":
      return t(`同一基因中的另一个变异：${arg}`, `Another variant in the same gene: ${arg}`);
    case "second_hit_same_copy":
      return t("两个变异在同一份拷贝上，所以只算携带者", "The two variants are on the same copy, so this counts as carrier status only");
    case "second_hit_is_clinvar_plp":
      return t(
        "另一个变异是 ClinVar 中的致病 / 可能致病变异，见临床发现页",
        "The other variant is pathogenic / likely pathogenic in ClinVar; see the Clinical findings page",
      );
    case "second_hit_is_mild_allele":
      return t(
        "另一个变异在已知的轻型致病变异清单上：即使分处两份拷贝，通常也不是典型的发病基因型",
        "The other variant is on the list of known mild pathogenic variants: even on different copies this is usually not the typical disease genotype",
      );
    case "filter":
      return t(`未通过变异检测的过滤（FILTER=${arg}）`, `Failed the variant caller's filters (FILTER=${arg})`);
    case "low_gq":
      return t(`基因型质量偏低（GQ=${arg}，低于 20）`, `Low genotype quality (GQ=${arg}, below 20)`);
    case "low_dp":
      return t(`测序深度偏低（DP=${arg}）`, `Low sequencing depth (DP=${arg})`);
    case "outside_callable":
      return t("位于可评估区域之外", "Outside the callable regions");
    case "one_copy_het":
      return t(
        "这个位置只有一份拷贝（男性的 X、Y 染色体），却检出了两种碱基：多半是检测假象",
        "There is only one copy at this position (a man's X or Y chromosome), yet two different bases were called: most likely an artefact",
      );
    case "no_copy":
      return t("女性样本在 Y 染色体上出现了检出：多半是检测假象", "A call on the Y chromosome in a female sample: most likely an artefact");
    case "allele_balance":
      return t(`支持变异的读数比例异常（${arg}），可能是检测假象`, `Unusual share of reads supporting the variant (${arg}); may be an artefact`);
    default:
      return r;
  }
}

// ------------------------------------------------------------------ structural-variant leads (大片段变化线索)
// Tiers, patterns and reason codes of `sv_leads` (src/genomemo/sv_leads.py, docstring rules).

export interface SvTierInfo {
  id: "lead" | "look" | "carrier" | "weak";
  label: string;
  short: string;
  intro: string;
  collapsed: boolean;
}

export const SV_TIERS: SvTierInfo[] = [
  {
    id: "lead",
    label: t("值得给临床遗传科医生看的线索", "A lead worth showing a clinical geneticist"),
    short: t("较强的线索", "Stronger lead"),
    intro: t(
      "隐性基因的两份拷贝都缺失、“少一份就会致病”已有定论的基因缺了一份、“多一份就会致病”的基因整个多了一份，或者 ClinGen 列出的反复出现的缺失 / 重复区域被大部分覆盖。即便如此，它也只是线索，不是诊断。",
      "Both copies of a recessive gene deleted; one copy missing from a gene where it is established that “one missing copy causes disease”; a whole extra copy of a gene where “one extra copy causes disease”; or most of a recurrent deletion / duplication region listed by ClinGen covered. Even so, it is only a lead, not a diagnosis.",
    ),
    collapsed: false,
  },
  {
    id: "look",
    label: t("值得留意的线索", "A lead worth a look"),
    short: t("一般线索", "Ordinary lead"),
    intro: t(
      "证据更弱的一类：致病机制只有部分证据、同一隐性基因里另有一个小变异但不知道是否分处两份拷贝、女性 X 连锁基因中的一份，或者有一项减弱可信度的因素。",
      "The kind with weaker evidence: only partial evidence for the disease mechanism; another small variant in the same recessive gene, where it is not known whether the two are one on each copy; one copy of an X-linked gene in a woman; or one factor that lowers confidence.",
    ),
    collapsed: false,
  },
  {
    id: "carrier",
    label: t("隐性基因中的一份（携带者）", "One copy in a recessive gene (carrier)"),
    short: t("携带者", "Carrier"),
    intro: t(
      "隐性遗传病的基因中一份拷贝缺了一段：通常不影响本人健康，只在伴侣也携带同一基因的有害变异时与生育有关。",
      "One copy of a gene for a recessive condition is missing a stretch: usually this does not affect your own health, and it matters for having children only if your partner also carries a harmful variant in the same gene.",
    ),
    collapsed: true,
  },
  {
    id: "weak",
    label: t("证据薄弱", "Weak evidence"),
    short: t("证据薄弱", "Weak evidence"),
    intro: t(
      "证据反对或很薄弱（例如没有证据表明这个基因少一份会致病、检测可能是假象，或有多个减弱可信度的因素），仅为完整而保留。",
      "The evidence is against it or very weak (for example, there is no evidence that losing one copy of this gene causes disease, the call may be an artefact, or there are several factors that lower confidence); kept only for completeness.",
    ),
    collapsed: true,
  },
];

export const SV_TYPE: Record<string, string> = { DEL: t("缺失", "Deletion"), DUP: t("重复", "Duplication"), INS: t("插入", "Insertion") };

export const SV_PATTERN: Record<string, string> = {
  biallelic: t(
    "两份拷贝都受影响，符合隐性遗传病的发病条件——前提是这个调用正确。",
    "Both copies are affected, which fits the conditions for a recessive disease, provided this call is right.",
  ),
  hemizygous: t(
    "这个基因在男性的 X 或 Y 染色体上，只有一份拷贝，而它受影响。",
    "This gene is on a man's X or Y chromosome, where there is only one copy, and that copy is affected.",
  ),
  two_hits_phase_unknown: t(
    "隐性基因中一份拷贝缺了一段，同一基因里另有一个罕见小变异，但不知道两者是否分处两份拷贝（相位未知）：分处两份则符合发病条件，在同一份上则只是携带者。",
    "One copy of a recessive gene is missing a stretch, and the same gene also has a rare small variant, but it is not known whether the two are one on each copy (phase unknown): if they are one on each copy, this fits the conditions for disease; if they are on the same copy, carrier only.",
  ),
  // the second hit lies in the deleted stretch (reason second_hit_inside_deletion): no phase question
  two_hits_inside_deletion: t(
    "隐性基因中一份拷贝缺了一段，剩下的那一份上另有一个罕见小变异（它位于缺失的范围内）：如果两个调用都正确，而且那个小变异确实致病，两份拷贝就都受影响。",
    "One copy of a recessive gene is missing a stretch, and the remaining copy carries a rare small variant (it lies inside the deleted stretch): if both calls are right and that small variant really causes disease, both copies are affected.",
  ),
  carrier: t("隐性基因中只有一份受影响：通常只是携带者。", "Only one copy of a recessive gene is affected: usually carrier only."),
  dominant: t(
    "该基因的相关疾病为显性遗传，少一份拷贝是否致病要看致病机制。",
    "The conditions linked to this gene are dominant; whether losing one copy causes disease depends on the disease mechanism.",
  ),
  dominant_or_carrier: t(
    "该基因既有显性也有隐性遗传的疾病：如果对应的是隐性的那种，一份拷贝只是携带者。",
    "This gene has both dominant and recessive conditions: if the one concerned is recessive, one copy means carrier only.",
  ),
  semidominant: t("半显性：一份拷贝可能表现为较轻的形式。", "Semidominant: one copy may show as a milder form."),
  x_linked_het: t(
    "X 连锁基因中的一份（女性的两份 X 中的一份）：影响因病而异。",
    "One copy in an X-linked gene (one of a woman's two X chromosomes): the effect varies by condition.",
  ),
  triplosensitive: t(
    "整个基因多了一份，而 ClinGen 认为这个基因多一份就可能致病。",
    "There is a whole extra copy of the gene, and ClinGen considers that one extra copy of this gene can cause disease.",
  ),
  region_deletion: t(
    "覆盖了 ClinGen 列出的“少一份就可能致病”的反复出现的缺失区域的大部分。",
    "Covers most of a recurrent deletion region that ClinGen lists as “one missing copy can cause disease”.",
  ),
  region_duplication: t(
    "覆盖了 ClinGen 列出的“多一份就可能致病”的反复出现的重复区域的大部分。",
    "Covers most of a recurrent duplication region that ClinGen lists as “one extra copy can cause disease”.",
  ),
};

export const SV_MECHANISM: Record<string, string> = {
  recessive: t("隐性遗传：两份拷贝都受影响才会发病", "Recessive: the disease appears only when both copies are affected"),
  x_linked: t("X 连锁遗传", "X-linked inheritance"),
  semidominant: t("半显性遗传", "Semidominant inheritance"),
  lof_mechanism_established: t("ClinGen：少一份正常拷贝就会致病，证据充分", "ClinGen: losing one working copy causes disease, with sufficient evidence"),
  lof_mechanism_some_evidence: t("ClinGen：少一份正常拷贝可能致病，有一些证据", "ClinGen: losing one working copy may cause disease, with some evidence"),
  lof_mechanism_unlikely: t("ClinGen：少一份拷贝不太可能致病", "ClinGen: losing one copy is unlikely to cause disease"),
  lof_constrained_gene: t(
    "gnomAD 人群统计提示这个基因不耐受失效（不是病例证据）",
    "gnomAD population statistics suggest this gene does not tolerate being disabled (not evidence from patients)",
  ),
  lof_mechanism_not_established: t("没有证据表明这个基因少一份会致病", "No evidence that losing one copy of this gene causes disease"),
  triplosensitivity_established: t("ClinGen：多一份就会致病，证据充分", "ClinGen: one extra copy causes disease, with sufficient evidence"),
  triplosensitivity_some_evidence: t("ClinGen：多一份可能致病，有一些证据", "ClinGen: one extra copy may cause disease, with some evidence"),
  haploinsufficient_region: t("ClinGen：这个区域少一份就可能致病", "ClinGen: losing one copy of this region can cause disease"),
  triplosensitive_region: t("ClinGen：这个区域多一份就可能致病", "ClinGen: one extra copy of this region can cause disease"),
};

/** What the event does to the gene. English: lower case, it follows "One copy: ..." or "GENE: ...". */
export const SV_EFFECT: Record<string, string> = {
  whole_gene: t("整个基因都在缺失范围内", "the whole gene lies inside the deletion"),
  frameshift: t("缺掉的外显子打乱其后的读码（移码）", "the missing exons shift the reading frame after them (frameshift)"),
  most_of_coding: t("缺掉了编码序列的一半以上", "more than half of the coding sequence is missing"),
  cds_start_removed: t("缺掉了蛋白质的起始部分", "the start of the protein is missing"),
  in_frame: t("只缺了外显子，读码不变", "only exons are missing; the reading frame is unchanged"),
  cds_end_removed: t("缺掉的是基因末端", "the end of the gene is missing"),
  frame_unknown: t("缺失的一端在外显子里，读码是否被打乱无法判断", "one end of the deletion is inside an exon; whether the reading frame is disrupted cannot be told"),
  insertion: t("插入落在编码序列里", "the insertion lies in the coding sequence"),
  whole_gene_duplicated: t("整个基因多了一份", "a whole extra copy of the gene"),
  region: t("覆盖了一个 ClinGen 区域", "covers a ClinGen region"),
};

export const SV_SUPPORT: Record<string, string> = {
  both_callers: t("两种方法都看到（读段断点和测序深度）", "Seen by both methods (breakpoints in the reads and sequencing depth)"),
  breakpoints_only: t("只有读段断点一种方法看到", "Seen by one method only: breakpoints in the reads"),
  depth_only: t("只有测序深度一种方法看到", "Seen by one method only: sequencing depth"),
};

export const SV_COPIES_LOST: Record<string, string> = {
  one: t("一份拷贝", "One copy"),
  both: t("两份拷贝", "Both copies"),
  only: t("唯一的一份拷贝（男性的 X 或 Y 染色体）", "The only copy (a man's X or Y chromosome)"),
};

export const SV_FREQ_BASIS: Record<string, string> = {
  matched: t("在人群数据库中找到了同样的变化", "The same change was found in the population databases"),
  matched_without_frequency: t("人群数据库中有同样的变化，但没有频率", "The population databases have the same change, but no frequency"),
  unmatched: t(
    "两个人群数据库里都没有找到同样的变化（这不说明它罕见）",
    "The same change was found in neither population database (this does not mean it is rare)",
  ),
};

/** Why an event of the provider's files is not a row (`run.excluded`, in the order the rules are applied). */
export const SV_EXCLUDED: Record<string, string> = {
  breakend_or_inversion: t("断点、倒位和易位（不解读）", "Breakends, inversions and translocations (not read)"),
  not_confident: t(
    "检测不够可靠（未通过过滤，或 1 万个碱基以上只有一种方法看到）",
    "Call not reliable enough (failed the filters, or 10,000 bases or more and seen by only one method)",
  ),
  ig_tr_locus: t(
    "位于免疫球蛋白或 T 细胞受体区域（血细胞里本来就会重排）",
    "In an immunoglobulin or T-cell receptor region (these rearrange in blood cells anyway)",
  ),
  under_300: t("短于 300 个碱基（这类调用最容易出错）", "Shorter than 300 bases (these calls are the most error-prone)"),
  unknown_length: t("长度不明的插入", "Insertions of unknown length"),
  no_coding_hit: t("没有碰到任何基因的编码序列", "Does not touch the coding sequence of any gene"),
  common: t("在人群中常见（任一数据库中频率高于 5%）", "Common in the population (frequency above 5% in either database)"),
  read_module_gene: t(
    "落在由专门读段分析回答的基因上（CYP2D6、SMN1、GBA1、α-珠蛋白、CYP2A6 等）",
    "On a gene that a dedicated read analysis answers (CYP2D6, SMN1, GBA1, α-globin, CYP2A6 and others)",
  ),
  no_disease_gene: t("碰到的基因没有确定的疾病关联", "The genes it touches have no established link to a disease"),
  partial_duplication: t(
    "只重复了基因的一部分（短读长看不出多出的一段插在哪里）",
    "Only part of a gene duplicated (short reads cannot show where the extra piece is inserted)",
  ),
  duplication_not_triplosensitive: t(
    "整基因重复，但没有证据表明这个基因多一份会致病",
    "Whole-gene duplication, but no evidence that one extra copy of this gene causes disease",
  ),
  too_common_for_reading: t("对相应的遗传方式来说人群频率太高", "Population frequency too high for the inheritance pattern concerned"),
};

/** English: lower case, the items are joined into one line. */
export const SV_NOT_ASSESSED: Record<string, string> = {
  position_of_extra_copy: t("多出的一份插在哪里（是否紧挨着原来的位置）", "where the extra copy is inserted (whether it sits right next to the original)"),
  reading_frame: t("缺失是否打乱读码（断点落在外显子里）", "whether the deletion disrupts the reading frame (a breakpoint falls inside an exon)"),
  splicing: t("剪接、调控序列和次要转录本", "splicing, regulatory sequences and minor transcripts"),
  small_variants_on_other_copy: t(
    "另一份拷贝上的小变异（临床筛查和罕见变异线索之外的）",
    "small variants on the other copy (other than those in the clinical screen and the rare-variant leads)",
  ),
  mosaicism: t("只存在于部分细胞的变化（嵌合）", "changes present in only some cells (mosaicism)"),
};

/** Translate a `reasons` code of the sv_leads table; codes shared with `candidates` fall back to leadReasonText. */
export function svLeadReasonText(r: string): string {
  const [code, arg = ""] = r.split(/:(.*)/s);
  switch (code) {
    case "insertion_effect_uncertain":
      return t(
        "插入是否真的破坏基因比缺失更难判断，插入的长度和内容也只能部分读出",
        "Whether an insertion really disrupts the gene is harder to judge than for a deletion, and the insertion's length and content can be read only in part",
      );
    case "in_frame":
      return arg === "one_exon"
        ? t(
            "只缺了一个外显子，而且不打乱读码：蛋白质可能仍有部分功能",
            "Only one exon is missing, and the reading frame is not disrupted: the protein may still partly work",
          )
        : t("这个变化不打乱读码：蛋白质可能仍有部分功能", "The change does not disrupt the reading frame: the protein may still partly work");
    case "last_exon_only":
      return t("只缺了最后一个外显子：细胞可能仍能做出大部分蛋白质", "Only the last exon is missing: the cell may still make most of the protein");
    case "cds_end_removed":
      return t("缺的是基因末端：蛋白质可能只是短了一截", "The end of the gene is missing: the protein may just be a little shorter");
    case "frame_unknown":
      return t(
        "缺失的一端落在外显子里，读码是否被打乱无法判断",
        "One end of the deletion falls inside an exon; whether the reading frame is disrupted cannot be told",
      );
    case "zygosity_unknown":
      return t("文件没有说明是一份还是两份拷贝，这里按一份处理", "The file does not say whether it is one copy or two; it is treated here as one");
    case "second_hit_inside_deletion":
      return t(
        `那个小变异（${arg}）位于缺失范围内：变异列表把它写成两份，但缺失的那一份上没有这段 DNA，它只可能在剩下的一份上（前提是两个调用都正确）`,
        `That small variant (${arg}) lies inside the deleted stretch: the variant list writes it as two copies, but the deleted copy lacks this piece of DNA, so it can only be on the remaining copy (provided both calls are right)`,
      );
    case "small_variant_inside_deletion":
      return t(
        `缺失范围内的小变异 ${arg} 被写成两份拷贝，实际上只有一份`,
        `The small variant ${arg} inside the deleted stretch is written as two copies, but there is really only one`,
      );
    case "population_homozygotes":
      return t(
        `人群数据库中有 ${arg} 人两份拷贝都带有这个变化，说明它未必致病`,
        `${plural(Number(arg), "person", "people")} in the population databases ${Number(arg) === 1 ? "carries" : "carry"} this change on both copies, which suggests it does not necessarily cause disease`,
      );
    case "insertion_zygosity_uncertain":
      return t(
        "插入写成“两份拷贝都有”时常常不准：验证中约十分之一到四分之一其实只在一份拷贝上",
        "When an insertion is written as “on both copies”, this is often wrong: in the validation, about one in ten to one in four were really on only one copy",
      );
    case "both_copies":
      return t("两份拷贝都缺失", "Both copies are deleted");
    case "triplosensitivity_established":
      return t(
        "ClinGen：多一份就会致病，证据充分（三倍剂量敏感评分 3）",
        "ClinGen: one extra copy causes disease, with sufficient evidence (triplosensitivity score 3)",
      );
    case "triplosensitivity_some_evidence":
      return t("ClinGen：多一份可能致病，有一些证据（评分 2）", "ClinGen: one extra copy may cause disease, with some evidence (score 2)");
    case "clingen_region": {
      const [id, score = ""] = arg.split(":");
      const [kind, n] = score.split("=");
      return t(
        `ClinGen 区域 ${id}：${kind === "ts" ? "多一份" : "少一份"}就可能致病（评分 ${n ?? "—"}）`,
        `ClinGen region ${id}: ${kind === "ts" ? "one extra copy" : "one missing copy"} can cause disease (score ${n ?? "—"})`,
      );
    }
    case "region_cover":
      return t(`覆盖了这个区域的 ${arg}`, `Covers ${arg} of this region`);
    case "region_seen_in_population":
      return t(
        `同样的变化在健康人群中约占 ${arg}：这类区域外显率较低，多数携带者没有症状`,
        `The same change is found in about ${arg} of the healthy population: such regions have low penetrance, and most carriers have no symptoms`,
      );
    case "not_in_population_sets":
      return t(
        "gnomAD-SV 和 1000 Genomes 都没有同样的变化：这不说明它罕见（每人约有 3,200 个可信的结构变异在两个数据库里都找不到）",
        "Neither gnomAD-SV nor 1000 Genomes has the same change: this does not mean it is rare (each person has about 3,200 confident structural variants that neither database has)",
      );
    case "population_site_without_frequency":
      return t("人群数据库里有同样的变化，但没有给出频率", "The population databases have the same change, but give no frequency");
    case "common_site_nearby":
      return t(
        `紧挨着它有一个大小相近的常见同类变化（频率 ${arg}）：它很可能就是那个常见变化，只是边界写得不同`,
        `Right next to it is a common change of the same kind and similar size (frequency ${arg}): it is probably that common change, with its boundaries written differently`,
      );
    case "low_gq":
      return t(
        `只有一种方法看到，且检测软件的把握不高（GQ=${arg}，低于 50）：这类调用在验证中约八个里有一个不是真的`,
        `Seen by only one method, and the calling software is not very confident (GQ=${arg}, below 50): in the validation, about one in eight such calls was not real`,
      );
    case "ends_in_segdup":
      return t(
        "只有一种方法看到，且两端都落在基因组的重复片段里：这类调用在验证中约七个里有一个不是真的",
        "Seen by only one method, and both ends fall in duplicated stretches of the genome: in the validation, about one in seven such calls was not real",
      );
    case "read_module_gene": {
      const [g] = arg.split("->");
      return t(`${g} 由专门的读段分析回答，这里不解读`, `${g} is answered by a dedicated read analysis and is not read here`);
    }
    default:
      return leadReasonText(r);
  }
}

// ------------------------------------------------------------------ ancestry (祖源)
// Who the reference groups are. Population descriptions follow the 1000 Genomes Project's own
// wording (IGSR); the four Han regions and their provinces follow Cong et al. 2022 (WBBC).

export const ANCESTRY_GROUPS: Record<string, string> = {
  EAS: t("东亚", "East Asian"),
  SAS: t("南亚", "South Asian"),
  EUR: t("欧洲", "European"),
  AMR: t("美洲（混合血统）", "American (admixed)"),
  AFR: t("非洲", "African"),
};

export interface AncestryPopInfo {
  /** short name used on charts */
  name: string;
  full: string;
  note: string;
  /** colour slot and mark shape: neighbours on the charts never share a colour */
  slot: 1 | 2 | 3;
  shape: "circle" | "triangle";
  han: boolean;
}

export const ANCESTRY_POPS: Record<string, AncestryPopInfo> = {
  CHB: {
    name: t("北京汉族", "Han Chinese in Beijing"),
    full: t("北京汉族", "Han Chinese in Beijing"),
    note: t("在北京采样的汉族", "Han Chinese sampled in Beijing"),
    slot: 1,
    shape: "circle",
    han: true,
  },
  CHS: {
    name: t("南方汉族", "Southern Han Chinese"),
    full: t("南方汉族", "Southern Han Chinese"),
    note: t("南方汉族样本", "Samples of Southern Han Chinese"),
    slot: 2,
    shape: "circle",
    han: true,
  },
  JPT: {
    name: t("日本人", "Japanese"),
    full: t("东京日本人", "Japanese in Tokyo"),
    note: t("在东京采样的日本人", "Japanese sampled in Tokyo"),
    slot: 3,
    shape: "circle",
    han: false,
  },
  KHV: {
    name: t("越南京族", "Kinh Vietnamese"),
    full: t("越南胡志明市京族", "Kinh in Ho Chi Minh City, Vietnam"),
    note: t("在越南胡志明市采样的京族", "Kinh sampled in Ho Chi Minh City, Vietnam"),
    slot: 3,
    shape: "triangle",
    han: false,
  },
  CDX: {
    name: t("傣族", "Dai"),
    full: t("云南西双版纳傣族", "Dai in Xishuangbanna, Yunnan"),
    note: t("在云南西双版纳采样的傣族", "Dai sampled in Xishuangbanna, Yunnan"),
    slot: 1,
    shape: "triangle",
    han: false,
  },
};
/** Fixed order everywhere a list of the five groups is shown: the two Han groups first. */
export const ANCESTRY_POP_ORDER = ["CHB", "CHS", "JPT", "KHV", "CDX"];

/** WBBC's four Han regions; `provinces` describes where that reference data was sampled, never the reader's origin. */
export const ANCESTRY_REGIONS: Record<string, { name: string; provinces: string }> = {
  north: {
    name: t("北方", "North"),
    provinces: t(
      "甘肃、河北、黑龙江、河南、内蒙古、吉林、辽宁、宁夏、青海、陕西、山东、山西、天津",
      "Gansu, Hebei, Heilongjiang, Henan, Inner Mongolia, Jilin, Liaoning, Ningxia, Qinghai, Shaanxi, Shandong, Shanxi, Tianjin",
    ),
  },
  central: { name: t("中部", "Central"), provinces: t("安徽、江苏", "Anhui, Jiangsu") },
  south: {
    name: t("南方", "South"),
    provinces: t(
      "重庆、福建、贵州、湖北、湖南、江西、四川、云南、浙江（测序的人大多来自湖南和江西）",
      "Chongqing, Fujian, Guizhou, Hubei, Hunan, Jiangxi, Sichuan, Yunnan, Zhejiang (most of the people sequenced came from Hunan and Jiangxi)",
    ),
  },
  lingnan: { name: t("岭南", "Lingnan"), provinces: t("广东、广西、海南", "Guangdong, Guangxi, Hainan") },
};
export const ANCESTRY_REGION_ORDER = ["north", "central", "south", "lingnan"];

export const ANCESTRY_LIMITS: string[] = [
  t(
    "说不出具体的省份或城市。汉族内部的差别主要是一条从北到南的渐变，相邻省份的人群在遗传上大量重叠。",
    "It cannot name a specific province or city. The differences within Han Chinese are mainly a gradual change from north to south, and the populations of neighbouring provinces overlap a great deal genetically.",
  ),
  t(
    "父母或祖辈来自不同地区的人，会落在这些地区之间。",
    "People whose parents or grandparents come from different regions fall between those regions.",
  ),
  t(
    "大洲占比里零点几到几个百分点的小数，在方法自身的误差之内，不代表有那一部分血统。",
    "Small continental shares, from a fraction of a percentage point to a few percentage points, are within the method's own error and do not mean you have ancestry from there.",
  ),
  t(
    "南北方向是用汉族数据定义的。日本人的参考个体也落在偏北一端，越南京族和傣族落在比岭南更南的一端，所以单看这个位置并不能说明属于哪个人群。",
    "The north-south direction is defined with Han Chinese data. The Japanese reference people also fall towards the northern end, and the Kinh Vietnamese and Dai fall at the southern end, beyond Lingnan, so this position on its own does not tell which population someone belongs to.",
  ),
  t(
    "以上三层结果的参考人群只有千人基因组计划的 26 个群体，其中东亚只有 5 组。本页下面“更广的参考人群”换了一套参考数据，人群多得多；即便如此，没有收进参考人群的族群仍然认不出来。",
    "The reference populations of the three levels above are only the 26 groups of the 1000 Genomes Project, five of them in East Asia. The block “A wider set of reference groups” below this uses another reference dataset with many more groups; even so, a population that is not among the reference people still cannot be recognised.",
    /* i18n: numbers differ (千人基因组计划 is the 1000 Genomes Project) */
  ),
  t(
    "父系（Y 染色体）和母系（线粒体）这两条祖先线是另一项分析，方法和把握程度都不同，见本页的“母系和父系”一节。",
    "The paternal (Y chromosome) and maternal (mitochondrial) lines of ancestors are a separate analysis, with a different method and a different degree of certainty; see the “Maternal and paternal lines” section on this page.",
  ),
];

// Maternal and paternal lines (lake table `haplogroups`): the chip shown when a line has no confidence level.
export const LINEAGE_STATE: Record<string, string> = {
  not_applicable: t("不适用", "Not applicable"),
  not_run: t("未运行", "Not run"),
};

// ------------------------------------------------------------------ polygenic scores (多基因评分)
// Statuses and matching categories of `prs` (src/genomemo/prs/run.py and build.py docstrings).

export const PRS_STATUS: Record<string, { label: string; text: string }> = {
  ok: { label: t("已比较", "Compared"), text: t("已放进参考人群里比较", "Compared within the reference population") },
  too_few_sites: { label: t("无法判断", "Cannot tell"), text: t("能确定基因型的位点太少", "Too few sites with a known genotype") },
  reference_mismatch: {
    label: t("无法判断", "Cannot tell"),
    text: t(
      "祖源与参考人群不匹配，或祖源分析还没有结果",
      "The ancestry does not match the reference population, or the ancestry analysis has no result yet",
    ),
  },
  not_applicable: { label: t("不适用", "Not applicable"), text: t("这个评分只适用于另一性别", "This score applies only to the other sex") },
  sex_unknown: { label: t("无法判断", "Cannot tell"), text: t("样本没有登记性别", "No sex is registered for the sample") },
  no_callable: { label: t("无法判断", "Cannot tell"), text: t("样本没有可评估区域的信息", "The sample has no callable-region information") },
};

export const PRS_EVIDENCE: Record<string, { label: string; text: string }> = {
  strong: {
    label: t("较强", "Fairly strong"),
    text: t(
      "在东亚人群中独立验证，病例 1,000 例以上，给出了置信区间",
      "Independently validated in East Asians, with more than 1,000 cases and a confidence interval given",
    ),
  },
  moderate: {
    label: t("中等", "Moderate"),
    text: t(
      "有东亚人群的验证，但病例较少、人群混合、缺置信区间或独立性未确认之一",
      "Validated in East Asians, but with one of these: few cases, a mixed population, no confidence interval, or independence not confirmed",
    ),
  },
  limited: {
    label: t("有限", "Limited"),
    text: t("东亚病例少于 200 例，或没有东亚人群的验证", "Fewer than 200 East Asian cases, or no validation in East Asians"),
  },
};

/** The panel's groups (prs/panel.py GROUPS): headings of the score page and the report, in this order. */
export const PRS_GROUP: Record<string, string> = {
  cardiometabolic: t("心血管和代谢", "Heart, blood vessels and metabolism"),
  cancer: t("癌症", "Cancer"),
  other: t("其他", "Other conditions"),
  check: t("流程检验", "Pipeline check"),
};
export const PRS_GROUP_ORDER = ["cardiometabolic", "cancer", "other", "check"] as const;

export const PRS_METRIC: Record<string, string> = {
  HR: t("风险比 HR", "Hazard ratio HR"),
  OR: t("比值比 OR", "Odds ratio OR"),
  R2: t("解释的差异 R²", "Variance explained R²"),
};

export const PRS_MATCH: Record<string, string> = {
  matched_same: t("直接对上", "Matched directly"),
  matched_flip: t("换到正链后对上", "Matched after switching to the plus strand"),
  matched_palindromic: t("回文位点，频率确认后保留", "Palindromic site, kept after a frequency check"),
  unmapped: t("没有 GRCh38 位置", "No GRCh38 position"),
  not_autosomal: t("不在常染色体上", "Not on an autosome"),
  not_snv: t("不是单碱基变异", "Not a single-base variant"),
  not_in_reference: t("参考人群里没有这个位点", "Site not in the reference population"),
  multi_record: t("参考人群在这个位置有多种变异", "Several variants at this position in the reference population"),
  other_allele_unresolved: t("评分文件没有给出另一个碱基，也无法从参考人群确定", "The scoring file gives no other allele and the reference population cannot settle it"),
  mismatch: t("碱基对不上", "Bases do not match"),
  palindromic_no_frequency: t("回文位点，无频率可确认链方向，舍弃", "Palindromic site with no frequency to confirm the strand, dropped"),
  palindromic_disagree: t("回文位点，频率与参考人群矛盾，舍弃", "Palindromic site whose frequency contradicts the reference population, dropped"),
};

/** What a score result cannot say; `n` is the number of reference people the stored reference has. */
export const prsLimits = (n?: number | null): string[] => [
  t(
    "多基因评分描述的是人群里的统计倾向，不是诊断，也不是对一个人会不会得病的预测。",
    "A polygenic score describes a statistical tendency in a population. It is not a diagnosis, and not a prediction of whether one person will get the disease.",
  ),
  n
    ? t(
        `百分位只来自 ${n} 位参考者，本身有几个百分点的误差，越靠两端越不稳（最高的 1% 只有 ${Math.round(n / 100)} 个人）。`,
        `The percentile comes from only ${n} reference people, so it has an error of a few percentage points of its own, and it is less stable towards the two ends (the top 1% is only ${plural(Math.round(n / 100), "person", "people")}).`,
      )
    : t(
        "百分位只来自约 500 位参考者，本身有几个百分点的误差，越靠两端越不稳（最高的 1% 只有约 5 个人）。",
        "The percentile comes from only about 500 reference people, so it has an error of a few percentage points of its own, and it is less stable towards the two ends (the top 1% is only about 5 people).",
      ),
  t(
    "参考人群是东亚人。祖源不以东亚为主的基因组不做比较；东亚内部的南北差异已按祖源分析的两个主成分校正。校正后各参考人群之间剩下的差别，多数和每组只有约 100 人时单靠偶然就会出现的差别一样大；多用几个主成分也没有让校正更准（见“方法、验证和数据来源”）。",
    "The reference population is East Asian. Genomes whose ancestry is not mainly East Asian are not compared; the north-south differences within East Asia are adjusted for with two principal components of the ancestry analysis. The differences left between the reference groups after adjustment are mostly as large as chance alone would produce with only about 100 people per group; using more principal components did not make the adjustment more accurate (see “Method, validation and data sources”).",
  ),
  t(
    "效应大小来自每个评分旁边写明的研究人群（中国人、韩国人、日本人、台湾地区汉族、混合的亚洲人群或英国的东亚人），换到别的人群不一定完全一样。",
    "The effect sizes come from the study population named next to each score (Chinese, Korean, Japanese, Han Chinese in Taiwan, mixed Asian samples, or East Asians in the UK), and may not be exactly the same in other populations.",
  ),
  t(
    "评分只包括常见变异。BRCA1/2、LDLR、MLH1 等基因里罕见的高影响变异由临床筛查部分评估，不在这里；评分低不能排除它们。",
    "The scores include only common variants. Rare high-impact variants in genes such as BRCA1/2, LDLR and MLH1 are assessed by the clinical screen, not here; a low score cannot rule them out.",
  ),
  t(
    "生活方式、年龄、家族史和体检指标通常比这些评分更重要，医生评估风险时先看它们。",
    "Lifestyle, age, family history and check-up measurements usually matter more than these scores, and doctors look at them first when assessing risk.",
  ),
  t("这不是临床检测。", "This is not a clinical test."),
];

// ---------------------------------------------------------------- carrier screening (genomemo carrier run)

/** `carrier_screen.status`: one per gene. Unknown values fall back to the raw value. */
export const CARRIER_STATUS: Record<string, { label: string; short: string; tone: "carrier" | "look" | "check" | "neutral" | "unknown" }> = {
  carrier: { label: t("携带者", "Carrier"), short: t("携带者", "Carrier"), tone: "carrier" },
  see_findings: {
    label: t("不是携带者结果，见临床发现", "Not a carrier result: see the clinical findings"),
    short: t("见临床发现", "See clinical findings"),
    tone: "look",
  },
  unclear: { label: t("看到了，但说不清", "Seen, but unclear"), short: t("说不清", "Unclear"), tone: "check" },
  none_found: {
    label: t("在能评估的范围内没有发现", "Nothing found in what could be assessed"),
    short: t("没有发现", "Nothing found"),
    tone: "neutral",
  },
  not_assessable: { label: t("无法评估", "Could not be assessed"), short: t("无法评估", "Could not be assessed"), tone: "unknown" },
};
export const CARRIER_STATUS_ORDER = ["carrier", "see_findings", "unclear", "none_found", "not_assessable"] as const;

/** `carrier_screen.coverage_level`: how much of the gene the data reads. */
export const CARRIER_COVERAGE: Record<string, string> = {
  good: t("覆盖好", "Good coverage"),
  partial: t("部分覆盖", "Partial coverage"),
  poor: t("覆盖不足", "Insufficient coverage"),
  none: t("没有数据", "No data"),
};

/** `carrier_screen.inheritance` as the list gives it. */
export const CARRIER_INHERITANCE: Record<string, string> = { AR: t("隐性", "Recessive"), XL: t("X 连锁", "X-linked") };

/** `carrier_screen.pattern`: what the status rests on (the table's note says it in a sentence). */
export const CARRIER_PATTERN: Record<string, string> = {
  carrier: t("一份致病变异", "One disease-causing variant"),
  x_linked_carrier: t("一条 X 染色体上带致病变异", "A disease-causing variant on one X chromosome"),
  two_variants_in_cis: t("两个致病变异在同一份拷贝上", "Two disease-causing variants on the same copy"),
  over_alpha_plus_deletion: t("点突变在缺一个 α 基因的染色体对面", "A point mutation opposite a chromosome missing one α gene"),
  biallelic: t("两份拷贝都受影响", "Both copies affected"),
  two_variants_phase_unknown: t("两个致病变异，相位未知", "Two disease-causing variants, phase unknown"),
  two_variants_in_trans: t("两个致病变异分在两份拷贝上", "Two disease-causing variants, one on each copy"),
  over_alpha0_deletion: t("点突变在缺两个 α 基因的染色体对面", "A point mutation opposite a chromosome missing two α genes"),
  dominant: t("按显性遗传记录", "Recorded as dominant"),
  dominant_or_recessive: t("遗传方式不止一种", "More than one inheritance pattern"),
  semidominant: t("半显性", "Semidominant"),
  hemizygous: t("唯一的一份拷贝受影响", "The only copy is affected"),
  repeat_and_small_variant: t("重复变长加一个致病小变异", "A repeat expansion plus a disease-causing small variant"),
  low_quality_call: t("检测质量不足", "Call quality not sufficient"),
  near_identical_copy_call: t("落在与假基因几乎相同的一段", "In a stretch nearly identical to a pseudogene"),
  misread_stretch_call: t("落在短读长经常读错的一段", "In a stretch short reads often misread"),
  tract_routes_differ: t("5T：变异列表和读段计数不一致", "5T: the variant list and the count in the reads differ"),
  sex_unknown: t("没有登记性别", "No sex registered"),
  unsized_allele: t("重复长度量不准", "Repeat length could not be measured accurately"),
  nothing_found: t("没有发现", "Nothing found"),
  smn1_one_copy: t("SMN1 一份", "SMN1: one copy"),
  smn1_zero_copies: t("SMN1 零份", "SMN1: zero copies"),
  smn1_two_or_more: t("SMN1 两份或更多", "SMN1: two or more copies"),
  alpha_globin_deletion: t("α 基因缺失", "α gene deletion"),
  hbh_genotype: t("HbH 病的基因型", "Genotype of HbH disease"),
  no_deletion_found: t("没有发现评估过的缺失", "None of the assessed deletions found"),
  gba1_carrier: t("GBA1 一个致病变异", "GBA1: one disease-causing variant"),
  gba1_two_alleles: t("GBA1 两个致病变异", "GBA1: two disease-causing variants"),
  gba1_none_found: t("名单上的变异都没有", "None of the listed variants"),
  one_expanded_allele: t("一个等位基因变长", "One allele expanded"),
  expanded_alleles: t("两个等位基因变长", "Two alleles expanded"),
  premutation: t("前突变", "Premutation"),
  full_mutation: t("全突变", "Full mutation"),
  no_expansion_seen: t("没有看到变长", "No expansion seen"),
  intermediate_allele: t("中间范围", "Intermediate range"),
  cyp21a2_none_seen: t("没有看到携带的迹象", "No sign of carrier status seen"),
  cyp21a2_carrier_pattern: t("读段里有携带的迹象（仅是线索）", "A sign of carrier status in the reads (a hint only)"),
  cyp21a2_no_intact_copy: t("没有看到完好的拷贝（仅是线索）", "No intact copy seen (a hint only)"),
  module_cannot_tell: t("读到了拷贝数，是否携带判断不了", "Copy number read; carrier status cannot be told"),
  module_not_run: t("读段分析没有运行", "Read analysis not run"),
  module_no_call: t("读段分析没有结果", "Read analysis gave no result"),
  no_caller: t("没有能读它的工具", "No tool that can read it"),
  no_callable: t("没有可评估区域", "No callable regions"),
  no_data_on_chromosome: t("数据不含这条染色体", "The data does not include this chromosome"),
  low_coverage: t("编码区可评估不到一半", "Less than half of the coding region could be assessed"),
  screen_not_run: t("临床筛查没有运行", "Clinical screen not run"),
  exon_deletion_seen: t("看到整段外显子缺失", "A deletion of whole exons seen"),
  exon_deletion_and_variant: t("外显子缺失加一个携带者结果", "An exon deletion plus a carrier result"),
};

/** Where an exon-level change on the carrier page comes from (`carrier_screen.exon_events.source`). */
export const EXON_SOURCE: Record<string, string> = {
  exon_copies: t("测序深度", "Read depth"),
  sv_leads: t("结构变异文件", "Structural-variant file"),
};

/** `exon_copies.status` and the carrier row's `exon_status` (genomemo reads exons). */
export const EXON_STATUS: Record<string, string> = {
  called: t("读过", "Read"),
  low_confidence: t("读过，有证据较弱的变化", "Read, with a change of weaker evidence"),
  no_call: t("无法判断", "Cannot tell"),
  not_run: t("没有运行", "Not run"),
  not_read: t("不在这一步的范围内", "Outside this step's scope"),
};
