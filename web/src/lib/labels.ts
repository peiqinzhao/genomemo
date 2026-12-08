// Chinese wording for every controlled vocabulary the API returns.
// Unknown values fall through to a readable form of the raw value, never to blank.

import type { Tier } from "../api/types";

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
    label: "建议与医生讨论",
    short: "建议就医讨论",
    intro: "证据较强、而且基因型符合致病条件的变异：值得带着这份结果咨询医生或遗传咨询师，并先在临床实验室复核。",
    collapsed: false,
  },
  {
    id: "look",
    label: "值得留意",
    short: "值得留意",
    intro: "有致病报告，但证据强度或遗传方式还不足以下结论的变异：了解即可，不宜单凭它做医疗决定。",
    collapsed: false,
  },
  {
    id: "carrier",
    label: "携带者（通常不影响本人，与生育相关）",
    short: "携带者",
    intro: "隐性遗传病的一份致病拷贝：通常不影响本人健康；如果伴侣携带同一基因的致病变异，每个孩子有 1/4 的概率受影响。",
    collapsed: false,
  },
  {
    id: "info",
    label: "用药与风险相关的已知位点",
    short: "用药与风险",
    intro: "与药物反应、疾病风险或保护作用相关的已知位点（ClinVar 至少一星），多数很常见，单个位点的影响通常较小。",
    collapsed: false,
  },
  {
    id: "review",
    label: "证据有争议",
    short: "证据有争议",
    intro: "提交者之间分类不一致、缺少评估标准，或在人群中太常见而不太可能是高外显致病的条目。",
    collapsed: true,
  },
  {
    id: "check",
    label: "检测质量待确认",
    short: "质量待确认",
    intro: "这些检测本身的质量不够（未通过过滤、GQ 或测序深度偏低、或位于可评估区域外），复核之前不要据此解读。",
    collapsed: true,
  },
  {
    id: "weak",
    label: "证据薄弱",
    short: "证据薄弱",
    intro: "没有评估标准（0 星）的风险或药物反应条目，多来自早期的单项研究，仅为完整而保留。",
    collapsed: true,
  },
];

export const TIER_BY_ID: Record<string, TierInfo> = Object.fromEntries(TIERS.map((t) => [t.id, t]));

/** One line telling why a row sits in its tier, derived from the documented tier rules. */
export function tierBasis(tier: string, pattern: string | null | undefined): string | null {
  switch (tier) {
    case "carrier":
      return "一份 P/LP 拷贝，且该基因只有隐性遗传的疾病";
    case "info":
      return pattern === "protective"
        ? "ClinVar 归为保护性因素（至少一星）"
        : pattern === "risk"
          ? "ClinVar 归为风险因子（至少一星）"
          : "ClinVar 归为药物反应（至少一星）";
    case "weak":
      return "ClinVar 中为 0 星（无评估标准）的风险或药物反应条目";
    default:
      return null;
  }
}

// ---------------------------------------------------------------- inheritance patterns

export const PATTERN: Record<string, string> = {
  carrier: "该基因的相关疾病为隐性遗传，通常两份拷贝都受影响才会发病；只有一份时一般是携带者。",
  biallelic: "两份拷贝都受影响（或该区域只有一份拷贝），符合隐性遗传病的发病条件。",
  two_variants_phase_unknown: "同一隐性基因中有两个致病变异，但无法判断它们在同一份还是两份拷贝上（相位未知）。若分处两份拷贝，则符合发病条件。",
  dominant: "该基因的相关疾病为显性遗传，一份拷贝就可能致病（外显率因病而异）。",
  dominant_or_recessive: "该基因既有显性也有隐性遗传的疾病。需要确认此变异对应哪一种：若是隐性疾病，一份拷贝只是携带者。",
  semidominant: "半显性：一份拷贝可能表现为较轻的形式，两份拷贝为完整形式。",
  unknown_inheritance: "该基因没有经过策展的遗传方式，因此无法判断一份拷贝意味着什么。",
  conflicting: "ClinVar 中不同提交者对它是否致病意见不一。",
  risk: "风险因子：与患病风险升高相关，通常效应较小，不是致病变异。",
  protective: "保护性因素：与患病风险降低相关。",
  drug_response: "药物反应：可能影响某些药物的效果、剂量或副作用。",
};

// ---------------------------------------------------------------- zygosity / genotype

export function copiesText(zygosity: string | null | undefined): string {
  switch (zygosity) {
    case "het":
      return "携带 1 份（杂合：另一份是参考序列）";
    case "hom":
      return "携带 2 份（纯合：两份拷贝都有）";
    case "hemi":
      return "携带（半合子：该区域只有一份拷贝）";
    case "het_alt":
      return "携带 1 份，另一份是同位置的另一种变异";
    default:
      return humanize(zygosity);
  }
}

export const ZYGOSITY_SHORT: Record<string, string> = {
  het: "杂合",
  hom: "纯合",
  hemi: "半合子",
  het_alt: "复合杂合",
};

export interface StatusInfo {
  label: string;
  explain: string;
  kind: "carried" | "ref" | "other" | "unknown";
}

export const GENOTYPE_STATUS: Record<string, StatusInfo> = {
  hom_ref: {
    label: "与参考序列相同",
    explain: "VCF 中没有记录，而该位点在可评估区域内，因此两份拷贝都是参考碱基。注意：参考碱基不一定是常见型或“正常型”。",
    kind: "ref",
  },
  het: {
    label: "携带 1 份",
    explain: "一份拷贝是所查询的变异，另一份是参考碱基（杂合）。",
    kind: "carried",
  },
  hom: {
    label: "携带 2 份",
    explain: "两份拷贝都是所查询的变异（纯合）。",
    kind: "carried",
  },
  hemi: {
    label: "携带（单拷贝）",
    explain: "该区域只有一份拷贝（例如男性的 X 染色体），这份拷贝就是所查询的变异。",
    kind: "carried",
  },
  het_alt: {
    label: "携带 1 份 + 另一种变异",
    explain: "一份拷贝是所查询的变异，另一份是同一位置上的另一种变异，而不是参考碱基。",
    kind: "carried",
  },
  other_allele: {
    label: "此处是另一种变异",
    explain: "该位置有另一个变异重叠，所查询的变异本身不存在。",
    kind: "other",
  },
  unknown: {
    label: "无法判断",
    explain:
      "没有变异记录，而且不能把它当作“与参考相同”：位点不在可评估区域内，或者它所在的区段与一个假基因几乎相同、带变异的读段可能被放错位置（原因见下面的说明）。这不是阴性结果。",
    kind: "unknown",
  },
};

export function statusInfo(status: string): StatusInfo {
  return GENOTYPE_STATUS[status] ?? { label: humanize(status), explain: "", kind: "other" };
}

/** Notes from genomemo.genotype.genotype_sites, in Chinese. */
export function noteText(note: string): string {
  let m: RegExpMatchArray | null;
  if ((m = note.match(/^FILTER=(.+)$/))) return `未通过过滤（FILTER=${m[1]}）`;
  if ((m = note.match(/^GQ (\S+) < (\S+)$/))) return `基因型质量偏低（GQ ${m[1]} < ${m[2]}）`;
  if ((m = note.match(/^DP (\S+) < (\S+)$/))) return `测序深度偏低（DP ${m[1]} < ${m[2]}）`;
  if (note === "outside the callable regions") return "位于可评估区域之外";
  if ((m = note.match(/^other allele: (.+)$/))) return `另一份等位基因：${m[1]}`;
  if ((m = note.match(/^overlapping variant: (.+)$/))) return `重叠的变异：${m[1]}`;
  if (note === "no record and the site is outside the callable regions") return "没有记录，且位点在可评估区域之外";
  const hidden = note.match(/^no record, but (\S+) is nearly identical to (\S+) here/);
  if (hidden)
    return (
      `没有记录，但 ${hidden[1]} 在这里和 ${hidden[2]} 几乎相同：带变异的读段可能被放到另一份上，所以不能当作与参考序列相同` +
      (hidden[1] === "GBA1" ? "。GBA1 的这类变异另有从原始读段做的专项分析，结果在报告的“携带者状态”一节" : "")
    );
  const shared = note.match(/^in (\S+) sequence nearly identical to (\S+):/);
  if (shared) return `位于 ${shared[1]} 与 ${shared[2]} 几乎相同的区段：这个检出可能来自另一份拷贝的读段`;
  if (note === "no record and this sample has no callable-region information") return "没有记录，且该样本没有可评估区域信息";
  return note;
}

// ---------------------------------------------------------------- ClinVar

export const SIG: Record<string, string> = {
  P: "致病",
  LP: "可能致病",
  "P/LP": "致病/可能致病",
  VUS: "意义不明",
  LB: "可能良性",
  B: "良性",
  "B/LB": "良性/可能良性",
  conflicting: "分类有冲突",
  drug_response: "药物反应",
  risk: "风险因子",
  protective: "保护性",
  other: "其他",
  none: "未分类",
};

export function sigLabel(sig: string | null | undefined): string {
  if (!sig) return "无 ClinVar 记录";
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
  practice_guideline: "实践指南",
  reviewed_by_expert_panel: "专家组审核",
  "criteria_provided,_multiple_submitters,_no_conflicts": "多个提交者，无冲突",
  "criteria_provided,_multiple_submitters": "多个提交者",
  "criteria_provided,_single_submitter": "单一提交者",
  "criteria_provided,_conflicting_classifications": "提交者分类有冲突",
  "criteria_provided,_conflicting_interpretations": "提交者分类有冲突",
  no_assertion_criteria_provided: "未提供评估标准",
  no_assertion_provided: "未提供分类",
  no_classification_provided: "未提供分类",
  no_classification_for_the_single_variant: "单个变异无分类",
  no_classifications_from_unflagged_records: "无有效分类",
};

export function reviewLabel(rs: string | null | undefined): string {
  if (!rs) return "—";
  return REVIEW_STATUS[rs] ?? humanize(rs);
}

const CONF_TERMS: Record<string, string> = {
  pathogenic: "致病",
  likely_pathogenic: "可能致病",
  "pathogenic/likely_pathogenic": "致病/可能致病",
  uncertain_significance: "意义不明",
  likely_benign: "可能良性",
  benign: "良性",
  "benign/likely_benign": "良性/可能良性",
  likely_risk_allele: "可能风险等位基因",
  risk_factor: "风险因子",
  established_risk_allele: "已确立的风险等位基因",
  uncertain_risk_allele: "风险不明的等位基因",
  "pathogenic,_low_penetrance": "致病（低外显）",
  "likely_pathogenic,_low_penetrance": "可能致病（低外显）",
  drug_response: "药物反应",
  protective: "保护性",
  affects: "有影响",
  association: "关联",
  other: "其他",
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
  missense: "错义",
  synonymous: "同义",
  stop_gained: "无义（提前终止）",
  stop_lost: "终止密码子丢失",
  stop_retained: "终止密码子保留",
  start_lost: "起始密码子丢失",
  start_retained: "起始密码子保留",
  frameshift: "移码",
  inframe_deletion: "框内缺失",
  inframe_insertion: "框内插入",
  inframe_altering: "框内改变",
  splice_acceptor: "剪接受体",
  splice_donor: "剪接供体",
  splice_region: "剪接区域",
  splice_polypyrimidine_tract: "剪接多嘧啶区",
  splice_donor_5th_base: "剪接供体第 5 位",
  splice_donor_region: "剪接供体区域",
  intron: "内含子",
  "5_prime_utr": "5′ UTR",
  "3_prime_utr": "3′ UTR",
  non_coding: "非编码",
  non_coding_transcript: "非编码转录本",
  non_coding_transcript_exon: "非编码外显子",
  coding_sequence: "编码序列",
  feature_elongation: "片段延长",
  feature_truncation: "片段截短",
  upstream_gene: "基因上游",
  downstream_gene: "基因下游",
  intergenic: "基因间",
  initiator_codon: "起始密码子",
  nonsense: "无义",
  genic_upstream_transcript: "转录本上游",
  genic_downstream_transcript: "转录本下游",
  no_sequence_alteration: "无序列改变",
  regulatory_region: "调控区",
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
  return out.join("、") || "—";
}

export const IMPACT: Record<string, string> = {
  HIGH: "高",
  MODERATE: "中",
  LOW: "低",
  MODIFIER: "修饰",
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
  AD: "常染色体显性",
  AR: "常染色体隐性",
  SD: "半显性",
  XL: "X 连锁",
  XLD: "X 连锁显性",
  XLR: "X 连锁隐性",
  YL: "Y 连锁",
  MT: "线粒体",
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
  condition: "GenCC：与此变异所对应疾病匹配的基因-疾病记录",
  gene: "GenCC：该基因的全部策展记录（未能匹配到此变异的具体疾病）",
};

export const GENCC_CLASS: Record<string, string> = {
  Definitive: "确定",
  Strong: "强",
  Moderate: "中等",
  Supportive: "支持性",
  Limited: "有限",
};

export const ACMG_RULE: Record<string, string> = {
  any: "任何 P/LP 变异即报告",
  biallelic: "需要两份拷贝都受影响",
  biallelic_or_hemi: "需要两份拷贝都受影响（或半合子）",
  truncating_only: "仅报告截短型变异",
  hfe_c282y_hom: "仅报告 HFE p.C282Y 纯合",
};

// ---------------------------------------------------------------- reasons from screen.py

/** Translate a `reasons` entry of the findings table. The English original stays available. */
export function reasonText(r: string): string {
  let m: RegExpMatchArray | null;
  if (r.startsWith("ACMG rule needs both copies affected"))
    return "ACMG 规则要求两份拷贝都受影响；发现了两个变异，但无法确定它们是否分处两份拷贝";
  if (r.startsWith("heterozygous call where this sample has one copy"))
    return "这个位置只有一份拷贝（男性的 X、Y 染色体），却检出了两种碱基：多半是检测假象";
  if (r.startsWith("call on chrY in a female sample")) return "女性样本在 Y 染色体上出现了检出：多半是检测假象";
  if ((m = r.match(/^call quality: FILTER=(.*), GQ=(.*), DP=(.*), in_callable=(.*)$/)))
    return `检测质量不足：FILTER=${m[1]}，GQ=${m[2]}，DP=${m[3]}，在可评估区域内=${m[4] === "True" ? "是" : m[4] === "False" ? "否" : m[4]}`;
  if ((m = r.match(/^submitters disagree: (.*)$/))) {
    const parts = parseConflicts(m[1]);
    return `提交者意见不一：${parts.map((p) => `${p.label} ${p.n}`).join("，")}`;
  }
  if ((m = r.match(/^population frequency (\S+) is above (\d+)%/)))
    return `人群频率 ${fmtAf(m[1])} 高于 ${m[2]}%：不太可能是高外显的致病变异`;
  if (r.startsWith("ClinVar entry has no assertion criteria")) return "ClinVar 条目没有评估标准（0 星）";
  if (r.startsWith("meets the ACMG SF")) return "符合该基因的 ACMG SF v3.3 报告规则";
  if (r.startsWith("both copies carry the variant in a recessive gene")) return "隐性遗传基因中，两份拷贝都带有该变异";
  if (r.startsWith("two P/LP variants in a recessive gene"))
    return "隐性遗传基因中有两个 P/LP 变异；是否分处两份拷贝尚未确定";
  if (r.startsWith("ClinVar marks this allele as low penetrance")) return "ClinVar 标注该等位基因为低外显率";
  if (r.startsWith("single-submitter classification")) return "分类只来自单一提交者（1 星）";
  if ((m = r.match(/^population frequency (\S+) is high for a fully penetrant dominant condition/)))
    return `人群频率 ${fmtAf(m[1])} 对完全外显的显性疾病来说偏高`;
  if (r.startsWith("one copy found; the gene has both dominant and recessive conditions"))
    return "发现一份拷贝；该基因既有显性也有隐性遗传的疾病，可能只是携带者——需确认此变异导致的是哪一种疾病";
  if (r.startsWith("semidominant gene")) return "半显性基因：一份拷贝可能导致较轻的形式，两份为完整形式";
  if (r.startsWith("no curated inheritance mode")) return "该基因没有经过策展的遗传方式";
  return r;
}

function fmtAf(s: string): string {
  const x = Number(s);
  if (!Number.isFinite(x)) return s;
  return `${(x * 100).toPrecision(3).replace(/\.?0+$/, "")}%`;
}

// ---------------------------------------------------------------- pharmacogenomics

export const PGX_GENE_STATUS: Record<string, { label: string; explain: string }> = {
  called: { label: "已判定", explain: "得到唯一的双倍型，所有定义位点都有数据。" },
  incomplete: { label: "部分位点缺失", explain: "得到唯一的双倍型，但有定义位点不在可评估区域内，缺失位点所定义的等位基因无法排除。" },
  ambiguous: { label: "多种可能", explain: "有多个候选双倍型，无法唯一确定。" },
  not_called: { label: "未能判定", explain: "没有得到双倍型。这不是“正常”，而是“不知道”。" },
};

const PHENO: Record<string, string> = {
  "normal metabolizer": "正常代谢型",
  "intermediate metabolizer": "中间代谢型",
  "likely intermediate metabolizer": "可能为中间代谢型",
  "poor metabolizer": "慢代谢型",
  "likely poor metabolizer": "可能为慢代谢型",
  "rapid metabolizer": "快代谢型",
  "ultrarapid metabolizer": "超快代谢型",
  "normal function": "功能正常",
  "decreased function": "功能降低",
  "possible decreased function": "可能功能降低",
  "poor function": "功能差",
  "increased function": "功能增强",
  "indeterminate": "无法确定",
  "uncertain susceptibility": "易感性不确定（未发现已知风险变异）",
  "malignant hyperthermia susceptibility": "恶性高热易感",
  "malignant hyperthermia susceptible": "恶性高热易感",
  "ivacaftor non-responsive in cf patients": "无 ivacaftor 适应变异（常规情况）",
  "ivacaftor responsive in cf patients": "有 ivacaftor 适应变异",
  normal: "正常",
  deficient: "缺乏",
  variable: "可能正常也可能偏低（要靠酶活性检测确定）",
  "deficient with cnsha": "缺乏，并伴慢性非球形红细胞溶血性贫血",
  positive: "阳性",
  negative: "阴性",
  "increased risk of aminoglycoside-induced hearing loss": "氨基糖苷类致聋风险升高",
  "normal risk of aminoglycoside-induced hearing loss": "氨基糖苷类致聋风险正常",
  "uncertain risk of aminoglycoside-induced hearing loss": "氨基糖苷类致聋风险不明",
  "no result": "无结果",
  "n/a": "不适用",
};

export function phenoLabel(raw: string | null | undefined): string | null {
  if (!raw) return null;
  return raw
    .split(" / ")
    .map((p) => {
      // HLA results from PharmCAT: "*15:02 positive", "*57:01 negative".
      const hla = p.trim().match(/^(\*\d+:\d+) (positive|negative)$/);
      if (hla) return `${hla[2] === "positive" ? "携带" : "未见"} ${hla[1]}`;
      return PHENO[p.trim().toLowerCase()] ?? p.trim();
    })
    .join(" / ");
}

/** How `pgx_genes.not_called_reason` starts when the mitochondrial module looked and gave no call. */
const MT_RNR1_PREFIX = "MT-RNR1 from the mitochondrial calls: ";
const MT_RNR1_REASONS: [string, string][] = [
  ["no mitochondrial DNA", "这份数据里没有线粒体 DNA"],
  ["no chrM call at all", "变异列表里没有任何线粒体 DNA 的记录，看起来检测流程跳过了它"],
  ["looks like an artefact", "读段里看到了会增加耳聋风险的变异，但这条检出更像测序假象，分不清真假"],
  ["no callable region on chrM", "这份数据没有线粒体 DNA 的可评估区域信息，没看到变异不能当作没有"],
  ["could not be read", "决定用药建议的关键位置不在可评估区域内，读不到"],
  ["allele list is not installed", "PharmCAT 的 MT-RNR1 位点表没有安装"],
];

function mtRnr1Reason(why: string): string {
  const tail = "这不代表没有风险；将来可能用到氨基糖苷类抗生素时，请先在临床实验室检测 MT-RNR1。";
  const m = why.match(/(m\.\d+[ACGT]>[ACGT]) is seen in ([\d.]+%) of reads, below/);
  if (m)
    return `在约 ${m[2]} 的读段里看到了会增加耳聋风险的 ${m[1]}。比例这么低时，分不清它是真的少量线粒体变异，还是测序误差或细胞核里与线粒体相似的片段造成的假象，所以没有给出结果。${tail}`;
  const hit = MT_RNR1_REASONS.find(([fragment]) => why.includes(fragment));
  return hit ? `${hit[1]}，所以没有给出 MT-RNR1 的结果。${tail}` : `线粒体分析没能给出 MT-RNR1 的结果（${why}）。${tail}`;
}

/** MT-RNR1 read by the mitochondrial module (`pgx_genes.call_from = "mito"`). */
export const MITO_ORIGIN =
  "PharmCAT 不从变异列表判定 MT-RNR1。这个结果是本项目的线粒体分析读出来的：看带有某个变异的读段占多少比例，只看用药指南列出的位点，占比低于 10% 的不评估。这是推断，不是临床检测；检验这个方法的公开样本里没有人真正携带 m.1555A>G 或 m.1494C>T。";
export const MITO_DOUBT = "这次判定还有疑点没有解决（见下面的英文说明），在临床检测确认之前只能当作线索。";

/** "genomemo mito (chrM calls, read-checked; PharmCAT 3.4.0 MT-RNR1 alleles)" -> plain words. */
export function mitoTool(raw: string | null | undefined): string {
  const version = raw?.match(/PharmCAT ([\d.]+)/)?.[1];
  const checked = raw?.includes("read-checked") ? "已回到原始读段复查" : "只用了变异列表，没有原始读段可复查";
  return `genomemo mito，${checked}${version ? `；位点表来自 PharmCAT ${version}` : ""}`;
}

/** `mito_variants.state`: how many of the mitochondrial copies carry the allele. */
export const MITO_STATE: Record<string, string> = {
  homoplasmic: "几乎全部拷贝",
  heteroplasmic: "一部分拷贝",
  low_level: "不到 10%，不评估",
  unknown_share: "比例未知",
};
/** `mito_variants.status` of a mixed position. */
export const MITO_STATUS: Record<string, string> = {
  heteroplasmy: "两种版本并存",
  uncertain: "存疑",
  likely_artefact: "更像测序假象",
};
export const MITO_FLAG: Record<string, string> = {
  length_in_repeat: "在长度不稳定的重复序列里",
  caller_filter: "检测流程标为不可靠",
  strand_bias: "读段几乎都来自同一个方向",
  nuclear_copy: "读段像是来自细胞核里的相似片段",
  few_reads: "支持的读段太少",
  common_low_level: "人群里这个位置常有低比例假信号",
  outside_callable: "不在可评估区域内",
  mixture_suspected: "样本像是混有两个人的 DNA",
};
export const MITO_TIER: Record<string, string> = {
  act: "值得与医生讨论",
  look: "值得留意",
  info: "风险因素或药物反应记录",
  review: "证据不足、有争议或常见",
  check: "占比低或像假象，无法判断",
};
export const MITO_DATA_STATUS: Record<string, string> = {
  ok: "已读取",
  no_data: "数据里没有线粒体 DNA",
  no_callable: "没有线粒体的可评估区域信息",
  no_chrm_calls: "变异列表里没有线粒体的记录",
};

/** A pharmacogene another tool called from the reads (`pgx_genes.call_from = "reads"`). */
export function readsOrigin(gene: string): string {
  return gene.startsWith("HLA-")
    ? "用专门工具从原始测序读段推断的 HLA 分型，精确到 *15:02 这样的两段编号。不是临床 HLA 检测；据此做用药决定之前，需要由临床实验室确认。"
    : "用专门工具从原始测序读段推断：有几份拷贝看测序深度，每份是什么类型看读段计数。这是推断，不是临床检测。";
}

/** "T1K 1.0.10 with IPD-IMGT/HLA 3.66.0 (genomemo reads hla)" -> "T1K 1.0.10，IPD-IMGT/HLA 3.66.0". */
export function readsTool(raw: string | null | undefined): string {
  if (!raw) return "工具未记录";
  return raw.replace(/\s*\(genomemo [^)]*\)\s*$/, "").replace(" with ", "，");
}

export function readsDoubt(gene: string): string {
  return gene.startsWith("HLA-")
    ? "工具没能在几个非常相似的类型之间定下确切类型；这几个候选都不是与用药有关的类型，所以对用药的结论相同。"
    : "另一个工具给出了不同的结果，两种方法不一致：在临床检测确认之前，这一项只能当作线索。";
}

const FUNC: Record<string, string> = {
  "normal function": "功能正常",
  "decreased function": "功能降低",
  "no function": "无功能",
  "increased function": "功能增强",
  "uncertain function": "功能不确定",
  "unknown function": "功能未知",
  "possible decreased function": "可能功能降低",
};

export function funcLabel(raw: string | null | undefined): string | null {
  if (!raw) return null;
  return FUNC[raw.trim().toLowerCase()] ?? raw;
}

export const PGX_POSITION_STATUS: Record<string, { label: string; kind: "ref" | "carried" | "unknown" | "other" }> = {
  ref_callable: { label: "参考碱基（可评估）", kind: "ref" },
  carried: { label: "携带变异", kind: "carried" },
  ref_in_vcf: { label: "VCF 中为参考", kind: "ref" },
  undocumented: { label: "未定义的等位基因", kind: "other" },
  missing_not_callable: { label: "缺失：不在可评估区域", kind: "unknown" },
  missing_no_callable_data: { label: "缺失：无可评估区域信息", kind: "unknown" },
  missing_inconsistent: { label: "缺失：结果不一致", kind: "unknown" },
  missing_discarded: { label: "缺失：被 PharmCAT 舍弃", kind: "unknown" },
  missing_overlap: { label: "缺失：与其他变异重叠", kind: "unknown" },
};

export function pgxPositionStatus(s: string) {
  return PGX_POSITION_STATUS[s] ?? { label: humanize(s), kind: s.startsWith("missing") ? ("unknown" as const) : ("other" as const) };
}

export function notCalledReason(raw: string | null | undefined): string | null {
  if (!raw) return null;
  let m: RegExpMatchArray | null;
  if (raw.startsWith("PharmCAT does not call CYP2D6"))
    return "PharmCAT 不从 VCF 判定 CYP2D6：基因缺失、重复等结构变异和 CYP2D7 假基因要从原始测序读段判定。样本有 CRAM 时运行 genomemo reads cyp2d6，再重新运行用药分析。";
  if (raw.startsWith("HLA types cannot be called"))
    return "HLA 分型无法从小变异 VCF 得到，要用专门工具从原始测序读段判定。样本有 CRAM 时运行 genomemo reads hla，再重新运行用药分析。";
  if (raw.startsWith("PharmCAT takes MT-RNR1 only as an outside call"))
    return "PharmCAT 不从 VCF 匹配线粒体变异，只接受 MT-RNR1 的外部结果。本项目的线粒体分析可以读它：运行 genomemo mito run，再重新运行用药分析。";
  if (raw.startsWith(MT_RNR1_PREFIX)) return mtRnr1Reason(raw.slice(MT_RNR1_PREFIX.length));
  if ((m = raw.match(/^CYP2D6 from the reads \(([^)]*)\): (ambiguous|low confidence|no call)/))) {
    const why = { ambiguous: "有几种可能，定不下来", "low confidence": "把握不足", "no call": "没有得出结果" }[m[2]];
    return `已经用 ${m[1]} 从原始测序读段判定过，但${why}，所以没有采用。这不代表正常，只能算“不知道”。`;
  }
  if ((m = raw.match(/^CYP2D6 from the reads \(([^)]*)\) called (.+?), but/)))
    return `${m[1]} 从原始测序读段判定为 ${m[2]}，但 PharmCAT 的定义表里没有这个类型，无法匹配指南。只能算“不知道”。`;
  if ((m = raw.match(/^HLA typing from the reads was (low confidence|not possible)/)))
    return `已经用专门工具从原始测序读段做过 HLA 分型，但这个基因${m[1] === "low confidence" ? "的结果把握不足" : "没有得出结果"}，没有采用。是否携带与用药有关的类型仍然未知，不能当作没有。`;
  if ((m = raw.match(/^all (\d+) defining positions missing/)))
    return `全部 ${m[1]} 个定义位点都不在可评估区域内（或无数据），无法判定。`;
  if (raw.startsWith("PharmCAT could not match a diplotype")) return "PharmCAT 无法匹配出双倍型。";
  return raw;
}

export const DRUG_CLASS: Record<string, string> = {
  Strong: "强推荐",
  Moderate: "中等推荐",
  Optional: "可选",
  "No recommendation": "无推荐",
  Unspecified: "未分级",
};

export const PGX_SOURCE: Record<string, string> = {
  "CPIC:guideline": "CPIC 指南",
  "DPWG:guideline": "DPWG 指南",
  "FDA:label": "FDA 药品说明书",
  "FDA:pgx_association": "FDA 药物基因组关联表",
};

export function pgxSourceLabel(source: string | null | undefined, type: string | null | undefined): string {
  return PGX_SOURCE[`${source}:${type}`] ?? [source, type].filter(Boolean).join(" ");
}

export function drugNoteText(raw: string): string {
  let m: RegExpMatchArray | null;
  if ((m = raw.match(/^no recommendation: (.+) not called$/))) return `没有建议：${m[1]} 未能判定（不代表没有影响）`;
  if (raw === "no recommendation for this genotype in this source") return "该来源对此基因型没有专门建议";
  if ((m = raw.match(/^highlighted variants: (.+)$/))) return `重点位点：${m[1]}`;
  // "inferred: HLA-B typed from the reads by T1K 1.0.10 ... (genomemo reads hla); not called by PharmCAT from the VCF"
  if ((m = raw.match(/^inferred: (.+); not called by PharmCAT from the VCF$/))) {
    const genes = [...m[1].matchAll(/(?:^|; )(\S+) typed from the reads by (.+?)(?= \(genomemo|;|$)/g)].map((x) => `${x[1]}（${x[2].replace(" with ", "，")}）`);
    return `依据从原始测序读段推断的类型：${genes.join("、") || m[1]}。不是 PharmCAT 从 VCF 判定的，也不是临床检测。`;
  }
  return raw;
}

export const CONFIDENCE: Record<string, string> = {
  high: "高",
  medium: "中",
  moderate: "中",
  low: "低",
};

// ------------------------------------------------------------------ chat (提问)

/** Error codes from chat.py (`kind`). */
export const CHAT_ERRORS: Record<string, string> = {
  no_credentials: "这台电脑上没有可用的 Claude API 凭证。在终端运行 ant auth login，或设置 ANTHROPIC_API_KEY 后重启 genomemo serve。",
  auth: "Claude API 拒绝了当前凭证：登录可能已过期（重新运行 ant auth login），或密钥无效、无权使用这个模型。",
  credit: "Claude Console 账户余额不足。请在 Console 的 Billing 里充值后再试。",
  rate_limit: "请求太频繁，被 Claude API 限流了。等一分钟再试。",
  overloaded: "Claude API 暂时出了问题。稍后再试。",
  connection: "连不上 Claude API。请检查网络。",
  refusal: "模型的安全分类器拒绝了这个问题（生物学相关的问题偶尔会被误判）。这一轮没有保存，可以换个问法再试。",
  truncated: "回答在调用查询工具的中途被长度上限截断，这一轮没有保存。可以把问题拆小一点再问。",
  busy: "这个对话正在回答上一个问题，请等它结束。",
  not_found: "找不到这个对话，可能已被删除。",
  stopped: "已停止。这一轮没有保存。",
  api: "Claude API 返回了错误。",
  internal: "程序内部出错了。",
};

/** Tool names from tools.py, as shown under an answer. */
export const TOOL_LABELS: Record<string, string> = {
  mitochondrial_dna: "线粒体 DNA",
  list_samples: "样本列表",
  list_tables: "数据表列表",
  describe_table: "数据表结构",
  genotype_rsid: "查基因型",
  genotype_site: "查基因型",
  gene_report: "查基因",
  find_variants: "筛选变异",
  clinical_findings: "临床发现",
  rare_candidates: "罕见变异线索",
  ancestry: "祖源",
  haplogroups: "母系与父系",
  polygenic_scores: "多基因评分",
  pharmacogenomics_genes: "用药基因",
  pharmacogenomics_drugs: "用药建议",
  traits: "性状",
  plain_language_report: "报告",
  notebook_list: "笔记列表",
  notebook_read: "读笔记",
  run_sql: "SQL 查询",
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
    label: "值得给临床遗传科医生看的线索",
    short: "较强的线索",
    intro:
      "预测最可能影响健康的一类：隐性基因的两份拷贝都带有可能使基因失效的变异，或在“少一份就会致病”已有定论的基因里有一份。即便如此，它也只是线索，不是诊断。",
    collapsed: false,
  },
  {
    id: "look",
    label: "值得留意的线索",
    short: "一般线索",
    intro:
      "证据更弱的一类：AlphaMissense 预测有害的错义变异、同一隐性基因中两个变异但不知道是否分处两份拷贝、或者有一项减弱可信度的因素。了解即可，不宜单凭它做任何决定。",
    collapsed: false,
  },
  {
    id: "carrier",
    label: "隐性基因中的一份（携带者）",
    short: "携带者",
    intro: "隐性遗传病的基因中只有一份受影响：通常不影响本人健康，只在伴侣也携带同一基因的有害变异时与生育有关。",
    collapsed: true,
  },
  {
    id: "check",
    label: "检测质量待确认",
    short: "质量待确认",
    intro: "检测本身的质量不够（未通过过滤、GQ 或测序深度偏低、等位基因比例异常、或位于可评估区域外），复核之前不要据此解读。",
    collapsed: true,
  },
  {
    id: "weak",
    label: "证据薄弱",
    short: "证据薄弱",
    intro: "证据反对或很薄弱（例如没有证据表明这个基因少一份会致病，或有多个减弱可信度的因素），仅为完整而保留。",
    collapsed: true,
  },
];

export const LEAD_PATTERN: Record<string, string> = {
  biallelic: "两份拷贝都受影响（同一个变异两份，或已确认分处两份拷贝的两个变异），符合隐性遗传病的发病条件——前提是预测正确。",
  two_hits_phase_unknown:
    "同一隐性基因中有两个变异，但无法判断它们在同一份还是两份拷贝上（相位未知）。若分处两份拷贝，则符合发病条件；若在同一份上，只是携带者。",
  carrier: "隐性基因中只有一份受影响：通常只是携带者。",
  dominant: "该基因的相关疾病为显性遗传，一份拷贝就可能有影响，但要看变异的作用方式是否与致病机制相符。",
  dominant_or_carrier: "该基因既有显性也有隐性遗传的疾病：如果对应的是隐性的那种，一份拷贝只是携带者。",
  semidominant: "半显性：一份拷贝可能表现为较轻的形式。",
  hemizygous: "X 连锁基因，该区域只有一份拷贝，而它受影响。",
  x_linked_het: "X 连锁基因中的一份（女性的两份 X 中的一份）：影响因病而异。",
};

export const LEAD_KIND: Record<string, string> = {
  lof: "可能使基因失效",
  missense: "预测有害的错义变异",
};

/** Translate a `reasons` code of the candidates table. The code itself stays available as a tooltip. */
export function leadReasonText(r: string): string {
  const [code, arg = ""] = r.split(/:(.*)/s);
  switch (code) {
    case "lof_mechanism_established":
      return "ClinGen：少一份正常拷贝就会致病，证据充分（单倍剂量不足评分 3）";
    case "lof_mechanism_some_evidence":
      return "ClinGen：少一份正常拷贝可能致病，有一些证据（评分 2）";
    case "lof_mechanism_unlikely":
      return arg === "hi=30"
        ? "ClinGen：这个基因的疾病需要两份拷贝都受影响，一份不够（评分 30）"
        : `ClinGen：少一份拷贝不太可能致病（${arg.replace("hi=", "评分 ")}）`;
    case "lof_mechanism_not_established":
      return "没有证据表明这个基因少一份会致病（ClinGen 未评估或证据不足，gnomAD 也不显示明显受限）";
    case "lof_constrained_gene":
      return `gnomAD：这个基因的失效变异在人群中明显偏少（LOEUF ${arg.replace("loeuf=", "")}，低于 0.45）；这是人群统计，不是病例证据`;
    case "clingen_hi_little_or_no_evidence":
      return `ClinGen 评估过：少一份拷贝就致病的证据很少或没有（${arg.replace("hi=", "评分 ")}）`;
    case "dominant_reading_not_supported":
      return "没有证据支持“一份就致病”的解读，只按携带者看待";
    case "too_common_for_dominant_reading":
      return "对显性遗传病来说人群频率偏高，只按携带者看待";
    case "missense_constrained_gene":
      return `gnomAD：这个基因的错义变异在人群中偏少（missense Z = ${arg.replace("mis_z=", "")}），仅作背景参考`;
    case "am_transcript_not_in_ensembl":
      return "AlphaMissense 打分用的转录本在 Ensembl 116 中已不存在，采用了这个变异的最高分";
    case "nmd_escape":
      return arg === "last_exon"
        ? "位于最后一个外显子：mRNA 可能不被降解，细胞仍能做出截短的蛋白，影响可能较小"
        : "位于倒数第二个外显子末端 50 bp 内：mRNA 可能不被降解，影响可能较小";
    case "late_truncation":
      return `截断发生在蛋白质的 ${arg} 处，靠近末端，影响可能较小`;
    case "lof_non_canonical_only": {
      const [k, n] = arg.split("/");
      return `只在次要转录本上造成失效（${k} 个；该处共有 ${n} 个编码转录本），主要转录本不受影响`;
    }
    case "start_lost":
      return "起始密码子丢失：细胞可能从下游另一个起始位点开始翻译";
    case "gnomad_homozygotes":
      return `gnomAD 中有 ${arg} 人两份拷贝都带有它，说明它未必致病`;
    case "gnomad_site_filtered":
      return `gnomAD 对这个位点的质控未通过（${arg}），这里的检测可能容易出错`;
    case "pseudogene_or_cnv_gene":
      return "基因有高度相似的假基因或常见的拷贝数变化，短读长检测不可靠";
    case "clinvar_benign_no_criteria":
      return "ClinVar 中有良性 / 可能良性的记录，但没有评估标准（0 星）";
    case "clinvar_vus":
      return "ClinVar：意义不明（VUS）";
    case "clinvar_conflicting":
      return "ClinVar：提交者之间意见不一";
    case "not_in_population_databases":
      return "人群数据库中没有记录：可能非常罕见，也可能那里没有覆盖到这个位置";
    case "in_trans":
      return `与 ${arg} 分处两份拷贝（由 VCF 的相位信息确定）`;
    case "second_hit":
      return `同一基因中的另一个变异：${arg}`;
    case "second_hit_same_copy":
      return "两个变异在同一份拷贝上，所以只算携带者";
    case "second_hit_is_clinvar_plp":
      return "另一个变异是 ClinVar 中的致病 / 可能致病变异，见临床发现页";
    case "filter":
      return `未通过变异检测的过滤（FILTER=${arg}）`;
    case "low_gq":
      return `基因型质量偏低（GQ=${arg}，低于 20）`;
    case "low_dp":
      return `测序深度偏低（DP=${arg}）`;
    case "outside_callable":
      return "位于可评估区域之外";
    case "one_copy_het":
      return "这个位置只有一份拷贝（男性的 X、Y 染色体），却检出了两种碱基：多半是检测假象";
    case "no_copy":
      return "女性样本在 Y 染色体上出现了检出：多半是检测假象";
    case "allele_balance":
      return `支持变异的读数比例异常（${arg}），可能是检测假象`;
    default:
      return r;
  }
}

// ------------------------------------------------------------------ ancestry (祖源)
// Who the reference groups are. Population descriptions follow the 1000 Genomes Project's own
// wording (IGSR); the four Han regions and their provinces follow Cong et al. 2022 (WBBC).

export const ANCESTRY_GROUPS: Record<string, string> = {
  EAS: "东亚",
  SAS: "南亚",
  EUR: "欧洲",
  AMR: "美洲（混合血统）",
  AFR: "非洲",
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
  CHB: { name: "北京汉族", full: "北京汉族", note: "在北京采样的汉族", slot: 1, shape: "circle", han: true },
  CHS: { name: "南方汉族", full: "南方汉族", note: "南方汉族样本", slot: 2, shape: "circle", han: true },
  JPT: { name: "日本人", full: "东京日本人", note: "在东京采样的日本人", slot: 3, shape: "circle", han: false },
  KHV: { name: "越南京族", full: "越南胡志明市京族", note: "在越南胡志明市采样的京族", slot: 3, shape: "triangle", han: false },
  CDX: { name: "傣族", full: "云南西双版纳傣族", note: "在云南西双版纳采样的傣族", slot: 1, shape: "triangle", han: false },
};
/** Fixed order everywhere a list of the five groups is shown: the two Han groups first. */
export const ANCESTRY_POP_ORDER = ["CHB", "CHS", "JPT", "KHV", "CDX"];

export const ANCESTRY_REGIONS: Record<string, { name: string; provinces: string }> = {
  north: { name: "北方", provinces: "甘肃、河北、黑龙江、河南、内蒙古、吉林、辽宁、宁夏、青海、陕西、山东、山西、天津" },
  central: { name: "中部", provinces: "安徽、江苏" },
  south: { name: "南方", provinces: "重庆、福建、贵州、湖北、湖南、江西、四川、云南、浙江（测序的人大多来自湖南和江西）" },
  lingnan: { name: "岭南", provinces: "广东、广西、海南" },
};
export const ANCESTRY_REGION_ORDER = ["north", "central", "south", "lingnan"];

export const ANCESTRY_LIMITS: string[] = [
  "说不出具体的省份或城市。汉族内部的差别主要是一条从北到南的渐变，相邻省份的人群在遗传上大量重叠。",
  "父母或祖辈来自不同地区的人，会落在这些地区之间。",
  "大洲占比里零点几到几个百分点的小数，在方法自身的误差之内，不代表有那一部分血统。",
  "南北方向是用汉族数据定义的。日本人的参考个体也落在偏北一端，越南京族和傣族落在比岭南更南的一端，所以单看这个位置并不能说明属于哪个人群。",
  "参考人群只有千人基因组计划的 26 个群体。朝鲜族、蒙古族、藏族和大多数中国少数民族都不在其中，这类血统在这里认不出来。",
  "父系（Y 染色体）和母系（线粒体）这两条祖先线是另一项分析，方法和把握程度都不同，见本页的“母系和父系”一节。",
];

// Maternal and paternal lines (lake table `haplogroups`): the chip shown when a line has no confidence level.
export const LINEAGE_STATE: Record<string, string> = {
  not_applicable: "不适用",
  not_run: "未运行",
};

// ------------------------------------------------------------------ polygenic scores (多基因评分)
// Statuses and matching categories of `prs` (src/genomemo/prs/run.py and build.py docstrings).

export const PRS_STATUS: Record<string, { label: string; text: string }> = {
  ok: { label: "已比较", text: "已放进参考人群里比较" },
  too_few_sites: { label: "无法判断", text: "能确定基因型的位点太少" },
  reference_mismatch: { label: "无法判断", text: "祖源与参考人群不匹配，或祖源分析还没有结果" },
  not_applicable: { label: "不适用", text: "这个评分只适用于另一性别" },
  sex_unknown: { label: "无法判断", text: "样本没有登记性别" },
  no_callable: { label: "无法判断", text: "样本没有可评估区域的信息" },
};

export const PRS_EVIDENCE: Record<string, { label: string; text: string }> = {
  strong: { label: "较强", text: "在东亚人群中独立验证，病例 1,000 例以上，给出了置信区间" },
  moderate: { label: "中等", text: "有东亚人群的验证，但病例较少、人群混合、缺置信区间或独立性未确认之一" },
  limited: { label: "有限", text: "东亚病例少于 200 例，或没有东亚人群的验证" },
};

export const PRS_METRIC: Record<string, string> = { HR: "风险比 HR", OR: "比值比 OR", R2: "解释的差异 R²" };

export const PRS_MATCH: Record<string, string> = {
  matched_same: "直接对上",
  matched_flip: "换到正链后对上",
  matched_palindromic: "回文位点，频率确认后保留",
  unmapped: "没有 GRCh38 位置",
  not_autosomal: "不在常染色体上",
  not_snv: "不是单碱基变异",
  not_in_reference: "参考人群里没有这个位点",
  multi_record: "参考人群在这个位置有多种变异",
  mismatch: "碱基对不上",
  palindromic_no_frequency: "回文位点，无频率可确认链方向，舍弃",
  palindromic_disagree: "回文位点，频率与参考人群矛盾，舍弃",
};

export const PRS_LIMITS: string[] = [
  "多基因评分描述的是人群里的统计倾向，不是诊断，也不是对一个人会不会得病的预测。",
  "百分位只来自 512 位参考者，本身有几个百分点的误差，越靠两端越不稳（最高的 1% 只有 5 个人）。",
  "参考人群是东亚人。祖源不以东亚为主的基因组不做比较；东亚内部的南北差异已按祖源分析的两个主成分校正，校正后各参考人群之间仍可能留有零点几个标准差的差别（见“方法和验证”）。",
  "效应大小来自每个评分旁边写明的研究人群（中国人、日本人、台湾地区汉族、新马亚洲女性或英国的东亚人），换到别的人群不一定完全一样。",
  "评分只包括常见变异。BRCA1/2、LDLR、MLH1 等基因里罕见的高影响变异由临床筛查部分评估，不在这里；评分低不能排除它们。",
  "生活方式、年龄、家族史和体检指标通常比这些评分更重要，医生评估风险时先看它们。",
  "这不是临床检测。",
];
