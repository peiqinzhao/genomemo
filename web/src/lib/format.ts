// Number and text formatting. Numbers always carry units or context at the call site.

import { lang, t } from "./i18n";

const nf = new Intl.NumberFormat(lang === "en" ? "en-GB" : "zh-CN");

export function int(n: number | null | undefined): string {
  return n === null || n === undefined || Number.isNaN(n) ? "—" : nf.format(n);
}

export function fixed(n: number | null | undefined, digits = 2): string {
  return n === null || n === undefined || Number.isNaN(n) ? "—" : n.toFixed(digits);
}

export function pct(part: number, whole: number, digits = 1): string {
  if (!whole) return "—";
  return `${((100 * part) / whole).toFixed(digits)}%`;
}

export function pctValue(p: number | null | undefined, digits = 1): string {
  if (p === null || p === undefined) return "—";
  if (p === 100) return "100%";
  return `${p.toFixed(digits)}%`;
}

/** Base pairs as "2.50 Gb", "1.2 Mb", "10,257 bp". */
export function bp(n: number | null | undefined): string {
  if (n === null || n === undefined) return "—";
  if (n >= 1e9) return `${(n / 1e9).toFixed(2)} Gb`;
  if (n >= 1e6) return `${(n / 1e6).toFixed(1)} Mb`;
  if (n >= 1e4) return `${(n / 1e3).toFixed(1)} kb`;
  return `${nf.format(n)} bp`;
}

/**
 * Compact count: 3,887,198 -> "389 万" (English "3.89 million"); small numbers in full.
 * The English form keeps the precision of the Chinese one: 1.2 万 = 12 thousand, 389 万 = 3.89 million,
 * 3.09 亿 = 309 million.
 */
export function compact(n: number | null | undefined): string {
  if (n === null || n === undefined) return "—";
  if (n >= 1e8) return t(`${(n / 1e8).toFixed(2)} 亿`, n >= 1e9 ? `${(n / 1e9).toFixed(2)} billion` : `${nf.format(Math.round(n / 1e6))} million`);
  if (n >= 1e4)
    return t(
      `${(n / 1e4).toFixed(n >= 1e6 ? 0 : 1)} 万`,
      n >= 1e6 ? `${(n / 1e6).toFixed(2)} million` : `${nf.format(Math.round(n / 1e3))} thousand`,
    );
  return nf.format(n);
}

/**
 * Allele frequency as a percentage, with "about 1 in N" for rare alleles.
 * 0 is shown as "not observed": upstream, a missing legacy frequency is stored as 0.
 */
export function af(x: number | null | undefined): { text: string; hint?: string; observed: boolean } {
  if (x === null || x === undefined || Number.isNaN(x)) return { text: t("无数据", "No data"), observed: false };
  if (x === 0)
    return {
      text: t("未观测到", "Not observed"),
      hint: t("频率数据库中没有此等位基因（或该来源无数据）", "This allele is not in the frequency database (or the source has no data)"),
      observed: false,
    };
  const p = x * 100;
  let text: string;
  if (p >= 10) text = `${p.toFixed(1)}%`;
  else if (p >= 1) text = `${p.toFixed(2)}%`;
  else if (p >= 0.01) text = `${p.toPrecision(2)}%`;
  else text = `${p.toPrecision(1)}%`;
  const hint = x < 0.01 ? t(`约 1/${nf.format(Math.round(1 / x))}`, `about 1 in ${nf.format(Math.round(1 / x))}`) : undefined;
  return { text, hint, observed: true };
}

export function vaf(x: number | null | undefined): string {
  return x === null || x === undefined ? "—" : `${Math.round(x * 100)}%`;
}

export function date(iso: string | null | undefined): string {
  if (!iso) return "—";
  const d = new Date(iso);
  if (Number.isNaN(d.getTime())) return iso;
  // English: "8 Dec 2026" (en-GB), which cannot be misread as month/day.
  return lang === "en"
    ? d.toLocaleDateString("en-GB", { year: "numeric", month: "short", day: "numeric" })
    : d.toLocaleDateString("zh-CN", { year: "numeric", month: "2-digit", day: "2-digit" });
}

export function locus(chrom: string, pos: number): string {
  return `${chrom}:${nf.format(pos)}`;
}

/** "chr12:111,803,962 G>A"; long alleles are shortened. */
export function variantLabel(v: { chrom: string; pos: number; ref: string; alt: string }): string {
  return `${locus(v.chrom, v.pos)} ${shortAllele(v.ref)}>${shortAllele(v.alt)}`;
}

export function shortAllele(a: string, max = 8): string {
  return a.length > max ? `${a.slice(0, 3)}…${a.slice(-2)}(${a.length})` : a;
}

/** Lists from the API arrive as arrays or "a|b|c" strings. */
export function asList(v: unknown, sep: RegExp | string = "|"): string[] {
  if (v === null || v === undefined) return [];
  if (Array.isArray(v)) return v.map(String).filter(Boolean);
  return String(v)
    .split(sep)
    .map((s) => s.trim())
    .filter(Boolean);
}

/** ClinVar condition lists contain placeholders that carry no information. */
const PLACEHOLDER_CONDITIONS = new Set(["not provided", "not specified", "see cases", "none provided"]);

export function conditions(raw: string | null | undefined): string[] {
  const seen = new Set<string>();
  const out: string[] = [];
  for (const c of asList(raw)) {
    const k = c.toLowerCase();
    if (PLACEHOLDER_CONDITIONS.has(k) || seen.has(k)) continue;
    seen.add(k);
    out.push(c.replace(/_/g, " "));
  }
  return out;
}

export function gnomadUrl(v: { chrom: string; pos: number; ref: string; alt: string }): string {
  return `https://gnomad.broadinstitute.org/variant/${v.chrom.replace(/^chr/, "")}-${v.pos}-${v.ref}-${v.alt}?dataset=gnomad_r4`;
}

export function clinvarUrl(variationId: number | string): string {
  return `https://www.ncbi.nlm.nih.gov/clinvar/variation/${variationId}/`;
}

export function dbsnpUrl(rsid: string): string {
  return `https://www.ncbi.nlm.nih.gov/snp/${rsid}`;
}

export function clinvarSearchUrl(term: string): string {
  return `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(term)}`;
}

export function pubmedSearchUrl(term: string): string {
  return `https://pubmed.ncbi.nlm.nih.gov/?term=${encodeURIComponent(term)}`;
}
