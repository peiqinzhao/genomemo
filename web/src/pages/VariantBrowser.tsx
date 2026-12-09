import { useEffect, useState } from "react";
import { useSearchParams } from "react-router";
import { useApi, withQuery } from "../api/client";
import type { BrowserResponse } from "../api/types";
import { Icon } from "../components/Icon";
import { Empty, ErrorState, Loading, PageHeader } from "../components/ui";
import { VariantTable } from "../components/VariantTable";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import { useSample } from "../lib/sample";

const IMPACTS = [
  { v: "HIGH", label: t("高", "High"), hint: t("截短、移码、剪接位点", "Truncating, frameshift, splice site") },
  { v: "MODERATE", label: t("中", "Moderate"), hint: t("错义、框内插入/缺失", "Missense, in-frame insertion/deletion") },
  { v: "LOW", label: t("低", "Low"), hint: t("同义、剪接区域", "Synonymous, splice region") },
];

const SIG_GROUPS = [
  { key: "plp", label: t("致病/可能致病", "Pathogenic/likely pathogenic"), sigs: ["P", "LP", "P/LP"] },
  { key: "conf", label: t("分类冲突", "Conflicting"), sigs: ["conflicting"] },
  { key: "vus", label: t("意义不明", "Uncertain significance"), sigs: ["VUS"] },
  { key: "info", label: t("药物/风险/保护", "Drug/risk/protective"), sigs: ["drug_response", "risk", "protective"] },
  { key: "benign", label: t("良性/可能良性", "Benign/likely benign"), sigs: ["B", "LB", "B/LB"] },
];

const ZYG = [
  { v: "", label: t("全部", "All") },
  { v: "het", label: t("杂合", "Heterozygous") },
  { v: "hom", label: t("纯合", "Homozygous") },
  { v: "het_alt", label: t("两种不同变异", "Two different variants") },
  { v: "hemi", label: t("半合子", "Hemizygous") },
];

const MAX_AF = [
  { v: "", label: t("不限", "Any") },
  { v: "0.01", label: "< 1%" },
  { v: "0.001", label: "< 0.1%" },
  { v: "0.0001", label: "< 0.01%" },
];

const SIZES = [50, 100, 200];

export default function VariantBrowser() {
  const { sample, meta } = useSample();
  const id = sample!.id;
  const [params, setParams] = useSearchParams();
  const impact = (params.get("impact") ?? "").split(",").filter(Boolean);
  const clinvar = (params.get("clinvar") ?? "").split(",").filter(Boolean);
  const gene = params.get("gene") ?? "";
  const zygosity = params.get("zygosity") ?? "";
  const maxAf = params.get("max_af") ?? "";
  const size = SIZES.includes(Number(params.get("size"))) ? Number(params.get("size")) : 100;
  const page = Math.max(1, Number(params.get("page")) || 1);
  const freqAvailable = Boolean(meta.data?.tables.includes("freq"));

  const [geneInput, setGeneInput] = useState(gene);
  useEffect(() => setGeneInput(gene), [gene]);

  const path = withQuery(`/api/samples/${id}/variants`, {
    impact: impact.join(","),
    gene,
    clinvar: clinvar.join(","),
    zygosity,
    max_af: freqAvailable ? maxAf : "",
    limit: size,
    offset: (page - 1) * size,
  });
  const { data, error, loading, reload } = useApi<BrowserResponse>(path);

  const update = (changes: Record<string, string>) =>
    setParams((p) => {
      const n = new URLSearchParams(p);
      for (const [k, v] of Object.entries(changes)) {
        if (v) n.set(k, v);
        else n.delete(k);
      }
      if (!("page" in changes)) n.delete("page");
      return n;
    });

  const toggleImpact = (v: string) => update({ impact: (impact.includes(v) ? impact.filter((x) => x !== v) : [...impact, v]).join(",") });
  const groupOn = (g: (typeof SIG_GROUPS)[number]) => g.sigs.every((s) => clinvar.includes(s));
  const toggleGroup = (g: (typeof SIG_GROUPS)[number]) => {
    const next = groupOn(g) ? clinvar.filter((s) => !g.sigs.includes(s)) : [...new Set([...clinvar, ...g.sigs])];
    update({ clinvar: next.join(",") });
  };
  const anyFilter = impact.length || clinvar.length || gene || zygosity || maxAf;
  const total = data?.total ?? 0;
  const pages = Math.max(1, Math.ceil(total / size));
  const freqKeysPresent = Boolean(data?.rows.length && "af_gnomad" in data.rows[0]);

  return (
    <div className="page">
      <PageHeader
        title={t("变异浏览", "Variant browser")}
        lead={t(
          "这个样本中改变蛋白质或剪接的变异（以及同义变异），可按影响、基因、ClinVar 分类和合子状态筛选。一个变异落在多个基因时，每个基因各占一行。",
          "Variants in this sample that change a protein or splicing (and synonymous variants), which can be filtered by impact, gene, ClinVar classification and zygosity. A variant that falls in several genes takes one row for each gene.",
        )}
      />

      <div className="filters card" role="search" aria-label={t("筛选变异", "Filter variants")}>
        <fieldset className="filter">
          <legend>{t("影响程度", "Impact")}</legend>
          <div className="toggle-row">
            {IMPACTS.map((i) => (
              <label key={i.v} className={`toggle ${impact.includes(i.v) ? "is-on" : ""}`} title={i.hint}>
                <input type="checkbox" checked={impact.includes(i.v)} onChange={() => toggleImpact(i.v)} />
                <span className={`impact-dot impact-${i.v}`}>{i.label}</span>
              </label>
            ))}
          </div>
        </fieldset>
        <fieldset className="filter">
          <legend>{t("ClinVar 分类", "ClinVar classification")}</legend>
          <div className="toggle-row">
            {SIG_GROUPS.map((g) => (
              <label key={g.key} className={`toggle ${groupOn(g) ? "is-on" : ""}`}>
                <input type="checkbox" checked={groupOn(g)} onChange={() => toggleGroup(g)} />
                <span>{g.label}</span>
              </label>
            ))}
          </div>
        </fieldset>
        <form
          className="filter"
          onSubmit={(e) => {
            e.preventDefault();
            update({ gene: geneInput.trim().toUpperCase() });
          }}
        >
          <label className="field">
            <span>{t("基因", "Gene")}</span>
            <input value={geneInput} onChange={(e) => setGeneInput(e.target.value)} onBlur={() => geneInput.trim().toUpperCase() !== gene && update({ gene: geneInput.trim().toUpperCase() })} placeholder={t("如 BRCA2", "e.g. BRCA2")} spellCheck={false} autoComplete="off" />
          </label>
        </form>
        <label className="field filter">
          <span>{t("合子", "Zygosity")}</span>
          <select value={zygosity} onChange={(e) => update({ zygosity: e.target.value })}>
            {ZYG.map((z) => (
              <option key={z.v} value={z.v}>
                {z.label}
              </option>
            ))}
          </select>
        </label>
        {freqAvailable ? (
          <label className="field filter">
            <span>{t("gnomAD 频率", "gnomAD frequency")}</span>
            <select value={maxAf} onChange={(e) => update({ max_af: e.target.value })}>
              {MAX_AF.map((z) => (
                <option key={z.v} value={z.v}>
                  {z.label}
                </option>
              ))}
            </select>
          </label>
        ) : null}
        {anyFilter ? (
          <button type="button" className="btn btn-small btn-ghost" onClick={() => setParams(new URLSearchParams({ s: id }))}>
            {t("清除筛选", "Clear filters")}
          </button>
        ) : null}
      </div>
      {maxAf && freqAvailable ? <p className="note">
          {t(
            "频率筛选把 gnomAD 中没有收录的等位基因也算作罕见（可能确实罕见，也可能该位置未被覆盖）。",
            "The frequency filter also counts alleles that gnomAD does not hold as rare (they may really be rare, or the position may not be covered).",
          )}
        </p> : null}
      {maxAf && freqAvailable && data && !freqKeysPresent && data.rows.length ? (
        <p className="callout callout-unknown">
          <Icon name="unknown" />{" "}
          {t(
            <>当前运行的 API 版本没有返回频率字段，频率筛选可能没有生效。重启 <code>genomemo serve</code> 后再试。</>,
            <>The API version now running did not return the frequency fields, so the frequency filter may not have taken effect. Restart <code>genomemo serve</code> and try again.</>,
          )}
        </p>
      ) : null}

      {loading ? <Loading rows={6} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data ? (
        data.rows.length ? (
          <>
            <Pager total={total} page={page} pages={pages} size={size} onPage={(p) => update({ page: String(p) })} onSize={(s) => update({ size: String(s) })} />
            <VariantTable rows={data.rows} showGene />
            <Pager total={total} page={page} pages={pages} size={size} onPage={(p) => update({ page: String(p) })} onSize={(s) => update({ size: String(s) })} />
          </>
        ) : (
          <Empty title={t("没有符合条件的变异", "No variants match these filters")}>
            <p>
              {t(
                "在这个样本的变异记录中，没有满足这些筛选条件的行。注意：这里只列出 VCF 中有记录的变异，可评估区域之外的位点无法判断。",
                "No row in this sample's variant records meets these filters. Note: only variants with a record in the VCF are listed here; for sites outside the callable regions we cannot tell.",
              )}
            </p>
          </Empty>
        )
      ) : null}
    </div>
  );
}

function Pager({ total, page, pages, size, onPage, onSize }: { total: number; page: number; pages: number; size: number; onPage: (p: number) => void; onSize: (s: number) => void }) {
  const from = (page - 1) * size + 1;
  const to = Math.min(total, page * size);
  return (
    <nav className="pager" aria-label={t("分页", "Pages")}>
      <span className="muted">
        {t(
          <>
            第 {fmt.int(from)}–{fmt.int(to)} 行，共 {fmt.int(total)} 行
          </>,
          <>
            Rows {fmt.int(from)}–{fmt.int(to)} of {fmt.int(total)}
          </>,
        )}
      </span>
      <div className="pager-btns">
        <button type="button" className="btn btn-small" disabled={page <= 1} onClick={() => onPage(page - 1)}>
          {t("上一页", "Previous")}
        </button>
        <span className="pager-pos">
          {page} / {fmt.int(pages)}
        </span>
        <button type="button" className="btn btn-small" disabled={page >= pages} onClick={() => onPage(page + 1)}>
          {t("下一页", "Next")}
        </button>
        <label className="pager-size">
          <span className="sr-only">{t("每页行数", "Rows per page")}</span>
          <select value={size} onChange={(e) => onSize(Number(e.target.value))}>
            {SIZES.map((s) => (
              <option key={s} value={s}>
                {t(<>每页 {s} 行</>, <>{s} per page</>)}
              </option>
            ))}
          </select>
        </label>
      </div>
    </nav>
  );
}
