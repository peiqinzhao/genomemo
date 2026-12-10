import { useEffect, useState, type FormEvent } from "react";
import { useSearchParams } from "react-router";
import { useApi, withQuery } from "../api/client";
import type { SiteGenotype, VariantLookup as Lookup } from "../api/types";
import { ClinvarEntry } from "../components/clinvar";
import { FrequencyTable } from "../components/Frequency";
import { Icon } from "../components/Icon";
import { Collapsible, Empty, ErrorState, GenotypeGlyph, Loading, PageHeader, Pill, Section, VariantLinks } from "../components/ui";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import { aaShort, csqLabel, GENOTYPE_STATUS, impactLabel, noteText, statusInfo } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

type Mode = "rsid" | "coord";

/** "chr12:111803962 G>A", "12-111803962-G-A", "chr12 111803962 G A" -> parts. */
function parseLocus(text: string): { chrom: string; pos: string; ref: string; alt: string } | null {
  const m = text.trim().match(/^(chr)?([0-9]{1,2}|X|Y|M|MT)[\s:_-]+([0-9,]+)[\s:_-]+([ACGTNacgtn]+)[\s:>/_-]+([ACGTNacgtn]+)$/i);
  if (!m) return null;
  const c = m[2].toUpperCase();
  return { chrom: `chr${c === "MT" ? "M" : c}`, pos: m[3].replace(/,/g, ""), ref: m[4].toUpperCase(), alt: m[5].toUpperCase() };
}

const VIA: Record<string, string> = {
  ensembl: t("rsID 经 Ensembl REST 定位到 GRCh38（只发送了公开的 rsID）", "rsID placed on GRCh38 through Ensembl REST (only the public rsID was sent)"),
  clinvar: t("rsID 经本地 ClinVar 定位", "rsID placed through the local ClinVar copy"),
  cache: t("rsID 经本地缓存定位", "rsID placed through the local cache"),
  coordinates: t("按坐标查询（已按参考基因组标准化）", "Looked up by coordinates (normalised against the reference genome)"),
};

function viaText(v: string): string {
  if (VIA[v]) return VIA[v];
  if (v.startsWith("clinvar"))
    return t(
      `rsID 经本地 ClinVar 定位${/fail/i.test(v) ? "（Ensembl 查询失败，已回退）" : ""}`,
      `rsID placed through the local ClinVar copy${/fail/i.test(v) ? " (the Ensembl lookup failed; fell back to it)" : ""}`,
    );
  return v;
}

export default function VariantLookup() {
  const { sample } = useSample();
  const id = sample!.id;
  const [params, setParams] = useSearchParams();
  const rsid = params.get("rsid") ?? "";
  const chrom = params.get("chrom") ?? "";
  const pos = params.get("pos") ?? "";
  const ref = params.get("ref") ?? "";
  const alt = params.get("alt") ?? "";
  const hasCoord = Boolean(chrom && pos && ref && alt);

  const [mode, setMode] = useState<Mode>(hasCoord && !rsid ? "coord" : "rsid");
  const [rsInput, setRsInput] = useState(rsid);
  const [coord, setCoord] = useState({ chrom, pos, ref, alt });
  const [formError, setFormError] = useState<string | null>(null);

  // Keep the form in step with the URL (back/forward, links from other pages).
  useEffect(() => {
    setRsInput(rsid);
    setCoord({ chrom, pos, ref, alt });
    if (rsid) setMode("rsid");
    else if (chrom) setMode("coord");
  }, [rsid, chrom, pos, ref, alt]);

  const path = rsid
    ? withQuery(`/api/samples/${id}/variant`, { rsid })
    : hasCoord
      ? withQuery(`/api/samples/${id}/variant`, { chrom, pos, ref, alt })
      : null;
  const { data, error, loading, reload } = useApi<Lookup>(path);

  const submit = (e: FormEvent) => {
    e.preventDefault();
    setFormError(null);
    const next = new URLSearchParams();
    next.set("s", id);
    if (mode === "rsid") {
      const v = rsInput.trim().toLowerCase();
      const parsed = parseLocus(rsInput);
      if (parsed) {
        Object.entries(parsed).forEach(([k, val]) => next.set(k, val));
      } else if (/^rs\d+$/.test(v)) {
        next.set("rsid", v);
      } else {
        setFormError(
          t(
            "rsID 的格式是 rs 加数字，例如 rs671。也可以直接粘贴坐标，例如 chr12:111803962 G>A。",
            "An rsID is rs followed by digits, for example rs671. You can also paste coordinates directly, for example chr12:111803962 G>A.",
          ),
        );
        return;
      }
    } else {
      const c = coord.chrom.trim().replace(/^chr/i, "");
      if (!/^([0-9]{1,2}|X|Y|M|MT)$/i.test(c)) return setFormError(t("染色体应为 1–22、X、Y 或 M。", "The chromosome should be 1–22, X, Y or M."));
      if (!/^\d+$/.test(coord.pos.replace(/,/g, ""))) return setFormError(t("位置应为正整数（GRCh38，1 起始）。", "The position should be a positive whole number (GRCh38, 1-based)."));
      if (!/^[ACGTN]+$/i.test(coord.ref) || !/^[ACGTN]+$/i.test(coord.alt)) return setFormError(t("参考与替代碱基只能包含 A、C、G、T、N。", "The reference and alternative bases may contain only A, C, G, T and N."));
      next.set("chrom", `chr${c.toUpperCase() === "MT" ? "M" : c.toUpperCase()}`);
      next.set("pos", coord.pos.replace(/,/g, ""));
      next.set("ref", coord.ref.toUpperCase());
      next.set("alt", coord.alt.toUpperCase());
    }
    setParams(next);
  };

  return (
    <div className="page">
      <PageHeader
        title={t("位点查询", "Site lookup")}
        lead={t(
          "查看这个样本在某个位点上的基因型。没有变异记录时，会根据可评估区域区分“与参考相同”和“无法判断”，而不是一律当作正常。",
          "See this sample's genotype at one site. Where there is no variant record, the callable regions decide between “same as the reference” and “cannot tell”, instead of treating every such site as normal.",
        )}
      />

      <form className="lookup-form card" onSubmit={submit} noValidate>
        <div className="seg-control" role="tablist" aria-label={t("查询方式", "Lookup method")}>
          <button type="button" role="tab" aria-selected={mode === "rsid"} className={mode === "rsid" ? "is-on" : ""} onClick={() => setMode("rsid")}>
            {t("按 rsID", "By rsID")}
          </button>
          <button type="button" role="tab" aria-selected={mode === "coord"} className={mode === "coord" ? "is-on" : ""} onClick={() => setMode("coord")}>
            {t("按坐标（GRCh38）", "By coordinates (GRCh38)")}
          </button>
        </div>
        {mode === "rsid" ? (
          <div className="form-row">
            <label className="field grow">
              <span>rsID</span>
              <input value={rsInput} onChange={(e) => setRsInput(e.target.value)} placeholder={t("例如 rs671；也可粘贴 chr12:111803962 G>A", "e.g. rs671; or paste chr12:111803962 G>A")} spellCheck={false} autoComplete="off" />
            </label>
            <button className="btn btn-primary" type="submit">
              <Icon name="search" /> {t("查询", "Look up")}
            </button>
          </div>
        ) : (
          <div className="form-row">
            <label className="field w-chrom">
              <span>{t("染色体", "Chromosome")}</span>
              <input
                value={coord.chrom}
                onChange={(e) => setCoord({ ...coord, chrom: e.target.value })}
                onPaste={(e) => {
                  const p = parseLocus(e.clipboardData.getData("text"));
                  if (p) {
                    e.preventDefault();
                    setCoord(p);
                  }
                }}
                placeholder="chr12"
                spellCheck={false}
                autoComplete="off"
              />
            </label>
            <label className="field w-pos">
              <span>{t("位置", "Position")}</span>
              <input value={coord.pos} onChange={(e) => setCoord({ ...coord, pos: e.target.value })} placeholder="111803962" inputMode="numeric" autoComplete="off" />
            </label>
            <label className="field w-allele">
              <span>{t("参考碱基", "Reference base")}</span>
              <input value={coord.ref} onChange={(e) => setCoord({ ...coord, ref: e.target.value })} placeholder="G" spellCheck={false} autoComplete="off" />
            </label>
            <label className="field w-allele">
              <span>{t("替代碱基", "Alternative base")}</span>
              <input value={coord.alt} onChange={(e) => setCoord({ ...coord, alt: e.target.value })} placeholder="A" spellCheck={false} autoComplete="off" />
            </label>
            <button className="btn btn-primary" type="submit">
              <Icon name="search" /> {t("查询", "Look up")}
            </button>
          </div>
        )}
        {formError ? (
          <p className="form-error" role="alert">
            {formError}
          </p>
        ) : (
          <p className="form-hint">
            {mode === "rsid"
              ? t(
                  "rsID 会发送给 Ensembl 以获取 GRCh38 坐标（只发送这个公开编号，不含任何基因型）。",
                  "The rsID is sent to Ensembl to get its GRCh38 coordinates (only this public identifier is sent, no genotype).",
                )
              : t(
                  "坐标为 GRCh38、1 起始，正链碱基。插入/缺失会先按参考基因组左对齐。可以把整段坐标粘贴到“染色体”框中。",
                  "Coordinates are GRCh38, 1-based, plus-strand bases. Insertions/deletions are first left-aligned against the reference genome. You can paste a whole coordinate string into the “Chromosome” box.",
                )}
          </p>
        )}
        <div className="examples small">
          {t("示例：", "Examples:")}
          {["rs671", "rs1229984", "rs429358", "rs3892097"].map((x) => (
            <SLink key={x} to={`/variant?rsid=${x}`} className="mono">
              {x}
            </SLink>
          ))}
        </div>
      </form>

      {!path ? <StatusLegend /> : null}
      {loading ? <Loading rows={4} label={t("正在查询（rsID 可能需要联网定位，稍候）…", "Looking up (an rsID may need an online lookup to be placed; please wait)…")} /> : null}
      {error ? (
        error.status === 404 || error.status === 400 ? (
          <Empty title={error.status === 404 ? t("找不到这个位点", "Site not found") : t("无法查询", "Could not look this up")} icon="alert">
            <p>{explainError(error.detail)}</p>
          </Empty>
        ) : (
          <ErrorState error={error} onRetry={reload} />
        )
      ) : null}
      {data ? <Results data={data} query={rsid || `${chrom}:${pos} ${ref}>${alt}`} /> : null}
    </div>
  );
}

function explainError(detail: string): string {
  if (/no GRCh38 mapping/i.test(detail))
    return t(
      `${detail}。这个 rsID 在 Ensembl 和本地 ClinVar 中都找不到 GRCh38 坐标（可能已合并、撤销，或输入有误）。`,
      `${detail}. Neither Ensembl nor the local ClinVar copy has GRCh38 coordinates for this rsID (it may have been merged or withdrawn, or mistyped).`,
    );
  if (/Reference allele mismatch|do not match the GRCh38 reference/i.test(detail))
    return t(
      `${detail}。输入的参考碱基与 GRCh38 不一致：请确认坐标是 GRCh38（不是 hg19），并且碱基是正链。`,
      `${detail}. The reference base you entered does not match GRCh38: check that the coordinates are GRCh38 (not hg19) and that the bases are on the plus strand.`,
    );
  if (/Not an rsID/i.test(detail)) return t(`${detail}。rsID 的格式是 rs 加数字。`, `${detail}. An rsID is rs followed by digits.`);
  return detail;
}

function StatusLegend() {
  const order = ["hom_ref", "het", "hom", "het_alt", "hemi", "other_allele", "unknown"];
  return (
    <Section title={t("结果可能是什么", "What the result can be")} sub={t("每个位点会得到下面七种状态之一。", "Each site gets one of the seven states below.")}>
      <ul className="status-legend">
        {order.map((s) => {
          const info = GENOTYPE_STATUS[s];
          return (
            <li key={s} className={`status-${info.kind}`}>
              <GenotypeGlyph status={s} size={14} />
              <div>
                <strong>{info.label}</strong> <span className="mono muted small">{s}</span>
                <p>{info.explain}</p>
              </div>
            </li>
          );
        })}
      </ul>
    </Section>
  );
}

function Results({ data, query }: { data: Lookup; query: string }) {
  const n = data.genotypes.length;
  return (
    <div className="results">
      <p className="meta-line">
        {viaText(data.resolved_via)}
        {n > 1
          ? t(`。${query} 在这个位置有 ${n} 种替代等位基因，分别判定如下。`, `. ${query} has ${n} alternative alleles at this position; each is judged below.`)
          : t("。", ".")}
      </p>
      {data.genotypes.map((g) => (
        <GenotypeCard key={`${g.chrom}-${g.pos}-${g.ref}-${g.alt}`} g={g} />
      ))}
    </div>
  );
}

function GenotypeCard({ g }: { g: SiteGenotype }) {
  const info = statusInfo(g.status);
  const genes = [...new Set([...g.clinvar.map((c) => c.gene), ...g.consequences.map((c) => c.gene)].filter(Boolean))] as string[];
  const rsid = g.clinvar.find((c) => c.rsid)?.rsid ?? (g.site_id?.startsWith("rs") ? g.site_id : null);
  const variationId = g.clinvar[0]?.variation_id ?? null;

  return (
    <article className={`gt-card status-${info.kind}`}>
      <header className="gt-card-head">
        <div className="gt-status">
          <span className="gt-status-icon">
            {info.kind === "unknown" ? <Icon name="unknown" size={28} /> : info.kind === "ref" ? <Icon name="equal" size={28} /> : <GenotypeGlyph status={g.status} size={18} />}
          </span>
          <div>
            <div className="gt-status-label">
              {info.label} <span className="mono muted small">{g.status}</span>
            </div>
            <div className="gt-status-sub">
              {g.genotype ? <span className="gt-genotype mono">{g.genotype}</span> : <span className="gt-genotype unknown-text">{t("基因型未知", "Genotype unknown")}</span>}
              <span className="mono">{fmt.variantLabel(g)}</span>
              {rsid ? <span className="mono muted">{rsid}</span> : null}
            </div>
          </div>
        </div>
        <div className="gt-confidence">
          {g.confident ? (
            <Pill tone="neutral">
              <Icon name="equal" size={12} /> {t("结果可信", "Reliable result")}
            </Pill>
          ) : g.status === "unknown" ? (
            <Pill tone="unknown">
              <Icon name="unknown" size={12} /> {t("无法判断", "Cannot tell")}
            </Pill>
          ) : (
            <Pill tone="uncertain">
              <Icon name="unknown" size={12} /> {t("低可信度", "Low confidence")}
            </Pill>
          )}
        </div>
      </header>

      <p className="gt-explain">{info.explain}</p>
      {g.notes.length ? (
        <ul className="gt-notes">
          {g.notes.map((n, i) => (
            <li key={i} title={n}>
              <Icon name="alert" size={14} /> {noteText(n)}
            </li>
          ))}
        </ul>
      ) : null}

      {g.tract ? (
        <p className="callout callout-neutral">
          <Icon name="alert" size={14} />
          <span>{g.tract.text}</span>
        </p>
      ) : null}

      <dl className="kv kv-inline">
        <div className="kv-row">
          <dt>{t("可评估区域", "Callable regions")}</dt>
          <dd>{g.in_callable === null ? t("无区域信息", "No region data") : g.in_callable ? t("在区域内", "Inside the regions") : t("在区域外", "Outside the regions")}</dd>
        </div>
        {g.gt ? (
          <div className="kv-row">
            <dt>{t("VCF 基因型", "VCF genotype")}</dt>
            <dd className="mono">
              {g.gt}
              {g.phased ? t("（已定相）", " (phased)") : ""}
            </dd>
          </div>
        ) : null}
        {g.dp !== null ? (
          <div className="kv-row">
            <dt>{t("测序深度 DP", "Read depth DP")}</dt>
            <dd>{g.dp}</dd>
          </div>
        ) : null}
        {g.gq !== null ? (
          <div className="kv-row">
            <dt>{t("基因型质量 GQ", "Genotype quality GQ")}</dt>
            <dd>{g.gq}</dd>
          </div>
        ) : null}
        {g.vaf !== null ? (
          <div className="kv-row">
            <dt>{t("变异等位基因比例", "Variant allele fraction")}</dt>
            <dd>{fmt.vaf(g.vaf)}</dd>
          </div>
        ) : null}
        {g.filter ? (
          <div className="kv-row">
            <dt>FILTER</dt>
            <dd className={g.filter === "PASS" ? "" : "q-bad"}>{g.filter}</dd>
          </div>
        ) : null}
        {g.overlapping ? (
          <div className="kv-row">
            <dt>{t("重叠的记录", "Overlapping records")}</dt>
            <dd className="mono small">{g.overlapping}</dd>
          </div>
        ) : null}
      </dl>

      <div className="gt-sections">
        <div>
          <h3 className="h4">ClinVar</h3>
          {g.clinvar.length ? g.clinvar.map((c, i) => <ClinvarEntry key={i} c={c} />) : <p className="muted">{t("ClinVar 中没有这个等位基因的记录。", "ClinVar has no record of this allele.")}</p>}
        </div>
        <div>
          <h3 className="h4">{t("对基因的影响", "Effect on genes")}</h3>
          {g.consequences.length ? (
            <ul className="csq-list">
              {g.consequences.map((c, i) => (
                <li key={i}>
                  {c.gene ? (
                    <SLink to={`/gene/${encodeURIComponent(c.gene)}`} className="mono strong">
                      {c.gene}
                    </SLink>
                  ) : null}{" "}
                  {csqLabel(c.consequence)}
                  {c.impact ? <span className={`impact-dot impact-${c.impact}`}>{t(<> {impactLabel(c.impact)}影响</>, <> {impactLabel(c.impact)} impact</>)}</span> : null}
                  {aaShort(c.aa_change) ? (
                    <span className="mono" title={c.aa_change ?? undefined}>
                      {" "}
                      {aaShort(c.aa_change)}
                    </span>
                  ) : null}
                  {c.transcript_id ? <span className="mono muted small"> {c.transcript_id}</span> : null}
                </li>
              ))}
            </ul>
          ) : (
            <p className="muted">
              {g.consequences_computed === false
                ? t(
                    "未计算：变异后果只对样本实际携带的等位基因做了注释，而这个等位基因没有被携带。它的功能后果请看 ClinVar 记录。",
                    "Not computed: consequences were annotated only for alleles the sample actually carries, and this allele is not carried. For its functional consequence, see the ClinVar record.",
                  )
                : t(
                    "不在任何基因的典型转录本范围内（基因间区，或只落在其他转录本上）。",
                    "Not within any gene's canonical transcript (between genes, or only on other transcripts).",
                  )}
            </p>
          )}
        </div>
      </div>

      {"frequency" in g ? (
        <Collapsible summary={t("人群频率", "Population frequency")} defaultOpen={Boolean(g.frequency)}>
          {g.frequency ? <FrequencyTable freq={g.frequency} /> : <p className="muted">{t("频率数据库中没有这个等位基因：可能确实罕见，也可能该位置未被覆盖。", "The frequency databases do not hold this allele: it may really be rare, or the position may not be covered.")}</p>}
        </Collapsible>
      ) : null}

      <footer className="gt-foot">
        <VariantLinks v={{ ...g, rsid, variation_id: variationId }} />
        {genes.map((x) => (
          <SLink key={x} to={`/gene/${encodeURIComponent(x)}`}>
            {t(<>{x} 基因页</>, <>{x} gene page</>)}
          </SLink>
        ))}
      </footer>
    </article>
  );
}
