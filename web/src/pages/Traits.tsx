import { useEffect, useMemo, useState } from "react";
import { useLocation } from "react-router";
import { useApi, withQuery } from "../api/client";
import type { TableResponse } from "../api/types";
import { Icon } from "../components/Icon";
import { Term } from "../components/Term";
import { Collapsible, ErrorState, ExtLink, Loading, NotGenerated, PageHeader, Pill } from "../components/ui";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import { noteText } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

const REVEAL_KEY = "lg.traits.revealSensitive";

// Table `traits` (genomemo.traits.run): one row per entry of panels/traits.yaml, read through
// genotype_sites. Columns not listed in KNOWN are shown under "其他字段" so a schema change
// is visible instead of silently dropped.

type Row = {
  entry_id?: string;
  category?: string;
  category_title?: string | null;
  title?: string;
  gene?: string | null;
  rsids?: string[] | null;
  sites?: string | null;
  genotype?: string | null;
  diplotype?: string | null;
  status?: string;
  result_label?: string | null;
  explanation?: string | null;
  evidence?: string | null;
  effect_note?: string | null;
  population_note?: string | null;
  caveat?: string | null;
  sensitive?: boolean | null;
  confident?: boolean | null;
  notes?: string[] | null;
  pmids?: (number | string)[] | null;
  panel_version?: string | null;
  evaluated_at?: string | null;
  [k: string]: unknown;
};

const KNOWN = new Set([
  "entry_id", "category", "category_title", "title", "gene", "rsids", "sites", "genotype", "diplotype", "status",
  "result_label", "explanation", "evidence", "effect_note", "population_note", "caveat", "sensitive", "confident",
  "notes", "pmids", "panel_version", "evaluated_at", "sample",
]); // prettier-ignore

/** Result status (traits/evaluate.py docstring). `kind` drives the visual state. */
const STATUS: Record<string, { label: string; kind: "read" | "assumed" | "ambiguous" | "unreadable"; explain: string }> = {
  read: {
    label: t("已判读", "Read"),
    kind: "read",
    explain: t("基因型明确，按面板直接给出解读。", "The genotype is clear; the panel's reading is given directly."),
  },
  phase_assumed: {
    label: t("相位为推定", "Phase assumed"),
    kind: "assumed",
    explain: t(
      "有两个以上杂合位点，无法确定它们是否在同一条染色体上；只有一种已知单倍型组合与之相符，按它解读，其他排列需要罕见单倍型。",
      "There are two or more heterozygous sites, and whether they sit on the same chromosome cannot be told; only one known combination of haplotypes fits, so it is read that way; any other arrangement would need a rare haplotype.",
    ),
  },
  ambiguous: {
    label: t("多种可能", "Several possible"),
    kind: "ambiguous",
    explain: t(
      "几种已知单倍型组合都与基因型相符，无法确定是哪一种，因此不给出单一结论。",
      "Several known combinations of haplotypes fit the genotype and which one it is cannot be told, so no single conclusion is given.",
    ),
  },
  other_haplotype: {
    label: t("不符合已知单倍型", "Fits no known haplotype"),
    kind: "unreadable",
    explain: t("基因型不能由面板中列出的单倍型组成，无法判读。", "The genotype cannot be made up of the haplotypes the panel lists, so it cannot be read."),
  },
  unknown: {
    label: t("没有可信数据", "No reliable data"),
    kind: "unreadable",
    explain: t(
      "位点没有记录，也不在可评估区域内：不知道，而不是“正常”。",
      'The site has no record and is not inside the callable regions: unknown, not "normal".',
    ),
  },
  other_allele: {
    label: t("检测到其他等位基因", "Another allele found"),
    kind: "unreadable",
    explain: t(
      "位点上是面板未覆盖的另一种碱基，无法按面板判读。",
      "The site carries a different base that the panel does not cover, so it cannot be read by the panel.",
    ),
  },
  low_confidence: {
    label: t("检测质量不足", "Quality too low"),
    kind: "unreadable",
    explain: t(
      "有检测结果，但质量（GQ、深度、FILTER 或倍性）不足以判读。",
      "There is a call, but its quality (GQ, depth, FILTER or ploidy) is not good enough to read it.",
    ),
  },
};

function statusOf(s: string | undefined) {
  return (
    STATUS[s ?? ""] ?? {
      label: s ?? t("未知状态", "Unknown status"),
      kind: "unreadable" as const,
      explain: t("前端不认识这个状态值，按无法判读显示。", "The page does not recognise this status value and shows it as cannot be read."),
    }
  );
}

const EVIDENCE: Record<string, { label: string; level: number; explain: string }> = {
  strong: {
    label: t("强", "strong"),
    level: 3,
    explain: t(
      "机制明确，或在多项大型研究、多个人群中反复证实，效应大小清楚。",
      "The mechanism is clear, or it has been confirmed again and again in several large studies and several populations, with a clear effect size.",
    ),
  },
  moderate: {
    label: t("中", "moderate"),
    level: 2,
    explain: t(
      "有重复验证，但效应较小、主要来自单一人群，或与日常表现的联系较弱。",
      "It has been replicated, but the effect is small, comes mainly from a single population, or is only weakly linked to what shows in everyday life.",
    ),
  },
  limited: {
    label: t("有限", "limited"),
    level: 1,
    explain: t("来自少数或小型研究，结果不完全一致，仅供参考。", "From few or small studies whose results do not fully agree; for reference only."),
  },
};

/** One-line framing for categories where a reader could over-read a negative. */
const CATEGORY_NOTE: Record<string, string> = {
  hereditary: t(
    "这里只读取几个人群中较常见、研究较充分的位点，不是遗传病筛查：未携带这些位点不排除同一基因的其他变异。全基因组范围的筛查结果见“临床发现”。",
    'Only a few sites that are fairly common in populations and well studied are read here; this is not a screen for inherited disease: not carrying these sites does not rule out other variants in the same gene. The genome-wide screen is under "Clinical findings".',
  ),
  health: t(
    "这些都是效应有限的常见变异，会与生活方式和其他基因共同作用；不能据此判断是否患病。",
    "These are all common variants with limited effects that act together with lifestyle and other genes; they cannot be used to judge whether you have a disease.",
  ),
};

function Evidence({ value }: { value: string | null | undefined }) {
  if (!value) return null;
  const e = EVIDENCE[value.toLowerCase()];
  return (
    <span className={`evidence ev-${e?.level ?? 0}`} title={e ? t(`证据等级：${e.explain}`, `Evidence level: ${e.explain}`) : t("证据等级", "Evidence level")}>
      <span className="ev-bars" aria-hidden>
        {[1, 2, 3].map((i) => (
          <span key={i} className={e && i <= e.level ? "on" : ""} />
        ))}
      </span>
      {t(<>证据{e?.label ?? value}</>, <>{e?.label ?? value} evidence</>)}
    </span>
  );
}

/** "rs123: no record ..." -> "rs123：没有记录 ..." */
function traitNote(n: string): string {
  const m = n.match(/^(rs\d+):\s*(.+)$/);
  return m ? t(`${m[1]}：${noteText(m[2])}`, `${m[1]}: ${noteText(m[2])}`) : noteText(n);
}

export default function Traits() {
  const { sample } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<TableResponse<Row>>(withQuery(`/api/samples/${id}/table/traits`, { limit: 20000 }));
  // Sensitive entries stay hidden by default; "show all" is remembered in this browser only.
  const [revealAll, setRevealAllState] = useState<boolean>(() => {
    try {
      return localStorage.getItem(REVEAL_KEY) === "1";
    } catch {
      return false;
    }
  });
  const setRevealAll = (v: boolean) => {
    setRevealAllState(v);
    try {
      if (v) localStorage.setItem(REVEAL_KEY, "1");
      else localStorage.removeItem(REVEAL_KEY);
    } catch {
      /* storage unavailable: the choice lasts for this visit only */
    }
  };
  const [revealed, setRevealed] = useState<Set<string>>(new Set());
  const [onlyUnreadable, setOnlyUnreadable] = useState(false);

  // Links such as /traits#cat-health (from the report) land on that category once the data is in.
  const location = useLocation();
  useEffect(() => {
    if (!data || !location.hash) return;
    const el = document.getElementById(decodeURIComponent(location.hash.slice(1)));
    if (el) requestAnimationFrame(() => el.scrollIntoView({ block: "start" }));
  }, [location.hash, data]);

  const rows = useMemo(() => data?.rows ?? [], [data]);
  // Categories in the order the panel lists them (first appearance in the table).
  const groups = useMemo(() => {
    const g = new Map<string, { title: string; items: Row[] }>();
    for (const r of rows) {
      const key = r.category ?? "other";
      const e = g.get(key) ?? { title: r.category_title || r.category || t("未分类", "Uncategorised"), items: [] };
      e.items.push(r);
      g.set(key, e);
    }
    return [...g.entries()];
  }, [rows]);

  const counts = useMemo(() => {
    const c = { read: 0, assumed: 0, ambiguous: 0, unreadable: 0 };
    for (const r of rows) c[statusOf(r.status).kind]++;
    return c;
  }, [rows]);
  const nSensitive = rows.filter((r) => r.sensitive).length;

  const header = (
    <PageHeader
      title={t("性状与常见位点", "Traits and common variants")}
      lead={t(
        "外貌、代谢、感官以及几个研究充分的常见变异。多数性状由许多基因和环境共同决定，单个位点只能解释一部分；结果供了解，不用于诊断。",
        "Appearance, metabolism, the senses and a few well-studied common variants. Most traits are shaped by many genes and the environment together, and a single site explains only part of them; the results are for your information, not for diagnosis.",
      )}
    />
  );

  if (loading) return <div className="page">{header}<Loading rows={5} /></div>;
  if (error?.isMissingTable)
    return (
      <div className="page">
        {header}
        <NotGenerated what={t("性状结果", "Trait results")} command={`uv run genomemo traits run ${id}`} onRecheck={reload} />
      </div>
    );
  if (error) return <div className="page">{header}<ErrorState error={error} onRetry={reload} /></div>;
  if (!data) return null;
  if (!rows.length)
    return (
      <div className="page">
        {header}
        <NotGenerated what={t(`${id} 的性状结果`, `Trait results for ${id}`)} command={`uv run genomemo traits run ${id}`} onRecheck={reload} />
      </div>
    );

  const extraCols = data.columns.filter((c) => !KNOWN.has(c));
  const version = rows.find((r) => r.panel_version)?.panel_version;
  const evaluated = rows.find((r) => r.evaluated_at)?.evaluated_at;
  const toggle = (key: string, on: boolean) => {
    const n = new Set(revealed);
    if (on) n.add(key);
    else n.delete(key);
    setRevealed(n);
  };

  return (
    <div className="page">
      {header}
      <p className="meta-line">
        {t(
          <>
            面板版本 {version ?? "未知"}
            {evaluated ? ` · 评估于 ${fmt.date(evaluated)}` : ""} · 共 {rows.length} 项
            {data.total > rows.length ? `（只显示前 ${rows.length} / ${data.total} 项）` : ""}
          </>,
          <>
            Panel version {version ?? "unknown"}
            {evaluated ? ` · evaluated on ${fmt.date(evaluated)}` : ""} · {rows.length} {rows.length === 1 ? "entry" : "entries"}
            {data.total > rows.length ? ` (showing only the first ${rows.length} of ${data.total})` : ""}
          </>,
        )}
      </p>

      <div className="trait-summary" role="group" aria-label={t("判读状态统计", "Reading status counts")}>
        <span className="trait-sum-item">
          {t(
            <>
              <strong>{counts.read}</strong> 项已判读
            </>,
            <>
              <strong>{counts.read}</strong> read
            </>,
          )}
        </span>
        {counts.assumed ? (
          <span className="trait-sum-item is-uncertain" title={STATUS.phase_assumed.explain}>
            <Icon name="help" size={14} />
            {t(
              <>
                <strong>{counts.assumed}</strong> 项<Term k="phase">相位</Term>为推定
              </>,
              <>
                <strong>{counts.assumed}</strong> with <Term k="phase">phase</Term> assumed
              </>,
            )}
          </span>
        ) : null}
        {counts.ambiguous ? (
          <span className="trait-sum-item is-uncertain" title={STATUS.ambiguous.explain}>
            <Icon name="help" size={14} />
            {t(
              <>
                <strong>{counts.ambiguous}</strong> 项有多种可能
              </>,
              <>
                <strong>{counts.ambiguous}</strong> with several possibilities
              </>,
            )}
          </span>
        ) : null}
        {counts.unreadable ? (
          <button
            type="button"
            className={`trait-sum-item is-unknown ${onlyUnreadable ? "is-on" : ""}`}
            aria-pressed={onlyUnreadable}
            onClick={() => setOnlyUnreadable(!onlyUnreadable)}
            title={t("点击只看无法判读的条目", "Click to show only the entries that cannot be read")}
          >
            <Icon name="unknown" size={14} />
            {t(
              <>
                <strong>{counts.unreadable}</strong> 项无法判读
              </>,
              <>
                <strong>{counts.unreadable}</strong> cannot be read
              </>,
            )}
          </button>
        ) : null}
        <span className="spacer" />
        {nSensitive ? (
          <button type="button" className="btn btn-small" onClick={() => setRevealAll(!revealAll)} aria-pressed={revealAll}>
            <Icon name={revealAll ? "eyeOff" : "eye"} />
            {revealAll
              ? t("重新隐藏敏感条目", "Hide sensitive entries again")
              : t(`显示全部 ${nSensitive} 个敏感条目`, `Show all ${nSensitive} sensitive ${nSensitive === 1 ? "entry" : "entries"}`)}
          </button>
        ) : null}
      </div>
      {nSensitive && !revealAll ? (
        <p className="callout callout-neutral">
          <Icon name="eyeOff" />
          <span>
            {t(
              <>
                有 {nSensitive} 个条目涉及疾病风险等敏感信息，结果默认隐藏。是否查看由你决定；点“显示全部”后这个浏览器会记住你的选择，之后也可以再隐藏。
              </>,
              <>
                {nSensitive} {nSensitive === 1 ? "entry involves" : "entries involve"} sensitive information such as disease risk, so
                the results are hidden by default. Whether to see them is up to you; after you click "Show all", this browser
                remembers your choice, and you can hide them again later.
              </>,
            )}
          </span>
        </p>
      ) : null}

      <nav className="chip-row trait-nav" aria-label={t("性状分类", "Trait categories")}>
        {groups.map(([key, g]) => (
          <a key={key} href={`#cat-${key}`} className="chip">
            {g.title} <span className="muted">{g.items.length}</span>
          </a>
        ))}
      </nav>

      {groups.map(([key, g]) => {
        const items = onlyUnreadable ? g.items.filter((r) => statusOf(r.status).kind === "unreadable") : g.items;
        if (!items.length) return null;
        return (
          <section key={key} id={`cat-${key}`} className="section trait-cat" aria-labelledby={`cat-h-${key}`}>
            <div className="section-head">
              <h2 id={`cat-h-${key}`}>
                {g.title} <span className="muted">{t(<>（{items.length}）</>, <>({items.length})</>)}</span>
              </h2>
            </div>
            {CATEGORY_NOTE[key] ? <p className="section-sub">{CATEGORY_NOTE[key]}</p> : null}
            <div className="trait-grid">
              {items.map((r, i) => {
                const k = r.entry_id ?? `${key}-${i}`;
                const hidden = !!r.sensitive && !revealAll && !revealed.has(k);
                return (
                  <TraitCard
                    key={k}
                    row={r}
                    extraCols={extraCols}
                    hidden={hidden}
                    canHide={!!r.sensitive && !revealAll}
                    onReveal={() => toggle(k, true)}
                    onHide={() => toggle(k, false)}
                  />
                );
              })}
            </div>
          </section>
        );
      })}
    </div>
  );
}

function TraitCard({
  row: r,
  extraCols,
  hidden,
  canHide,
  onReveal,
  onHide,
}: {
  row: Row;
  extraCols: string[];
  hidden: boolean;
  canHide: boolean;
  onReveal: () => void;
  onHide: () => void;
}) {
  const st = statusOf(r.status);
  const title = r.title ?? r.entry_id ?? t("（未命名条目）", "(unnamed entry)");
  const genes = (r.gene ?? "").split(/\s*[/,;]\s*/).filter(Boolean);
  const rsids = r.rsids ?? [];
  const siteLabels = new Map(
    (r.sites ?? "")
      .split(/;\s*/)
      .map((s) => s.trim().split(/\s+/))
      .filter((p) => p.length > 1)
      .map((p) => [p[0], p.slice(1).join(" ")]),
  );
  // "./." is the evaluator's no-call marker; the status block already says why.
  const genoParts = (r.genotype ?? "").split(/\s*·\s*/).filter((g) => g && !/^(\S+\s)?\.\/\.$/.test(g));
  const notes = (r.notes ?? []).filter(Boolean);
  const extras = extraCols.filter((c) => r[c] !== null && r[c] !== undefined && r[c] !== "");

  if (hidden)
    return (
      <article className="trait-card is-hidden">
        <header className="trait-head">
          <h3>{title}</h3>
          <Pill tone="neutral">
            <Icon name="eyeOff" size={12} /> {t("敏感", "Sensitive")}
          </Pill>
        </header>
        <p className="muted small">
          {t(
            "结果已隐藏。这个条目涉及疾病风险等敏感信息，基因型和解读都未显示。",
            "Result hidden. This entry involves sensitive information such as disease risk; neither the genotype nor the reading is shown.",
          )}
        </p>
        <div>
          <button type="button" className="btn btn-small" onClick={onReveal}>
            <Icon name="eye" /> {t("显示结果", "Show result")}
          </button>
        </div>
      </article>
    );

  const unreadable = st.kind === "unreadable";
  const uncertain = st.kind === "assumed" || st.kind === "ambiguous";

  return (
    <article className={`trait-card ${unreadable ? "is-unreadable" : ""} ${uncertain ? "is-uncertain" : ""}`}>
      <header className="trait-head">
        <h3>{title}</h3>
        <Evidence value={r.evidence} />
        {r.sensitive ? (
          <span className="trait-sens">
            <Pill tone="neutral">{t("敏感", "Sensitive")}</Pill>
            {canHide ? (
              <button type="button" className="link-btn" onClick={onHide}>
                {t("隐藏", "Hide")}
              </button>
            ) : null}
          </span>
        ) : null}
      </header>

      {unreadable ? (
        <div className="trait-unreadable">
          <Icon name="unknown" size={18} />
          <div>
            <strong>{t(<>无法判读：{st.label}</>, <>Cannot be read: {st.label}</>)}</strong>
            <p>{r.explanation || st.explain}</p>
            <p className="muted small">{t("这表示“不知道”，不表示“正常”或“未携带”。", 'This means "don\'t know", not "normal" or "not carried".')}</p>
          </div>
        </div>
      ) : (
        <>
          <div className="trait-result">
            {uncertain ? <Icon name="help" size={18} className="trait-unc-icon" label={st.label} /> : null}
            <span className="trait-result-text">{r.result_label ?? <span className="muted">{t("无结果文字", "No result text")}</span>}</span>
          </div>
          {uncertain ? (
            <p className="trait-uncertain small">
              <Pill tone="uncertain">{st.label}</Pill> {st.explain}
            </p>
          ) : null}
          {r.confident === false ? (
            <p className="small">
              <Pill tone="uncertain">{t("低可信度", "Low confidence")}</Pill>{" "}
              {t("这个结果的可信度较低，见下方说明。", "This result is less reliable; see the notes below.")}
            </p>
          ) : null}
          {r.explanation ? <p className="trait-explain">{r.explanation}</p> : null}
        </>
      )}

      {genoParts.length || r.diplotype ? (
        <dl className="trait-geno small">
          {genoParts.length ? (
            <div>
              <dt>{t("基因型", "Genotype")}</dt>
              <dd>
                {genoParts.map((g, i) => (
                  <span key={i} className="mono geno-chip">
                    {g}
                  </span>
                ))}
              </dd>
            </div>
          ) : null}
          {r.diplotype ? (
            <div>
              <dt>{t("单倍型组合", "Haplotype combination")}</dt>
              <dd className="mono">{r.diplotype}</dd>
            </div>
          ) : null}
        </dl>
      ) : null}

      {r.caveat ? (
        <p className="trait-caveat small">
          <Icon name="alert" size={13} />
          <span>{r.caveat}</span>
        </p>
      ) : null}
      {notes.length ? (
        <ul className="trait-notes small">
          {notes.map((n, i) => (
            <li key={i} title={n}>
              {traitNote(n)}
            </li>
          ))}
        </ul>
      ) : null}

      {r.effect_note || r.population_note ? (
        <Collapsible level={4} summary={t("研究证据与人群频率", "Research evidence and population frequency")} className="trait-more">
          {r.effect_note ? (
            <div className="trait-more-block">
              <div className="label">{t("效应与研究", "Effect and studies")}</div>
              <p>{r.effect_note}</p>
            </div>
          ) : null}
          {r.population_note ? (
            <div className="trait-more-block">
              <div className="label">{t("人群频率", "Population frequency")}</div>
              <p>{r.population_note}</p>
            </div>
          ) : null}
        </Collapsible>
      ) : null}

      <div className="trait-ids small">
        {genes.map((g) =>
          /^[A-Z0-9-]+$/.test(g) ? (
            <SLink key={g} className="mono" to={`/gene/${encodeURIComponent(g)}`}>
              {g}
            </SLink>
          ) : (
            <span key={g} className="mono">
              {g}
            </span>
          ),
        )}
        {rsids.map((s) => (
          <SLink key={s} className="mono" to={`/variant?rsid=${encodeURIComponent(s)}`} title={siteLabels.get(s) ? t(`${s} · ${siteLabels.get(s)}（GRCh38）`, `${s} · ${siteLabels.get(s)} (GRCh38)`) : s}>
            {s}
          </SLink>
        ))}
      </div>
      {r.pmids?.length ? (
        <div className="trait-sources small">
          <span className="label">{t("文献", "References")}</span>
          {r.pmids.map((p) => (
            <ExtLink key={String(p)} href={`https://pubmed.ncbi.nlm.nih.gov/${p}/`}>
              PMID {p}
            </ExtLink>
          ))}
        </div>
      ) : null}
      {extras.length ? (
        <details className="trait-extra">
          <summary>{t("其他字段", "Other fields")}</summary>
          <dl className="kv kv-tight">
            {extras.map((c) => (
              <div key={c} className="kv-row">
                <dt className="mono">{c}</dt>
                <dd>{Array.isArray(r[c]) ? (r[c] as unknown[]).join(t("、", ", ")) : typeof r[c] === "object" ? JSON.stringify(r[c]) : String(r[c])}</dd>
              </div>
            ))}
          </dl>
        </details>
      ) : null}
    </article>
  );
}
