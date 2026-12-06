import { useEffect, useMemo, useState } from "react";
import { useLocation } from "react-router";
import { useApi, withQuery } from "../api/client";
import type { TableResponse } from "../api/types";
import { Icon } from "../components/Icon";
import { Term } from "../components/Term";
import { Collapsible, ErrorState, ExtLink, Loading, NotGenerated, PageHeader, Pill } from "../components/ui";
import * as fmt from "../lib/format";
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
  read: { label: "已判读", kind: "read", explain: "基因型明确，按面板直接给出解读。" },
  phase_assumed: {
    label: "相位为推定",
    kind: "assumed",
    explain: "有两个以上杂合位点，无法确定它们是否在同一条染色体上；只有一种已知单倍型组合与之相符，按它解读，其他排列需要罕见单倍型。",
  },
  ambiguous: {
    label: "多种可能",
    kind: "ambiguous",
    explain: "几种已知单倍型组合都与基因型相符，无法确定是哪一种，因此不给出单一结论。",
  },
  other_haplotype: { label: "不符合已知单倍型", kind: "unreadable", explain: "基因型不能由面板中列出的单倍型组成，无法判读。" },
  unknown: { label: "没有可信数据", kind: "unreadable", explain: "位点没有记录，也不在可评估区域内：不知道，而不是“正常”。" },
  other_allele: { label: "检测到其他等位基因", kind: "unreadable", explain: "位点上是面板未覆盖的另一种碱基，无法按面板判读。" },
  low_confidence: { label: "检测质量不足", kind: "unreadable", explain: "有检测结果，但质量（GQ、深度、FILTER 或倍性）不足以判读。" },
};

function statusOf(s: string | undefined) {
  return STATUS[s ?? ""] ?? { label: s ?? "未知状态", kind: "unreadable" as const, explain: "前端不认识这个状态值，按无法判读显示。" };
}

const EVIDENCE: Record<string, { label: string; level: number; explain: string }> = {
  strong: { label: "强", level: 3, explain: "机制明确，或在多项大型研究、多个人群中反复证实，效应大小清楚。" },
  moderate: { label: "中", level: 2, explain: "有重复验证，但效应较小、主要来自单一人群，或与日常表现的联系较弱。" },
  limited: { label: "有限", level: 1, explain: "来自少数或小型研究，结果不完全一致，仅供参考。" },
};

/** One-line framing for categories where a reader could over-read a negative. */
const CATEGORY_NOTE: Record<string, string> = {
  hereditary:
    "这里只读取几个人群中较常见、研究较充分的位点，不是遗传病筛查：未携带这些位点不排除同一基因的其他变异。全基因组范围的筛查结果见“临床发现”。",
  health: "这些都是效应有限的常见变异，会与生活方式和其他基因共同作用；不能据此判断是否患病。",
};

function Evidence({ value }: { value: string | null | undefined }) {
  if (!value) return null;
  const e = EVIDENCE[value.toLowerCase()];
  return (
    <span className={`evidence ev-${e?.level ?? 0}`} title={e ? `证据等级：${e.explain}` : "证据等级"}>
      <span className="ev-bars" aria-hidden>
        {[1, 2, 3].map((i) => (
          <span key={i} className={e && i <= e.level ? "on" : ""} />
        ))}
      </span>
      证据{e?.label ?? value}
    </span>
  );
}

/** "rs123: no record ..." -> "rs123：没有记录 ..." */
function traitNote(n: string): string {
  const m = n.match(/^(rs\d+):\s*(.+)$/);
  return m ? `${m[1]}：${noteText(m[2])}` : noteText(n);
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
      const e = g.get(key) ?? { title: r.category_title || r.category || "未分类", items: [] };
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
      title="性状与常见位点"
      lead="外貌、代谢、感官以及几个研究充分的常见变异。多数性状由许多基因和环境共同决定，单个位点只能解释一部分；结果供了解，不用于诊断。"
    />
  );

  if (loading) return <div className="page">{header}<Loading rows={5} /></div>;
  if (error?.isMissingTable)
    return (
      <div className="page">
        {header}
        <NotGenerated what="性状结果" command={`uv run genomemo traits run ${id}`} onRecheck={reload} />
      </div>
    );
  if (error) return <div className="page">{header}<ErrorState error={error} onRetry={reload} /></div>;
  if (!data) return null;
  if (!rows.length)
    return (
      <div className="page">
        {header}
        <NotGenerated what={`${id} 的性状结果`} command={`uv run genomemo traits run ${id}`} onRecheck={reload} />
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
        面板版本 {version ?? "未知"}
        {evaluated ? ` · 评估于 ${fmt.date(evaluated)}` : ""} · 共 {rows.length} 项
        {data.total > rows.length ? `（只显示前 ${rows.length} / ${data.total} 项）` : ""}
      </p>

      <div className="trait-summary" role="group" aria-label="判读状态统计">
        <span className="trait-sum-item">
          <strong>{counts.read}</strong> 项已判读
        </span>
        {counts.assumed ? (
          <span className="trait-sum-item is-uncertain" title={STATUS.phase_assumed.explain}>
            <Icon name="help" size={14} />
            <strong>{counts.assumed}</strong> 项<Term k="phase">相位</Term>为推定
          </span>
        ) : null}
        {counts.ambiguous ? (
          <span className="trait-sum-item is-uncertain" title={STATUS.ambiguous.explain}>
            <Icon name="help" size={14} />
            <strong>{counts.ambiguous}</strong> 项有多种可能
          </span>
        ) : null}
        {counts.unreadable ? (
          <button
            type="button"
            className={`trait-sum-item is-unknown ${onlyUnreadable ? "is-on" : ""}`}
            aria-pressed={onlyUnreadable}
            onClick={() => setOnlyUnreadable(!onlyUnreadable)}
            title="点击只看无法判读的条目"
          >
            <Icon name="unknown" size={14} />
            <strong>{counts.unreadable}</strong> 项无法判读
          </button>
        ) : null}
        <span className="spacer" />
        {nSensitive ? (
          <button type="button" className="btn btn-small" onClick={() => setRevealAll(!revealAll)} aria-pressed={revealAll}>
            <Icon name={revealAll ? "eyeOff" : "eye"} />
            {revealAll ? "重新隐藏敏感条目" : `显示全部 ${nSensitive} 个敏感条目`}
          </button>
        ) : null}
      </div>
      {nSensitive && !revealAll ? (
        <p className="callout callout-neutral">
          <Icon name="eyeOff" />
          <span>
            有 {nSensitive} 个条目涉及疾病风险等敏感信息，结果默认隐藏。是否查看由你决定；点“显示全部”后这个浏览器会记住你的选择，之后也可以再隐藏。
          </span>
        </p>
      ) : null}

      <nav className="chip-row trait-nav" aria-label="性状分类">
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
                {g.title} <span className="muted">（{items.length}）</span>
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
  const title = r.title ?? r.entry_id ?? "（未命名条目）";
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
            <Icon name="eyeOff" size={12} /> 敏感
          </Pill>
        </header>
        <p className="muted small">结果已隐藏。这个条目涉及疾病风险等敏感信息，基因型和解读都未显示。</p>
        <div>
          <button type="button" className="btn btn-small" onClick={onReveal}>
            <Icon name="eye" /> 显示结果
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
            <Pill tone="neutral">敏感</Pill>
            {canHide ? (
              <button type="button" className="link-btn" onClick={onHide}>
                隐藏
              </button>
            ) : null}
          </span>
        ) : null}
      </header>

      {unreadable ? (
        <div className="trait-unreadable">
          <Icon name="unknown" size={18} />
          <div>
            <strong>无法判读：{st.label}</strong>
            <p>{r.explanation || st.explain}</p>
            <p className="muted small">这表示“不知道”，不表示“正常”或“未携带”。</p>
          </div>
        </div>
      ) : (
        <>
          <div className="trait-result">
            {uncertain ? <Icon name="help" size={18} className="trait-unc-icon" label={st.label} /> : null}
            <span className="trait-result-text">{r.result_label ?? <span className="muted">无结果文字</span>}</span>
          </div>
          {uncertain ? (
            <p className="trait-uncertain small">
              <Pill tone="uncertain">{st.label}</Pill> {st.explain}
            </p>
          ) : null}
          {r.confident === false ? (
            <p className="small">
              <Pill tone="uncertain">低可信度</Pill> 这个结果的可信度较低，见下方说明。
            </p>
          ) : null}
          {r.explanation ? <p className="trait-explain">{r.explanation}</p> : null}
        </>
      )}

      {genoParts.length || r.diplotype ? (
        <dl className="trait-geno small">
          {genoParts.length ? (
            <div>
              <dt>基因型</dt>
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
              <dt>单倍型组合</dt>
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
        <Collapsible level={4} summary="研究证据与人群频率" className="trait-more">
          {r.effect_note ? (
            <div className="trait-more-block">
              <div className="label">效应与研究</div>
              <p>{r.effect_note}</p>
            </div>
          ) : null}
          {r.population_note ? (
            <div className="trait-more-block">
              <div className="label">人群频率</div>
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
          <SLink key={s} className="mono" to={`/variant?rsid=${encodeURIComponent(s)}`} title={siteLabels.get(s) ? `${s} · ${siteLabels.get(s)}（GRCh38）` : s}>
            {s}
          </SLink>
        ))}
      </div>
      {r.pmids?.length ? (
        <div className="trait-sources small">
          <span className="label">文献</span>
          {r.pmids.map((p) => (
            <ExtLink key={String(p)} href={`https://pubmed.ncbi.nlm.nih.gov/${p}/`}>
              PMID {p}
            </ExtLink>
          ))}
        </div>
      ) : null}
      {extras.length ? (
        <details className="trait-extra">
          <summary>其他字段</summary>
          <dl className="kv kv-tight">
            {extras.map((c) => (
              <div key={c} className="kv-row">
                <dt className="mono">{c}</dt>
                <dd>{Array.isArray(r[c]) ? (r[c] as unknown[]).join("、") : typeof r[c] === "object" ? JSON.stringify(r[c]) : String(r[c])}</dd>
              </div>
            ))}
          </dl>
        </details>
      ) : null}
    </article>
  );
}
