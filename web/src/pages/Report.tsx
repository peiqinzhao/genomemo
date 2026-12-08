import { useEffect, useLayoutEffect, useMemo, useRef, useState } from "react";
import { useLocation } from "react-router";
import { useApi } from "../api/client";
import type {
  Confidence,
  LineageLine,
  LineagesPlain,
  Report as ReportData,
  ReportDrug,
  ReportDrugRow,
  ReportGeneBlock,
  ReportItem,
  ReportLink,
  ReportPartNotRun,
} from "../api/types";
import { Icon } from "../components/Icon";
import { Marked, Term, useGlossary } from "../components/Term";
import { ErrorState, ExtLink, Loading, PageHeader, Section } from "../components/ui";
import { LINEAGE_STATE } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

// The landing page: what the results mean, in plain Chinese, composed by genomemo.report.
// Every sentence comes from the API; this file only lays it out. Unknown is drawn hatched +
// dashed + "?", never green.

const REVEAL_KEY = "lg.traits.revealSensitive"; // shared with the Traits page

const CONF: Record<Confidence, { label: string; term: string; read: string }> = {
  solid: { label: "确定", term: "confidence_solid", read: "可以当作事实" },
  fairly: { label: "比较确定", term: "confidence_fairly", read: "读作“很可能”" },
  hint: { label: "仅是线索", term: "confidence_hint", read: "只是一种可能" },
  unknown: { label: "无法判断", term: "confidence_unknown", read: "不知道，不是“正常”" },
};

const CHROM_ZH: Record<string, string> = { chrX: "X 染色体", chrY: "Y 染色体", chrM: "线粒体 DNA" };

/** "chr3, chrX, chrM" -> "3 号染色体、X 染色体、线粒体 DNA" */
function chromNames(chroms: string[]): string {
  return chroms.map((c) => CHROM_ZH[c] ?? `${c.replace("chr", "")} 号染色体`).join("、");
}

function anchorOf(id: string): string {
  return `r-${id.replace(/[^A-Za-z0-9_-]+/g, "-")}`;
}

function notRun(p: { status: string }): p is ReportPartNotRun {
  return p.status === "not_run";
}

/** Whether the reader chose to see sensitive items; one setting for the report, 性状 and 临床发现. */
export function useReveal(): [boolean, (v: boolean) => void] {
  const [v, setV] = useState<boolean>(() => {
    try {
      return localStorage.getItem(REVEAL_KEY) === "1";
    } catch {
      return false;
    }
  });
  const set = (x: boolean) => {
    setV(x);
    try {
      if (x) localStorage.setItem(REVEAL_KEY, "1");
      else localStorage.removeItem(REVEAL_KEY);
    } catch {
      /* storage unavailable: the choice lasts for this visit only */
    }
  };
  return [v, set];
}

export function Report() {
  const { sample } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<ReportData>(`/api/samples/${id}/report`);
  const [reveal, setReveal] = useReveal();
  const today = new Date().toLocaleDateString("sv-SE"); // local YYYY-MM-DD

  return (
    <div className="page page-report">
      <div className="print-only print-head">
        <strong>genomemo 个人基因组报告</strong>
        <span>
          样本 {id}
          {sample?.label && sample.label !== id ? ` · ${sample.label}` : ""} · 打印于 {today}
        </span>
      </div>
      <PageHeader
        title="报告"
        lead="用通俗的话说明这份基因组数据对你意味着什么、有多确定、可以做什么。每一项后面都有链接，想看细节时再点进去。"
      >
        <div className="report-actions no-print">
          <button type="button" className="btn btn-small" onClick={() => window.print()}>
            <Icon name="printer" /> 打印 / 存为 PDF
          </button>
          <span className="muted small">打印版包含“非临床检测”的说明，可以带给医生。</span>
        </div>
      </PageHeader>

      <p className="callout callout-act report-notice">
        <Icon name="shield" />
        <span>
          <strong>这不是临床检测。</strong>
          {data?.notice.replace(/^这不是临床检测。/, "") ??
            "结果来自研究级的测序数据和公开数据库，没有经过临床实验室的验证，不能作为诊断依据。"}
        </span>
      </p>

      {loading ? <Loading rows={6} label="正在生成报告…" /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data ? <ReportBody r={data} reveal={reveal} setReveal={setReveal} /> : null}
    </div>
  );
}

function ReportBody({ r, reveal, setReveal }: { r: ReportData; reveal: boolean; setReveal: (v: boolean) => void }) {
  const items = useMemo(() => {
    const m = new Map<string, ReportItem>();
    const add = (list?: ReportItem[]) => list?.forEach((i) => m.set(i.id, i));
    if (!notRun(r.health)) add(r.health.items);
    add(r.health.checks);
    if (!notRun(r.carrier)) add(r.carrier.items);
    add(r.carrier.checks);
    if (!notRun(r.drugs)) {
      add(r.drugs.items);
      add(r.drugs.uncalled);
    }
    if (r.gene_copies?.status === "ok") add(r.gene_copies.items);
    if (r.repeats?.status === "ok") add(r.repeats.items);
    if (!notRun(r.traits)) {
      add(r.traits.items);
      add(r.traits.hints);
    }
    if (r.leads && !notRun(r.leads)) add(r.leads.items);
    if (r.sv_leads && !notRun(r.sv_leads)) add(r.sv_leads.items);
    return m;
  }, [r]);

  return (
    <>
      {r.warning ? (
        <p className="callout callout-unknown">
          <Icon name="unknown" /> {r.warning}
        </p>
      ) : null}
      <SummarySection r={r} items={items} reveal={reveal} />
      <HealthSection r={r} reveal={reveal} setReveal={setReveal} />
      <CarrierSection r={r} reveal={reveal} setReveal={setReveal} />
      <LeadsSection r={r} />
      <DrugsSection r={r} />
      <TraitsSection r={r} reveal={reveal} setReveal={setReveal} />
      <AncestrySection r={r} />
      <PrsSection r={r} />
      <BlindSection r={r} />
      <NextSection r={r} />
      <GlossarySection terms={r.terms} />
      <p className="meta-line report-sources">
        数据版本：
        {[
          ...r.sources.map((s) => `${s.label} ${s.version ?? ""}`.trim()),
          ...(r.modules.findings?.version ? [`临床筛查 ${r.modules.findings.version}`] : []),
          ...(r.modules.pgx?.version ? [`PharmCAT ${r.modules.pgx.version}`] : []),
          ...(r.modules.traits?.version ? [`性状面板 ${r.modules.traits.version}`] : []),
          ...(r.modules.candidates?.version ? [`罕见变异线索 ${r.modules.candidates.version}`] : []),
        ].join(" · ")}
      </p>
    </>
  );
}

// ---------------------------------------------------------------- pieces

export function ConfidenceChip({ c }: { c: Confidence }) {
  const info = CONF[c];
  return (
    <span className={`conf-chip conf-${c}`}>
      <span className="conf-mark" aria-hidden>
        {c === "unknown" ? "?" : null}
      </span>
      <Term k={info.term}>{info.label}</Term>
    </span>
  );
}

/** The chip of a maternal / paternal line: its confidence, or a plain label when it has none. */
export function LineageChip({ l }: { l: LineageLine }) {
  if (l.confidence) return <ConfidenceChip c={l.confidence} />;
  return <span className="conf-chip conf-na">{LINEAGE_STATE[l.state] ?? l.state}</span>;
}

function Links({ links, ask }: { links?: ReportLink[]; ask?: string }) {
  if (!links?.length && !ask) return null;
  // "问问这条" opens the chat page with a question about this item filled in (not sent yet).
  const question = ask ? `关于报告里的这一条：“${ask}”。它对我意味着什么？有多确定？我需要做什么吗？` : "";
  return (
    <footer className="r-links no-print">
      {(links ?? []).map((l) => (
        <SLink key={l.to} to={l.to}>
          {l.label} <Icon name="chevron" size={12} />
        </SLink>
      ))}
      {ask ? (
        <SLink to={`/chat?q=${encodeURIComponent(question)}`} className="r-ask">
          <Icon name="chat" size={12} /> 问问这条
        </SLink>
      ) : null}
    </footer>
  );
}

function NotRun({ p }: { p: ReportPartNotRun }) {
  return (
    <div className="state state-pending">
      <Icon name="flask" size={22} />
      <div>
        <p className="state-title">还没有运行</p>
        <p>{p.text}</p>
        <pre className="cmd">{p.command}</pre>
      </div>
    </div>
  );
}

function EmptyKnown({ text, scope }: { text: string; scope?: string }) {
  return (
    <div className="r-empty">
      <p className="r-empty-title">
        <Icon name="info" /> {text}
      </p>
      {scope ? (
        <p className="r-empty-scope">
          <Marked text={scope} />
        </p>
      ) : null}
    </div>
  );
}

export function ItemCard({ item }: { item: ReportItem }) {
  return (
    <article id={anchorOf(item.id)} className={`r-item conf-${item.confidence} ${item.tier ? `tier-${item.tier}` : ""}`}>
      <header className="r-item-head">
        <h3 className="r-item-title">
          <Marked text={item.title} />
        </h3>
        <ConfidenceChip c={item.confidence} />
      </header>
      {item.kind === "drug_gene" ? (
        <GeneBlocks genes={item.genes ?? []} />
      ) : item.what ? (
        <p className="r-what">
          <Marked text={item.what} />
        </p>
      ) : null}
      {item.sure ? (
        <p className="r-sure">
          <span className="r-label">有多确定</span>
          <span>
            <Marked text={item.sure} />
          </span>
        </p>
      ) : null}
      {item.caveats?.map((c, i) => (
        <p key={i} className="r-caveat">
          <Icon name="unknown" size={14} />
          <span>
            <Marked text={c} />
          </span>
        </p>
      ))}
      {item.drugs?.length ? <DrugList drugs={item.drugs} /> : null}
      {item.fyi?.length ? <FyiList drugs={item.fyi} /> : null}
      {item.todo ? (
        <p className="r-todo">
          <span className="r-label">可以做什么</span>
          <span>{item.todo}</span>
        </p>
      ) : null}
      <Links links={item.links} ask={item.title} />
    </article>
  );
}

function GeneBlocks({ genes }: { genes: ReportGeneBlock[] }) {
  return (
    <div className="r-genes">
      {genes.map((g) => (
        <div key={g.gene} className="r-gene">
          <p className="r-what">
            <span className="mono strong">{g.gene}</span>
            {g.what ? <>：{g.what}</> : null}
          </p>
          <p className="r-pheno">
            <span className="r-label">你的类型</span>
            <span>
              <strong>{g.phenotype_short}</strong>
              {g.phenotype_short ? "。" : ""}
              {g.phenotype_text}
            </span>
          </p>
          {g.population ? <p className="r-pop small muted">人群中：{g.population}</p> : null}
        </div>
      ))}
    </div>
  );
}

function drugName(d: ReportDrug) {
  return d.drug_zh ? (
    <>
      {d.drug_zh} <span className="muted" lang="en">（{d.drug}）</span>
    </>
  ) : (
    <span lang="en">{d.drug}</span>
  );
}

const ROW_KIND: Record<ReportDrugRow["kind"], string> = {
  change: "与常规不同",
  calc: "需要按指南的剂量算法计算",
  fyi: "指南认为不需要因此改变用法",
};

function DrugList({ drugs }: { drugs: ReportDrug[] }) {
  return (
    <div className="r-drugs">
      <div className="r-label">涉及的药物与建议原文（英文原文，供医生阅读）</div>
      <ul className="r-drug-list">
        {drugs.map((d) => (
          <DrugView key={d.drug} d={d} />
        ))}
      </ul>
    </div>
  );
}

/** One drug: the first (strongest) source quoted, the others one click away (all of them in print). */
function DrugView({ d }: { d: ReportDrug }) {
  const [more, setMore] = useState(false);
  const [first, ...rest] = d.rows;
  return (
    <li className="r-drug">
      <div className="r-drug-name">
        {drugName(d)}
        <span className="r-drug-sources">{d.rows.map((x) => x.source_label).join(" · ")}</span>
      </div>
      {first ? <DrugRowView x={first} /> : null}
      {rest.length ? (
        <>
          <button type="button" className="link-btn no-print r-more" onClick={() => setMore(!more)} aria-expanded={more}>
            {more ? "收起其他来源" : `其他 ${rest.length} 个来源的原文`}
          </button>
          <div className="print-expand" hidden={!more}>
            {rest.map((x, i) => (
              <DrugRowView key={i} x={x} />
            ))}
          </div>
        </>
      ) : null}
    </li>
  );
}

function DrugRowView({ x }: { x: ReportDrugRow }) {
  return (
    <div className={`r-drug-row kind-${x.kind}`}>
      <div className="r-drug-src">
        <span className="src-label">{x.source_label}</span>
        {x.classification_label ? <span className="pill pill-neutral">{x.classification_label}</span> : null}
        {x.kind !== "change" ? <span className="muted small">{ROW_KIND[x.kind]}</span> : null}
        {x.url ? (
          <span className="no-print">
            <ExtLink href={x.url}>ClinPGx</ExtLink>
          </span>
        ) : null}
      </div>
      {x.text ? (
        <Quote text={x.text} />
      ) : x.kind === "calc" ? (
        <p className="small muted">指南给出的是一个剂量计算方法（结合基因型、年龄、体重等），需要医生使用。</p>
      ) : null}
      {x.uncalled_genes.length ? (
        <p className="r-caveat small">
          <Icon name="unknown" size={13} />
          <span>这条建议没有考虑 {x.uncalled_genes.join("、")}（未能判定）。</span>
        </p>
      ) : null}
    </div>
  );
}

/** Quoted guideline text, clamped to four lines with a toggle only when it actually overflows. */
function Quote({ text, small }: { text: string; small?: boolean }) {
  const ref = useRef<HTMLDivElement>(null);
  const [open, setOpen] = useState(false);
  const [over, setOver] = useState(false);
  useLayoutEffect(() => {
    const el = ref.current;
    if (el && !open) setOver(el.scrollHeight > el.clientHeight + 1);
  }, [text, open]);
  return (
    <>
      <blockquote className={`r-quote ${small ? "small" : ""}`} lang="en">
        <div ref={ref} className={open ? undefined : "clamp"}>
          {text}
        </div>
      </blockquote>
      {over || open ? (
        <button type="button" className="link-btn no-print" onClick={() => setOpen(!open)} aria-expanded={open}>
          {open ? "收起" : "展开全文"}
        </button>
      ) : null}
    </>
  );
}

function FyiList({ drugs }: { drugs: ReportDrug[] }) {
  return (
    <div className="r-fyi">
      <div className="r-label">知道即可：指南认为这些药不需要因此改变用法</div>
      <ul>
        {drugs.map((d) => (
          <li key={d.drug}>
            {drugName(d)}
            <span className="small muted"> · {d.rows.map((x) => x.source_label).join(" · ")}</span>
            {d.rows[0]?.text ? <Quote text={d.rows[0].text} small /> : null}
          </li>
        ))}
      </ul>
    </div>
  );
}

// ---------------------------------------------------------------- summary

function SummarySection({ r, items, reveal }: { r: ReportData; items: Map<string, ReportItem>; reveal: boolean }) {
  const c = r.summary.counts;
  const cs = r.summary.counts_sensitive;
  const n = (k: Confidence) => c[k] + (reveal ? cs[k] : 0);
  const hiddenSensitive = reveal ? 0 : cs.solid + cs.fairly + cs.hint + cs.unknown;
  const total = n("solid") + n("fairly") + n("hint");
  const top = r.summary.top.map((id) => items.get(id)).filter((x): x is ReportItem => Boolean(x));
  const frac = r.coverage.callable_fraction;

  return (
    <Section
      id="summary"
      title="概括"
      sub={
        <>
          这份报告整理出 {total} 条与你有关的结论，按“有多确定”分成三类；另有 {n("unknown")} 项因为数据缺失或检查做不到而无法判断。
          {hiddenSensitive ? ` 另有 ${hiddenSensitive} 条敏感条目默认隐藏，没有计入。` : ""}
        </>
      }
    >
      <ul className="conf-tiles">
        {(["solid", "fairly", "hint", "unknown"] as Confidence[]).map((k) => (
          <li key={k} className={`conf-tile conf-${k}`}>
            <span className="conf-tile-n">{n(k)}</span>
            <span className="conf-tile-label">
              <span className="conf-mark" aria-hidden>
                {k === "unknown" ? "?" : null}
              </span>
              <Term k={CONF[k].term}>{CONF[k].label}</Term>
            </span>
            <span className="conf-tile-read">{CONF[k].read}</span>
          </li>
        ))}
      </ul>
      <p className="r-note">
        {frac !== null ? `能评估的范围约占基因组的 ${Math.round(frac * 100)}%` : "这个样本没有可评估区域信息，所有“没有发现”都只能算不知道"}
        {r.coverage.missing_chroms.length ? `；${chromNames(r.coverage.missing_chroms)} 没有数据` : ""}
        。看不到的部分见
        <a href="#blind">“这份数据回答不了什么”</a>。
      </p>

      <h3 className="h3">最值得知道的几件事</h3>
      {top.length ? (
        <ol className="top-list">
          {top.map((i) => (
            <li key={i.id} className={`top-item conf-${i.confidence}`}>
              <div className="top-head">
                <a href={`#${anchorOf(i.id)}`} className="top-title">
                  <Marked text={i.title} />
                </a>
                <ConfidenceChip c={i.confidence} />
              </div>
              <p className="top-what">
                <Marked text={topSentence(i)} />
              </p>
            </li>
          ))}
        </ol>
      ) : (
        <EmptyKnown text={r.summary.top_empty} />
      )}
      {r.summary.top_unknown ? (
        <p className="callout callout-unknown">
          <Icon name="unknown" />
          <span>{r.summary.top_unknown}</span>
        </p>
      ) : null}
    </Section>
  );
}

/** One or two sentences for the top list: what it means, then what to do. */
function topSentence(i: ReportItem): string {
  if (i.kind === "drug_gene") {
    const g = i.genes?.map((b) => `${b.gene}：${b.phenotype_short}。${b.phenotype_text}`).join(" ") ?? "";
    return g;
  }
  const first = (i.what ?? "").split(/(?<=。)/)[0];
  return first + (i.todo ? i.todo.split(/(?<=。)/)[0] : "");
}

// ---------------------------------------------------------------- sections

type RevealProps = { reveal: boolean; setReveal: (v: boolean) => void };

/** Sensitive items (a disease risk nobody can act on) stay hidden until the reader chooses to see them.
 *  The choice is the one the 性状 section and page use. */
function SensitiveNote({ n, reveal, setReveal }: { n: number } & RevealProps) {
  if (!n) return null;
  return (
    <div className="r-sensitive no-print">
      <Icon name={reveal ? "eye" : "eyeOff"} />
      <span>
        {reveal
          ? `${n} 个敏感条目（涉及目前无法预防的疾病风险）正在显示。`
          : `${n} 个条目涉及目前无法预防的疾病风险，默认隐藏。是否查看由你决定；这个选择与“性状”一节共用。`}
      </span>
      <button type="button" className="btn btn-small" onClick={() => setReveal(!reveal)} aria-pressed={reveal}>
        {reveal ? "重新隐藏" : "显示敏感条目"}
      </button>
    </div>
  );
}

const nSensitive = (list?: ReportItem[]) => (list ?? []).filter((i) => i.sensitive).length;

function HealthSection({ r, reveal, setReveal }: { r: ReportData } & RevealProps) {
  const p = r.health;
  const shown = notRun(p) ? [] : p.items.filter((i) => reveal || !i.sensitive);
  return (
    <Section
      id="health"
      title="与健康相关的发现"
      sub="已知会致病的变异中，你携带的、而且可能与你自己的健康有关的那些。"
    >
      <SensitiveNote n={notRun(p) ? 0 : nSensitive(p.items)} reveal={reveal} setReveal={setReveal} />
      {notRun(p) ? (
        <NotRun p={p} />
      ) : shown.length ? (
        <>
          <div className="r-items">
            {shown.map((i) => (
              <ItemCard key={i.id} item={i} />
            ))}
          </div>
          <p className="r-note">
            <Marked text={p.scope} />
          </p>
        </>
      ) : (
        <EmptyKnown text={p.empty} scope={p.scope} />
      )}
      {p.checks?.length ? (
        <div className="r-sub">
          <h3 className="h3">线粒体 DNA</h3>
          <p className="r-sub-note">
            <Term k="mito">线粒体 DNA</Term> 只从母亲遗传，每个细胞里有很多份拷贝，所以这里看的是“多大比例的拷贝带有某个变异”，规则和上面不同，单独列出。
          </p>
          <div className="r-items">
            {p.checks.map((i) => (
              <ItemCard key={i.id} item={i} />
            ))}
          </div>
        </div>
      ) : null}
      <Repeats r={r} reveal={reveal} setReveal={setReveal} />
      {!notRun(r.lower) ? (
        <p className="r-lower">
          <Marked text={r.lower.text} />{" "}
          {r.lower.links.map((l) => (
            <SLink key={l.to} to={l.to} className="no-print r-lower-link">
              {l.label}
            </SLink>
          ))}
        </p>
      ) : null}
    </Section>
  );
}

/** Repeat expansions sized from the reads. A sensitive locus stays hidden whatever its result, the clear ones
 *  included, so that neither a card nor the list of clear loci gives a result away before the reader chooses. */
function Repeats({ r, reveal, setReveal }: { r: ReportData } & RevealProps) {
  const p = r.repeats;
  const ref = useRef<HTMLDivElement>(null);
  const { hash } = useLocation();
  useEffect(() => {
    // the gene page links here; the block exists only once the report has loaded
    if (hash === "#repeats") requestAnimationFrame(() => ref.current?.scrollIntoView({ block: "start" }));
  }, [hash]);
  if (!p || p.status !== "ok") return null;
  const items = p.items.filter((i) => reveal || !i.sensitive);
  const clear = p.clear.filter((c) => reveal || !c.sensitive);
  const plain = clear.filter((c) => !c.doubt);
  const doubtful = clear.filter((c) => c.doubt);
  return (
    <div className="r-sub" id="repeats" ref={ref}>
      <h3 className="h3">重复序列扩增（从原始测序读段补查）</h3>
      <p className="r-sub-note">
        <Marked text={p.intro} />
      </p>
      {p.n_sensitive ? (
        <div className="r-sensitive no-print">
          <Icon name={reveal ? "eye" : "eyeOff"} />
          <span>{reveal ? `${p.n_sensitive} 个敏感位点的结果正在显示。` : p.sensitive_note}</span>
          <button type="button" className="btn btn-small" onClick={() => setReveal(!reveal)} aria-pressed={reveal}>
            {reveal ? "重新隐藏" : "显示敏感条目"}
          </button>
        </div>
      ) : null}
      {items.length ? (
        <div className="r-items">
          {items.map((i) => (
            <ItemCard key={i.id} item={i} />
          ))}
        </div>
      ) : null}
      {clear.length ? (
        <ul className="r-plain-list">
          {plain.length ? (
            <li>
              没有看到变长的位点（{plain.length} 个）：{plain.map((c) => `${c.gene}（${c.name}）`).join("、")}。
            </li>
          ) : null}
          {doubtful.map((c) => (
            <li key={c.locus}>
              {c.gene}（{c.name}）：没有看到变长，但把握较低：{c.doubt}。
            </li>
          ))}
        </ul>
      ) : null}
      <p className="r-note">
        <Marked text={p.clear_note} /> {p.not_assessed}
      </p>
    </div>
  );
}

function CarrierSection({ r, reveal, setReveal }: { r: ReportData } & RevealProps) {
  const p = r.carrier;
  const checks = (p.checks ?? []).filter((i) => reveal || !i.sensitive);
  return (
    <Section
      id="carrier"
      title="携带者状态"
      sub={
        <>
          <Term k="carrier">携带者</Term>带有一份<Term k="recessive">隐性遗传</Term>病的致病变异，通常不影响自己的健康，主要与生育有关。
        </>
      }
    >
      {notRun(p) ? (
        <NotRun p={p} />
      ) : p.items.length ? (
        <div className="r-items">
          {p.items.map((i) => (
            <ItemCard key={i.id} item={i} />
          ))}
        </div>
      ) : (
        <EmptyKnown text={p.empty} scope={p.scope} />
      )}
      {p.screen ? (
        // one line about the gene-by-gene carrier screen: no item, no count (report.py, "carrier list")
        <p className="r-note r-carrier-screen">
          <Marked text={p.screen.text} />
          {p.screen.link ? (
            <>
              {" "}
              <SLink to={p.screen.link.to}>{p.screen.link.label}</SLink>
            </>
          ) : null}
          {p.screen.command ? (
            <>
              {" "}
              <code>{p.screen.command}</code>
            </>
          ) : null}
        </p>
      ) : null}
      {p.checks?.length ? (
        <div className="r-sub">
          <h3 className="h3">从原始测序读段补查的项目</h3>
          <p className="r-sub-note">
            有些携带者项目在变异列表里看不到：要数基因有几份拷贝，或者要把基因和它几乎相同的“复制品”分开。所以用专门工具回到原始测序读段去查。结果是推断，不是临床检测。
          </p>
          <SensitiveNote n={nSensitive(p.checks)} reveal={reveal} setReveal={setReveal} />
          <div className="r-items">
            {checks.map((i) => (
              <ItemCard key={i.id} item={i} />
            ))}
          </div>
        </div>
      ) : null}
    </Section>
  );
}

/** Leads beyond ClinVar (genomemo.candidates): predictions only, so every item is 仅是线索. The structural-variant
 *  leads (genomemo.sv_leads) follow as a block of their own; absent when no SV file is registered. */
function LeadsSection({ r }: { r: ReportData }) {
  const p = r.leads;
  if (!p) return r.sv_leads ? <Section id="leads" title="ClinVar 之外的线索"><SvLeadsBlock r={r} /></Section> : null;
  return (
    <Section
      id="leads"
      title="ClinVar 之外的线索"
      sub={
        <>
          按计算机预测挑出的罕见变异，全部只算<Term k="confidence_hint">仅是线索</Term>，不是诊断。
        </>
      }
    >
      {notRun(p) ? (
        <NotRun p={p} />
      ) : (
        <>
          <p className="r-note">
            <Marked text={p.intro} />
          </p>
          {p.items.length ? (
            <div className="r-items">
              {p.items.map((i) => (
                <ItemCard key={i.id} item={i} />
              ))}
            </div>
          ) : (
            <EmptyKnown text={p.empty} scope={p.scope} />
          )}
          {p.items.length ? (
            <p className="r-note">
              <Marked text={p.scope} />
            </p>
          ) : null}
          {p.rest ? (
            <p className="r-lower">
              <Marked text={p.rest} />{" "}
              {p.links.map((l) => (
                <SLink key={l.to} to={l.to} className="no-print r-lower-link">
                  {l.label}
                </SLink>
              ))}
            </p>
          ) : null}
        </>
      )}
      <SvLeadsBlock r={r} />
    </Section>
  );
}

/** Structural-variant leads (genomemo.sv_leads): every item 仅是线索, at most two, one per event. */
function SvLeadsBlock({ r }: { r: ReportData }) {
  const p = r.sv_leads;
  if (!p) return null;
  return (
    <div className="r-sub" id="sv-leads">
      <h3 className="h3">大片段的缺失和重复（<Term k="cnv">结构变异</Term>）</h3>
      {notRun(p) ? (
        <NotRun p={p} />
      ) : (
        <>
          <p className="r-sub-note">
            <Marked text={p.intro} />
          </p>
          {p.items.length ? (
            <div className="r-items">
              {p.items.map((i) => (
                <ItemCard key={i.id} item={i} />
              ))}
            </div>
          ) : (
            <EmptyKnown text={p.empty} scope={p.scope} />
          )}
          {p.items.length ? (
            <p className="r-note">
              <Marked text={p.scope} />
            </p>
          ) : null}
          {p.rest ? (
            <p className="r-lower">
              <Marked text={p.rest} />{" "}
              {p.links.map((l) => (
                <SLink key={l.to} to={l.to} className="no-print r-lower-link">
                  {l.label}
                </SLink>
              ))}
            </p>
          ) : null}
        </>
      )}
    </div>
  );
}

/** Genes that are often deleted outright, counted from read depth (genomemo.reads.genedel): information,
 *  outside the counts. Absent when the step has not run; the blind spots and next steps then name it. */
function GeneCopies({ r }: { r: ReportData }) {
  const p = r.gene_copies;
  if (!p || p.status !== "ok" || !p.items.length) return null;
  return (
    <div className="r-sub">
      <h3 className="h3">常见的整基因缺失（从原始测序读段补查）</h3>
      <p className="r-sub-note">{p.intro}</p>
      <div className="r-items">
        {p.items.map((i) => (
          <ItemCard key={i.id} item={i} />
        ))}
      </div>
    </div>
  );
}

function DrugsSection({ r }: { r: ReportData }) {
  const p = r.drugs;
  return (
    <Section
      id="drugs"
      title="用药"
      sub={
        <>
          基因会影响某些药物在体内的代谢和效果（<Term k="pgx">药物基因组学</Term>）。只列出你的基因型会改变常规用法的药。
        </>
      }
    >
      {notRun(p) ? (
        <NotRun p={p} />
      ) : (
        <>
          <p className="callout callout-neutral r-doctor">
            <Icon name="pill" />
            <span>
              <strong>请把这一部分给开药的医生看。</strong>
              <Marked text={p.intro} />
              不要自行开始、停止或调整任何药物。
            </span>
          </p>
          {p.items.length ? (
            <div className="r-items">
              {p.items.map((i) => (
                <ItemCard key={i.id} item={i} />
              ))}
            </div>
          ) : (
            <EmptyKnown text={p.empty} />
          )}

          {p.no_change.length ? (
            <div className="r-sub">
              <h3 className="h3">类型与多数人不同，但不需要因此改变用药</h3>
              <ul className="r-plain-list">
                {p.no_change.map((g) => (
                  <li key={g.gene}>
                    <span className="mono strong">{g.gene}</span>（{g.phenotype_short}）：{g.phenotype_text}
                    {g.population ? <span className="small muted"> 人群中：{g.population}</span> : null}
                    {g.caveats.map((c, i) => (
                      <span key={i} className="r-caveat small">
                        <Icon name="unknown" size={13} />
                        <span>
                          <Marked text={c} />
                        </span>
                      </span>
                    ))}
                    {g.link ? (
                      <SLink to={g.link.to} className="no-print small">
                        {" "}
                        详情
                      </SLink>
                    ) : null}
                  </li>
                ))}
              </ul>
            </div>
          ) : null}

          {p.typical.text ? (
            <p className="r-note r-typical">
              <Marked text={p.typical.text} />
            </p>
          ) : null}

          {p.uncalled.length ? (
            <div className="r-sub">
              <h3 className="h3">
                <Icon name="unknown" /> 没能判定的用药基因（{p.uncalled.length}）
              </h3>
              <p className="section-sub">这些基因没有结果：不是“正常”，而是“不知道”。依赖它们的用药建议因此缺失。</p>
              <div className="r-uncalled">
                {p.uncalled.map((u) => (
                  <article key={u.id} id={anchorOf(u.id)} className="r-unknown-card">
                    <header className="r-item-head">
                      <h4 className="mono strong">{u.gene}</h4>
                      <ConfidenceChip c="unknown" />
                    </header>
                    <p className="small">
                      <Marked text={u.reason} />
                    </p>
                    {u.drugs_text ? (
                      <p className="small">
                        <span className="r-label">影响的药物</span> {u.drugs_text}
                        {u.n_drugs ? `（共 ${u.n_drugs} 种）` : ""}
                      </p>
                    ) : null}
                    {u.todo ? (
                      <p className="small r-todo-inline">
                        <span className="r-label">可以做什么</span> {u.todo}
                      </p>
                    ) : null}
                  </article>
                ))}
              </div>
            </div>
          ) : null}
        </>
      )}
      <GeneCopies r={r} />
    </Section>
  );
}

function TraitsSection({ r, reveal, setReveal }: { r: ReportData; reveal: boolean; setReveal: (v: boolean) => void }) {
  const p = r.traits;
  const [shown, setShown] = useState<Set<string>>(new Set());
  if (notRun(p))
    return (
      <Section id="traits" title="性状">
        <NotRun p={p} />
      </Section>
    );
  const groups = new Map<string, { title: string; items: ReportItem[] }>();
  for (const i of p.items) {
    const key = i.category ?? "other";
    const g = groups.get(key) ?? { title: i.category_title ?? key, items: [] };
    g.items.push(i);
    groups.set(key, g);
  }
  const nSensitive = [...p.items, ...p.hints, ...p.unreadable].filter((i) => i.sensitive).length;
  const hidden = (i: ReportItem) => Boolean(i.sensitive) && !reveal && !shown.has(i.id);
  const show = (id: string) => setShown(new Set(shown).add(id));

  return (
    <Section id="traits" title="性状" sub={p.intro}>
      {nSensitive ? (
        <div className="r-sensitive no-print">
          <Icon name={reveal ? "eye" : "eyeOff"} />
          <span>
            {reveal
              ? `${nSensitive} 个敏感条目（涉及疾病风险）正在显示。`
              : `${nSensitive} 个条目涉及疾病风险等敏感信息，结果默认隐藏。是否查看由你决定；这个选择与“性状”页共用。`}
          </span>
          <button type="button" className="btn btn-small" onClick={() => setReveal(!reveal)} aria-pressed={reveal}>
            {reveal ? "重新隐藏" : "显示敏感条目"}
          </button>
        </div>
      ) : null}
      {[...groups.entries()].map(([key, g]) => (
        <div key={key} className="r-trait-group">
          <h3 className="h3">
            {g.title}
            <SLink to={`/traits#cat-${key}`} className="no-print small r-group-link">
              详情 <Icon name="chevron" size={12} />
            </SLink>
          </h3>
          <ul className="r-traits">
            {g.items.map((i) => (
              <TraitRow key={i.id} item={i} hidden={hidden(i)} onShow={() => show(i.id)} />
            ))}
          </ul>
        </div>
      ))}
      {p.hints.length ? (
        <div className="r-trait-group">
          <h3 className="h3">
            只能当作线索的 {p.hints.length} 项
            <ConfidenceChip c="hint" />
          </h3>
          <ul className="r-traits">
            {p.hints.map((i) => (
              <TraitRow key={i.id} item={i} hidden={hidden(i)} onShow={() => show(i.id)} />
            ))}
          </ul>
        </div>
      ) : null}
      {p.unreadable.length ? (
        <div className="r-trait-group r-unreadable">
          <h3 className="h3">
            <Icon name="unknown" /> 无法判读的 {p.unreadable.length} 项
          </h3>
          <p className="section-sub">这表示“不知道”，不表示“正常”或“未携带”。</p>
          <ul className="r-plain-list">
            {p.unreadable.map((i) => (
              <li key={i.id}>
                {i.title}
                {hidden(i) ? <span className="muted">：（敏感，已隐藏）</span> : <span className="muted">：{i.reason}</span>}
              </li>
            ))}
          </ul>
        </div>
      ) : null}
    </Section>
  );
}

function TraitRow({ item, hidden, onShow }: { item: ReportItem; hidden: boolean; onShow: () => void }) {
  const [open, setOpen] = useState(false);
  if (hidden)
    return (
      <li className="r-trait is-hidden">
        <span className="r-trait-title">{item.title}</span>
        <span className="muted small">敏感条目，结果已隐藏</span>
        <button type="button" className="link-btn no-print" onClick={onShow}>
          显示
        </button>
      </li>
    );
  const hasMore = Boolean(item.what || item.sure || item.caveats?.length);
  return (
    <li className={`r-trait conf-${item.confidence}`}>
      <div className="r-trait-line">
        <span className="r-trait-title">{item.title}</span>
        <span className="r-trait-result">{item.result}</span>
        <ConfidenceChip c={item.confidence} />
        {hasMore ? (
          <button type="button" className="link-btn no-print r-trait-toggle" onClick={() => setOpen(!open)} aria-expanded={open}>
            {open ? "收起" : "说明"}
          </button>
        ) : null}
      </div>
      <div className="r-trait-more" hidden={!open}>
        {item.what ? <p>{item.what}</p> : null}
        {item.sure ? (
          <p className="small muted">
            有多确定：<Marked text={item.sure} />
          </p>
        ) : null}
        {item.caveats?.map((c, i) => (
          <p key={i} className="r-caveat small">
            <Icon name="unknown" size={13} />
            <span>
              <Marked text={c} />
            </span>
          </p>
        ))}
      </div>
    </li>
  );
}

function LineageLines({ p }: { p: LineagesPlain }) {
  return (
    <div className="r-sub r-lineages">
      <h3 className="h3">母系和父系</h3>
      {p.status === "not_run" ? (
        <NotRun p={{ status: "not_run", text: p.text ?? "", command: p.command }} />
      ) : (
        <>
          <p className="r-sub-note">两条单独的祖先线，和上面按全基因组算的结果是两回事。</p>
          <ul className="r-ancestry">
            {(p.lines ?? []).map((l) => (
              <li key={l.id} className={l.confidence ? `conf-${l.confidence}` : undefined}>
                <LineageChip l={l} />
                <span>
                  <strong>{l.title}：</strong>
                  <Marked text={l.text} />
                  {l.hint ? ` ${l.hint}` : null}
                </span>
              </li>
            ))}
          </ul>
          <p className="r-lower">
            <Marked text={p.limits} />{" "}
            <SLink to="/ancestry" className="no-print r-lower-link">
              祖源页
            </SLink>
          </p>
        </>
      )}
    </div>
  );
}

function AncestrySection({ r }: { r: ReportData }) {
  const p = r.ancestry;
  if (!p) return null;
  return (
    <Section id="ancestry" title="祖源" sub="这份基因组在遗传上和哪些人群最像。与健康无关，也不计入上面的统计。">
      {p.status === "not_run" ? (
        <NotRun p={{ status: "not_run", text: p.text ?? "", command: p.command ?? "" }} />
      ) : p.status === "unknown" ? (
        <p className="callout callout-unknown">
          <Icon name="unknown" />
          <span>
            <Marked text={p.text} />
          </span>
        </p>
      ) : (
        <>
          <ul className="r-ancestry">
            {(p.lines ?? []).map((l) => (
              <li key={l.id} className={`conf-${l.confidence}`}>
                <ConfidenceChip c={l.confidence} />
                <span>
                  <Marked text={l.text} />
                </span>
              </li>
            ))}
          </ul>
          <p className="r-lower">
            {p.limits}{" "}
            {(p.links ?? []).map((l) => (
              <SLink key={l.to} to={l.to} className="no-print r-lower-link">
                {l.label}
              </SLink>
            ))}
          </p>
        </>
      )}
      {p.lineages ? <LineageLines p={p.lineages} /> : null}
    </Section>
  );
}

function PrsSection({ r }: { r: ReportData }) {
  const p = r.prs;
  if (!p) return null;
  return (
    <Section
      id="prs"
      title="多基因评分"
      sub="常见变异加在一起的统计倾向，每一项都只算“仅是线索”，不计入上面的统计。评分高的人很多一辈子也不会得这个病。"
    >
      {p.status === "not_run" ? (
        <NotRun p={{ status: "not_run", text: p.text ?? "", command: p.command ?? "" }} />
      ) : (
        <>
          {p.status === "unknown" ? (
            <p className="callout callout-unknown">
              <Icon name="unknown" />
              <span>
                <strong>无法判断。</strong>没有一个评分能放进参考人群里比较，原因见下。这不是“正常”。
              </span>
            </p>
          ) : null}
          <ul className="r-prs-list">
            {(p.items ?? []).map((i) => (
              <li key={i.id} className={`conf-${i.confidence ?? "unknown"}`}>
                <ConfidenceChip c={i.confidence ?? "unknown"} />
                <span>
                  {i.confidence === "hint" ? null : <strong>{i.title}：</strong>}
                  <Marked text={i.short ?? i.text} />
                </span>
              </li>
            ))}
          </ul>
          <p className="r-lower">
            {p.hint_reason} {p.no_absolute} {p.limits}{" "}
            {(p.links ?? []).map((l) => (
              <SLink key={l.to} to={l.to} className="no-print r-lower-link">
                {l.label}
              </SLink>
            ))}
          </p>
        </>
      )}
    </Section>
  );
}

function BlindSection({ r }: { r: ReportData }) {
  return (
    <Section id="blind" title="这份数据回答不了什么" sub="下面这些情况，“没有发现”只说明没有检查，不能当作阴性结果。">
      <ul className="blind-list">
        {r.blind_spots.map((b, i) => (
          <li key={i} className={`blind-item ${b.kind === "sample" ? "blind-sample" : ""}`}>
            <Icon name={b.kind === "sample" ? "unknown" : "alert"} size={20} />
            <div>
              <strong>
                <Marked text={b.title} />
              </strong>
              <p>
                <Marked text={b.text} />
              </p>
            </div>
          </li>
        ))}
      </ul>
      <p className="r-note no-print">
        数据层面的细节（变异数量、各染色体的覆盖情况、数据来源）见<SLink to="/data">数据概况</SLink>。
      </p>
    </Section>
  );
}

function NextSection({ r }: { r: ReportData }) {
  return (
    <Section id="next" title="下一步">
      <ol className="r-next">
        {r.next_steps.map((s, i) => (
          <li key={i} className={`r-next-${s.kind}`}>
            {s.text}
          </li>
        ))}
      </ol>
    </Section>
  );
}

function GlossarySection({ terms }: { terms: string[] }) {
  const g = useGlossary();
  const [open, setOpen] = useState(false);
  if (!g) return null;
  const list = terms.filter((t) => g[t]);
  if (!list.length) return null;
  return (
    <Section
      id="glossary"
      title="术语表"
      sub="报告里用到的词。在页面上把鼠标停在带虚线的词上（或点一下），也能看到解释。"
      actions={
        <button type="button" className="btn btn-small no-print" onClick={() => setOpen(!open)} aria-expanded={open}>
          {open ? "收起" : `展开 ${list.length} 个词`}
        </button>
      }
    >
      <dl className="r-glossary print-expand" hidden={!open}>
        {list.map((t) => (
          <div key={t} className="r-gloss-row">
            <dt>{g[t].term}</dt>
            <dd>{g[t].text}</dd>
          </div>
        ))}
      </dl>
    </Section>
  );
}
