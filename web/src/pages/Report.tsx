import { useEffect, useLayoutEffect, useMemo, useRef, useState } from "react";
import { useLocation } from "react-router";
import { useApi } from "../api/client";
import type {
  AncestryGroupsPlain,
  Confidence,
  LineageLine,
  LineagesPlain,
  Report as ReportData,
  ReportDrug,
  ReportDrugRow,
  ReportExonsBlock,
  ReportGeneBlock,
  ReportItem,
  ReportLink,
  ReportPartNotRun,
} from "../api/types";
import { Icon } from "../components/Icon";
import { Marked, Term, useGlossary } from "../components/Term";
import { ErrorState, ExtLink, Loading, PageHeader, Section } from "../components/ui";
import { lang, plural, t } from "../lib/i18n";
import { LINEAGE_STATE, PRS_GROUP, PRS_GROUP_ORDER } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

// The landing page: what the results mean, in plain Chinese, composed by genomemo.report.
// Every sentence comes from the API; this file only lays it out. Unknown is drawn hatched +
// dashed + "?", never green.

const REVEAL_KEY = "lg.traits.revealSensitive"; // shared with the Traits page

const CONF: Record<Confidence, { label: string; term: string; read: string }> = {
  solid: { label: t("确定", "Certain"), term: "confidence_solid", read: t("可以当作事实", "can be taken as fact") },
  fairly: { label: t("比较确定", "Fairly certain"), term: "confidence_fairly", read: t("读作“很可能”", 'read as "very likely"') },
  hint: { label: t("仅是线索", "A hint only"), term: "confidence_hint", read: t("只是一种可能", "only a possibility") },
  unknown: { label: t("无法判断", "Cannot tell"), term: "confidence_unknown", read: t("不知道，不是“正常”", 'unknown, not "normal"') },
};

const CHROM_ZH: Record<string, string> = {
  chrX: t("X 染色体", "chromosome X"),
  chrY: t("Y 染色体", "chromosome Y"),
  chrM: t("线粒体 DNA", "mitochondrial DNA"),
};

/** "chr3, chrX, chrM" -> "3 号染色体、X 染色体、线粒体 DNA" */
function chromNames(chroms: string[]): string {
  return chroms
    .map((c) => CHROM_ZH[c] ?? t(`${c.replace("chr", "")} 号染色体`, `chromosome ${c.replace("chr", "")}`))
    .join(t("、", ", "));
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
        <strong>{t("genomemo 个人基因组报告", "genomemo personal genome report")}</strong>
        <span>
          {t(
            <>
              样本 {id}
              {sample?.label && sample.label !== id ? ` · ${sample.label}` : ""} · 打印于 {today}
            </>,
            <>
              Sample {id}
              {sample?.label && sample.label !== id ? ` · ${sample.label}` : ""} · printed on {today}
            </>,
          )}
        </span>
      </div>
      <PageHeader
        title={t("报告", "Report")}
        lead={t(
          "用通俗的话说明这份基因组数据对你意味着什么、有多确定、可以做什么。每一项后面都有链接，想看细节时再点进去。",
          "In plain words: what these genome data mean for you, how sure we are, and what you can do. Each item has links after it; follow them when you want the details.",
        )}
      >
        <div className="report-actions no-print">
          <button type="button" className="btn btn-small" onClick={() => window.print()}>
            <Icon name="printer" /> {t("打印 / 存为 PDF", "Print / save as PDF")}
          </button>
          <span className="muted small">
            {t(
              "打印版包含“非临床检测”的说明，可以带给医生。",
              'The printed version includes the "not a clinical test" notice, so you can take it to a doctor.',
            )}
          </span>
        </div>
      </PageHeader>

      <p className="callout callout-act report-notice">
        <Icon name="shield" />
        <span>
          <strong>{t("这不是临床检测。", "This is not a clinical test. ")}</strong>
          {data?.notice.replace(t(/^这不是临床检测。/, /^This is not a clinical test\.\s*/), "") ??
            t(
              "结果来自研究级的测序数据和公开数据库，没有经过临床实验室的验证，不能作为诊断依据。",
              "The results come from research-grade sequencing data and public databases, have not been validated by a clinical laboratory, and cannot be used for a diagnosis.",
            )}
        </span>
      </p>

      {loading ? <Loading rows={6} label={t("正在生成报告…", "Building the report…")} /> : null}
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
        {t("数据版本：", "Data versions: ")}
        {[
          ...r.sources.map((s) => `${s.label} ${s.version ?? ""}`.trim()),
          ...(r.modules.findings?.version ? [t(`临床筛查 ${r.modules.findings.version}`, `Clinical screen ${r.modules.findings.version}`)] : []),
          ...(r.modules.pgx?.version ? [`PharmCAT ${r.modules.pgx.version}`] : []),
          ...(r.modules.traits?.version ? [t(`性状面板 ${r.modules.traits.version}`, `Trait panel ${r.modules.traits.version}`)] : []),
          ...(r.modules.candidates?.version
            ? [t(`罕见变异线索 ${r.modules.candidates.version}`, `Rare-variant leads ${r.modules.candidates.version}`)]
            : []),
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
  const question = ask
    ? t(
        `关于报告里的这一条：“${ask}”。它对我意味着什么？有多确定？我需要做什么吗？`,
        `About this item in the report: "${ask}". What does it mean for me? How sure is it? Do I need to do anything?`,
      )
    : "";
  return (
    <footer className="r-links no-print">
      {(links ?? []).map((l) => (
        <SLink key={l.to} to={l.to}>
          {l.label} <Icon name="chevron" size={12} />
        </SLink>
      ))}
      {ask ? (
        <SLink to={`/chat?q=${encodeURIComponent(question)}`} className="r-ask">
          <Icon name="chat" size={12} /> {t("问问这条", "Ask about this")}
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
        <p className="state-title">{t("还没有运行", "Not run yet")}</p>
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
          <span className="r-label">{t("有多确定", "How sure")}</span>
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
          <span className="r-label">{t("可以做什么", "What you can do")}</span>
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
            {g.what ? t(<>：{g.what}</>, <>: {g.what}</>) : null}
          </p>
          <p className="r-pheno">
            <span className="r-label">{t("你的类型", "Your type")}</span>
            <span>
              <strong>{g.phenotype_short}</strong>
              {g.phenotype_short ? t("。", ". ") : ""}
              {g.phenotype_text}
            </span>
          </p>
          {g.population ? <p className="r-pop small muted">{t(<>人群中：{g.population}</>, <>In the population: {g.population}</>)}</p> : null}
        </div>
      ))}
    </div>
  );
}

function drugName(d: ReportDrug) {
  // In English only the English name is shown, whatever the API sends as drug_zh.
  return d.drug_zh && lang !== "en" ? (
    <>
      {d.drug_zh} <span className="muted" lang="en">（{d.drug}）</span>
    </>
  ) : (
    <span lang="en">{d.drug}</span>
  );
}

const ROW_KIND: Record<ReportDrugRow["kind"], string> = {
  change: t("与常规不同", "Differs from the usual"),
  calc: t("需要按指南的剂量算法计算", "Dose to be calculated with the guideline's algorithm"),
  fyi: t("指南认为不需要因此改变用法", "The guideline sees no need to change how it is used because of this"),
};

function DrugList({ drugs }: { drugs: ReportDrug[] }) {
  return (
    <div className="r-drugs">
      <div className="r-label">
        {t("涉及的药物与建议原文（英文原文，供医生阅读）", "Drugs involved and the recommendation text (original English, for your doctor to read)")}
      </div>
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
            {more
              ? t("收起其他来源", "Hide the other sources")
              : t(`其他 ${rest.length} 个来源的原文`, `The text from ${plural(rest.length, "other source", "other sources")}`)}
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
        <p className="small muted">
          {t(
            "指南给出的是一个剂量计算方法（结合基因型、年龄、体重等），需要医生使用。",
            "The guideline gives a way to calculate the dose (from the genotype, age, weight and so on), for a doctor to use.",
          )}
        </p>
      ) : null}
      {x.uncalled_genes.length ? (
        <p className="r-caveat small">
          <Icon name="unknown" size={13} />
          <span>
            {t(
              <>这条建议没有考虑 {x.uncalled_genes.join("、")}（未能判定）。</>,
              <>This recommendation does not take {x.uncalled_genes.join(", ")} into account (could not be called).</>,
            )}
          </span>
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
          {open ? t("收起", "Collapse") : t("展开全文", "Show full text")}
        </button>
      ) : null}
    </>
  );
}

function FyiList({ drugs }: { drugs: ReportDrug[] }) {
  return (
    <div className="r-fyi">
      <div className="r-label">
        {t(
          "知道即可：指南认为这些药不需要因此改变用法",
          "Good to know: the guidelines see no need to change how these drugs are used because of this",
        )}
      </div>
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
      title={t("概括", "Summary")}
      sub={t(
        <>
          这份报告整理出 {total} 条与你有关的结论，按“有多确定”分成三类；另有 {n("unknown")} 项因为数据缺失或检查做不到而无法判断。
          {hiddenSensitive ? ` 另有 ${hiddenSensitive} 条敏感条目默认隐藏，没有计入。` : ""}
        </>,
        <>
          This report sets out {plural(total, "conclusion", "conclusions")} about you, sorted into three groups by "how
          sure"; for another {plural(n("unknown"), "item", "items")} we cannot tell, because data are missing or the check
          cannot be done.
          {hiddenSensitive
            ? ` Another ${plural(hiddenSensitive, "sensitive item is", "sensitive items are")} hidden by default and not counted.`
            : ""}
        </>,
      )}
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
        {t(
          <>
            {frac !== null ? `能评估的范围约占基因组的 ${Math.round(frac * 100)}%` : "这个样本没有可评估区域信息，所有“没有发现”都只能算不知道"}
            {r.coverage.missing_chroms.length ? `；${chromNames(r.coverage.missing_chroms)} 没有数据` : ""}
            。看不到的部分见
            <a href="#blind">“这份数据回答不了什么”</a>。
          </>,
          <>
            {frac !== null
              ? `The part that could be assessed is about ${Math.round(frac * 100)}% of the genome`
              : 'This sample has no information on callable regions, so every "nothing found" only counts as unknown'}
            {r.coverage.missing_chroms.length ? `; there are no data for ${chromNames(r.coverage.missing_chroms)}` : ""}. For
            what cannot be seen, see <a href="#blind">"What these data cannot answer"</a>.
          </>,
        )}
      </p>

      <h3 className="h3">{t("最值得知道的几件事", "The things most worth knowing")}</h3>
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
    const g =
      i.genes
        ?.map((b) => t(`${b.gene}：${b.phenotype_short}。${b.phenotype_text}`, `${b.gene}: ${b.phenotype_short}. ${b.phenotype_text}`))
        .join(" ") ?? "";
    return g;
  }
  // The first sentence of each: Chinese ends a sentence with 。, English with a stop and a space.
  const sentence = t(/(?<=。)/, /(?<=[.!?])\s+/);
  const first = (i.what ?? "").split(sentence)[0];
  return first + (i.todo ? t("", " ") + i.todo.split(sentence)[0] : "");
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
          ? t(
              `${n} 个敏感条目（涉及目前无法预防的疾病风险）正在显示。`,
              `${plural(n, "sensitive item", "sensitive items")} (disease risks that cannot be prevented at present) ${n === 1 ? "is" : "are"} shown.`,
            )
          : t(
              `${n} 个条目涉及目前无法预防的疾病风险，默认隐藏。是否查看由你决定；这个选择与“性状”一节共用。`,
              `${plural(n, "item involves", "items involve")} a disease risk that cannot be prevented at present, hidden by default. Whether to see ${n === 1 ? "it" : "them"} is up to you; this choice is shared with the "Traits" section.`,
            )}
      </span>
      <button type="button" className="btn btn-small" onClick={() => setReveal(!reveal)} aria-pressed={reveal}>
        {reveal ? t("重新隐藏", "Hide again") : t("显示敏感条目", "Show sensitive items")}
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
      title={t("与健康相关的发现", "Findings about your health")}
      sub={t(
        "已知会致病的变异中，你携带的、而且可能与你自己的健康有关的那些。",
        "Of the variants known to cause disease, the ones you carry that may matter for your own health.",
      )}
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
          <h3 className="h3">{t("线粒体 DNA", "Mitochondrial DNA")}</h3>
          <p className="r-sub-note">
            {t(
              <>
                <Term k="mito">线粒体 DNA</Term> 只从母亲遗传，每个细胞里有很多份拷贝，所以这里看的是“多大比例的拷贝带有某个变异”，规则和上面不同，单独列出。
              </>,
              <>
                <Term k="mito">Mitochondrial DNA</Term> is inherited from the mother only, and each cell has many copies, so what
                counts here is "what share of the copies carries a variant"; the rules differ from those above, so it is
                listed on its own.
              </>,
            )}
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
      <h3 className="h3">{t("重复序列扩增（从原始测序读段补查）", "Repeat expansions (checked further from the raw sequencing reads)")}</h3>
      <p className="r-sub-note">
        <Marked text={p.intro} />
      </p>
      {p.n_sensitive ? (
        <div className="r-sensitive no-print">
          <Icon name={reveal ? "eye" : "eyeOff"} />
          <span>
            {reveal
              ? t(
                  `${p.n_sensitive} 个敏感位点的结果正在显示。`,
                  `The results for ${plural(p.n_sensitive, "sensitive site", "sensitive sites")} are shown.`,
                )
              : p.sensitive_note}
          </span>
          <button type="button" className="btn btn-small" onClick={() => setReveal(!reveal)} aria-pressed={reveal}>
            {reveal ? t("重新隐藏", "Hide again") : t("显示敏感条目", "Show sensitive items")}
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
              {t(
                <>
                  没有看到变长的位点（{plain.length} 个）：{plain.map((c) => `${c.gene}（${c.name}）`).join("、")}。
                </>,
                <>
                  Sites with no expansion seen ({plain.length}): {plain.map((c) => `${c.gene} (${c.name})`).join(", ")}.
                </>,
              )}
            </li>
          ) : null}
          {doubtful.map((c) => (
            <li key={c.locus}>
              {t(
                <>
                  {c.gene}（{c.name}）：没有看到变长，但把握较低：{c.doubt}。
                </>,
                <>
                  {c.gene} ({c.name}): no expansion seen, but with low confidence: {c.doubt}.
                </>,
              )}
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
      title={t("携带者状态", "Carrier status")}
      sub={t(
        <>
          <Term k="carrier">携带者</Term>带有一份<Term k="recessive">隐性遗传</Term>病的致病变异，通常不影响自己的健康，主要与生育有关。
        </>,
        <>
          A <Term k="carrier">carrier</Term> carries one copy of a disease-causing variant for a{" "}
          <Term k="recessive">recessive</Term> disease; it usually does not affect their own health and matters mainly for
          having children.
        </>,
      )}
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
          <h3 className="h3">{t("从原始测序读段补查的项目", "Items checked further from the raw sequencing reads")}</h3>
          <p className="r-sub-note">
            {t(
              "有些携带者项目在变异列表里看不到：要数基因有几份拷贝，或者要把基因和它几乎相同的“复制品”分开。所以用专门工具回到原始测序读段去查。结果是推断，不是临床检测。",
              'Some carrier items cannot be seen in the variant list (VCF): they need the copies of a gene counted, or the gene told apart from its near-identical "duplicate". So dedicated tools go back to the raw sequencing reads to check. The results are inferences, not a clinical test.',
            )}
          </p>
          <SensitiveNote n={nSensitive(p.checks)} reveal={reveal} setReveal={setReveal} />
          <div className="r-items">
            {checks.map((i) => (
              <ItemCard key={i.id} item={i} />
            ))}
          </div>
        </div>
      ) : null}
      {p.exons ? <ExonsBlock e={p.exons} /> : null}
    </Section>
  );
}

/** Exon-level copy number of the carrier genes (report.py, "exon copies"): absent when the step never ran. */
function ExonsBlock({ e }: { e: ReportExonsBlock }) {
  return (
    <div className="r-sub" id="carrier-exons">
      <h3 className="h3">{t("整段外显子的缺失和重复", "Deletions and duplications of whole exons")}</h3>
      <p className="r-sub-note">
        <Marked text={e.line} />
        {e.link ? (
          <>
            {" "}
            <SLink to={e.link.to}>{e.link.label}</SLink>
          </>
        ) : null}
      </p>
      {e.items.length ? (
        <div className="r-items">
          {e.items.map((i) => (
            <ItemCard key={i.id} item={i} />
          ))}
        </div>
      ) : null}
      {e.pointers.map((x) => (
        <p key={x.id} className="r-note">
          <Marked text={x.text} /> <a href={`#${anchorOf(x.to)}`}>{t("去看那一条", "Go to that item")}</a>
        </p>
      ))}
      {e.info ? (
        <p className="r-note">
          <Marked text={e.info} />
        </p>
      ) : null}
    </div>
  );
}

/** Leads beyond ClinVar (genomemo.candidates): predictions only, so every item is 仅是线索. The structural-variant
 *  leads (genomemo.sv_leads) follow as a block of their own; absent when no SV file is registered. */
function LeadsSection({ r }: { r: ReportData }) {
  const p = r.leads;
  if (!p)
    return r.sv_leads ? (
      <Section id="leads" title={t("ClinVar 之外的线索", "Leads beyond ClinVar")}>
        <SvLeadsBlock r={r} />
      </Section>
    ) : null;
  return (
    <Section
      id="leads"
      title={t("ClinVar 之外的线索", "Leads beyond ClinVar")}
      sub={t(
        <>
          按计算机预测挑出的罕见变异，全部只算<Term k="confidence_hint">仅是线索</Term>，不是诊断。
        </>,
        <>
          Rare variants picked out by computer predictions. Every one of them is{" "}
          <Term k="confidence_hint">a hint only</Term>, not a diagnosis.
        </>,
      )}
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
      <h3 className="h3">
        {t(
          <>
            大片段的缺失和重复（<Term k="cnv">结构变异</Term>）
          </>,
          <>
            Large deletions and duplications (<Term k="cnv">structural variants</Term>)
          </>,
        )}
      </h3>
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
      <h3 className="h3">{t("常见的整基因缺失（从原始测序读段补查）", "Common whole-gene deletions (checked further from the raw sequencing reads)")}</h3>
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
      title={t("用药", "Drugs")}
      sub={t(
        <>
          基因会影响某些药物在体内的代谢和效果（<Term k="pgx">药物基因组学</Term>）。只列出你的基因型会改变常规用法的药。
        </>,
        <>
          Genes affect how some drugs are processed in the body and how well they work (<Term k="pgx">pharmacogenomics</Term>).
          Only the drugs whose usual use your genotype changes are listed.
        </>,
      )}
    >
      {notRun(p) ? (
        <NotRun p={p} />
      ) : (
        <>
          <p className="callout callout-neutral r-doctor">
            <Icon name="pill" />
            <span>
              {t(
                <>
                  <strong>请把这一部分给开药的医生看。</strong>
                  <Marked text={p.intro} />
                  不要自行开始、停止或调整任何药物。
                </>,
                <>
                  <strong>Please show this part to the doctor who prescribes your drugs.</strong> <Marked text={p.intro} /> Do
                  not start, stop or change any drug on your own.
                </>,
              )}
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
              <h3 className="h3">
                {t("类型与多数人不同，但不需要因此改变用药", "A type that differs from most people's, but no need to change drugs because of it")}
              </h3>
              <ul className="r-plain-list">
                {p.no_change.map((g) => (
                  <li key={g.gene}>
                    {t(
                      <>
                        <span className="mono strong">{g.gene}</span>（{g.phenotype_short}）：{g.phenotype_text}
                      </>,
                      <>
                        <span className="mono strong">{g.gene}</span> ({g.phenotype_short}): {g.phenotype_text}
                      </>,
                    )}
                    {g.population ? (
                      <span className="small muted">{t(<> 人群中：{g.population}</>, <> In the population: {g.population}</>)}</span>
                    ) : null}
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
                        {t("详情", "Details")}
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
                <Icon name="unknown" />{" "}
                {t(<>没能判定的用药基因（{p.uncalled.length}）</>, <>Drug genes that could not be called ({p.uncalled.length})</>)}
              </h3>
              <p className="section-sub">
                {t(
                  "这些基因没有结果：不是“正常”，而是“不知道”。依赖它们的用药建议因此缺失。",
                  'These genes have no result: not "normal", but "don\'t know". The drug recommendations that depend on them are therefore missing.',
                )}
              </p>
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
                        <span className="r-label">{t("影响的药物", "Drugs affected")}</span> {u.drugs_text}
                        {u.n_drugs ? t(`（共 ${u.n_drugs} 种）`, ` (${u.n_drugs} in all)`) : ""}
                      </p>
                    ) : null}
                    {u.todo ? (
                      <p className="small r-todo-inline">
                        <span className="r-label">{t("可以做什么", "What you can do")}</span> {u.todo}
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
      <Section id="traits" title={t("性状", "Traits")}>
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
    <Section id="traits" title={t("性状", "Traits")} sub={p.intro}>
      {nSensitive ? (
        <div className="r-sensitive no-print">
          <Icon name={reveal ? "eye" : "eyeOff"} />
          <span>
            {reveal
              ? t(
                  `${nSensitive} 个敏感条目（涉及疾病风险）正在显示。`,
                  `${plural(nSensitive, "sensitive item", "sensitive items")} (involving disease risk) ${nSensitive === 1 ? "is" : "are"} shown.`,
                )
              : t(
                  `${nSensitive} 个条目涉及疾病风险等敏感信息，结果默认隐藏。是否查看由你决定；这个选择与“性状”页共用。`,
                  `${plural(nSensitive, "item involves", "items involve")} sensitive information such as disease risk, so the results are hidden by default. Whether to see them is up to you; this choice is shared with the "Traits" page.`,
                )}
          </span>
          <button type="button" className="btn btn-small" onClick={() => setReveal(!reveal)} aria-pressed={reveal}>
            {reveal ? t("重新隐藏", "Hide again") : t("显示敏感条目", "Show sensitive items")}
          </button>
        </div>
      ) : null}
      {[...groups.entries()].map(([key, g]) => (
        <div key={key} className="r-trait-group">
          <h3 className="h3">
            {g.title}
            <SLink to={`/traits#cat-${key}`} className="no-print small r-group-link">
              {t("详情", "Details")} <Icon name="chevron" size={12} />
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
            {t(<>只能当作线索的 {p.hints.length} 项</>, <>{plural(p.hints.length, "item", "items")} to take only as a hint</>)}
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
            <Icon name="unknown" />{" "}
            {t(<>无法判读的 {p.unreadable.length} 项</>, <>{plural(p.unreadable.length, "item", "items")} that cannot be read</>)}
          </h3>
          <p className="section-sub">{t("这表示“不知道”，不表示“正常”或“未携带”。", 'This means "don\'t know", not "normal" or "not carried".')}</p>
          <ul className="r-plain-list">
            {p.unreadable.map((i) => (
              <li key={i.id}>
                {i.title}
                {hidden(i) ? (
                  <span className="muted">{t("：（敏感，已隐藏）", ": (sensitive, hidden)")}</span>
                ) : (
                  <span className="muted">{t(<>：{i.reason}</>, <>: {i.reason}</>)}</span>
                )}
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
        <span className="muted small">{t("敏感条目，结果已隐藏", "Sensitive item, result hidden")}</span>
        <button type="button" className="link-btn no-print" onClick={onShow}>
          {t("显示", "Show")}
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
            {open ? t("收起", "Collapse") : t("说明", "Notes")}
          </button>
        ) : null}
      </div>
      <div className="r-trait-more" hidden={!open}>
        {item.what ? <p>{item.what}</p> : null}
        {item.sure ? (
          <p className="small muted">
            {t(
              <>
                有多确定：<Marked text={item.sure} />
              </>,
              <>
                How sure: <Marked text={item.sure} />
              </>,
            )}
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
      <h3 className="h3">{t("母系和父系", "Maternal and paternal lines")}</h3>
      {p.status === "not_run" ? (
        <NotRun p={{ status: "not_run", text: p.text ?? "", command: p.command }} />
      ) : (
        <>
          <p className="r-sub-note">
            {t(
              "两条单独的祖先线，和上面按全基因组算的结果是两回事。",
              "Two single lines of ancestors, a different thing from the genome-wide result above.",
            )}
          </p>
          <ul className="r-ancestry">
            {(p.lines ?? []).map((l) => (
              <li key={l.id} className={l.confidence ? `conf-${l.confidence}` : undefined}>
                <LineageChip l={l} />
                <span>
                  <strong>{t(<>{l.title}：</>, <>{l.title}: </>)}</strong>
                  <Marked text={l.text} />
                  {l.hint ? ` ${l.hint}` : null}
                </span>
              </li>
            ))}
          </ul>
          <p className="r-lower">
            <Marked text={p.limits} />{" "}
            <SLink to="/ancestry" className="no-print r-lower-link">
              {t("祖源页", "Ancestry page")}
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
    <Section
      id="ancestry"
      title={t("祖源", "Ancestry")}
      sub={t(
        "这份基因组在遗传上和哪些人群最像。与健康无关，也不计入上面的统计。",
        "Which populations this genome is genetically most like. It has nothing to do with health and is not counted in the totals above.",
      )}
    >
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
      {p.groups ? <GroupLine p={p.groups} /> : null}
      {p.lineages ? <LineageLines p={p.lineages} /> : null}
    </Section>
  );
}

/** The wider reference groups (`genomemo ancestry groups`): one line, outside the counts and the top list. */
function GroupLine({ p }: { p: AncestryGroupsPlain }) {
  return (
    <div className="r-sub r-groups">
      <h3 className="h3">{t("更广的参考人群", "A wider set of reference groups")}</h3>
      {p.status === "not_run" ? (
        <NotRun p={{ status: "not_run", text: p.text ?? "", command: p.command ?? "" }} />
      ) : (
        <>
          <ul className="r-ancestry">
            <li className={`conf-${p.confidence ?? "unknown"}`}>
              <ConfidenceChip c={p.confidence ?? "unknown"} />
              <span>
                <Marked text={p.text} />
              </span>
            </li>
          </ul>
          <p className="r-lower">
            <Marked text={p.limits} />{" "}
            <SLink to="/ancestry#anc-groups" className="no-print r-lower-link">
              {t("祖源页", "Ancestry page")}
            </SLink>
          </p>
        </>
      )}
    </div>
  );
}

function PrsSection({ r }: { r: ReportData }) {
  const p = r.prs;
  if (!p) return null;
  return (
    <Section
      id="prs"
      title={t("多基因评分", "Polygenic scores")}
      sub={t(
        "常见变异加在一起的统计倾向，每一项都只算“仅是线索”，不计入上面的统计。评分高的人很多一辈子也不会得这个病。",
        'Statistical tendencies from many common variants added together. Each one counts as "a hint only" and is not counted in the totals above. Many people with a high score never get the disease in their whole life.',
      )}
    >
      {p.status === "not_run" ? (
        <NotRun p={{ status: "not_run", text: p.text ?? "", command: p.command ?? "" }} />
      ) : (
        <>
          {p.status === "unknown" ? (
            <p className="callout callout-unknown">
              <Icon name="unknown" />
              <span>
                {t(
                  <>
                    <strong>无法判断。</strong>没有一个评分能放进参考人群里比较，原因见下。这不是“正常”。
                  </>,
                  <>
                    <strong>Cannot tell.</strong> Not one score could be compared within the reference population; the reasons
                    are below. This is not "normal".
                  </>,
                )}
              </span>
            </p>
          ) : null}
          {/* one list per group of the panel (cardiometabolic, cancer, other, pipeline check), in the panel's order */}
          {[...PRS_GROUP_ORDER, null].map((g) => {
            const items = (p.items ?? []).filter((i) => (i.group ?? (i.kind === "quantitative" ? "check" : null)) === g);
            if (!items.length) return null;
            return (
              <div key={g ?? "none"} className="r-prs-group">
                {g ? <h3 className="r-prs-group-title">{PRS_GROUP[g] ?? g}</h3> : null}
                <ul className="r-prs-list">
                  {items.map((i) => (
                    <li key={i.id} className={`conf-${i.confidence ?? "unknown"}`}>
                      <ConfidenceChip c={i.confidence ?? "unknown"} />
                      <span>
                        {i.confidence === "hint" ? null : <strong>{t(<>{i.title}：</>, <>{i.title}: </>)}</strong>}
                        <Marked text={i.short ?? i.text} />
                      </span>
                    </li>
                  ))}
                </ul>
              </div>
            );
          })}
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
    <Section
      id="blind"
      title={t("这份数据回答不了什么", "What these data cannot answer")}
      sub={t(
        "下面这些情况，“没有发现”只说明没有检查，不能当作阴性结果。",
        'In the cases below, "nothing found" only means it was not checked and cannot be taken as a negative result.',
      )}
    >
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
        {t(
          <>
            数据层面的细节（变异数量、各染色体的覆盖情况、数据来源）见<SLink to="/data">数据概况</SLink>。
          </>,
          <>
            Details about the data (the number of variants, the coverage of each chromosome, the data sources) are on the{" "}
            <SLink to="/data">Data overview</SLink> page.
          </>,
        )}
      </p>
    </Section>
  );
}

function NextSection({ r }: { r: ReportData }) {
  return (
    <Section id="next" title={t("下一步", "Next steps")}>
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
      title={t("术语表", "Glossary")}
      sub={t(
        "报告里用到的词。在页面上把鼠标停在带虚线的词上（或点一下），也能看到解释。",
        "Words used in the report. On the page you can also see the explanation by resting the mouse on a word with a dashed underline (or tapping it).",
      )}
      actions={
        <button type="button" className="btn btn-small no-print" onClick={() => setOpen(!open)} aria-expanded={open}>
          {open ? t("收起", "Collapse") : t(`展开 ${list.length} 个词`, `Show ${plural(list.length, "term", "terms")}`)}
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
