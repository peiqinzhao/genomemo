import { useEffect, useMemo, useRef, useState } from "react";
import { useLocation } from "react-router";
import { useApi } from "../api/client";
import { ApiError } from "../api/client";
import type {
  CarrierExons,
  CarrierGene,
  CarrierResponse,
  Finding,
  FindingsResponse,
  MildWording,
  MitoResponse,
  MitoVariant,
} from "../api/types";
import { ConflictBar } from "../components/clinvar";
import { Marked, Term } from "../components/Term";
import { Icon } from "../components/Icon";
import {
  AfValue,
  Collapsible,
  Empty,
  ErrorState,
  ExtLink,
  GenotypeGlyph,
  Loading,
  MoreList,
  NotGenerated,
  PageHeader,
  Pill,
  QualityLine,
  SigBadge,
  Stars,
  VariantLinks,
} from "../components/ui";
import * as fmt from "../lib/format";
import { plural, t } from "../lib/i18n";
import {
  aaShort,
  CARRIER_COVERAGE,
  CARRIER_INHERITANCE,
  CARRIER_PATTERN,
  CARRIER_STATUS,
  CARRIER_STATUS_ORDER,
  copiesText,
  EXON_SOURCE,
  csqLabel,
  MITO_DATA_STATUS,
  MITO_FLAG,
  MITO_STATE,
  MITO_STATUS,
  MITO_TIER,
  MOI_SOURCE,
  moiLabel,
  moiList,
  MILD_PATTERN,
  PATTERN,
  reasonText,
  sigLabel,
  tierBasis,
  TIERS,
  ZYGOSITY_SHORT,
  type TierInfo,
} from "../lib/labels";
import { SLink, useSample } from "../lib/sample";
import { ItemCard, useReveal } from "./Report";

function matches(f: Finding, q: string): boolean {
  if (!q) return true;
  const hay = [f.gene, f.rsid, f.conditions, f.consequence, f.aa_change, `${f.chrom}:${f.pos}`, sigLabel(f.sig)]
    .filter(Boolean)
    .join(" ")
    .toLowerCase();
  return q
    .toLowerCase()
    .split(/\s+/)
    .every((w) => hay.includes(w));
}

export default function Findings() {
  const { sample, meta } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<FindingsResponse>(`/api/samples/${id}/findings`);
  const [q, setQ] = useState("");
  const source = meta.data?.sources.find((s) => s.name === `findings_${id}`);

  const byTier = useMemo(() => {
    const m = new Map<string, Finding[]>();
    for (const f of data?.rows ?? []) {
      if (!matches(f, q.trim())) continue;
      const list = m.get(f.tier) ?? [];
      list.push(f);
      m.set(f.tier, list);
    }
    return m;
  }, [data, q]);

  const totalAll = data?.rows.length ?? 0;
  const totalShown = [...byTier.values()].reduce((a, l) => a + l.length, 0);
  const unknownTiers = [...byTier.keys()].filter((t) => !TIERS.some((x) => x.id === t));

  return (
    <div className="page">
      <PageHeader
        title={t("临床发现", "Clinical findings")}
        lead={t(
          <>
            这个样本携带的、在 <Term k="clinvar">ClinVar</Term> 中有记录的变异，按“对你可能意味着什么”分级。规则保守且公开，每一条都写明了它为什么在这一级。
          </>,
          <>
            Variants this sample carries that are listed in <Term k="clinvar">ClinVar</Term>, sorted into levels by "what
            it may mean for you". The rules are cautious and open, and each entry says why it is at its level.
          </>,
        )}
      >
        <RulesBox version={source?.version ?? null} />
      </PageHeader>

      {loading ? <Loading rows={6} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data && !data.available ? (
        <NotGenerated what={t("临床筛查结果", "Clinical screen results")} command={`uv run genomemo screen -s ${id}`} onRecheck={reload} />
      ) : null}

      {data?.available ? (
        <>
          <nav className="tier-nav" aria-label={t("分级导航", "Levels")}>
            {TIERS.map((t) => {
              const n = data.rows.filter((r) => r.tier === t.id).length;
              return (
                <a key={t.id} href={`#tier-${t.id}`} className={`tier-chip tier-${t.id} ${n ? "" : "is-zero"}`}>
                  <Icon name={t.id} size={14} />
                  <span>{t.short}</span>
                  <span className="tier-chip-n">{n}</span>
                </a>
              );
            })}
          </nav>

          <div className="toolbar">
            <label className="search-field">
              <Icon name="search" />
              <span className="sr-only">{t("筛选", "Filter")}</span>
              <input
                type="search"
                value={q}
                onChange={(e) => setQ(e.target.value)}
                placeholder={t("按基因、疾病、rsID 或位置筛选", "Filter by gene, disease, rsID or position")}
              />
            </label>
            {q ? (
              <span className="muted">
                {t(<>匹配 {totalShown} / {totalAll} 条</>, <>{totalShown} / {totalAll} match</>)}
              </span>
            ) : (
              <span className="muted">{t(<>共 {totalAll} 条</>, <>{totalAll} in total</>)}</span>
            )}
          </div>

          {TIERS.map((t) => (
            <TierSection key={t.id} tier={t} rows={byTier.get(t.id) ?? []} filtering={Boolean(q.trim())} />
          ))}
          {unknownTiers.map((u) => (
            <TierSection
              key={u}
              tier={{
                id: u as TierInfo["id"],
                label: t(`其他分级：${u}`, `Other level: ${u}`),
                short: u,
                intro: t("前端尚不认识的分级。", "A level the page does not recognise yet."),
                collapsed: true,
              }}
              rows={byTier.get(u) ?? []}
              filtering={Boolean(q.trim())}
            />
          ))}
        </>
      ) : null}

      <CarrierSection id={id} ready={!loading} />
      <MitoSection id={id} />
    </div>
  );
}

const CARRIER_TONE: Record<string, string> = { carrier: "carrier", look: "look", check: "uncertain", neutral: "neutral", unknown: "unknown" };

function CarrierPill({ status }: { status: string }) {
  const s = CARRIER_STATUS[status];
  const tone = CARRIER_TONE[s?.tone ?? "neutral"];
  return (
    <Pill tone={tone} title={s?.label ?? status}>
      {status === "not_assessable" ? "? " : null}
      {s?.short ?? status}
    </Pill>
  );
}

function pct(x: number | null | undefined): string {
  return x === null || x === undefined ? "—" : `${Math.round(x * 100)}%`;
}

/** Carrier screening gene by gene (`genomemo carrier run`), for the ACMG Tier 3 list. The summary counts and every
 *  sentence come from the API; a sensitive row (FMR1 once the repeats were sized) stays hidden, in the table and
 *  in the cards, until the reader chooses to see sensitive items (the same setting as the report and 性状). */
/** `ready`: the tiers above have loaded, so scrolling to #carrier lands where the section will stay. */
function CarrierSection({ id, ready }: { id: string; ready: boolean }) {
  const { data, error, loading, reload } = useApi<CarrierResponse>(`/api/samples/${id}/carrier`);
  const [reveal, setReveal] = useReveal();
  const [filter, setFilter] = useState<string>("all");
  const location = useLocation();
  const ref = useRef<HTMLElement>(null);
  useEffect(() => {
    if (location.hash === "#carrier" && ready && (data || error)) requestAnimationFrame(() => ref.current?.scrollIntoView({ block: "start" }));
  }, [location.hash, data, error, ready]);
  const genes = data?.genes ?? [];
  const hidden = (g: CarrierGene) => g.sensitive && !reveal;
  const rows = genes.filter((g) => filter === "all" || (g.status === filter && !hidden(g)));
  const cards = (data?.cards ?? []).filter((c) => reveal || !c.sensitive);
  const carrierCards = cards.filter((c) => c.kind !== "carrier_unclear" && c.state !== "unclear");
  const unclearCards = cards.filter((c) => c.kind === "carrier_unclear" || c.state === "unclear");
  const s = data?.summary;
  // A server older than this section answers 404 (or, behind the SPA fallback, a page that is not JSON): no result,
  // never "nothing found". An unknown sample is a 404 that names the sample and stays an error.
  const noEndpoint =
    error instanceof ApiError && !error.network && ((error.status === 404 && !/sample/i.test(error.detail)) || error.status < 300);

  return (
    <section className="tier-section carrier-section" id="carrier" ref={ref} aria-labelledby="carrier-h">
      <h2 className="tier-head carrier-head" id="carrier-h">
        <span className="tier-title">{t("携带者筛查（按 ACMG 推荐的基因清单）", "Carrier screening (on the gene list ACMG recommends)")}</span>
        {s ? <span className="tier-count">{t(`${s.n_genes} 个基因`, plural(s.n_genes, "gene", "genes"))}</span> : null}
      </h2>
      {data?.intro ? (
        <p className="tier-intro">
          <Marked text={data.intro} />
        </p>
      ) : (
        <p className="tier-intro">
          {t(
            <>
              逐个基因回答：你是不是某种<Term k="recessive">隐性遗传</Term>病或 X 连锁遗传病的<Term k="carrier">携带者</Term>。它关系的是孩子，通常不影响你自己。
            </>,
            <>
              Answered gene by gene: are you a <Term k="carrier">carrier</Term> of a <Term k="recessive">recessive</Term> or
              X-linked disease? It matters for children and usually does not affect you yourself.
            </>,
          )}
        </p>
      )}
      {loading ? <Loading rows={2} /> : null}
      {noEndpoint ? (
        <div className="state state-pending">
          <Icon name="flask" size={22} />
          <div>
            <p className="state-title">{t("这个服务器版本还没有携带者筛查", "This server version does not have carrier screening yet")}</p>
            <p>
              {t(
                "后台不认识这项分析，所以这里没有任何结果——这既不是“正常”，也不是“异常”。更新 genomemo 后重启 genomemo serve。",
                'The backend does not know this analysis, so there is no result here at all: this is neither "normal" nor "abnormal". Update genomemo, then restart genomemo serve.',
              )}
            </p>
          </div>
        </div>
      ) : error ? (
        <ErrorState error={error} onRetry={reload} />
      ) : null}
      {data && !data.available ? <NotGenerated what={t("携带者筛查结果", "Carrier screening results")} command={data.command} onRecheck={reload} /> : null}
      {data?.available && s ? (
        <>
          <p className="carrier-summary">
            <strong>{t(<>{s.sentence}。</>, <>{s.sentence}.</>)}</strong>
          </p>
          {data.off_list_note ? (
            <p className="muted small carrier-off-list">
              <Marked text={data.off_list_note} /> <a href="#tier-carrier">{t("看携带者一级", "See the carrier level")}</a>
            </p>
          ) : null}
          <div className="carrier-notes">
            <p className="carrier-callout">
              <Icon name="info" size={16} />
              <span>
                <Marked text={data.not_clinical} />
              </span>
            </p>
            <p className="muted small">
              <Marked text={data.negative} />
            </p>
            {data.sex_note ? (
              <p className="muted small">
                <Marked text={data.sex_note} />
              </p>
            ) : null}
            {data.missing_steps?.length ? (
              <p className="muted small">
                {t(
                  "这些从原始测序读段补查的步骤没有为这个样本运行，相关基因因此“无法评估”：",
                  'These steps, which check further from the raw sequencing reads, were not run for this sample, so the genes they cover read "could not be assessed":',
                )}
                {data.missing_steps.map((c) => (
                  <code key={c} className="carrier-cmd">
                    {c}
                  </code>
                ))}
              </p>
            ) : null}
          </div>
          {s.hidden_genes.length ? (
            <div className="r-sensitive no-print">
              <Icon name={reveal ? "eye" : "eyeOff"} />
              <span>
                {reveal
                  ? t(
                      `${s.hidden_genes.join("、")} 的结果正在显示（它仍然不计入上面的数字）。`,
                      s.hidden_genes.length === 1
                        ? `The result for ${s.hidden_genes[0]} is shown (it still does not count in the numbers above).`
                        : `The results for ${s.hidden_genes.join(", ")} are shown (they still do not count in the numbers above).`,
                    )
                  : s.hidden_note}
              </span>
              <button type="button" className="btn btn-small" onClick={() => setReveal(!reveal)} aria-pressed={reveal}>
                {reveal ? t("重新隐藏", "Hide again") : t("显示敏感条目", "Show sensitive items")}
              </button>
            </div>
          ) : null}
          {carrierCards.length ? (
            <div className="carrier-cards">
              <h3 className="h3">{t("携带者", "Carrier")}</h3>
              <div className="r-items">
                {carrierCards.map((i) => (
                  <ItemCard key={i.id} item={i} />
                ))}
              </div>
            </div>
          ) : null}
          {unclearCards.length ? (
            <div className="carrier-cards">
              <h3 className="h3">{t("看到了，但说不清", "Seen, but unclear")}</h3>
              <div className="r-items">
                {unclearCards.map((i) => (
                  <ItemCard key={i.id} item={i} />
                ))}
              </div>
            </div>
          ) : null}
          {data.exons ? <CarrierExonsBlock e={data.exons} /> : null}
          <div className="carrier-table">
            <h3 className="h3">{t("逐个基因", "Gene by gene")}</h3>
            <div className="toggle-row carrier-filter" role="group" aria-label={t("按结果筛选", "Filter by result")}>
              {["all", ...CARRIER_STATUS_ORDER].map((st) => {
                const n = st === "all" ? genes.length : genes.filter((g) => g.status === st && !hidden(g)).length;
                return (
                  <button
                    key={st}
                    type="button"
                    className={`toggle ${filter === st ? "is-on" : ""}`}
                    aria-pressed={filter === st}
                    onClick={() => setFilter(st)}
                  >
                    {st === "all" ? t("全部", "All") : CARRIER_STATUS[st].short}
                    <span className="carrier-filter-n">{n}</span>
                  </button>
                );
              })}
            </div>
            <div className="table-wrap">
              <table className="table table-compact carrier-genes">
                <thead>
                  <tr>
                    <th>{t("基因", "Gene")}</th>
                    <th>{t("疾病", "Disease")}</th>
                    <th className="nowrap">{t("遗传方式", "Inheritance")}</th>
                    <th>{t("结果", "Result")}</th>
                    <th
                      className="num"
                      title={t(
                        "标准转录本编码区里，落在可评估区域内的比例",
                        "The share of the canonical transcript's coding region that lies inside the callable regions",
                      )}
                    >
                      {t("编码区可评估", "Coding region callable")}
                    </th>
                    <th
                      className="num"
                      title={t(
                        "ClinVar 里 2 星及以上的致病或可能致病位点，有多少个能读出基因型",
                        "How many of ClinVar's pathogenic or likely pathogenic sites with 2 stars or more have a genotype that could be read",
                      )}
                    >
                      {t("已知致病位点测得到（2 星及以上）", "Known pathogenic sites read (2 stars or more)")}
                    </th>
                    <th>{t("说明与看不到的", "Notes and what cannot be seen")}</th>
                  </tr>
                </thead>
                <tbody>
                  {rows.map((g) => (hidden(g) ? <CarrierHiddenRow key={g.gene} g={g} /> : <CarrierRow key={g.gene} g={g} />))}
                </tbody>
              </table>
            </div>
            {!rows.length ? <p className="muted small">{t("没有这一类结果的基因。", "No gene has this result.")}</p> : null}
          </div>
          <Collapsible
            summary={t(
              "对每个基因都看不到的变异类型，以及这份清单从哪里来",
              "Variant types that cannot be seen in any gene, and where this list comes from",
            )}
            level={3}
          >
            <ul className="carrier-plain-list">
              {(data.general_not_seen ?? []).map((n) => (
                <li key={n.key}>
                  <Marked text={n.text} />
                </li>
              ))}
            </ul>
            <p className="muted small">
              <Marked text={data.list_note} />
            </p>
            <p className="muted small">
              <Marked text={data.freq_note} />
            </p>
            {data.panel?.read ? (
              <p className="muted small">{t(<>清单的读取方式：{data.panel.read}。</>, <>How the list was read: {data.panel.read}.</>)}</p>
            ) : null}
          </Collapsible>
        </>
      ) : null}
    </section>
  );
}

function CarrierRow({ g }: { g: CarrierGene }) {
  const c = g.coverage;
  const assessed = c.coverage_level !== "none" && c.cds_callable_share !== null;
  return (
    <tr className={`carrier-row carrier-${g.status}`}>
      <td>
        <SLink to={`/gene/${g.gene}`} className="mono">
          {g.gene}
        </SLink>
        {g.paper_symbol && g.paper_symbol !== g.gene ? <div className="muted small">{t(<>论文写作 {g.paper_symbol}</>, <>The paper writes {g.paper_symbol}</>)}</div> : null}
      </td>
      <td>
        {g.condition_zh}
        {g.paper_frequency ? <div className="muted small">{t(<>论文列出的携带率：{g.paper_frequency}</>, <>Carrier rate listed in the paper: {g.paper_frequency}</>)}</div> : null}
      </td>
      <td className="nowrap">{CARRIER_INHERITANCE[g.inheritance] ?? g.inheritance}</td>
      <td>
        <CarrierPill status={g.status} />
        {g.pattern && CARRIER_PATTERN[g.pattern] && g.status !== "none_found" ? (
          <div className="muted small">{CARRIER_PATTERN[g.pattern]}</div>
        ) : null}
      </td>
      <td className="num">
        {assessed ? pct(c.cds_callable_share) : "—"}
        {assessed ? <div className="muted small">{CARRIER_COVERAGE[c.coverage_level] ?? c.coverage_level}</div> : null}
      </td>
      <td className="num">{c.plp2_sites ? `${c.plp2_sites_assessable ?? 0} / ${c.plp2_sites}` : t("无", "None")}</td>
      <td className="carrier-note">
        <Marked text={g.note} />
        {g.lead_note ? (
          <div className="muted small">
            <Marked text={g.lead_note} /> <SLink to="/leads">{t("罕见变异线索", "Rare-variant leads")}</SLink>
          </div>
        ) : null}
        {g.review_note ? (
          <div className="muted small">
            <Marked text={g.review_note} />
          </div>
        ) : null}
        {g.exon_note ? (
          <div className="muted small">
            <Marked text={g.exon_note} />
          </div>
        ) : null}
        {g.tract_note ? (
          <div className="muted small">
            <Marked text={g.tract_note} />
          </div>
        ) : null}
        {g.exon_line ? (
          <div className="muted small carrier-exon-line">
            <Marked text={g.exon_line} />
          </div>
        ) : null}
        {g.link ? (
          <div className="small">
            <SLink to={g.link.to}>{g.link.label}</SLink>
          </div>
        ) : null}
        {g.not_seen.length ? (
          <details className="carrier-not-seen">
            <summary>{t(<>看不到的（{g.not_seen.length}）</>, <>What cannot be seen ({g.not_seen.length})</>)}</summary>
            <ul>
              {g.not_seen.map((n) => (
                <li key={n.key}>
                  <Marked text={n.text} />
                </li>
              ))}
            </ul>
          </details>
        ) : null}
      </td>
    </tr>
  );
}

/** Exon-level copy number of the carrier genes (`genomemo reads exons`): what was read, the reported changes (the
 *  sensitive rows are left out by the server) and the measured detection limits. */
function CarrierExonsBlock({ e }: { e: CarrierExons }) {
  const events = e.events ?? [];
  return (
    <div className="carrier-exons" id="carrier-exons">
      <h3 className="h3">{t("整段外显子的缺失和重复", "Deletions and duplications of whole exons")}</h3>
      <p className="small">
        <Marked text={e.line} />
      </p>
      {events.length ? (
        <ul className="carrier-exon-events">
          {events.map((x, i) => (
            <li key={`${x.gene}-${x.source}-${x.first_rank}-${i}`}>
              <SLink to={`/gene/${x.gene}`} className="mono">
                {x.gene}
              </SLink>{" "}
              <span className="muted small">({x.condition})</span>{" "}
              <Marked text={x.text} />{" "}
              <span className="pill">{EXON_SOURCE[x.source] ?? x.source}</span>{" "}
              <span className={`pill ${x.sets_status ? "pill-look" : "pill-uncertain"}`}>
                {x.sets_status ? t("看到了，但说不清", "Seen, but unclear") : t("仅是线索，不改变结果", "A hint only; changes no result")}
              </span>
            </li>
          ))}
        </ul>
      ) : null}
      {e.limits ? (
        <p className="muted small">
          <Marked text={e.limits} />
        </p>
      ) : null}
      {e.not_clinical ? (
        <p className="muted small">
          <Marked text={e.not_clinical} />
        </p>
      ) : null}
    </div>
  );
}

function CarrierHiddenRow({ g }: { g: CarrierGene }) {
  return (
    <tr className="carrier-row carrier-hidden">
      <td className="mono">{g.gene}</td>
      <td>{g.condition_zh}</td>
      <td className="nowrap">{CARRIER_INHERITANCE[g.inheritance] ?? g.inheritance}</td>
      <td>
        <span className="pill pill-neutral">
          <Icon name="eyeOff" size={12} /> {t("已评估，默认隐藏", "Assessed, hidden by default")}
        </span>
      </td>
      <td className="num">—</td>
      <td className="num">—</td>
      <td className="carrier-note muted small">
        {t(
          "这个基因从原始测序读段读过，结果属于敏感条目：选择“显示敏感条目”之后才会出现在这里；量过的重复序列也可以在报告的“重复序列扩增”一节看到。",
          'This gene was read from the raw sequencing reads, and its result is a sensitive item: it appears here only after you choose "Show sensitive items"; a repeat that was measured can also be seen in the "Repeat expansions" part of the report.',
        )}
      </td>
    </tr>
  );
}

/** Mitochondrial DNA (`genomemo mito run`): read by share of reads, so it has its own section and rules. */
function MitoSection({ id }: { id: string }) {
  const { data, error, loading, reload } = useApi<MitoResponse>(`/api/samples/${id}/mito`);
  const location = useLocation();
  const ref = useRef<HTMLElement>(null);
  useEffect(() => {
    if (location.hash === "#mito" && data) requestAnimationFrame(() => ref.current?.scrollIntoView({ block: "start" }));
  }, [location.hash, data]);
  const variants = data?.variants ?? [];
  const s = data?.summary;

  return (
    <section className="tier-section mito-section" id="mito" ref={ref} aria-labelledby="mito-h">
      <h2 className="tier-head mito-head" id="mito-h">
        <span className="tier-title">{t("线粒体 DNA", "Mitochondrial DNA")}</span>
        {s ? <span className="tier-count">{MITO_DATA_STATUS[s.status] ?? s.status}</span> : null}
      </h2>
      <p className="tier-intro">
        {t(
          <>
            <Term k="mito">线粒体 DNA</Term> 只从母亲遗传，每个细胞里有成百上千份拷贝。上面按“一份或两份、显性或隐性”分级的规则在这里不适用，所以单独分析：看的是带有某个变异的读段占多少比例。占比低于
            10% 的变异不评估。与用药有关的 MT-RNR1 在“用药”页。
          </>,
          <>
            <Term k="mito">Mitochondrial DNA</Term> is inherited from the mother only, and each cell holds hundreds to thousands
            of copies. The rules above, which sort by "one copy or two, dominant or recessive", do not apply here, so it
            is analysed on its own: what counts is the share of reads that carry a variant. Variants below a 10% share are not
            assessed. MT-RNR1, which matters for drugs, is on the "Drugs" page.
          </>,
        )}
      </p>
      {loading ? <Loading rows={2} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data && !data.available ? <NotGenerated what={t("线粒体分析结果", "Mitochondrial analysis results")} command={data.command} onRecheck={reload} /> : null}
      {data?.available ? (
        <>
          <div className="r-items">
            {(data.checks ?? []).map((i) => (
              // the report's link to this section would point at itself here
              <ItemCard key={i.id} item={{ ...i, links: (i.links ?? []).filter((l) => !l.to.startsWith("/findings")) }} />
            ))}
          </div>
          {s && s.status === "ok" ? (
            <p className="muted small mito-counts">
              {t(
                <>
                  读到 {s.n_calls ?? 0} 个线粒体变异：{s.n_homoplasmic ?? 0} 个几乎全部拷贝都带有（多数是母系祖先留下的普通差异），{s.n_heteroplasmy ?? 0} 个位置两种版本并存，
                  {(s.n_uncertain ?? 0) + (s.n_likely_artefact ?? 0)} 个存疑或更像测序假象，{s.n_low_level ?? 0} 个占比不到 10%（不评估）。
                  {s.input === "reads" ? "已回到原始读段复查测序假象。" : "这个样本没有原始读段，没能复查测序假象。"}
                </>,
                <>
                  {plural(s.n_calls ?? 0, "mitochondrial variant was", "mitochondrial variants were")} read:{" "}
                  {s.n_homoplasmic ?? 0} {(s.n_homoplasmic ?? 0) === 1 ? "is" : "are"} carried by nearly every copy (mostly
                  ordinary differences left by maternal ancestors), at {s.n_heteroplasmy ?? 0}{" "}
                  {(s.n_heteroplasmy ?? 0) === 1 ? "position" : "positions"} two versions are present together,{" "}
                  {(s.n_uncertain ?? 0) + (s.n_likely_artefact ?? 0)}{" "}
                  {(s.n_uncertain ?? 0) + (s.n_likely_artefact ?? 0) === 1 ? "is doubtful or looks" : "are doubtful or look"} more
                  like sequencing artefacts, and {s.n_low_level ?? 0} {(s.n_low_level ?? 0) === 1 ? "is" : "are"} below a 10% share (not
                  assessed).{" "}
                  {s.input === "reads"
                    ? "The raw reads were checked again for sequencing artefacts."
                    : "This sample has no raw reads, so sequencing artefacts could not be checked."}
                </>,
              )}
            </p>
          ) : null}
          {variants.length ? (
            <Collapsible
              summary={t(
                `明细：有致病记录、两种版本并存或与 MT-RNR1 有关的 ${variants.length} 个变异`,
                `Details: the ${plural(variants.length, "variant", "variants")} with a pathogenic record, with two versions present together, or linked to MT-RNR1`,
              )}
              level={3}
            >
              <div className="table-wrap">
                <table className="table table-compact">
                  <thead>
                    <tr>
                      <th>{t("变异", "Variant")}</th>
                      <th>{t("基因", "Gene")}</th>
                      <th className="num">{t("占比", "Share")}</th>
                      <th>{t("有多少拷贝带有", "How many copies carry it")}</th>
                      <th>ClinVar</th>
                      <th>{t("判断", "Assessment")}</th>
                    </tr>
                  </thead>
                  <tbody>
                    {variants.map((v) => (
                      <MitoRow key={`${v.pos}-${v.ref}-${v.alt}`} v={v} />
                    ))}
                  </tbody>
                </table>
              </div>
            </Collapsible>
          ) : null}
        </>
      ) : null}
    </section>
  );
}

function MitoRow({ v }: { v: MitoVariant }) {
  const flags = (v.flags ?? []).map((f) => MITO_FLAG[f] ?? f);
  const verdict = v.tier ? (MITO_TIER[v.tier] ?? v.tier) : v.status ? (MITO_STATUS[v.status] ?? v.status) : v.mt_rnr1_allele ? t("MT-RNR1 位点表里的变异", "A variant in the MT-RNR1 site table") : "";
  return (
    <tr>
      <td className="mono">
        <SLink to={`/variant?chrom=chrM&pos=${v.pos}&ref=${encodeURIComponent(v.ref)}&alt=${encodeURIComponent(v.alt)}`}>
          m.{v.pos}
          {v.ref}&gt;{v.alt}
        </SLink>
      </td>
      <td>{v.gene ?? (v.mt_rnr1_allele ? "MT-RNR1" : "")}</td>
      <td className="num">{v.share === null ? "?" : `${(v.share * 100).toFixed(v.share < 0.02 ? 1 : 0)}%`}</td>
      <td>{MITO_STATE[v.state] ?? v.state}</td>
      <td>
        {v.sig ? (
          <>
            {sigLabel(v.sig)}
            {v.stars !== null ? (
              <span className="muted">{t(<>（{v.stars} 星）</>, <> ({v.stars} {v.stars === 1 ? "star" : "stars"})</>)}</span>
            ) : null}
          </>
        ) : (
          <span className="muted">{t("无致病记录", "No pathogenic record")}</span>
        )}
      </td>
      <td>
        {verdict}
        {flags.length ? <div className="muted small">{flags.join(t("；", "; "))}</div> : null}
      </td>
    </tr>
  );
}

function RulesBox({ version }: { version: string | null }) {
  return (
    <Collapsible
      summary={t(
        <>分级规则与数据版本{version ? <span className="muted">（{version}）</span> : null}</>,
        <>Level rules and data version{version ? <span className="muted"> ({version})</span> : null}</>,
      )}
      className="rules"
    >
      <ul className="rules-list">
        <li>
          {t(
            <>
              <strong>候选：</strong>ClinVar 中为致病 / 可能致病、至少一个提交者认为致病的“分类冲突”条目，以及风险因子、保护性、药物反应条目。
            </>,
            <>
              <strong>Candidates:</strong> entries that ClinVar lists as pathogenic / likely pathogenic, entries with
              "conflicting classifications" where at least one submitter says pathogenic, and risk-factor, protective
              and drug-response entries.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>检测质量：</strong>FILTER 为 PASS、GQ ≥ 30、测序深度 DP ≥ 10、且不在可评估区域之外，才算可信；否则一律归入“检测质量待确认”。
            </>,
            <>
              <strong>Call quality:</strong> a call counts as reliable only with FILTER PASS, GQ ≥ 30, read depth DP ≥ 10, and
              not outside the callable regions; anything else goes to "Call quality to be confirmed".
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>读不准的区段：</strong>GBA1、PMS2、CYP21A2 与假基因几乎相同的区段，以及 RPGR 的 ORF15 外显子中段，短读长测序
              可能把读段放错位置或读错序列。落在这些区段里的检出即使质量达标，也归入“检测质量待确认”，并写明原因。
            </>,
            <>
              <strong>Stretches that cannot be relied on:</strong> where GBA1, PMS2 and CYP21A2 are nearly identical to a
              pseudogene, and in the middle of RPGR's exon ORF15, short-read sequencing can place reads wrongly or misread the
              sequence. A call in these stretches goes to "Call quality to be confirmed" even when its quality meets the
              standard, with the reason.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>遗传方式：</strong>优先采用 GenCC 中与该变异所对应疾病匹配的记录，否则用该基因的全部策展记录。
            </>,
            <>
              <strong>Inheritance:</strong> GenCC records that match the disease the variant is linked to come first; otherwise
              all curated records for the gene are used.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>拷贝数与遗传方式：</strong>隐性基因中只有一份 = 携带者；两份（或同一基因两个不同变异）= 可能双等位。没有 reads 或父母数据时无法确定两个变异是否分处两份拷贝。
            </>,
            <>
              <strong>Copies and inheritance:</strong> one copy in a recessive gene = carrier; two copies (or two different
              variants in the same gene) = possibly biallelic. Without reads or the parents' data, whether two variants sit
              one on each copy cannot be told.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>证据：</strong>ClinVar 星级 ≥ 2 为较强，1 星为单一提交者，0 星为无评估标准；人群频率超过 1% 视为常见，很少是高外显的致病变异；隐性遗传的情形放宽到 5%，因为有些隐性致病变异在某个人群里确实有这么常见。
            </>,
            <>
              <strong>Evidence:</strong> ClinVar stars ≥ 2 are fairly strong, 1 star is a single submitter, 0 stars means no
              assertion criteria; a population frequency above 1% counts as common, and such a variant is rarely a
              high-penetrance pathogenic one; for recessive patterns the line is 5%, because some recessive pathogenic
              variants really are that common in one population.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>ACMG SF v3.3：</strong>该基因的报告规则必须被基因型满足（例如有些基因要求两份拷贝都受影响）。
            </>,
            <>
              <strong>ACMG SF v3.3:</strong> the genotype must meet the gene's reporting rule (some genes, for example,
              require both copies to be affected).
            </>,
          )}
        </li>
      </ul>
      <p className="note">
        {t(
          "这一页只覆盖 ClinVar 已有记录的变异。ClinVar 里没有的新变异、结构变异和数据盲区（见数据概况页）都不在其中。",
          "This page covers only variants that ClinVar already lists. New variants that ClinVar does not have, structural variants and the blind spots of the data (see the Data overview page) are not included.",
        )}
      </p>
    </Collapsible>
  );
}

function TierSection({ tier, rows, filtering }: { tier: TierInfo; rows: Finding[]; filtering: boolean }) {
  const location = useLocation();
  const anchor = `tier-${tier.id}`;
  const [open, setOpen] = useState(!tier.collapsed);
  const ref = useRef<HTMLElement>(null);

  // Arriving at #tier-x opens that tier and brings it into view.
  useEffect(() => {
    if (location.hash === `#${anchor}`) {
      setOpen(true);
      requestAnimationFrame(() => ref.current?.scrollIntoView({ block: "start" }));
    }
  }, [location.hash, anchor]);

  const shown = open || (filtering && rows.length > 0);
  const full = tier.id === "act" || tier.id === "look" || tier.id === "carrier";

  return (
    <section className={`tier-section tier-${tier.id}`} id={anchor} ref={ref} aria-labelledby={`${anchor}-h`}>
      <h2 className="tier-head" id={`${anchor}-h`}>
        <button type="button" aria-expanded={shown} onClick={() => setOpen(!shown)} className="tier-toggle">
          <Icon name="chevron" className="chev" />
          <span className="tier-icon">
            <Icon name={tier.id} size={20} />
          </span>
          <span className="tier-title">{tier.label}</span>
          <span className="tier-count">{rows.length ? t(`${rows.length} 项`, plural(rows.length, "item", "items")) : t("未发现", "None found")}</span>
        </button>
      </h2>
      <p className="tier-intro">{tier.intro}</p>
      {shown ? (
        rows.length ? (
          <div className={full ? "finding-list" : "finding-rows"}>
            {rows.map((f) =>
              full ? (
                <FindingCard key={`${f.chrom}-${f.pos}-${f.ref}-${f.alt}-${f.variation_id}`} f={f} />
              ) : (
                <FindingRow key={`${f.chrom}-${f.pos}-${f.ref}-${f.alt}-${f.variation_id}`} f={f} />
              ),
            )}
          </div>
        ) : (
          <Empty
            title={
              filtering
                ? t("没有符合筛选条件的条目", "No entries match the filter")
                : t("在可评估的范围内未发现此类结果", "Nothing of this kind found in what could be assessed")
            }
          >
            {filtering ? null : (
              <p>
                {t(
                  "这不代表没有风险：不可评估的区域、ClinVar 尚未收录的变异，以及结构变异、重复扩增等这份数据看不到的类型都不在其中。",
                  "This does not mean there is no risk: regions that could not be assessed, variants ClinVar has not listed yet, and types these data cannot see, such as structural variants and repeat expansions, are not included.",
                )}
              </p>
            )}
          </Empty>
        )
      ) : null}
    </section>
  );
}

function Headline({ f }: { f: Finding }) {
  const aa = aaShort(f.aa_change);
  return (
    <div className="finding-title">
      {f.gene ? (
        <SLink className="gene-sym" to={`/gene/${encodeURIComponent(f.gene)}`}>
          {f.gene}
        </SLink>
      ) : (
        <span className="gene-sym muted">{t("无基因注释", "No gene annotation")}</span>
      )}
      {aa ? (
        <span className="mono aa" title={f.aa_change ?? undefined}>
          {aa}
        </span>
      ) : null}
      <span className="csq">{csqLabel(f.consequence)}</span>
      {f.rsid ? <span className="mono muted">{f.rsid}</span> : null}
    </div>
  );
}

function FindingRow({ f }: { f: Finding }) {
  const [open, setOpen] = useState(false);
  const conds = fmt.conditions(f.conditions);
  if (open)
    return (
      <div className="finding-row-open">
        <button type="button" className="link-btn collapse-btn" onClick={() => setOpen(false)} aria-expanded>
          <Icon name="chevronDown" /> {t("收起", "Collapse")}
        </button>
        <FindingCard f={f} />
      </div>
    );
  return (
    <button type="button" className="finding-row" onClick={() => setOpen(true)} aria-expanded={false}>
      <span className="fr-gene">
        <span className="mono strong">{f.gene ?? "—"}</span>
        {f.rsid ? <span className="mono muted small">{f.rsid}</span> : null}
      </span>
      <span className="fr-cond">
        {conds[0] ?? <span className="muted">{t("未注明疾病", "No disease given")}</span>}
        {conds.length > 1 ? <span className="muted">{t(<> 等 {conds.length} 项</>, <> and others ({conds.length} in all)</>)}</span> : null}
      </span>
      <span className="fr-sig">
        {sigLabel(f.sig)} <Stars n={f.stars} />
      </span>
      <span className="fr-gt">
        <GenotypeGlyph status={f.zygosity} /> {ZYGOSITY_SHORT[f.zygosity] ?? f.zygosity}
      </span>
      <span className="fr-af" title={t("分级所用的最高人群频率", "The highest population frequency, used for the level")}>
        <AfValue value={f.af_max} label={t("频率", "Frequency")} />
      </span>
      <Icon name="chevron" className="fr-chev" />
    </button>
  );
}

/** What the list of known mild alleles says about the variant and about this genotype (panels/mild_alleles.yaml). */
function MildBlock({ w, beside }: { w: MildWording; beside: boolean }) {
  // the gene's other variant: one sentence, the full text is on the listed allele's own card
  if (beside)
    return (
      <div className="finding-block finding-mild">
        <p>
          {t(
            <>
              这个基因里的另一个致病变异 <strong>{w.name}</strong> 是已知的轻型致病变异。两者在一起意味着什么，见 {w.name}{" "}
              自己的那一条；它不按“两个致病变异”的通常含义来读。
            </>,
            <>
              The gene's other pathogenic variant, <strong>{w.name}</strong>, is a known mild pathogenic variant. What the two
              mean together is explained in {w.name}'s own entry; it is not read as two pathogenic variants usually are.
            </>,
          )}
        </p>
      </div>
    );
  return (
    <div className="finding-block finding-mild">
      <div className="label">
        <Pill tone="info">{w.label}</Pill> {w.name}
      </div>
      <p>
        <Marked text={w.what} />
      </p>
      <p>
        <Marked text={w.meaning} />
      </p>
      <p>
        <strong>{t("下一步：", "Next step: ")}</strong>
        <Marked text={w.todo} />
      </p>
      <p className="fcell-note">
        <Marked text={w.frequency} />
      </p>
      {w.found_by ? (
        <p className={w.found_by.route === "differ" ? "fcell-note unknown-text" : "fcell-note"}>
          <strong>{t("这个等位基因从哪里读到：", "Where this allele was read: ")}</strong>
          {w.found_by.text}
        </p>
      ) : null}
      {w.caveat ? <p className="fcell-note">{w.caveat}</p> : null}
      <p className="fcell-note">
        {t("依据的文献：", "Sources: ")}
        {w.sources.map((s, i) => (
          <span key={s.pmid}>
            {i ? t("、", ", ") : ""}
            <ExtLink href={`https://pubmed.ncbi.nlm.nih.gov/${s.pmid}/`}>PMID {s.pmid}</ExtLink>
            {s.read === "full_text" ? t("（读了全文）", " (full text read)") : t("（只读了摘要）", " (abstract only)")}
          </span>
        ))}
      </p>
    </div>
  );
}

function FindingCard({ f }: { f: Finding }) {
  const conds = fmt.conditions(f.conditions);
  const mois = moiList(f.moi);
  // a listed mild allele is not at its level for the general reason (GJB2 also has dominant conditions)
  const basis = f.mild_allele
    ? f.mild_case === "one_copy"
      ? t(
          "带一份清单上的轻型致病变异，这个基因里没有发现其他致病变异",
          "One copy of a listed mild pathogenic variant, and no other pathogenic variant found in the gene",
        )
      : null
    : tierBasis(String(f.tier), f.pattern);
  const patternNote = f.pattern ? ((f.mild_case ? MILD_PATTERN[f.pattern] : undefined) ?? PATTERN[f.pattern]) : undefined;
  const reasons = [...(basis ? [basis] : []), ...(f.reasons ?? []).map((r) => reasonText(r))];
  const originals = [...(basis ? [""] : []), ...(f.reasons ?? [])];
  const freqs: [string, number | null | undefined][] = [
    [t("gnomAD 全体", "gnomAD overall"), f.af_gnomad],
    [t("gnomAD 东亚", "gnomAD East Asian"), f.af_gnomad_eas],
    [t("WBBC 中国汉族", "WBBC Han Chinese"), f.af_wbbc],
  ];
  const hasDetailFreq = freqs.some(([, v]) => v !== null && v !== undefined);

  return (
    <article className={`finding tier-${f.tier}`}>
      <header className="finding-head">
        <Headline f={f} />
        <SigBadge sig={f.sig} stars={f.stars} review={f.review_status} />
      </header>

      <div className="finding-conds">
        <span className="label">{t("相关疾病/性状", "Related diseases/traits")}</span>
        <MoreList items={conds} max={3} />
      </div>

      {f.mild ? <MildBlock w={f.mild} beside={!f.mild_allele} /> : null}

      <div className="finding-grid">
        <div className="fcell">
          <div className="label">{t("基因型", "Genotype")}</div>
          <div className="fcell-main">
            <GenotypeGlyph status={f.zygosity} size={16} />
            <span>{copiesText(f.zygosity)}</span>
          </div>
          {patternNote ? <p className="fcell-note">{patternNote}</p> : null}
          {f.n_plp_in_gene && f.n_plp_in_gene >= 2 ? (
            <p className="fcell-note">
              {t(
                <>该基因中共有 {f.n_plp_in_gene} 个致病/可能致病变异，是否分处两份拷贝未确定。</>,
                <>
                  This gene has {f.n_plp_in_gene} pathogenic/likely pathogenic variants in all; whether they sit one on each
                  copy has not been determined.
                </>,
              )}
            </p>
          ) : null}
        </div>

        <div className="fcell">
          <div className="label">
            {t(
              <>
                遗传方式（<Term k="dominant">显性</Term> / <Term k="recessive">隐性</Term>）
              </>,
              <>
                Inheritance (<Term k="dominant">dominant</Term> / <Term k="recessive">recessive</Term>)
              </>,
            )}
          </div>
          <div className="fcell-main">
            {mois.length ? mois.map(moiLabel).join(t("、", ", ")) : <span className="unknown-text">{t("没有策展的遗传方式", "No curated inheritance mode")}</span>}
          </div>
          {f.moi_source ? (
            <p className="fcell-note">{t(<>来源：{MOI_SOURCE[f.moi_source] ?? f.moi_source}</>, <>Source: {MOI_SOURCE[f.moi_source] ?? f.moi_source}</>)}</p>
          ) : null}
          {f.in_acmg_sf ? (
            <p className="fcell-note">
              <Pill tone="info" title={f.acmg_conditions ?? undefined}>
                {t("ACMG SF v3.3 基因", "ACMG SF v3.3 gene")}
              </Pill>{" "}
              {f.acmg_rule_met
                ? t("基因型符合报告规则", "The genotype meets the reporting rule")
                : t("基因型未达到报告规则", "The genotype does not meet the reporting rule")}
              {f.acmg_conditions ? t(`（${f.acmg_conditions}）`, ` (${f.acmg_conditions})`) : ""}
            </p>
          ) : null}
        </div>

        <div className="fcell">
          <div className="label">
            <Term k="frequency">{t("人群频率", "Population frequency")}</Term>
          </div>
          <div className="fcell-main">
            <AfValue value={f.af_max} />
            {f.common ? <Pill tone="neutral">{t("常见", "Common")}</Pill> : null}
            {f.low_penetrance ? <Pill tone="neutral">{t("低外显", "Low penetrance")}</Pill> : null}
          </div>
          <p className="fcell-note">{t("分级所用的最高频率。", "The highest frequency, used for the level.")}</p>
          {hasDetailFreq ? (
            <ul className="freq-mini">
              {freqs.map(([label, v]) => (
                <li key={label}>
                  <span>{label}</span> <AfValue value={v} />
                </li>
              ))}
            </ul>
          ) : null}
        </div>
      </div>

      {f.clnsigconf ? (
        <div className="finding-block">
          <div className="label">{t("ClinVar 提交者意见", "ClinVar submitters' views")}</div>
          <ConflictBar raw={f.clnsigconf} />
        </div>
      ) : null}

      <div className="finding-block">
        <div className="label">{t("为什么在这一级", "Why it is at this level")}</div>
        {reasons.length ? (
          <ul className="reasons">
            {reasons.map((r, i) => (
              <li key={i} title={originals[i] || undefined}>
                {r}
              </li>
            ))}
          </ul>
        ) : (
          <p className="muted">{t("（未记录具体原因）", "(no specific reason recorded)")}</p>
        )}
      </div>

      {f.tier === "act" ? (
        <p className="callout callout-act">
          <Icon name="act" />
          <span>
            {t(
              <>
                <strong>下一步：</strong>带上基因、变异和 rsID 去咨询医生或遗传咨询师；在采取任何措施之前，请临床实验室用独立方法复核这个变异。
              </>,
              <>
                <strong>Next step:</strong> take the gene, the variant and the rsID to a doctor or a genetic counsellor; before
                taking any action, have a clinical laboratory confirm this variant with an independent method.
              </>,
            )}
          </span>
        </p>
      ) : null}
      {f.tier === "carrier" && !f.mild ? (
        <p className="callout callout-carrier">
          <Icon name="carrier" />
          <span>
            {t(
              "与生育相关：如有生育计划，可以考虑让伴侣检测同一基因；结果需经临床实验室确认。",
              "Matters for having children: if you plan to have children, you could consider having your partner tested for the same gene; the result needs to be confirmed by a clinical laboratory.",
            )}
          </span>
        </p>
      ) : null}

      <div className="finding-foot">
        <div className="finding-quality">
          {f.mild_evidence === "reads" ? (
            // counted in the reads over the repeat: no VCF record, so no FILTER, GQ or depth of one
            <span className="qual-badge qual-ok">
              <Icon name="equal" size={14} />
              {t(
                `从原始测序读段直接数出：这段重复上 ${f.tract_fragments ?? "—"} 个片段里有 ${f.tract_allele_fragments ?? "—"} 个带它`,
                `Counted in the raw sequencing reads: ${f.tract_allele_fragments ?? "—"} of ${f.tract_fragments ?? "—"} fragments over the repeat carry it`,
              )}
            </span>
          ) : (
            <>
              <span className={f.trusted_call ? "qual-badge qual-ok" : "qual-badge qual-bad"}>
                <Icon name={f.trusted_call ? "equal" : "unknown"} size={14} />
                {f.trusted_call ? t("检测质量达标", "Call quality met") : t("检测质量待确认", "Call quality to be confirmed")}
              </span>
              <QualityLine q={f} />
            </>
          )}
        </div>
        <div className="finding-where">
          <span className="mono small">
            {fmt.variantLabel(f)}
            {f.transcript_id ? ` · ${f.transcript_id}` : ""}
            {f.dna_change && !/^\d+[ACGTN]+>[ACGTN]+$/.test(f.dna_change) ? ` · ${f.dna_change}` : ""}
          </span>
          <span className="links">
            <SLink to={`/variant?chrom=${f.chrom}&pos=${f.pos}&ref=${f.ref}&alt=${f.alt}`}>{t("位点查询", "Site lookup")}</SLink>
            <VariantLinks v={f} />
          </span>
        </div>
      </div>
    </article>
  );
}
