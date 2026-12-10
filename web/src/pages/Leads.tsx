// 罕见变异线索: rare variants predicted to damage a protein that ClinVar does not classify
// (lake table `candidates`, `genomemo candidates run <id>`), and below them the structural-variant leads
// (`sv_leads`, LeadsSv.tsx). Every row is a lead, never a diagnosis.
import { useEffect, useMemo, useRef, useState } from "react";
import { useLocation } from "react-router";
import { useApi } from "../api/client";
import type { Candidate, CandidatesResponse, GeneSetCoverage, InframeRun, SpliceRun, UorfRun } from "../api/types";
import { Icon } from "../components/Icon";
import { Term } from "../components/Term";
import {
  AfValue,
  Collapsible,
  Empty,
  ErrorState,
  GenotypeGlyph,
  Loading,
  MoreList,
  NotGenerated,
  PageHeader,
  Pill,
  QualityLine,
  VariantLinks,
} from "../components/ui";
import * as fmt from "../lib/format";
import { plural, t } from "../lib/i18n";
import {
  aaShort,
  copiesText,
  csqLabel,
  LEAD_KIND,
  LEAD_PATTERN,
  LEAD_TIERS,
  leadReasonText,
  SPLICE_CHANGE,
  SPLICE_NOT_SCORED,
  SPLICE_REGION,
  UORF_EFFECT,
  UORF_KOZAK,
  UORF_SET_ASIDE,
  moiLabel,
  moiList,
  sigLabel,
  ZYGOSITY_SHORT,
  type LeadTierInfo,
} from "../lib/labels";
import { SLink, useSample } from "../lib/sample";
import { SvLeadsSection } from "./LeadsSv";

const EXCLUDED: Record<string, string> = {
  no_disease_gene: t("所在基因没有确定的疾病关联（只计数，不列出）", "The gene has no established disease association (counted, not listed)"),
  clinvar_benign: t("ClinVar 中被判定为良性 / 可能良性（至少一星）", "Classified benign / likely benign in ClinVar (at least one star)"),
  in_clinical_screen: t(
    "ClinVar 已有致病或相关分类，在临床发现页",
    "ClinVar already has a pathogenic or related classification: these are on the Clinical findings page",
  ),
  too_common: t("在人群中太常见", "Too common in the population"),
};

const GENE_SETS: [string, string][] = [
  ["disease_genes", t("有确定疾病关联的基因", "Genes with an established disease association")],
  ["recessive_genes", t("其中有隐性遗传病的基因", "Of these, genes with a recessive disease")],
  [
    "haploinsufficient",
    t("“少一份就致病”已有定论的基因（ClinGen 3 分）", 'Genes where "one copy missing causes disease" is established (ClinGen score 3)'),
  ],
  ["acmg_sf", t("ACMG 主动报告基因", "ACMG secondary-findings genes")],
];

function matches(c: Candidate, q: string): boolean {
  if (!q) return true;
  const hay = [c.gene, c.rsid, ...(c.diseases ?? []), c.consequence, c.aa_change, `${c.chrom}:${c.pos}`]
    .filter(Boolean)
    .join(" ")
    .toLowerCase();
  return q
    .toLowerCase()
    .split(/\s+/)
    .every((w) => hay.includes(w));
}

export default function Leads() {
  const { sample } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<CandidatesResponse>(`/api/samples/${id}/candidates`);
  const [q, setQ] = useState("");

  const byTier = useMemo(() => {
    const m = new Map<string, Candidate[]>();
    for (const c of data?.rows ?? []) {
      if (!matches(c, q.trim())) continue;
      const list = m.get(c.tier) ?? [];
      list.push(c);
      m.set(c.tier, list);
    }
    return m;
  }, [data, q]);
  const totalAll = data?.rows.length ?? 0;
  const totalShown = [...byTier.values()].reduce((a, l) => a + l.length, 0);

  return (
    <div className="page">
      <PageHeader
        title={t("罕见变异线索", "Rare-variant leads")}
        lead={t(
          <>
            按计算机预测挑出的、可能影响蛋白质功能的罕见变异，只看已知与疾病有关的基因。它们在{" "}
            <Term k="clinvar">ClinVar</Term> 中没有致病分类（已有分类的在临床发现页）。
          </>,
          <>
            Rare variants that computer predictions pick out as possibly affecting a protein's function, looking only at genes
            known to be linked to disease. They have no pathogenic classification in <Term k="clinvar">ClinVar</Term> (those
            already classified are on the Clinical findings page).
          </>,
        )}
      >
        <p className="callout callout-lead">
          <Icon name="lead" />
          <span>
            {t(
              <>
                <strong>这一页是线索，不是诊断。</strong>“有害”只是对蛋白质影响的预测，没有实验室或专家评估过这些变异。健康人通常也会带有几个这样的变异；
                如果你和家人都没有相关的症状，它们多半没有实际意义。任何一条如果要用于医疗决定，都需要临床遗传科医生评估，并在临床实验室复核。
              </>,
              <>
                <strong>This page holds leads, not a diagnosis.</strong> "Damaging" is only a prediction of the effect on the protein;
                no laboratory or expert has assessed these variants. Healthy people usually carry a few such variants too; if
                neither you nor your family have related symptoms, they most likely have no practical meaning. Before any of them is
                used for a medical decision, it needs to be assessed by a clinical geneticist and confirmed in a clinical
                laboratory.
              </>,
            )}
          </span>
        </p>
        <RulesBox data={data} />
      </PageHeader>

      {loading ? <Loading rows={6} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data && !data.available ? (
        <NotGenerated what={t("罕见变异线索", "Rare-variant leads")} command={`uv run genomemo ingest csq-all && uv run genomemo candidates run ${id}`} onRecheck={reload} />
      ) : null}

      {data?.available ? (
        <>
          <CoverageLine cov={data.run?.gene_set_coverage ?? null} />
          <nav className="tier-nav" aria-label={t("分级导航", "Levels")}>
            {LEAD_TIERS.map((tier) => {
              const n = data.rows.filter((r) => r.tier === tier.id).length;
              return (
                <a key={tier.id} href={`#lead-${tier.id}`} className={`tier-chip tier-${tier.id} ${n ? "" : "is-zero"}`}>
                  <Icon name={tier.id} size={14} />
                  <span>{tier.short}</span>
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
            <span className="muted">
              {q ? t(`匹配 ${totalShown} / ${totalAll} 条`, `${totalShown} / ${totalAll} match`) : t(`共 ${totalAll} 条`, `${totalAll} in total`)}
            </span>
          </div>
          {LEAD_TIERS.map((tier) => (
            <TierSection
              key={tier.id}
              tier={tier}
              rows={byTier.get(tier.id) ?? []}
              filtering={Boolean(q.trim())}
              spliceAssessed={Boolean(data.run?.splice?.assessed)}
              inframeAssessed={Boolean(data.run?.inframe?.assessed)}
              uorfAssessed={Boolean(data.run?.uorf?.assessed)}
            />
          ))}
        </>
      ) : null}
      <SvLeadsSection id={id} q={q} />
    </div>
  );
}

function CoverageLine({ cov }: { cov: Record<string, GeneSetCoverage> | null }) {
  const d = cov?.disease_genes;
  if (!d) {
    return (
      <p className="callout callout-unknown">
        <Icon name="unknown" />
        <span>
          {t(
            "这个样本没有可评估区域信息，无法说明这些基因中有多少能被评估；没有列出的变异只能算“不知道”。",
            'This sample has no information on callable regions, so it cannot be said how much of these genes could be assessed; a variant that is not listed only counts as "don\'t know".',
          )}
        </span>
      </p>
    );
  }
  return (
    <p className="r-note">
      {t(
        <>
          能评估的范围：有确定疾病关联的 {fmt.int(d.n_genes)} 个基因，编码区约 {d.callable_pct ?? "—"}% 在
          <Term k="callable">可评估区域</Term>内（{fmt.int(d.n_genes_under_90pct)} 个基因低于 90%）。可评估区域之外没有列出的变异只能算“不知道”。
        </>,
        <>
          What could be assessed: {fmt.int(d.n_genes)} {d.n_genes === 1 ? "gene" : "genes"} with an established disease
          association, with about {d.callable_pct ?? "—"}% of the coding regions inside the <Term k="callable">callable regions</Term>{" "}
          ({fmt.int(d.n_genes_under_90pct)} {d.n_genes_under_90pct === 1 ? "gene" : "genes"} below 90%). Outside the callable
          regions, a variant that is not listed only counts as "don't know".
        </>,
      )}
    </p>
  );
}

function RulesBox({ data }: { data: CandidatesResponse | undefined }) {
  const run = data?.run;
  const excluded = run?.excluded ?? {};
  const cov = run?.gene_set_coverage ?? null;
  return (
    <Collapsible
      summary={t(
        <>挑选与分级规则、数据版本{run?.version ? <span className="muted">（{run.version}）</span> : null}</>,
        <>Selection and level rules, data versions{run?.version ? <span className="muted"> ({run.version})</span> : null}</>,
      )}
      className="rules"
    >
      <ul className="rules-list">
        <li>
          {t(
            <>
              <strong>预测有害：</strong>
              <Term k="lof">可能使基因失效</Term>（提前终止、移码、破坏外显子两端的剪接位点、破坏起始密码子，在任何一个编码转录本上），或{" "}
              <Term k="alphamissense">AlphaMissense</Term> 打分高于 0.564 的错义变异，或{" "}
              <Term k="spliceai">SpliceAI</Term>（在本机运行）预测会影响<Term k="splicing">剪接</Term>、位于外显子边界附近的变异（见下一条），或改变蛋白质长度、但不打乱读码的插入缺失和使终止密码子失效的变异（见“长度改变”一条），或基因编码序列之前的一段（<Term k="utr5">5′ 非翻译区</Term>）里新造出上游起始信号的变异（见“上游起始信号”一条）。其他调控区的变异不在评估范围内。
            </>,
            <>
              <strong>Predicted damaging:</strong> a variant that <Term k="lof">may disable the gene</Term> (an early stop, a
              frameshift, a broken splice site at either end of an exon, a broken start codon, on any coding transcript), or a
              missense variant that <Term k="alphamissense">AlphaMissense</Term> scores above 0.564, or a variant that{" "}
              <Term k="spliceai">SpliceAI</Term> (run on this computer) predicts will affect <Term k="splicing">splicing</Term>, near an exon boundary (see the next item), or an insertion or deletion that changes the protein's length without shifting the reading frame, or a variant that removes the stop codon (see the "Length changes" item), or a variant in the stretch before the start of a gene's coding sequence (the <Term k="utr5">5′ untranslated region</Term>) that creates an upstream start signal (see the "Upstream start signals" item). Other variants in regulatory regions are
              outside what was assessed.
            </>,
          )}
        </li>
        <SpliceRule splice={run?.splice ?? null} />
        <InframeRule inframe={run?.inframe ?? null} />
        <UorfRule uorf={run?.uorf ?? null} />
        <li>
          {t(
            <>
              <strong>疾病基因：</strong>GenCC 中有“确定 / 强 / 中等”证据的基因-疾病关系，并且有遗传方式。
            </>,
            <>
              <strong>Disease genes:</strong> a gene-disease relationship with "definitive / strong / moderate" evidence in GenCC, and
              with an inheritance mode.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>罕见：</strong>取 gnomAD 全体、gnomAD 东亚（样本足够时）和 WBBC 中国人群中最高的频率；按显性解读要 ≤ 0.01%，按隐性解读要 ≤ 1%。
            </>,
            <>
              <strong>Rare:</strong> the highest frequency among gnomAD overall, gnomAD East Asian (when it has enough samples) and
              the WBBC Chinese population is taken; a dominant reading needs ≤ 0.01%, a recessive reading ≤ 1%.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>ClinVar：</strong>已有致病 / 可能致病分类的变异留给临床发现页；至少一星的良性 / 可能良性记录直接排除；意义不明和有分歧的保留，并注明。
            </>,
            <>
              <strong>ClinVar:</strong> variants already classified pathogenic / likely pathogenic are left to the Clinical findings
              page; benign / likely benign records with at least one star are excluded outright; those of uncertain significance
              and those with conflicting classifications are kept, with a note.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>遗传方式：</strong>隐性基因中只有一份 = 携带者；两个变异只有在确认分处两份拷贝时才算两份都受影响，相位未知时明确说“不知道”。
              显性基因中的失效变异，只有在已知“少一份就致病”（ClinGen 单倍剂量不足评分）时才进入最高一级；只有 gnomAD 人群统计支持时降一级。
            </>,
            <>
              <strong>Inheritance:</strong> only one copy in a recessive gene = carrier; two variants count as both copies affected
              only when they are confirmed to be one on each copy, and when the phase is unknown the page says plainly "don't
              know". A variant that disables a dominant gene reaches the top level only when "one copy missing causes disease" is
              known (ClinGen haploinsufficiency score); when only gnomAD population statistics support it, it goes down one level.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>降级因素：</strong>靠近基因末端（可能逃过 mRNA 降解）、只在次要转录本上失效、起始密码子丢失、gnomAD 中有纯合个体、gnomAD 质控未通过、基因有相似的假基因、变异位于短读长难以准确定位的区段。
            </>,
            <>
              <strong>What lowers the level:</strong> near the end of the gene (may escape mRNA decay); disables only a minor
              transcript; loss of the start codon; homozygous people in gnomAD; failed gnomAD quality control; the gene has a
              similar pseudogene; the variant lies in a stretch where short reads cannot be placed with certainty.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>检测质量：</strong>FILTER 为 PASS、GQ ≥ 20、DP ≥ 10、在可评估区域内、杂合时变异读数比例在 25%–75% 之间，才算可信。
            </>,
            <>
              <strong>Call quality:</strong> a call is taken as reliable only with FILTER PASS, GQ ≥ 20, DP ≥ 10, inside the
              callable regions and, when heterozygous, a share of variant reads between 25% and 75%.
            </>,
          )}
        </li>
      </ul>
      {run ? (
        <>
          <p className="note">
            {t(
              <>
                这个样本共有 {fmt.int(run.n_alleles_predicted_damaging)} 个预测有害的变异（其中 {fmt.int(run.n_lof_alleles_canonical)}{" "}
                个在主要转录本上可能使基因失效，绝大多数在人群中常见或不在疾病基因里）。没有列出的：
              </>,
              <>
                This sample has {fmt.int(run.n_alleles_predicted_damaging)} predicted damaging{" "}
                {run.n_alleles_predicted_damaging === 1 ? "variant" : "variants"} in all ({fmt.int(run.n_lof_alleles_canonical)} of
                them may disable the gene on the main transcript; the great majority are common in the population or not in a
                disease gene). Not listed:
              </>,
            )}
          </p>
          <ul className="rules-list">
            {Object.entries(excluded).map(([k, n]) => (
              <li key={k}>
                {t(
                  <>
                    {EXCLUDED[k] ?? k}：{fmt.int(n)} 个
                  </>,
                  <>
                    {EXCLUDED[k] ?? k}: {fmt.int(n)}
                  </>,
                )}
              </li>
            ))}
          </ul>
          <SpliceRunNote splice={run.splice ?? null} />
          <InframeRunNote inframe={run.inframe ?? null} />
          <UorfRunNote uorf={run.uorf ?? null} />
          {cov ? (
            <div className="table-wrap">
            <table className="table table-compact">
              <thead>
                <tr>
                  <th>{t("基因集合", "Gene set")}</th>
                  <th>{t("基因数", "Genes")}</th>
                  <th>{t("编码区在可评估区域内", "Coding region inside the callable regions")}</th>
                  <th>{t("低于 90% 的基因", "Genes below 90%")}</th>
                </tr>
              </thead>
              <tbody>
                {GENE_SETS.filter(([k]) => cov[k]).map(([k, label]) => (
                  <tr key={k}>
                    <td>{label}</td>
                    <td className="num">{fmt.int(cov[k].n_genes)}</td>
                    <td className="num">{cov[k].callable_pct ?? "—"}%</td>
                    <td className="num">{fmt.int(cov[k].n_genes_under_90pct)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
            </div>
          ) : null}
          {run.input_versions ? (
            <p className="note small">
              {t("数据版本：", "Data versions: ")}
              {Object.entries(run.input_versions)
                .map(([k, v]) => `${k} ${v}`)
                .join(" · ")}
            </p>
          ) : null}
        </>
      ) : null}
    </Collapsible>
  );
}

function TierSection({
  tier,
  rows,
  filtering,
  spliceAssessed,
  inframeAssessed,
  uorfAssessed,
}: {
  tier: LeadTierInfo;
  rows: Candidate[];
  filtering: boolean;
  spliceAssessed: boolean;
  inframeAssessed: boolean;
  uorfAssessed: boolean;
}) {
  const location = useLocation();
  const anchor = `lead-${tier.id}`;
  const [open, setOpen] = useState(!tier.collapsed);
  const ref = useRef<HTMLElement>(null);
  useEffect(() => {
    if (location.hash === `#${anchor}`) {
      setOpen(true);
      requestAnimationFrame(() => ref.current?.scrollIntoView({ block: "start" }));
    }
  }, [location.hash, anchor]);
  const shown = open || (filtering && rows.length > 0);
  const full = tier.id === "lead" || tier.id === "look";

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
            {rows.map((c) =>
              full ? <LeadCard key={`${c.chrom}-${c.pos}-${c.ref}-${c.alt}-${c.gene}`} c={c} /> : <LeadRow key={`${c.chrom}-${c.pos}-${c.ref}-${c.alt}-${c.gene}`} c={c} />,
            )}
          </div>
        ) : (
          <Empty
            title={
              filtering
                ? t("没有符合筛选条件的条目", "No entries match the filter")
                : t("在可评估的范围内未发现此类线索", "No lead of this kind found in what could be assessed")
            }
          >
            {filtering ? null : (
              <p>
                {t(
                  <>
                    这不代表没有风险：不可评估的区域、没有评估的变异类型（{uorfAssessed ? "上游起始信号以外的调控区变异" : "调控区"}、
                    {inframeAssessed ? "同时替换碱基又改变长度的复杂插入缺失" : "不改变读码的插入缺失"}、结构变异、重复扩增
                    {spliceAssessed
                      ? "，以及内含子深处和外显子中不编码蛋白质的部分影响剪接的变异"
                      : "，以及外显子两端各两个碱基以外影响剪接的变异：剪接预测没有运行"}
                    ）都不在其中。
                    {spliceAssessed ? "剪接预测打分低只说明“没有预测到影响”。" : ""}
                  </>,
                  <>
                    This does not mean there is no risk: regions that could not be assessed and the kinds of variant that were not
                    assessed ({uorfAssessed ? "regulatory variants other than upstream start signals" : "regulatory regions"},{" "}
                    {inframeAssessed
                      ? "complex insertion-deletions that replace bases and change the length at once"
                      : "insertions and deletions that do not shift the reading frame"}
                    , structural variants, repeat expansions
                    {spliceAssessed
                      ? ", and variants that affect splicing from deep inside an intron or from a part of an exon that does not code for protein"
                      : ", and variants that affect splicing beyond the two bases at each end of an exon: the splice prediction was not run"}
                    ) are not included.
                    {spliceAssessed ? ' A low splice-prediction score only means "no effect was predicted".' : ""}
                  </>,
                )}
              </p>
            )}
          </Empty>
        )
      ) : null}
    </section>
  );
}

function Headline({ c }: { c: Candidate }) {
  const aa = aaShort(c.aa_change);
  return (
    <div className="finding-title">
      {c.gene ? (
        <SLink className="gene-sym" to={`/gene/${encodeURIComponent(c.gene)}`}>
          {c.gene}
        </SLink>
      ) : (
        <span className="gene-sym muted">{t("无基因注释", "No gene annotation")}</span>
      )}
      {aa ? (
        <span className="mono aa" title={c.aa_change ?? undefined}>
          {aa}
        </span>
      ) : null}
      <span className="csq">{csqLabel(c.consequence)}</span>
      {c.rsid ? <span className="mono muted">{c.rsid}</span> : null}
    </div>
  );
}

function LeadRow({ c }: { c: Candidate }) {
  const [open, setOpen] = useState(false);
  if (open)
    return (
      <div className="finding-row-open">
        <button type="button" className="link-btn collapse-btn" onClick={() => setOpen(false)} aria-expanded>
          <Icon name="chevronDown" /> {t("收起", "Collapse")}
        </button>
        <LeadCard c={c} />
      </div>
    );
  const dis = c.diseases ?? [];
  return (
    <button type="button" className="finding-row" onClick={() => setOpen(true)} aria-expanded={false}>
      <span className="fr-gene">
        <span className="mono strong">{c.gene ?? "—"}</span>
        <span className="muted small">{LEAD_KIND[c.kind] ?? c.kind}</span>
      </span>
      <span className="fr-cond">
        {dis[0] ?? <span className="muted">{t("未注明疾病", "No disease given")}</span>}
        {dis.length > 1 ? (
          <span className="muted">{t(<> 等 {c.n_diseases ?? dis.length} 项</>, <> and others ({c.n_diseases ?? dis.length} in all)</>)}</span>
        ) : null}
      </span>
      <span className="fr-sig">
        {c.kind === "splice" && c.splice_score !== null && c.splice_score !== undefined
          ? t(`剪接 ${c.splice_score.toFixed(2)}`, `Splicing ${c.splice_score.toFixed(2)}`)
          : csqLabel(c.consequence)}
      </span>
      <span className="fr-gt">
        <GenotypeGlyph status={c.zygosity} /> {ZYGOSITY_SHORT[c.zygosity] ?? c.zygosity}
      </span>
      <span className="fr-af" title={t("分级所用的最高人群频率", "The highest population frequency, used for the level")}>
        <AfValue value={c.af_max} label={t("频率", "Frequency")} />
      </span>
      <Icon name="chevron" className="fr-chev" />
    </button>
  );
}

function SpliceRule({ splice }: { splice: SpliceRun | null }) {
  if (!splice?.assessed) {
    return (
      <li>
        {t(
          <>
            <strong>剪接预测：</strong>
            <span className="unknown-text">没有运行</span>。外显子两端各两个碱基以外可能影响剪接的变异（剪接区域的其他碱基、靠近边界的外显子碱基、同义变异、内含子里的变异）这次都没有评估，
            既不算“有影响”，也不算“没影响”。运行 <code>uv run genomemo ingest splice</code> 后重新运行线索即可。
          </>,
          <>
            <strong>Splice prediction:</strong> <span className="unknown-text">not run</span>. Variants that may affect splicing
            beyond the two bases at each end of an exon (the other bases of the splice region, exon bases near the boundary,
            synonymous variants, variants inside introns) were not assessed this time: they count neither as "an effect" nor as
            "no effect". Run <code>uv run genomemo ingest splice</code>, then run the leads again.
          </>,
        )}
      </li>
    );
  }
  return (
    <li>
      {t(
        <>
          <strong>剪接预测：</strong>SpliceAI 对罕见（≤ 1%）、位于疾病基因主要转录本内、靠近外显子边界的变异打分：内含子里离边界 50
          个碱基以内的，以及外显子中编码蛋白质的部分（紧挨边界的两个碱基按“使基因失效”的规则看）。内含子深处、外显子中不编码蛋白质的部分和只有一个外显子的基因没有评估。
          四种变化（受体 / 供体位点的新增或减弱）中最大的分数达到 {fmt.fixed(splice.min_score ?? null, 1)}{" "}
          才列出。已经是“失效”或 AlphaMissense 有害错义的变异按原来的类别列出，不重复。 剪接预测单独最多到“
          {splice.max_tier === "look" ? "值得留意的线索" : splice.max_tier}”一级，插入或缺失再降一级；打分低只说明“没有预测到影响”，不等于剪接一定正常。只有 RNA
          检测或临床实验室能确认剪接是否改变。
        </>,
        <>
          <strong>Splice prediction:</strong> SpliceAI scores rare (≤ 1%) variants that lie within the main transcript of a disease
          gene and near an exon boundary: in an intron within 50 bases of the boundary, and in the protein-coding part of an exon
          (the two bases right at the boundary follow the "may disable the gene" rule). Variants deep inside introns, in parts of
          exons that do not code for protein, and in genes with only one exon were not assessed. A variant is listed only when
          the largest of the four scores (gain or loss of an acceptor / donor site) reaches{" "}
          {fmt.fixed(splice.min_score ?? null, 1)}. A variant that is already "disabling" or an AlphaMissense damaging missense
          variant is listed under its original kind, not twice. Splice prediction alone goes no higher than the "
          {splice.max_tier === "look" ? "A lead worth a look" : splice.max_tier}" level, and an insertion or deletion goes one
          level lower; a low score only means "no effect was predicted", not that splicing is certainly normal. Only an RNA test or a clinical laboratory can confirm whether
          splicing is changed.
        </>,
      )}
    </li>
  );
}

function SpliceRunNote({ splice }: { splice: SpliceRun | null }) {
  if (!splice?.assessed) return null;
  const notScored = Object.entries(splice.not_scored_by_reason ?? {});
  // rare alleles outside what the splice prediction reads: counted, never scored
  const outside = Object.entries(splice.not_assessed_by_region ?? {}).filter(([, n]) => (n ?? 0) > 0);
  const atBoundary = splice.n_canonical_left_to_lof_rule ?? 0;
  const inScope = splice.n_in_scope;
  return (
    <p className="note">
      {t(
        <>
          剪接预测：这个样本在疾病基因内有 {fmt.int(splice.n_rare_alleles_in_disease_genes)} 个罕见变异
          {inScope !== null && inScope !== undefined ? <>，其中 {fmt.int(inScope)} 个在外显子边界附近（剪接预测看的范围）</> : null}；SpliceAI 打过分的{" "}
          {fmt.int(splice.n_scored)} 个，其中 {fmt.int(splice.n_alleles_at_or_above)} 个达到列出的分数（{fmt.int(splice.n_left_to_other_kind)}{" "}
          个已按其他类别列出）。
          {notScored.length ? (
            <>
              {" "}
              没有打分、因此没有评估的：{notScored.map(([k, n]) => `${SPLICE_NOT_SCORED[k] ?? k} ${fmt.int(n)} 个`).join("，")}。
            </>
          ) : null}
          {outside.length ? (
            <>
              {" "}
              范围以外、没有评估的：{outside.map(([k, n]) => `${SPLICE_REGION[k] ?? k}的 ${fmt.int(n)} 个`).join("，")}。
            </>
          ) : null}
          {atBoundary ? <> 紧挨外显子边界两个碱基上的 {fmt.int(atBoundary)} 个按“使基因失效”的规则看。</> : null}
          {splice.n_not_in_table ? <> 还有 {fmt.int(splice.n_not_in_table)} 个在打分之后才加入，需要重新运行 <code>genomemo ingest splice</code>。</> : null}
        </>,
        <>
          Splice prediction: this sample has {fmt.int(splice.n_rare_alleles_in_disease_genes)} rare{" "}
          {splice.n_rare_alleles_in_disease_genes === 1 ? "variant" : "variants"} in disease genes
          {inScope !== null && inScope !== undefined ? <>, {fmt.int(inScope)} of them near an exon boundary (what the splice prediction reads)</> : null}
          ; SpliceAI scored{" "}
          {fmt.int(splice.n_scored)}, and {fmt.int(splice.n_alleles_at_or_above)} of them reached the score for listing (
          {fmt.int(splice.n_left_to_other_kind)} already listed under another kind).
          {notScored.length ? (
            <> Not scored, and therefore not assessed: {notScored.map(([k, n]) => `${SPLICE_NOT_SCORED[k] ?? k} (${fmt.int(n)})`).join(", ")}.</>
          ) : null}
          {outside.length ? (
            <> Outside that range, and not assessed: {outside.map(([k, n]) => `${SPLICE_REGION[k] ?? k} (${fmt.int(n)})`).join("; ")}.</>
          ) : null}
          {atBoundary ? (
            <>
              {" "}
              {fmt.int(atBoundary)} on the two bases right at an exon boundary {atBoundary === 1 ? "follows" : "follow"} the "may disable
              the gene" rule.
            </>
          ) : null}
          {splice.n_not_in_table ? (
            <>
              {" "}
              {fmt.int(splice.n_not_in_table)} more {splice.n_not_in_table === 1 ? "variant was" : "variants were"} added after the
              scoring; <code>genomemo ingest splice</code> needs to be run again.
            </>
          ) : null}
        </>,
      )}
    </p>
  );
}

function InframeRule({ inframe }: { inframe: InframeRun | null }) {
  if (!inframe?.assessed) {
    return (
      <li>
        {t(
          <>
            <strong>长度改变：</strong>
            <span className="unknown-text">没有评估</span>。这次线索运行在加入这条规则之前，改变蛋白质长度、但不打乱读码的插入缺失和使终止密码子失效的变异都没有看，
            既不算“有影响”，也不算“没影响”。重新运行线索（<code>uv run genomemo candidates run</code>）即可。
          </>,
          <>
            <strong>Length changes:</strong> <span className="unknown-text">not assessed</span>. This run of the leads predates
            the rule: insertions and deletions that change the protein's length without shifting the reading frame, and variants
            that remove the stop codon, were not looked at; they count neither as "an effect" nor as "no effect". Run the leads
            again (<code>uv run genomemo candidates run</code>).
          </>,
        )}
      </li>
    );
  }
  return (
    <li>
      {t(
        <>
          <strong>长度改变：</strong>改变蛋白质长度、但不打乱读码的插入缺失，以及使终止密码子失效的变异。没有像 AlphaMissense 那样可靠的预测工具，按 ACMG
          标准这样的长度改变本身只算中等强度的证据，所以单独最多到“
          {inframe.max_tier === "look" ? "值得留意的线索" : inframe.max_tier}”一级。在 ClinVar 有明确结论的罕见同类变异中，落在重复序列里的、在蛋白质最前端
          10% 或最后一个外显子里的、以及插入（相对缺失而言）被判为良性的比例明显更高，所以各降一级；只在次要转录本上改变的也降一级。重复序列取自 GIAB
          的串联重复与单碱基重复区段。已经是“失效”“有害错义”或剪接线索的变异按原来的类别列出，不重复。同时替换碱基又改变长度的复杂插入缺失没有评估。
          {inframe.tandem_repeats_present === false ? (
            <>
              {" "}
              <span className="unknown-text">这次没有重复序列表</span>，无法排除插入缺失落在重复序列里，所以每一个都降了一级；运行{" "}
              <code>uv run genomemo fetch giab_strat</code> 和 <code>uv run genomemo ingest regions</code> 后重新运行线索。
            </>
          ) : null}
        </>,
        <>
          <strong>Length changes:</strong> insertions and deletions that change the protein's length without shifting the reading
          frame, and variants that remove the stop codon. There is no prediction tool for them as reliable as AlphaMissense, and
          under the ACMG standard such a length change counts only as moderate evidence on its own, so on its own it goes no higher
          than the "{inframe.max_tier === "look" ? "A lead worth a look" : inframe.max_tier}" level. Among the rare variants of
          this kind that ClinVar has a clear conclusion on, those in repeated sequence, those in the first 10% of the protein or in
          its last exon, and insertions (compared with deletions) are classified as benign clearly more often, so each of these
          goes one level lower; a change on minor transcripts only goes one level lower as well. Repeated sequence is taken from
          GIAB's tandem-repeat and homopolymer stretches. A variant that is already "disabling", a damaging missense or a splicing
          lead is listed under its original kind, not twice. Complex insertion-deletions that replace bases and change the length
          at once were not assessed.
          {inframe.tandem_repeats_present === false ? (
            <>
              {" "}
              <span className="unknown-text">There was no repeat table this time</span>, so it could not be ruled out that an
              insertion or deletion lies in repeated sequence, and each one went one level lower; run{" "}
              <code>uv run genomemo fetch giab_strat</code> and <code>uv run genomemo ingest regions</code>, then run the leads again.
            </>
          ) : null}
        </>,
      )}
    </li>
  );
}

function InframeRunNote({ inframe }: { inframe: InframeRun | null }) {
  if (!inframe?.assessed) return null;
  const excluded = Object.entries(inframe.excluded ?? {}).filter(([, n]) => n > 0);
  const delins = inframe.n_delins_not_assessed ?? 0;
  return (
    <p className="note">
      {t(
        <>
          长度改变：这个样本有 {fmt.int(inframe.n_alleles)} 个这样的变异，其中 {fmt.int(inframe.n_rare_alleles_in_disease_genes)}{" "}
          个罕见且在疾病基因里；{fmt.int(inframe.n_left_to_other_kind)} 个已按其他类别列出。
          {excluded.length ? <> 没有列出的：{excluded.map(([k, n]) => `${EXCLUDED[k] ?? k} ${fmt.int(n)} 个`).join("，")}。</> : null}
          {delins ? <> 另有 {fmt.int(delins)} 个同时替换碱基又改变长度的复杂插入缺失没有评估。</> : null}
        </>,
        <>
          Length changes: this sample has {fmt.int(inframe.n_alleles)} such{" "}
          {inframe.n_alleles === 1 ? "variant" : "variants"}, {fmt.int(inframe.n_rare_alleles_in_disease_genes)} of them rare and
          in a disease gene; {fmt.int(inframe.n_left_to_other_kind)} already listed under another kind.
          {excluded.length ? <> Not listed: {excluded.map(([k, n]) => `${EXCLUDED[k] ?? k} (${fmt.int(n)})`).join("; ")}.</> : null}
          {delins ? (
            <>
              {" "}
              {fmt.int(delins)} more complex insertion-{delins === 1 ? "deletion" : "deletions"} that replace bases and change the
              length at once {delins === 1 ? "was" : "were"} not assessed.
            </>
          ) : null}
        </>,
      )}
    </p>
  );
}

function UorfRule({ uorf }: { uorf: UorfRun | null }) {
  if (!uorf?.assessed) {
    return (
      <li>
        {t(
          <>
            <strong>上游起始信号：</strong>
            <span className="unknown-text">没有评估</span>。基因编码序列之前的一段（<Term k="utr5">5′ 非翻译区</Term>
            ）里新造出上游起始信号的变异这次没有看（线索运行在加入这条规则之前，或缺少基因模型、参考基因组或 samtools），既不算“有影响”，也不算“没影响”。重新运行线索（
            <code>uv run genomemo candidates run</code>）即可。
          </>,
          <>
            <strong>Upstream start signals:</strong> <span className="unknown-text">not assessed</span>. Variants in the stretch
            before the start of a gene's coding sequence (the <Term k="utr5">5′ untranslated region</Term>) that create an upstream
            start signal were not looked at this time (the leads ran before this rule, or the gene models, the reference genome or
            samtools were missing); they count neither as "an effect" nor as "no effect". Run the leads again (
            <code>uv run genomemo candidates run</code>).
          </>,
        )}
      </li>
    );
  }
  return (
    <li>
      {t(
        <>
          <strong>上游起始信号：</strong>疾病基因主要转录本上，基因编码序列之前的一段（<Term k="utr5">5′ 非翻译区</Term>
          ）里的罕见变异：新造出一个起始信号（ATG），或去掉一段上游小阅读框的终止信号，使核糖体从那里开始后一直读进编码序列（错开读码，或按原读码在蛋白质前端多加一段）；起始信号周围的序列（Kozak：-3 位是 A 或 G、+4 位是 G）至少要符合一项。规则来自 Whiffin 等 2020 年的研究（PMID 32461616）。在一些基因里，这样的上游起始会让正常蛋白质的量变少，已知这类变化只在少数基因中致病，所以单独最多到“
          {uorf.max_tier === "look" ? "值得留意的线索" : uorf.max_tier}
          ”一级；按原读码读进去的、这个基因本来就有类似起始信号的、隐性基因中只有一份的，各降一级。在编码序列之前就停下的、起始信号周围序列弱的、落在已经开始的阅读框里的，不列出。已经按其他类别列出的变异不重复。其他转录本的这一段、上游起始信号的丢失和其他调控区变异没有评估。只有临床实验室结合功能实验或家人的检测结果才能确认。
        </>,
        <>
          <strong>Upstream start signals:</strong> rare variants on the main transcript of a disease gene, in the stretch before
          the start of the gene's coding sequence (the <Term k="utr5">5′ untranslated region</Term>), that create a start signal
          (ATG), or remove the stop of a small upstream reading frame, so that ribosomes starting there read on into the coding
          sequence (out of frame, or in frame, adding a stretch to the front of the protein); the sequence around the start signal
          (Kozak: A or G at -3, G at +4) must fit at least one of the two. The rule comes from Whiffin et al. 2020 (PMID 32461616).
          In some genes such an upstream start lowers the amount of normal protein, and changes of this kind are known to cause
          disease in only a few genes, so on its own a variant of this kind goes no higher than the "
          {uorf.max_tier === "look" ? "A lead worth a look" : uorf.max_tier}" level; one in frame with the original reading frame,
          one in a gene that already has a similar start signal, and one copy in a recessive gene each go one level lower. Those
          that stop before the coding sequence, those with a weak sequence around the start signal and those inside a reading
          frame that has already started are not listed. A variant already listed under another kind is not listed twice. This
          stretch of other transcripts, the loss of an upstream start signal and other regulatory variants were not assessed.
          Only a clinical laboratory, with a functional test or family members' results, can confirm such a variant.
        </>,
      )}
    </li>
  );
}

function UorfRunNote({ uorf }: { uorf: UorfRun | null }) {
  if (!uorf?.assessed) return null;
  const setAside = Object.entries(uorf.rare_set_aside ?? {}).filter(([, n]) => n > 0);
  const notAssessed = Object.entries(uorf.rare_not_assessed ?? {}).filter(([, n]) => n > 0);
  const excluded = Object.entries(uorf.excluded ?? {}).filter(([, n]) => n > 0);
  const other = uorf.n_left_to_other_kind ?? 0;
  return (
    <p className="note">
      {t(
        <>
          上游起始信号：这个样本在疾病基因的这一段里有 {fmt.int(uorf.n_alleles)} 个变异，其中 {fmt.int(uorf.n_rare)} 个罕见（≤ 1%）、评估了{" "}
          {fmt.int(uorf.n_rare_assessed)} 个；{fmt.int(uorf.n_rare_no_event)} 个没有新造出起始信号，也没有去掉终止信号。
          {setAside.length ? <> 有改变但不列出的：{setAside.map(([k, n]) => `${UORF_SET_ASIDE[k] ?? k} ${fmt.int(n)} 个`).join("，")}。</> : null}
          {notAssessed.length ? <> 没有评估的：{notAssessed.map(([k, n]) => `${UORF_SET_ASIDE[k] ?? k} ${fmt.int(n)} 个`).join("，")}。</> : null}
          不论频率，符合条件的共 {fmt.int(uorf.n_gathered)} 个
          {other || excluded.length ? (
            <>
              ，其中：
              {[
                ...(other ? [`已按其他类别列出 ${fmt.int(other)} 个`] : []),
                ...excluded.map(([k, n]) => `${EXCLUDED[k] ?? k} ${fmt.int(n)} 个`),
              ].join("，")}
            </>
          ) : null}
          。
        </>,
        <>
          Upstream start signals: this sample has {fmt.int(uorf.n_alleles)} {uorf.n_alleles === 1 ? "variant" : "variants"} in
          this stretch of disease genes, {fmt.int(uorf.n_rare)} of them rare (≤ 1%), and {fmt.int(uorf.n_rare_assessed)} of those
          were assessed; {fmt.int(uorf.n_rare_no_event)} created no start signal and removed no stop.
          {setAside.length ? <> Changed something but not listed: {setAside.map(([k, n]) => `${UORF_SET_ASIDE[k] ?? k} (${fmt.int(n)})`).join("; ")}.</> : null}
          {notAssessed.length ? <> Not assessed: {notAssessed.map(([k, n]) => `${UORF_SET_ASIDE[k] ?? k} (${fmt.int(n)})`).join("; ")}.</> : null}
          {" "}At any frequency, {fmt.int(uorf.n_gathered)} met the conditions
          {other || excluded.length ? (
            <>
              ; of those:{" "}
              {[
                ...(other ? [`already listed under another kind (${fmt.int(other)})`] : []),
                ...excluded.map(([k, n]) => `${EXCLUDED[k] ?? k} (${fmt.int(n)})`),
              ].join("; ")}
            </>
          ) : null}
          .
        </>,
      )}
    </p>
  );
}

function spliceText(c: Candidate): string {
  const score =
    c.splice_score !== null && c.splice_score !== undefined
      ? t(`SpliceAI 打分 ${c.splice_score.toFixed(2)}`, `SpliceAI score ${c.splice_score.toFixed(2)}`)
      : t("SpliceAI 预测", "SpliceAI prediction");
  const change = SPLICE_CHANGE[c.splice_change ?? ""] ?? t("剪接改变", "a change in splicing");
  const where = SPLICE_REGION[c.splice_region ?? ""] ?? "";
  return t(`${score}：${change}${where ? `；变异${where}` : ""}`, `${score}: ${change}${where ? `; the variant is ${where}` : ""}`);
}

function inframeText(c: Candidate): string {
  const n = c.inframe_aa ?? null;
  const what =
    c.inframe_change === "stop_lost"
      ? t("终止密码子丢失，蛋白质会延长", "Stop codon lost, so the protein runs on")
      : c.inframe_change === "deletion" && n !== null
        ? t(`少了 ${n} 个氨基酸，读码不变`, `${plural(n, "amino acid", "amino acids")} fewer, reading frame kept`)
        : c.inframe_change === "insertion" && n !== null
          ? t(`多了 ${n} 个氨基酸，读码不变`, `${plural(n, "amino acid", "amino acids")} more, reading frame kept`)
          : t("蛋白质长度改变，读码不变", "Protein length changed, reading frame kept");
  const indel = c.ref.length !== c.alt.length;
  const repeat = !indel
    ? ""
    : c.in_tandem_repeat === true
      ? t("；位于重复序列中", "; in repeated sequence")
      : c.in_tandem_repeat === false
        ? t("；不在重复序列中", "; not in repeated sequence")
        : t("；是否在重复序列中不知道", "; whether it is in repeated sequence is not known");
  return t(`${what}${repeat}。这类变异没有可靠的预测工具`, `${what}${repeat}. There is no reliable prediction tool for this kind of variant`);
}

function uorfText(c: Candidate): string {
  const what = UORF_EFFECT[c.uorf_effect ?? ""] ?? t("在编码序列之前多出一个起始信号", "An extra start signal before the coding sequence");
  const kozak = c.uorf_kozak ? UORF_KOZAK[c.uorf_kozak] ?? c.uorf_kozak : null;
  return t(
    `${what}${kozak ? `；起始信号周围的序列${kozak}` : ""}。核糖体是否真的从这里开始，数据里看不出来`,
    `${what}${kozak ? `; the sequence around the start signal is ${kozak}` : ""}. Whether ribosomes really start there cannot be told from the data`,
  );
}

function predictionText(c: Candidate): string {
  if (c.kind === "splice") return spliceText(c);
  if (c.kind === "inframe") return inframeText(c);
  if (c.kind === "uorf") return uorfText(c);
  if (c.kind === "lof") {
    const where = c.on_canonical_transcript ? t("在主要转录本上", "on the main transcript") : t("只在次要转录本上", "only on a minor transcript");
    const exon = c.exon_rank && c.n_exons ? t(`，第 ${c.exon_rank} / ${c.n_exons} 个外显子`, `, exon ${c.exon_rank} of ${c.n_exons}`) : "";
    return t(`${csqLabel(c.consequence)}，${where}${exon}`, `${csqLabel(c.consequence)}, ${where}${exon}`);
  }
  return c.am_score !== null && c.am_score !== undefined
    ? t(`AlphaMissense 打分 ${c.am_score.toFixed(2)}（> 0.564 视为可能有害）`, `AlphaMissense score ${c.am_score.toFixed(2)} (> 0.564 is taken as likely damaging)`)
    : t("AlphaMissense 预测可能有害", "AlphaMissense predicts it is likely damaging");
}

function LeadCard({ c }: { c: Candidate }) {
  const mois = moiList(c.moi);
  const reasons = c.reasons ?? [];
  const freqs: [string, number | null | undefined][] = [
    [t("gnomAD 全体", "gnomAD overall"), c.af_gnomad],
    [t("gnomAD 东亚", "gnomAD East Asian"), c.af_gnomad_eas],
    [t("WBBC 中国汉族", "WBBC Han Chinese"), c.af_wbbc],
  ];
  return (
    <article className={`finding tier-${c.tier}`}>
      <header className="finding-head">
        <Headline c={c} />
        <Pill tone="neutral">{LEAD_KIND[c.kind] ?? c.kind}</Pill>
      </header>

      <div className="finding-conds">
        <span className="label">{t("相关疾病（GenCC）", "Related diseases (GenCC)")}</span>
        <MoreList items={c.diseases ?? []} max={3} />
      </div>

      <div className="finding-grid">
        <div className="fcell">
          <div className="label">{t("基因型", "Genotype")}</div>
          <div className="fcell-main">
            <GenotypeGlyph status={c.zygosity} size={16} />
            <span>{copiesText(c.zygosity)}</span>
          </div>
          {c.pattern && LEAD_PATTERN[c.pattern] ? <p className="fcell-note">{LEAD_PATTERN[c.pattern]}</p> : null}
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
          {c.in_acmg_sf ? (
            <p className="fcell-note">
              <Pill tone="info">{t("ACMG SF v3.3 基因", "ACMG SF v3.3 gene")}</Pill>
            </p>
          ) : null}
        </div>
        <div className="fcell">
          <div className="label">
            <Term k="frequency">{t("人群频率", "Population frequency")}</Term>
          </div>
          <div className="fcell-main">
            <AfValue value={c.af_max} />
          </div>
          <p className="fcell-note">
            {t(
              "分级所用的最高频率；没有记录时按 0 计，这本身只是很弱的证据。",
              "The highest frequency, used for the level; with no record it counts as 0, which on its own is only very weak evidence.",
            )}
          </p>
          <ul className="freq-mini">
            {freqs.map(([label, v]) => (
              <li key={label}>
                <span>{label}</span> <AfValue value={v} />
              </li>
            ))}
          </ul>
        </div>
        <div className="fcell">
          <div className="label">{t("预测依据", "Basis of the prediction")}</div>
          <div className="fcell-main">{predictionText(c)}</div>
          {c.clinvar_sig ? (
            <p className="fcell-note">
              {t("ClinVar：", "ClinVar: ")}
              {sigLabel(c.clinvar_sig)}
              {c.clinvar_stars !== null && c.clinvar_stars !== undefined
                ? t(`（${c.clinvar_stars} 星）`, ` (${plural(c.clinvar_stars, "star", "stars")})`)
                : ""}
            </p>
          ) : (
            <p className="fcell-note">{t("ClinVar：没有记录", "ClinVar: no record")}</p>
          )}
        </div>
      </div>

      <div className="finding-block">
        <div className="label">{t("为什么在这一级", "Why it is at this level")}</div>
        {reasons.length ? (
          <ul className="reasons">
            {reasons.map((r, i) => (
              <li key={i} title={r}>
                {leadReasonText(r)}
              </li>
            ))}
          </ul>
        ) : (
          <p className="muted">{t("没有减弱或加强可信度的额外因素。", "No further factor that weakens or strengthens confidence.")}</p>
        )}
      </div>

      <Collapsible summary={t("技术细节", "Technical details")} className="lead-tech" level={4}>
        <dl className="kv-tight">
          <dt>{t("转录本", "Transcript")}</dt>
          <dd className="mono">
            {c.transcript_id ?? "—"}{" "}
            {c.on_canonical_transcript ? t("（主要转录本）", "(main transcript)") : t("（次要转录本）", "(minor transcript)")}
          </dd>
          <dt>{t("后果（主要转录本）", "Consequence (main transcript)")}</dt>
          <dd>
            {c.consequence_canonical ? (
              csqLabel(c.consequence_canonical)
            ) : (
              <span className="unknown-text">{t("主要转录本上没有编码改变", "No coding change on the main transcript")}</span>
            )}
          </dd>
          <dt>{t("氨基酸改变", "Amino-acid change")}</dt>
          <dd className="mono">{c.aa_change ?? "—"}</dd>
          <dt>{t("外显子", "Exon")}</dt>
          <dd>{c.exon_rank && c.n_exons ? t(`${c.exon_rank} / ${c.n_exons}`, `${c.exon_rank} of ${c.n_exons}`) : "—"}</dd>
          <dt>{t("蛋白质位置", "Protein position")}</dt>
          <dd>
            {c.protein_pos && c.protein_length
              ? t(`${c.protein_pos} / 约 ${c.protein_length} 个氨基酸`, `${c.protein_pos} of about ${c.protein_length} amino acids`)
              : "—"}
          </dd>
          {c.kind === "splice" ? (
            <>
              <dt>{t("SpliceAI 四项打分", "SpliceAI's four scores")}</dt>
              <dd className="mono small">
                {t(
                  <>
                    受体新增 {fmt.fixed(c.splice_ds_ag, 2)} · 受体减弱 {fmt.fixed(c.splice_ds_al, 2)} · 供体新增{" "}
                    {fmt.fixed(c.splice_ds_dg, 2)} · 供体减弱 {fmt.fixed(c.splice_ds_dl, 2)}
                  </>,
                  <>
                    acceptor gain {fmt.fixed(c.splice_ds_ag, 2)} · acceptor loss {fmt.fixed(c.splice_ds_al, 2)} · donor gain{" "}
                    {fmt.fixed(c.splice_ds_dg, 2)} · donor loss {fmt.fixed(c.splice_ds_dl, 2)}
                  </>,
                )}
              </dd>
              <dt>{t("预测改变的位置", "Position of the predicted change")}</dt>
              <dd className="mono small">
                {c.splice_change_pos ? `${c.chrom}:${c.splice_change_pos}` : "—"}
                {c.splice_score_masked !== null && c.splice_score_masked !== undefined
                  ? t(
                      `（屏蔽已注释位点后 ${c.splice_score_masked.toFixed(2)}）`,
                      ` (${c.splice_score_masked.toFixed(2)} after masking annotated sites)`,
                    )
                  : ""}
              </dd>
              <dt>{t("离最近的外显子边界", "Distance to the nearest exon boundary")}</dt>
              <dd>
                {c.splice_junction_distance !== null && c.splice_junction_distance !== undefined
                  ? t(
                      `${c.splice_junction_distance} 个碱基（${c.splice_junction_side === "exon" ? "外显子一侧" : c.splice_junction_side === "intron" ? "内含子一侧" : "—"}）`,
                      `${plural(c.splice_junction_distance, "base", "bases")} (${c.splice_junction_side === "exon" ? "on the exon side" : c.splice_junction_side === "intron" ? "on the intron side" : "—"})`,
                    )
                  : "—"}
              </dd>
              <dt>{t("剪接预测工具", "Splice prediction tool")}</dt>
              <dd className="small">{c.splice_tool ?? "—"}</dd>
            </>
          ) : null}
          {c.kind === "inframe" ? (
            <>
              <dt>{t("重复序列（GIAB 串联重复与单碱基重复）", "Repeated sequence (GIAB tandem repeats and homopolymers)")}</dt>
              <dd>
                {c.in_tandem_repeat === true ? (
                  t("在其中", "Inside")
                ) : c.in_tandem_repeat === false ? (
                  t("不在其中", "Outside")
                ) : (
                  <span className="unknown-text">{t("不知道（没有重复序列表）", "Not known (no repeat table)")}</span>
                )}
              </dd>
            </>
          ) : null}
          {c.kind === "uorf" ? (
            <>
              <dt>{t("上游起始信号", "Upstream start signal")}</dt>
              <dd>{UORF_EFFECT[c.uorf_effect ?? ""] ?? c.uorf_effect ?? "—"}</dd>
              <dt>{t("起始信号周围的序列（Kozak）", "Sequence around the start signal (Kozak)")}</dt>
              <dd>{c.uorf_kozak ? UORF_KOZAK[c.uorf_kozak] ?? c.uorf_kozak : "—"}</dd>
              <dt>{t("离编码序列起点", "Distance to the start of the coding sequence")}</dt>
              <dd>
                {c.uorf_distance !== null && c.uorf_distance !== undefined
                  ? t(`${c.uorf_distance} 个碱基`, plural(c.uorf_distance, "base", "bases"))
                  : "—"}
              </dd>
            </>
          ) : null}
          {c.kind === "lof" ? (
            <>
              <dt>{t("失效的转录本", "Transcripts disabled")}</dt>
              <dd className="mono small">
                {t(
                  <>
                    {(c.lof_transcripts ?? []).join("、") || "—"}（共 {c.n_coding_tx_spanning ?? "—"} 个编码转录本覆盖此处）
                  </>,
                  <>
                    {(c.lof_transcripts ?? []).join(", ") || "—"} (covered by {c.n_coding_tx_spanning ?? "—"} coding{" "}
                    {c.n_coding_tx_spanning === 1 ? "transcript" : "transcripts"} in all)
                  </>,
                )}
              </dd>
            </>
          ) : null}
          <dt>{t("ClinGen 单倍剂量不足评分", "ClinGen haploinsufficiency score")}</dt>
          <dd>{c.hi_score ?? <span className="unknown-text">{t("未评估", "Not assessed")}</span>}</dd>
          <dt>{t("gnomAD 约束", "gnomAD constraint")}</dt>
          <dd>
            LOEUF {fmt.fixed(c.loeuf)} · pLI {fmt.fixed(c.pli)} · missense Z {fmt.fixed(c.mis_z)}
          </dd>
          {c.nhomalt_gnomad ? (
            <>
              <dt>{t("gnomAD 纯合个体", "Homozygous people in gnomAD")}</dt>
              <dd>{c.nhomalt_gnomad}</dd>
            </>
          ) : null}
          <dt>{t("基因型", "Genotype")}</dt>
          <dd className="mono">
            {c.gt ?? "—"}
            {c.phase ? t(` · 相位：${c.phase}`, ` · phase: ${c.phase}`) : ""}
          </dd>
        </dl>
      </Collapsible>

      <div className="finding-foot">
        <div className="finding-quality">
          <span className={c.trusted_call ? "qual-badge qual-ok" : "qual-badge qual-bad"}>
            <Icon name={c.trusted_call ? "equal" : "unknown"} size={14} />
            {c.trusted_call ? t("检测质量达标", "Call quality met") : t("检测质量待确认", "Call quality to be confirmed")}
          </span>
          <QualityLine q={c} minGq={20} />
        </div>
        <div className="finding-where">
          <span className="mono small">{fmt.variantLabel(c)}</span>
          <span className="links">
            <SLink to={`/variant?chrom=${c.chrom}&pos=${c.pos}&ref=${c.ref}&alt=${c.alt}`}>{t("位点查询", "Site lookup")}</SLink>
            <VariantLinks v={{ ...c, variation_id: c.clinvar_variation_id }} />
          </span>
        </div>
      </div>
    </article>
  );
}
