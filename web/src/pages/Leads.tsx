// 罕见变异线索: rare variants predicted to damage a protein that ClinVar does not classify
// (lake table `candidates`, `genomemo candidates run <id>`), and below them the structural-variant leads
// (`sv_leads`, LeadsSv.tsx). Every row is a lead, never a diagnosis.
import { useEffect, useMemo, useRef, useState } from "react";
import { useLocation } from "react-router";
import { useApi } from "../api/client";
import type { Candidate, CandidatesResponse, GeneSetCoverage } from "../api/types";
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
import {
  aaShort,
  copiesText,
  csqLabel,
  LEAD_KIND,
  LEAD_PATTERN,
  LEAD_TIERS,
  leadReasonText,
  moiLabel,
  moiList,
  sigLabel,
  ZYGOSITY_SHORT,
  type LeadTierInfo,
} from "../lib/labels";
import { SLink, useSample } from "../lib/sample";
import { SvLeadsSection } from "./LeadsSv";

const EXCLUDED: Record<string, string> = {
  no_disease_gene: "所在基因没有确定的疾病关联（只计数，不列出）",
  clinvar_benign: "ClinVar 中被判定为良性 / 可能良性（至少一星）",
  in_clinical_screen: "ClinVar 已有致病或相关分类，在临床发现页",
  too_common: "在人群中太常见",
};

const GENE_SETS: [string, string][] = [
  ["disease_genes", "有确定疾病关联的基因"],
  ["recessive_genes", "其中有隐性遗传病的基因"],
  ["haploinsufficient", "“少一份就致病”已有定论的基因（ClinGen 3 分）"],
  ["acmg_sf", "ACMG 主动报告基因"],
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
        title="罕见变异线索"
        lead={
          <>
            按计算机预测挑出的、可能影响蛋白质功能的罕见变异，只看已知与疾病有关的基因。它们在{" "}
            <Term k="clinvar">ClinVar</Term> 中没有致病分类（已有分类的在临床发现页）。
          </>
        }
      >
        <p className="callout callout-lead">
          <Icon name="lead" />
          <span>
            <strong>这一页是线索，不是诊断。</strong>“有害”只是对蛋白质影响的预测，没有实验室或专家评估过这些变异。健康人通常也会带有几个这样的变异；
            如果你和家人都没有相关的症状，它们多半没有实际意义。任何一条如果要用于医疗决定，都需要临床遗传科医生评估，并在临床实验室复核。
          </span>
        </p>
        <RulesBox data={data} />
      </PageHeader>

      {loading ? <Loading rows={6} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data && !data.available ? (
        <NotGenerated what="罕见变异线索" command={`uv run genomemo ingest csq-all && uv run genomemo candidates run ${id}`} onRecheck={reload} />
      ) : null}

      {data?.available ? (
        <>
          <CoverageLine cov={data.run?.gene_set_coverage ?? null} />
          <nav className="tier-nav" aria-label="分级导航">
            {LEAD_TIERS.map((t) => {
              const n = data.rows.filter((r) => r.tier === t.id).length;
              return (
                <a key={t.id} href={`#lead-${t.id}`} className={`tier-chip tier-${t.id} ${n ? "" : "is-zero"}`}>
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
              <span className="sr-only">筛选</span>
              <input type="search" value={q} onChange={(e) => setQ(e.target.value)} placeholder="按基因、疾病、rsID 或位置筛选" />
            </label>
            <span className="muted">{q ? `匹配 ${totalShown} / ${totalAll} 条` : `共 ${totalAll} 条`}</span>
          </div>
          {LEAD_TIERS.map((t) => (
            <TierSection key={t.id} tier={t} rows={byTier.get(t.id) ?? []} filtering={Boolean(q.trim())} />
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
        <span>这个样本没有可评估区域信息，无法说明这些基因中有多少能被评估；没有列出的变异只能算“不知道”。</span>
      </p>
    );
  }
  return (
    <p className="r-note">
      能评估的范围：有确定疾病关联的 {fmt.int(d.n_genes)} 个基因，编码区约 {d.callable_pct ?? "—"}% 在
      <Term k="callable">可评估区域</Term>内（{fmt.int(d.n_genes_under_90pct)} 个基因低于 90%）。可评估区域之外没有列出的变异只能算“不知道”。
    </p>
  );
}

function RulesBox({ data }: { data: CandidatesResponse | undefined }) {
  const run = data?.run;
  const excluded = run?.excluded ?? {};
  const cov = run?.gene_set_coverage ?? null;
  return (
    <Collapsible summary={<>挑选与分级规则、数据版本{run?.version ? <span className="muted">（{run.version}）</span> : null}</>} className="rules">
      <ul className="rules-list">
        <li>
          <strong>预测有害：</strong>
          <Term k="lof">可能使基因失效</Term>（提前终止、移码、破坏外显子两端的剪接位点、破坏起始密码子，在任何一个编码转录本上），或{" "}
          <Term k="alphamissense">AlphaMissense</Term> 打分高于 0.564 的错义变异。不改变读码的插入缺失、内含子深处和调控区的变异不在评估范围内。
        </li>
        <li>
          <strong>疾病基因：</strong>GenCC 中有“确定 / 强 / 中等”证据的基因-疾病关系，并且有遗传方式。
        </li>
        <li>
          <strong>罕见：</strong>取 gnomAD 全体、gnomAD 东亚（样本足够时）和 WBBC 中国人群中最高的频率；按显性解读要 ≤ 0.01%，按隐性解读要 ≤ 1%。
        </li>
        <li>
          <strong>ClinVar：</strong>已有致病 / 可能致病分类的变异留给临床发现页；至少一星的良性 / 可能良性记录直接排除；意义不明和有分歧的保留，并注明。
        </li>
        <li>
          <strong>遗传方式：</strong>隐性基因中只有一份 = 携带者；两个变异只有在确认分处两份拷贝时才算两份都受影响，相位未知时明确说“不知道”。
          显性基因中的失效变异，只有在已知“少一份就致病”（ClinGen 单倍剂量不足评分）时才进入最高一级；只有 gnomAD 人群统计支持时降一级。
        </li>
        <li>
          <strong>降级因素：</strong>靠近基因末端（可能逃过 mRNA 降解）、只在次要转录本上失效、起始密码子丢失、gnomAD 中有纯合个体、gnomAD 质控未通过、基因有相似的假基因。
        </li>
        <li>
          <strong>检测质量：</strong>FILTER 为 PASS、GQ ≥ 20、DP ≥ 10、在可评估区域内、杂合时变异读数比例在 25%–75% 之间，才算可信。
        </li>
      </ul>
      {run ? (
        <>
          <p className="note">
            这个样本共有 {fmt.int(run.n_alleles_predicted_damaging)} 个预测有害的变异（其中 {fmt.int(run.n_lof_alleles_canonical)}{" "}
            个在主要转录本上可能使基因失效，绝大多数在人群中常见或不在疾病基因里）。没有列出的：
          </p>
          <ul className="rules-list">
            {Object.entries(excluded).map(([k, n]) => (
              <li key={k}>
                {EXCLUDED[k] ?? k}：{fmt.int(n)} 个
              </li>
            ))}
          </ul>
          {cov ? (
            <div className="table-wrap">
            <table className="table table-compact">
              <thead>
                <tr>
                  <th>基因集合</th>
                  <th>基因数</th>
                  <th>编码区在可评估区域内</th>
                  <th>低于 90% 的基因</th>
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
              数据版本：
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

function TierSection({ tier, rows, filtering }: { tier: LeadTierInfo; rows: Candidate[]; filtering: boolean }) {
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
          <span className="tier-count">{rows.length ? `${rows.length} 项` : "未发现"}</span>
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
          <Empty title={filtering ? "没有符合筛选条件的条目" : "在可评估的范围内未发现此类线索"}>
            {filtering ? null : (
              <p>这不代表没有风险：不可评估的区域、没有评估的变异类型（调控区、不改变读码的插入缺失、结构变异、重复扩增）都不在其中。</p>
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
        <span className="gene-sym muted">无基因注释</span>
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
          <Icon name="chevronDown" /> 收起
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
        {dis[0] ?? <span className="muted">未注明疾病</span>}
        {dis.length > 1 ? <span className="muted"> 等 {c.n_diseases ?? dis.length} 项</span> : null}
      </span>
      <span className="fr-sig">{csqLabel(c.consequence)}</span>
      <span className="fr-gt">
        <GenotypeGlyph status={c.zygosity} /> {ZYGOSITY_SHORT[c.zygosity] ?? c.zygosity}
      </span>
      <span className="fr-af" title="分级所用的最高人群频率">
        <AfValue value={c.af_max} label="频率" />
      </span>
      <Icon name="chevron" className="fr-chev" />
    </button>
  );
}

function predictionText(c: Candidate): string {
  if (c.kind === "lof") {
    const where = c.on_canonical_transcript ? "在主要转录本上" : "只在次要转录本上";
    const exon = c.exon_rank && c.n_exons ? `，第 ${c.exon_rank} / ${c.n_exons} 个外显子` : "";
    return `${csqLabel(c.consequence)}，${where}${exon}`;
  }
  return c.am_score !== null && c.am_score !== undefined ? `AlphaMissense 打分 ${c.am_score.toFixed(2)}（> 0.564 视为可能有害）` : "AlphaMissense 预测可能有害";
}

function LeadCard({ c }: { c: Candidate }) {
  const mois = moiList(c.moi);
  const reasons = c.reasons ?? [];
  const freqs: [string, number | null | undefined][] = [
    ["gnomAD 全体", c.af_gnomad],
    ["gnomAD 东亚", c.af_gnomad_eas],
    ["WBBC 中国汉族", c.af_wbbc],
  ];
  return (
    <article className={`finding tier-${c.tier}`}>
      <header className="finding-head">
        <Headline c={c} />
        <Pill tone="neutral">{LEAD_KIND[c.kind] ?? c.kind}</Pill>
      </header>

      <div className="finding-conds">
        <span className="label">相关疾病（GenCC）</span>
        <MoreList items={c.diseases ?? []} max={3} />
      </div>

      <div className="finding-grid">
        <div className="fcell">
          <div className="label">基因型</div>
          <div className="fcell-main">
            <GenotypeGlyph status={c.zygosity} size={16} />
            <span>{copiesText(c.zygosity)}</span>
          </div>
          {c.pattern && LEAD_PATTERN[c.pattern] ? <p className="fcell-note">{LEAD_PATTERN[c.pattern]}</p> : null}
        </div>
        <div className="fcell">
          <div className="label">
            遗传方式（<Term k="dominant">显性</Term> / <Term k="recessive">隐性</Term>）
          </div>
          <div className="fcell-main">{mois.length ? mois.map(moiLabel).join("、") : <span className="unknown-text">没有策展的遗传方式</span>}</div>
          {c.in_acmg_sf ? (
            <p className="fcell-note">
              <Pill tone="info">ACMG SF v3.3 基因</Pill>
            </p>
          ) : null}
        </div>
        <div className="fcell">
          <div className="label">
            <Term k="frequency">人群频率</Term>
          </div>
          <div className="fcell-main">
            <AfValue value={c.af_max} />
          </div>
          <p className="fcell-note">分级所用的最高频率；没有记录时按 0 计，这本身只是很弱的证据。</p>
          <ul className="freq-mini">
            {freqs.map(([label, v]) => (
              <li key={label}>
                <span>{label}</span> <AfValue value={v} />
              </li>
            ))}
          </ul>
        </div>
        <div className="fcell">
          <div className="label">预测依据</div>
          <div className="fcell-main">{predictionText(c)}</div>
          {c.clinvar_sig ? (
            <p className="fcell-note">
              ClinVar：{sigLabel(c.clinvar_sig)}
              {c.clinvar_stars !== null && c.clinvar_stars !== undefined ? `（${c.clinvar_stars} 星）` : ""}
            </p>
          ) : (
            <p className="fcell-note">ClinVar：没有记录</p>
          )}
        </div>
      </div>

      <div className="finding-block">
        <div className="label">为什么在这一级</div>
        {reasons.length ? (
          <ul className="reasons">
            {reasons.map((r, i) => (
              <li key={i} title={r}>
                {leadReasonText(r)}
              </li>
            ))}
          </ul>
        ) : (
          <p className="muted">没有减弱或加强可信度的额外因素。</p>
        )}
      </div>

      <Collapsible summary="技术细节" className="lead-tech" level={4}>
        <dl className="kv-tight">
          <dt>转录本</dt>
          <dd className="mono">
            {c.transcript_id ?? "—"} {c.on_canonical_transcript ? "（主要转录本）" : "（次要转录本）"}
          </dd>
          <dt>后果（主要转录本）</dt>
          <dd>{c.consequence_canonical ? csqLabel(c.consequence_canonical) : <span className="unknown-text">主要转录本上没有编码改变</span>}</dd>
          <dt>氨基酸改变</dt>
          <dd className="mono">{c.aa_change ?? "—"}</dd>
          <dt>外显子</dt>
          <dd>{c.exon_rank && c.n_exons ? `${c.exon_rank} / ${c.n_exons}` : "—"}</dd>
          <dt>蛋白质位置</dt>
          <dd>{c.protein_pos && c.protein_length ? `${c.protein_pos} / 约 ${c.protein_length} 个氨基酸` : "—"}</dd>
          {c.kind === "lof" ? (
            <>
              <dt>失效的转录本</dt>
              <dd className="mono small">
                {(c.lof_transcripts ?? []).join("、") || "—"}（共 {c.n_coding_tx_spanning ?? "—"} 个编码转录本覆盖此处）
              </dd>
            </>
          ) : null}
          <dt>ClinGen 单倍剂量不足评分</dt>
          <dd>{c.hi_score ?? <span className="unknown-text">未评估</span>}</dd>
          <dt>gnomAD 约束</dt>
          <dd>
            LOEUF {fmt.fixed(c.loeuf)} · pLI {fmt.fixed(c.pli)} · missense Z {fmt.fixed(c.mis_z)}
          </dd>
          {c.nhomalt_gnomad ? (
            <>
              <dt>gnomAD 纯合个体</dt>
              <dd>{c.nhomalt_gnomad}</dd>
            </>
          ) : null}
          <dt>基因型</dt>
          <dd className="mono">
            {c.gt ?? "—"}
            {c.phase ? ` · 相位：${c.phase}` : ""}
          </dd>
        </dl>
      </Collapsible>

      <div className="finding-foot">
        <div className="finding-quality">
          <span className={c.trusted_call ? "qual-badge qual-ok" : "qual-badge qual-bad"}>
            <Icon name={c.trusted_call ? "equal" : "unknown"} size={14} />
            {c.trusted_call ? "检测质量达标" : "检测质量待确认"}
          </span>
          <QualityLine q={c} minGq={20} />
        </div>
        <div className="finding-where">
          <span className="mono small">{fmt.variantLabel(c)}</span>
          <span className="links">
            <SLink to={`/variant?chrom=${c.chrom}&pos=${c.pos}&ref=${c.ref}&alt=${c.alt}`}>位点查询</SLink>
            <VariantLinks v={{ ...c, variation_id: c.clinvar_variation_id }} />
          </span>
        </div>
      </div>
    </article>
  );
}
