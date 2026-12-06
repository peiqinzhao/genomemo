import { useApi } from "../api/client";
import type { SourceRow, Summary } from "../api/types";
import { ColumnChart, CoverageMeter, SegmentedBar } from "../components/charts";
import { Icon } from "../components/Icon";
import { Collapsible, ErrorState, ExtLink, Loading, PageHeader, Section, Stat } from "../components/ui";
import * as fmt from "../lib/format";
import { TIERS } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

const CHROMS = [...Array.from({ length: 22 }, (_, i) => `chr${i + 1}`), "chrX", "chrY", "chrM"];

const SOURCE_NAMES: Record<string, string> = {
  clinvar: "ClinVar 变异临床意义",
  csq: "变异后果注释（bcftools csq）",
  ensembl_genes: "Ensembl 基因注释",
  gencc: "GenCC 基因-疾病关系",
  acmg_sf: "ACMG SF 次要发现基因列表",
  gnomad: "gnomAD 人群频率",
  wbbc: "WBBC 中国人群频率",
  freq: "人群频率（gnomAD + WBBC）",
  alphamissense: "AlphaMissense 错义变异预测",
};

const KIND: Record<string, string> = {
  annotation: "注释库",
  analysis: "分析结果",
  pgx: "药物基因组",
  sample: "样本数据",
  traits: "性状",
};

function sourceName(row: SourceRow, sample: string): string {
  if (row.name === `findings_${sample}`) return "临床筛查（本样本）";
  if (row.name === `pgx_${sample}`) return "PharmCAT 药物基因组（本样本）";
  if (row.name === `sample_${sample}`) return "样本 VCF 导入（本样本）";
  if (row.name === `traits_${sample}`) return "性状分析（本样本）";
  return SOURCE_NAMES[row.name] ?? row.name;
}

/** Keep shared sources and this sample's own rows; drop other samples' per-sample rows. */
function sourcesFor(rows: SourceRow[], sample: string, allSamples: string[]): SourceRow[] {
  const others = allSamples.filter((s) => s !== sample);
  return rows.filter((r) => !others.some((o) => r.name.endsWith(`_${o}`)));
}

export function Overview() {
  const { sample, meta } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<Summary>(`/api/samples/${id}/summary`);

  return (
    <div className="page">
      <PageHeader title="数据概况" lead={sample?.label}>
        {sample?.notes ? (
          <p className="callout callout-neutral">
            <Icon name="info" /> <span>{sample.notes}</span>
          </p>
        ) : null}
      </PageHeader>

      {loading ? <Loading rows={5} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data ? <SummaryBody s={data} tables={meta.data?.tables ?? []} /> : null}

      <BlindSpots s={data} />

      <Section id="sources" title="数据来源与版本" sub="每一项结果都可以追溯到这些数据集；引用时请注明版本。">
        {meta.data ? (
          <div className="table-wrap">
            <table className="table">
              <thead>
                <tr>
                  <th scope="col">数据集</th>
                  <th scope="col">类型</th>
                  <th scope="col">版本</th>
                  <th scope="col" className="num">
                    记录数
                  </th>
                  <th scope="col">导入时间</th>
                  <th scope="col">来源</th>
                </tr>
              </thead>
              <tbody>
                {sourcesFor(meta.data.sources, id, meta.data.samples.map((s) => s.id)).map((r) => (
                  <tr key={r.name}>
                    <td>
                      <div>{sourceName(r, id)}</div>
                      <div className="mono muted small">{r.name}</div>
                    </td>
                    <td>{KIND[r.kind ?? ""] ?? r.kind ?? "—"}</td>
                    <td className="mono small">{r.version ?? "—"}</td>
                    <td className="num">{fmt.int(r.n_rows)}</td>
                    <td className="small">{fmt.date(r.ingested_at)}</td>
                    <td>{r.url ? <ExtLink href={r.url}>链接</ExtLink> : <span className="muted">本地</span>}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        ) : (
          <Loading rows={2} />
        )}
      </Section>
    </div>
  );
}

function SummaryBody({ s, tables }: { s: Summary; tables: string[] }) {
  const t = s.totals;
  const indel = t.n_ins + t.n_del;
  const byChrom = new Map(s.by_chrom.map((c) => [c.chrom, c]));
  const present = CHROMS.filter((c) => byChrom.has(c));
  const extra = s.by_chrom.filter((c) => !CHROMS.includes(c.chrom));
  const hasFindings = tables.includes("findings");
  const tierTotal = Object.values(s.findings_by_tier).reduce((a, b) => a + b, 0);
  const impactTotal = (s.impact.HIGH ?? 0) + (s.impact.MODERATE ?? 0) + (s.impact.LOW ?? 0);

  return (
    <>
      <Section id="analysed" title="分析了什么" sub="与参考基因组 GRCh38 相比，这个样本的所有差异位点（小变异：单碱基替换和短插入/缺失）。">
        <div className="stats">
          <Stat
            label="变异位点总数"
            value={fmt.int(t.n_calls)}
            unit="个"
            hint={
              <>
                单碱基替换 {fmt.int(t.n_snv)} · 插入/缺失 {fmt.int(indel)}
                {t.n_other ? ` · 其他 ${fmt.int(t.n_other)}` : ""}
              </>
            }
          />
          <Stat label="Ti/Tv（转换/颠换）" value={fmt.fixed(t.titv, 2)} hint="全基因组 SNV 通常约 2.0–2.1；明显偏低常提示假阳性偏多。" />
          <Stat label="杂合/纯合比" value={fmt.fixed(t.het_hom_ratio, 2)} hint="随祖源不同，常见约 1.3–2.0（东亚人群通常偏低端）。" />
          <Stat
            label="位于可评估区域内"
            value={fmt.pct(t.n_in_callable, t.n_calls)}
            hint={`${fmt.int(t.n_in_callable)} 个；区域外的变异记录可信度较低。${t.n_not_pass ? ` 未通过过滤：${fmt.int(t.n_not_pass)} 个。` : " 全部通过 FILTER。"}`}
          />
        </div>

        <h3 className="h3">合子状态</h3>
        <SegmentedBar
          label="合子状态"
          unit=" 个"
          segments={[
            { key: "het", label: "杂合（1 份）", value: t.n_het, className: "seg-1" },
            { key: "hom", label: "纯合（2 份）", value: t.n_hom, className: "seg-2" },
            { key: "het_alt", label: "两种不同变异", value: t.n_het_alt, className: "seg-3" },
            ...(t.n_hemi ? [{ key: "hemi", label: "半合子（单拷贝）", value: t.n_hemi, className: "seg-4" }] : []),
          ]}
        />

        <h3 className="h3">各染色体的变异数</h3>
        <ColumnChart
          label="各染色体的变异位点数"
          columns={[...CHROMS, ...extra.map((c) => c.chrom)].map((c) => {
            const row = byChrom.get(c);
            const label = c.replace(/^chr/, "").replace(/^M$/, "MT");
            return {
              key: c,
              label,
              value: row ? row.n : null,
              tip: row
                ? `${c}：${fmt.int(row.n)} 个变异（杂合 ${fmt.int(row.n_het)}，纯合 ${fmt.int(row.n_hom)}）`
                : `${c}：没有数据（不是“没有变异”）`,
            };
          })}
        />
        {present.length < CHROMS.length ? (
          <p className="note">
            <span className="legend-swatch seg-unknown" aria-hidden /> 斜线条纹表示该染色体没有任何数据：
            {CHROMS.filter((c) => !byChrom.has(c)).join("、")}。没有数据不等于没有变异。
          </p>
        ) : null}
        <Collapsible summary="表格视图">
          <div className="table-wrap">
            <table className="table table-compact">
              <thead>
                <tr>
                  <th scope="col">染色体</th>
                  <th scope="col" className="num">
                    变异数
                  </th>
                  <th scope="col" className="num">
                    杂合
                  </th>
                  <th scope="col" className="num">
                    纯合
                  </th>
                </tr>
              </thead>
              <tbody>
                {s.by_chrom.map((c) => (
                  <tr key={c.chrom}>
                    <td className="mono">{c.chrom}</td>
                    <td className="num">{fmt.int(c.n)}</td>
                    <td className="num">{fmt.int(c.n_het)}</td>
                    <td className="num">{fmt.int(c.n_hom)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </Collapsible>
      </Section>

      <Section
        id="callable"
        title="基因组中有多少可以评估"
        sub="VCF 只列出与参考不同的位点。只有在“可评估区域”内，没有记录才能读作“与参考相同”；区域之外没有记录只能算“不知道”。"
      >
        {s.callable_bp !== null ? (
          <CoverageMeter part={s.callable_bp} whole={s.genome_bp} partLabel="可评估" restLabel="不可评估或无数据" format={fmt.bp} />
        ) : (
          <p className="callout callout-unknown">
            <Icon name="unknown" /> 这个样本没有可评估区域信息：所有“没有记录”的位点都只能算未知。
          </p>
        )}
        <p className="note">
          分母为 GRCh38 全长 {fmt.bp(s.genome_bp)}（{fmt.int(s.genome_bp)} bp，含 N 缺口及 X、Y、线粒体）。可评估区域由样本自带的可信区域文件定义。
        </p>
      </Section>

      <Section
        id="findings-summary"
        title="临床发现摘要"
        sub="ClinVar 中有记录、且这个样本携带的变异，按含义分级。数字为 0 表示在可评估范围内没有发现，不表示“健康”。"
        actions={
          hasFindings ? (
            <SLink className="btn btn-small" to="/findings">
              查看全部 <Icon name="chevron" />
            </SLink>
          ) : null
        }
      >
        {hasFindings ? (
          <ul className="tier-summary">
            {TIERS.map((tier) => {
              const n = s.findings_by_tier[tier.id] ?? 0;
              return (
                <li key={tier.id} className={`tier-summary-item tier-${tier.id} ${n ? "" : "is-zero"}`}>
                  <SLink to={`/findings#tier-${tier.id}`}>
                    <span className="tier-summary-icon">
                      <Icon name={tier.id} size={18} />
                    </span>
                    <span className="tier-summary-label">{tier.label}</span>
                    <span className="tier-summary-n">{n ? `${fmt.int(n)} 项` : "未发现"}</span>
                  </SLink>
                </li>
              );
            })}
          </ul>
        ) : (
          <p className="callout callout-pending">
            <Icon name="flask" /> 临床筛查尚未为这个样本运行（<code>uv run genomemo screen -s {s.sample}</code>）。
          </p>
        )}
        {hasFindings ? <p className="note">共 {fmt.int(tierTotal)} 条，其中多数是常见的风险/药物反应位点或证据薄弱的条目。</p> : null}

        {impactTotal ? (
          <>
            <h3 className="h3">改变蛋白或剪接的变异</h3>
            <div className="impact-row">
              {(["HIGH", "MODERATE", "LOW"] as const).map((k) => (
                <SLink key={k} to={`/variants?impact=${k}`} className={`impact-tile impact-${k}`}>
                  <span className="impact-n">{fmt.int(s.impact[k] ?? 0)}</span>
                  <span className="impact-l">{k === "HIGH" ? "高影响（截短、移码、剪接位点）" : k === "MODERATE" ? "中影响（错义、框内）" : "低影响（同义、剪接区域）"}</span>
                </SLink>
              ))}
            </div>
            <p className="note">每个人都携带上百个“高影响”变异，绝大多数无害；这些数字本身不代表风险。</p>
          </>
        ) : null}
      </Section>
    </>
  );
}

function BlindSpots({ s }: { s: Summary | undefined }) {
  const missing = s ? CHROMS.filter((c) => !s.by_chrom.some((r) => r.chrom === c)) : [];
  const unassessed = s && s.callable_bp !== null ? 1 - s.callable_bp / s.genome_bp : null;
  return (
    <Section
      id="blind-spots"
      title="这份数据看不到什么"
      sub="短读长测序的小变异 VCF 有固定的盲区。下面这些情况，“没有发现”只能说明没有检测，不能当作阴性结果。"
    >
      <ul className="blind-list">
        {missing.length ? (
          <li className="blind-item blind-sample">
            <Icon name="unknown" size={20} />
            <div>
              <strong>本样本没有数据的染色体</strong>
              <p>{missing.join("、")} 完全没有变异记录，这些染色体上的任何位点都只能算“未知”。</p>
            </div>
          </li>
        ) : null}
        {unassessed !== null && unassessed > 0.005 ? (
          <li className="blind-item blind-sample">
            <Icon name="unknown" size={20} />
            <div>
              <strong>可评估区域之外（约 {Math.round(unassessed * 100)}% 的基因组）</strong>
              <p>多为重复序列、高度相似区段和难以比对的区域；那里没有变异记录不代表与参考相同。</p>
            </div>
          </li>
        ) : null}
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>结构变异与拷贝数</strong>
            <p>大片段缺失、重复、倒位，例如 CYP2D6 的整基因缺失/重复、SMN1 的拷贝数（脊髓性肌萎缩症携带者筛查）。</p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>HLA 分型</strong>
            <p>与药物超敏反应（如 HLA-B*58:01 与别嘌醇、HLA-B*15:02 与卡马西平）和移植配型相关，需要专门工具从测序 reads 判定。</p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>重复序列扩增</strong>
            <p>亨廷顿病（HTT）、脆性 X 综合征（FMR1）等由短串联重复扩增导致的疾病，VCF 无法反映重复次数。</p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>线粒体异质性</strong>
            <p>线粒体 DNA 中低比例存在的变异，需要专门的分析流程。</p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>有近似假基因的基因</strong>
            <p>
              <span className="mono">GBA1</span>、<span className="mono">PMS2</span>、<span className="mono">CYP21A2</span>、
              <span className="mono">CYP2D6</span> 等：短读长难以区分真基因和假基因，结果不可靠或缺失。
            </p>
          </div>
        </li>
      </ul>
      <p className="note">这些情况需要原始测序 reads（CRAM）和针对性的工具来分析。</p>
    </Section>
  );
}
