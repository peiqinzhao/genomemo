import { useApi } from "../api/client";
import type { SourceRow, Summary } from "../api/types";
import { ColumnChart, CoverageMeter, SegmentedBar } from "../components/charts";
import { Icon } from "../components/Icon";
import { Collapsible, ErrorState, ExtLink, Loading, PageHeader, Section, Stat } from "../components/ui";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import { TIERS } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

const CHROMS = [...Array.from({ length: 22 }, (_, i) => `chr${i + 1}`), "chrX", "chrY", "chrM"];

const SOURCE_NAMES: Record<string, string> = {
  clinvar: t("ClinVar 变异临床意义", "ClinVar clinical significance of variants"),
  csq: t("变异后果注释（bcftools csq）", "Variant consequences (bcftools csq)"),
  ensembl_genes: t("Ensembl 基因注释", "Ensembl gene annotation"),
  gencc: t("GenCC 基因-疾病关系", "GenCC gene-disease relationships"),
  acmg_sf: t("ACMG SF 次要发现基因列表", "ACMG SF secondary-findings gene list"),
  gnomad: t("gnomAD 人群频率", "gnomAD population frequencies"),
  wbbc: t("WBBC 中国人群频率", "WBBC frequencies in Chinese populations"),
  freq: t("人群频率（gnomAD + WBBC）", "Population frequencies (gnomAD + WBBC)"),
  alphamissense: t("AlphaMissense 错义变异预测", "AlphaMissense missense predictions"),
};

const KIND: Record<string, string> = {
  annotation: t("注释库", "Annotation"),
  analysis: t("分析结果", "Analysis result"),
  pgx: t("药物基因组", "Pharmacogenomics"),
  sample: t("样本数据", "Sample data"),
  traits: t("性状", "Traits"),
};

function sourceName(row: SourceRow, sample: string): string {
  if (row.name === `findings_${sample}`) return t("临床筛查（本样本）", "Clinical screen (this sample)");
  if (row.name === `pgx_${sample}`) return t("PharmCAT 药物基因组（本样本）", "PharmCAT pharmacogenomics (this sample)");
  if (row.name === `sample_${sample}`) return t("样本 VCF 导入（本样本）", "Sample VCF import (this sample)");
  if (row.name === `traits_${sample}`) return t("性状分析（本样本）", "Trait analysis (this sample)");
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
      <PageHeader title={t("数据概况", "Data overview")} lead={sample?.label}>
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

      <Section
        id="sources"
        title={t("数据来源与版本", "Data sources and versions")}
        sub={t("每一项结果都可以追溯到这些数据集；引用时请注明版本。", "Every result can be traced back to these datasets; give the version when you cite one.")}
      >
        {meta.data ? (
          <div className="table-wrap">
            <table className="table">
              <thead>
                <tr>
                  <th scope="col">{t("数据集", "Dataset")}</th>
                  <th scope="col">{t("类型", "Type")}</th>
                  <th scope="col">{t("版本", "Version")}</th>
                  <th scope="col" className="num">
                    {t("记录数", "Records")}
                  </th>
                  <th scope="col">{t("导入时间", "Imported")}</th>
                  <th scope="col">{t("来源", "Source")}</th>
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
                    <td>{r.url ? <ExtLink href={r.url}>{t("链接", "Link")}</ExtLink> : <span className="muted">{t("本地", "Local")}</span>}</td>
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
  const tot = s.totals;
  const indel = tot.n_ins + tot.n_del;
  const byChrom = new Map(s.by_chrom.map((c) => [c.chrom, c]));
  const present = CHROMS.filter((c) => byChrom.has(c));
  const extra = s.by_chrom.filter((c) => !CHROMS.includes(c.chrom));
  const hasFindings = tables.includes("findings");
  const tierTotal = Object.values(s.findings_by_tier).reduce((a, b) => a + b, 0);
  const impactTotal = (s.impact.HIGH ?? 0) + (s.impact.MODERATE ?? 0) + (s.impact.LOW ?? 0);

  return (
    <>
      <Section
        id="analysed"
        title={t("分析了什么", "What was analysed")}
        sub={t(
          "与参考基因组 GRCh38 相比，这个样本的所有差异位点（小变异：单碱基替换和短插入/缺失）。",
          "Every site where this sample differs from the reference genome GRCh38 (small variants: single-base substitutions and short insertions/deletions).",
        )}
      >
        <div className="stats">
          <Stat
            label={t("变异位点总数", "Variant sites")}
            value={fmt.int(tot.n_calls)}
            unit={t("个", "in total")}
            hint={t(
              <>
                单碱基替换 {fmt.int(tot.n_snv)} · 插入/缺失 {fmt.int(indel)}
                {tot.n_other ? ` · 其他 ${fmt.int(tot.n_other)}` : ""}
              </>,
              <>
                Single-base substitutions {fmt.int(tot.n_snv)} · insertions/deletions {fmt.int(indel)}
                {tot.n_other ? ` · other ${fmt.int(tot.n_other)}` : ""}
              </>,
            )}
          />
          <Stat
            label={t("Ti/Tv（转换/颠换）", "Ti/Tv (transitions/transversions)")}
            value={fmt.fixed(tot.titv, 2)}
            hint={t(
              "全基因组 SNV 通常约 2.0–2.1；明显偏低常提示假阳性偏多。",
              "Usually about 2.0–2.1 for whole-genome SNVs; a clearly lower value often points to many false positives.",
            )}
          />
          <Stat
            label={t("杂合/纯合比", "Heterozygous/homozygous ratio")}
            value={fmt.fixed(tot.het_hom_ratio, 2)}
            hint={t(
              "随祖源不同，常见约 1.3–2.0（东亚人群通常偏低端）。",
              "Commonly about 1.3–2.0, depending on ancestry (East Asian populations are usually at the low end).",
            )}
          />
          <Stat
            label={t("位于可评估区域内", "In callable regions")}
            value={fmt.pct(tot.n_in_callable, tot.n_calls)}
            hint={t(
              `${fmt.int(tot.n_in_callable)} 个；区域外的变异记录可信度较低。${tot.n_not_pass ? ` 未通过过滤：${fmt.int(tot.n_not_pass)} 个。` : " 全部通过 FILTER。"}`,
              `${fmt.int(tot.n_in_callable)} ${tot.n_in_callable === 1 ? "variant" : "variants"}; variant records outside these regions are less reliable.${tot.n_not_pass ? ` Did not pass the filters: ${fmt.int(tot.n_not_pass)}.` : " All passed FILTER."}`,
            )}
          />
        </div>

        <h3 className="h3">{t("合子状态", "Zygosity")}</h3>
        <SegmentedBar
          label={t("合子状态", "Zygosity")}
          unit={t(" 个", " variants")}
          segments={[
            { key: "het", label: t("杂合（1 份）", "Heterozygous (1 copy)"), value: tot.n_het, className: "seg-1" },
            { key: "hom", label: t("纯合（2 份）", "Homozygous (2 copies)"), value: tot.n_hom, className: "seg-2" },
            { key: "het_alt", label: t("两种不同变异", "Two different variants"), value: tot.n_het_alt, className: "seg-3" },
            ...(tot.n_hemi ? [{ key: "hemi", label: t("半合子（单拷贝）", "Hemizygous (single copy)"), value: tot.n_hemi, className: "seg-4" }] : []),
          ]}
        />

        <h3 className="h3">{t("各染色体的变异数", "Variants per chromosome")}</h3>
        <ColumnChart
          label={t("各染色体的变异位点数", "Variant sites per chromosome")}
          columns={[...CHROMS, ...extra.map((c) => c.chrom)].map((c) => {
            const row = byChrom.get(c);
            const label = c.replace(/^chr/, "").replace(/^M$/, "MT");
            return {
              key: c,
              label,
              value: row ? row.n : null,
              tip: row
                ? t(
                    `${c}：${fmt.int(row.n)} 个变异（杂合 ${fmt.int(row.n_het)}，纯合 ${fmt.int(row.n_hom)}）`,
                    `${c}: ${fmt.int(row.n)} ${row.n === 1 ? "variant" : "variants"} (heterozygous ${fmt.int(row.n_het)}, homozygous ${fmt.int(row.n_hom)})`,
                  )
                : t(`${c}：没有数据（不是“没有变异”）`, `${c}: no data (not "no variants")`),
            };
          })}
        />
        {present.length < CHROMS.length ? (
          <p className="note">
            <span className="legend-swatch seg-unknown" aria-hidden />{" "}
            {t(
              <>
                斜线条纹表示该染色体没有任何数据：
                {CHROMS.filter((c) => !byChrom.has(c)).join("、")}。没有数据不等于没有变异。
              </>,
              <>
                Diagonal stripes mean there are no data at all for that chromosome:{" "}
                {CHROMS.filter((c) => !byChrom.has(c)).join(", ")}. No data does not mean no variants.
              </>,
            )}
          </p>
        ) : null}
        <Collapsible summary={t("表格视图", "Table view")}>
          <div className="table-wrap">
            <table className="table table-compact">
              <thead>
                <tr>
                  <th scope="col">{t("染色体", "Chromosome")}</th>
                  <th scope="col" className="num">
                    {t("变异数", "Variants")}
                  </th>
                  <th scope="col" className="num">
                    {t("杂合", "Heterozygous")}
                  </th>
                  <th scope="col" className="num">
                    {t("纯合", "Homozygous")}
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
        title={t("基因组中有多少可以评估", "How much of the genome could be assessed")}
        sub={t(
          "VCF 只列出与参考不同的位点。只有在“可评估区域”内，没有记录才能读作“与参考相同”；区域之外没有记录只能算“不知道”。",
          'A VCF lists only the sites that differ from the reference. Only inside the "callable regions" can a missing record be read as "same as the reference"; outside them a missing record only counts as "don\'t know".',
        )}
      >
        {s.callable_bp !== null ? (
          <CoverageMeter part={s.callable_bp} whole={s.genome_bp} partLabel={t("可评估", "Could be assessed")} restLabel={t("不可评估或无数据", "Could not be assessed, or no data")} format={fmt.bp} />
        ) : (
          <p className="callout callout-unknown">
            <Icon name="unknown" />{" "}
            {t(
              "这个样本没有可评估区域信息：所有“没有记录”的位点都只能算未知。",
              'This sample has no information on callable regions: every site with "no record" can only count as unknown.',
            )}
          </p>
        )}
        <p className="note">
          {t(
            <>
              分母为 GRCh38 全长 {fmt.bp(s.genome_bp)}（{fmt.int(s.genome_bp)} bp，含 N 缺口及 X、Y、线粒体）。可评估区域由样本自带的可信区域文件定义。
            </>,
            <>
              The denominator is the full length of GRCh38, {fmt.bp(s.genome_bp)} ({fmt.int(s.genome_bp)} bp, including the N gaps,
              X, Y and the mitochondrial genome). The callable regions are defined by the confident-regions file that came with
              the sample.
            </>,
          )}
        </p>
      </Section>

      <Section
        id="findings-summary"
        title={t("临床发现摘要", "Summary of clinical findings")}
        sub={t(
          "ClinVar 中有记录、且这个样本携带的变异，按含义分级。数字为 0 表示在可评估范围内没有发现，不表示“健康”。",
          'Variants that ClinVar lists and this sample carries, grouped by what they mean. A 0 means nothing found in what could be assessed, not "healthy".',
        )}
        actions={
          hasFindings ? (
            <SLink className="btn btn-small" to="/findings">
              {t("查看全部", "View all")} <Icon name="chevron" />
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
                    <span className="tier-summary-n">{n ? t(`${fmt.int(n)} 项`, `${fmt.int(n)} ${n === 1 ? "item" : "items"}`) : t("未发现", "None found")}</span>
                  </SLink>
                </li>
              );
            })}
          </ul>
        ) : (
          <p className="callout callout-pending">
            <Icon name="flask" />{" "}
            {t(
              <>
                临床筛查尚未为这个样本运行（<code>uv run genomemo screen -s {s.sample}</code>）。
              </>,
              <>
                The clinical screen has not been run for this sample yet (<code>uv run genomemo screen -s {s.sample}</code>).
              </>,
            )}
          </p>
        )}
        {hasFindings ? (
          <p className="note">
            {t(
              <>共 {fmt.int(tierTotal)} 条，其中多数是常见的风险/药物反应位点或证据薄弱的条目。</>,
              <>
                {fmt.int(tierTotal)} {tierTotal === 1 ? "entry" : "entries"} in total; most of them are common risk or drug-response
                sites, or entries with weak evidence.
              </>,
            )}
          </p>
        ) : null}

        {impactTotal ? (
          <>
            <h3 className="h3">{t("改变蛋白或剪接的变异", "Variants that change a protein or splicing")}</h3>
            <div className="impact-row">
              {(["HIGH", "MODERATE", "LOW"] as const).map((k) => (
                <SLink key={k} to={`/variants?impact=${k}`} className={`impact-tile impact-${k}`}>
                  <span className="impact-n">{fmt.int(s.impact[k] ?? 0)}</span>
                  <span className="impact-l">{k === "HIGH"
                      ? t("高影响（截短、移码、剪接位点）", "High impact (truncating, frameshift, splice site)")
                      : k === "MODERATE"
                        ? t("中影响（错义、框内）", "Moderate impact (missense, in-frame)")
                        : t("低影响（同义、剪接区域）", "Low impact (synonymous, splice region)")}</span>
                </SLink>
              ))}
            </div>
            <p className="note">
              {t(
                "每个人都携带上百个“高影响”变异，绝大多数无害；这些数字本身不代表风险。",
                'Everyone carries a hundred or more "high-impact" variants, nearly all of them harmless; these numbers do not mean risk by themselves.',
              )}
            </p>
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
      title={t("这份数据看不到什么", "What these data cannot see")}
      sub={t(
        "短读长测序的小变异 VCF 有固定的盲区。下面这些情况，“没有发现”只能说明没有检测，不能当作阴性结果。其中几类在有原始读段（CRAM）时由专门的步骤另外去看：CYP2D6、HLA、SMN1、α-地中海贫血的缺失、GBA1、CYP21A2、几个整基因缺失、重复扩增和线粒体 DNA；那一步有没有运行、结果如何，以报告页和各结果页为准。",
        'A small-variant VCF from short-read sequencing has fixed blind spots. In the cases below, "nothing found" only means it was not tested and cannot be taken as a negative result. Several of them are looked at separately by dedicated steps when the raw reads (CRAM) are available: CYP2D6, HLA, SMN1, the alpha-thalassaemia deletions, GBA1, CYP21A2, a few whole-gene deletions, repeat expansions and mitochondrial DNA; whether such a step ran, and what it found, is on the report page and the result pages.',
      )}
    >
      <ul className="blind-list">
        {missing.length ? (
          <li className="blind-item blind-sample">
            <Icon name="unknown" size={20} />
            <div>
              <strong>{t("本样本没有数据的染色体", "Chromosomes with no data in this sample")}</strong>
              <p>
                {t(
                  <>{missing.join("、")} 完全没有变异记录，这些染色体上的任何位点都只能算“未知”。</>,
                  missing.length === 1 ? (
                    <>{missing[0]} has no variant records at all; any site on this chromosome can only count as "unknown".</>
                  ) : (
                    <>{missing.join(", ")} have no variant records at all; any site on these chromosomes can only count as "unknown".</>
                  ),
                )}
              </p>
            </div>
          </li>
        ) : null}
        {unassessed !== null && unassessed > 0.005 ? (
          <li className="blind-item blind-sample">
            <Icon name="unknown" size={20} />
            <div>
              <strong>
                {t(
                  <>可评估区域之外（约 {Math.round(unassessed * 100)}% 的基因组）</>,
                  <>Outside the callable regions (about {Math.round(unassessed * 100)}% of the genome)</>,
                )}
              </strong>
              <p>
                {t(
                  "多为重复序列、高度相似区段和难以比对的区域；那里没有变异记录不代表与参考相同。",
                  "Mostly repeats, near-identical segments and regions that are hard to align; no variant record there does not mean the same as the reference.",
                )}
              </p>
            </div>
          </li>
        ) : null}
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>{t("结构变异与拷贝数", "Structural variants and copy number")}</strong>
            <p>
              {t(
                "大片段缺失、重复、倒位，例如 CYP2D6 的整基因缺失/重复、SMN1 的拷贝数（脊髓性肌萎缩症携带者筛查）。",
                "Large deletions, duplications and inversions, for example a whole-gene deletion/duplication of CYP2D6, or the copy number of SMN1 (carrier screening for spinal muscular atrophy).",
              )}
            </p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>{t("HLA 分型", "HLA typing")}</strong>
            <p>
              {t(
                "与药物超敏反应（如 HLA-B*58:01 与别嘌醇、HLA-B*15:02 与卡马西平）和移植配型相关，需要专门工具从测序 reads 判定。",
                "Matters for drug hypersensitivity (such as HLA-B*58:01 with allopurinol, HLA-B*15:02 with carbamazepine) and for transplant matching; it has to be determined from the sequencing reads with a dedicated tool.",
              )}
            </p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>{t("重复序列扩增", "Repeat expansions")}</strong>
            <p>
              {t(
                "亨廷顿病（HTT）、脆性 X 综合征（FMR1）等由短串联重复扩增导致的疾病，VCF 无法反映重复次数。",
                "For diseases caused by an expanded short tandem repeat, such as Huntington's disease (HTT) and fragile X syndrome (FMR1), a VCF cannot show the number of repeats.",
              )}
            </p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>{t("线粒体异质性", "Mitochondrial heteroplasmy")}</strong>
            <p>
              {t(
                "线粒体 DNA 中低比例存在的变异，需要专门的分析流程。",
                "Variants present in a small share of the mitochondrial DNA need a dedicated analysis pipeline.",
              )}
            </p>
          </div>
        </li>
        <li className="blind-item">
          <Icon name="alert" size={20} />
          <div>
            <strong>{t("有近似假基因的基因", "Genes with a near-identical pseudogene")}</strong>
            <p>
              {t(
                <>
                  <span className="mono">GBA1</span>、<span className="mono">PMS2</span>、<span className="mono">CYP21A2</span>、
                  <span className="mono">CYP2D6</span> 等：短读长难以区分真基因和假基因，结果不可靠或缺失。
                </>,
                <>
                  <span className="mono">GBA1</span>, <span className="mono">PMS2</span>, <span className="mono">CYP21A2</span>,{" "}
                  <span className="mono">CYP2D6</span> and others: short reads can hardly tell the gene from its pseudogene, so
                  results are unreliable or missing.
                </>,
              )}
            </p>
          </div>
        </li>
      </ul>
      <p className="note">
        {t("这些情况需要原始测序 reads（CRAM）和针对性的工具来分析。", "These cases need the raw sequencing reads (CRAM) and targeted tools to analyse.")}
      </p>
    </Section>
  );
}
