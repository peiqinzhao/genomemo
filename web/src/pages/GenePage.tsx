import { useParams } from "react-router";
import { useApi } from "../api/client";
import type { GeneReport, GeneVariant } from "../api/types";
import { CoverageMeter } from "../components/charts";
import { GeneSearchBox } from "../components/GeneSearchBox";
import { Icon } from "../components/Icon";
import { Empty, ErrorState, ExtLink, Loading, PageHeader, Pill, Section } from "../components/ui";
import { VariantTable } from "../components/VariantTable";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import { ACMG_RULE, GENCC_CLASS, moiLabel } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

// Genes a short-read small-variant VCF cannot speak for reliably (CLAUDE.md, "What a short-read VCF cannot see").
const HARD_GENES: Record<string, string> = {
  GBA1: t("有高度相似的假基因 GBAP1，短读长比对容易出错。", "It has a highly similar pseudogene, GBAP1, and short-read alignment easily goes wrong."),
  PMS2: t("有多个高度相似的假基因（PMS2CL 等），短读长结果不可靠。", "It has several highly similar pseudogenes (PMS2CL and others), and short-read results are unreliable."),
  CYP21A2: t("与假基因 CYP21A1P 高度相似，且常见基因转换和缺失。", "It is highly similar to the pseudogene CYP21A1P, and gene conversions and deletions are common."),
  CYP2D6: t(
    "有假基因 CYP2D7，且常见整基因缺失/重复，需要从 reads 专门判定。",
    "It has the pseudogene CYP2D7, and whole-gene deletions/duplications are common; it needs a dedicated call from the reads.",
  ),
  SMN1: t(
    "与 SMN2 几乎相同，致病机制主要是拷贝数缺失，小变异 VCF 看不到。",
    "It is almost identical to SMN2; disease comes mainly from a loss of copies (copy number), which a small-variant VCF cannot see.",
  ),
  SMN2: t("与 SMN1 几乎相同，拷贝数需要专门工具判定。", "It is almost identical to SMN1; its copy number needs a dedicated tool."),
};

// Genes where a disease comes from a repeat that grows (the loci of panels/repeats.yaml). The note is the same for
// every sample and says nothing about this one's result: most of these loci are sensitive and hidden by default.
const REPEAT_GENES = new Set(["HTT", "FMR1", "DMPK", "CNBP", "C9orf72", "FXN", "AR", "ATXN1", "ATXN2", "ATXN3", "CACNA1A",
  "ATXN7", "TBP", "PPP2R2B", "ATXN10", "ATN1", "JPH3", "NOP56", "NOTCH2NLC", "PABPN1", "PHOX2B", "CSTB", "TCF4",
  "AFF2"]);

const PLP = new Set(["P", "LP", "P/LP"]);
const CLASS_RANK = ["Definitive", "Strong", "Moderate", "Supportive", "Limited"];

export default function GenePage() {
  const { symbol = "" } = useParams();
  const { sample } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<GeneReport>(`/api/samples/${id}/gene/${encodeURIComponent(symbol)}`);

  if (loading)
    return (
      <div className="page">
        <PageHeader title={symbol} />
        <Loading rows={6} label={t("正在汇总基因信息…", "Gathering gene information…")} />
      </div>
    );
  if (error?.status === 404)
    return (
      <div className="page">
        <PageHeader
          title={t("未找到这个基因", "Gene not found")}
          lead={t(
            `基因注释中没有符号或 Ensembl ID 为 “${symbol}” 的基因。请检查拼写（大小写不影响查找），或从下方搜索。`,
            `The gene annotation has no gene whose symbol or Ensembl ID is “${symbol}”. Check the spelling (upper and lower case make no difference), or search below.`,
          )}
        />
        <GeneSearchBox autoFocus initial={symbol} />
      </div>
    );
  if (error)
    return (
      <div className="page">
        <PageHeader title={symbol} />
        <ErrorState error={error} onRetry={reload} />
      </div>
    );
  if (!data) return null;
  return <GeneBody r={data} />;
}

function GeneBody({ r }: { r: GeneReport }) {
  const g = r.gene;
  const plpCarried = r.variants.filter((v) => v.clinvar_sig && PLP.has(v.clinvar_sig));
  const hard = HARD_GENES[g.symbol];
  const diseases = groupDiseases(r.diseases ?? []);
  const inh = r.inheritance;

  return (
    <div className="page">
      <PageHeader title={g.symbol} lead={g.description ?? undefined}>
        <p className="meta-line">
          <span className="mono">
            {g.chrom}:{fmt.int(g.start_pos)}–{fmt.int(g.end_pos)}
          </span>
          {g.strand ? <span>{t(<>（{g.strand} 链）</>, <>({g.strand} strand)</>)}</span> : null}
          <span>· {fmt.bp(g.end_pos - g.start_pos + 1)}</span>
          {g.biotype ? <span>· {g.biotype === "protein_coding" ? t("蛋白编码基因", "protein-coding gene") : g.biotype.replace(/_/g, " ")}</span> : null}
          {g.canonical_transcript ? (
            <span>
              {t("· 典型转录本 ", "· canonical transcript ")}
              <span className="mono">{g.canonical_transcript}</span>
              {g.has_mane_select ? <Pill tone="neutral">MANE Select</Pill> : null}
            </span>
          ) : null}
          <span className="mono muted">· {g.gene_id}</span>
        </p>
        <p className="links">
          <ExtLink href={fmt.clinvarSearchUrl(`${g.symbol}[gene]`)}>{t(<>ClinVar 中的 {g.symbol}</>, <>{g.symbol} in ClinVar</>)}</ExtLink>
          <ExtLink href={`https://gnomad.broadinstitute.org/gene/${g.gene_id}?dataset=gnomad_r4`}>gnomAD</ExtLink>
          <ExtLink href={fmt.pubmedSearchUrl(`${g.symbol}[Title/Abstract]`)}>PubMed</ExtLink>
        </p>
      </PageHeader>

      {hard ? (
        <p className="callout callout-unknown">
          <Icon name="unknown" />
          <span>
            {t(
              <>
                <strong>这个基因的结果不可靠：</strong>
                {hard}这里的“未发现”不能当作阴性结果。
              </>,
              <>
                <strong>Results for this gene are unreliable:</strong> {hard} A “not found” here cannot be taken as a negative result.
              </>,
            )}
          </span>
        </p>
      ) : null}
      {REPEAT_GENES.has(g.symbol) ? (
        <p className="callout callout-unknown">
          <Icon name="unknown" />
          <span>
            {t(
              <>
                <strong>这一页看不到重复次数：</strong>
                这个基因有一种致病方式是一小段序列的重复次数增多（重复扩增），普通的变异列表不记录重复次数，所以这里没有记录不说明重复次数正常。
                有原始读段（CRAM）时由 <span className="mono">genomemo reads repeats</span> 去量，结果在
                <SLink to="/#repeats">报告的“重复序列扩增”一节</SLink>
                （其中敏感位点默认隐藏）。这个基因里其他类型的变异照常读取。
              </>,
              <>
                <strong>This page cannot see repeat counts:</strong> one way this gene causes disease is a short stretch of
                sequence repeated more times than usual (a repeat expansion). An ordinary variant list does not record repeat
                counts, so no record here does not mean the repeat count is normal. When there are raw sequencing reads (CRAM),{" "}
                <span className="mono">genomemo reads repeats</span> measures it, and the result is in{" "}
                <SLink to="/#repeats">the report's “Repeat expansions” section</SLink> (where sensitive loci are hidden by
                default). Other kinds of variants in this gene are read as usual.
              </>,
            )}
          </span>
        </p>
      ) : null}

      <Outcome r={r} plpCarried={plpCarried} />

      <Section
        id="coverage"
        title={t("能评估多少", "How much could be assessed")}
        sub={t(
          "只有落在样本可评估区域内的部分，“没有变异记录”才代表与参考序列相同。",
          "Only inside the sample's callable regions does “no variant record” mean the same as the reference sequence.",
        )}
      >
        {r.has_callable_data ? (
          <div className="two-col">
            <div>
              <h3 className="h3">{t("编码区（典型转录本）", "Coding region (canonical transcript)")}</h3>
              {r.cds_bp && r.cds_callable_pct !== null ? (
                <CoverageMeter
                  part={Math.round((r.cds_bp * r.cds_callable_pct) / 100)}
                  whole={r.cds_bp}
                  partLabel={t("可评估", "Could be assessed")}
                  restLabel={t("不可评估", "Could not be assessed")}
                  format={(n) => `${fmt.int(n)} bp`}
                />
              ) : (
                <p className="muted">{t("这个基因没有编码区注释（非蛋白编码基因或无典型转录本）。", "This gene has no coding-region annotation (not a protein-coding gene, or no canonical transcript).")}</p>
              )}
            </div>
            <div>
              <h3 className="h3">{t("ClinVar 已知的致病/可能致病变异", "Pathogenic/likely pathogenic variants known to ClinVar")}</h3>
              {r.plp_known ? (
                <CoverageMeter
                  part={r.plp_assessable ?? 0}
                  whole={r.plp_known}
                  partLabel={t("位于可评估区域", "In callable regions")}
                  restLabel={t("无法评估", "Could not be assessed")}
                  format={(n) => t(`${fmt.int(n)} 个`, `${fmt.int(n)} ${n === 1 ? "variant" : "variants"}`)}
                />
              ) : (
                <p className="muted">{t("ClinVar 中没有这个基因的致病/可能致病记录。", "ClinVar has no pathogenic/likely pathogenic record for this gene.")}</p>
              )}
            </div>
          </div>
        ) : (
          <p className="callout callout-unknown">
            <Icon name="unknown" />{" "}
            {t(
              "这个样本没有可评估区域信息：无法区分“没有携带”和“没有检测到”。",
              "This sample has no callable-region data: “not carried” cannot be told apart from “not detected”.",
            )}
          </p>
        )}
        {r.paralog ? (
          <p className="callout callout-unknown">
            <Icon name="unknown" />{" "}
            {t(
              <>
                这个基因有一段和假基因 {r.paralog} 几乎相同（编码区 {fmt.int(r.paralog_cds_bp ?? 0)} bp，ClinVar 已知的致病/可能致病变异{" "}
                {fmt.int(r.plp_in_paralog ?? 0)} 个）。带变异的读段在那里可能被放到假基因上：位置看上去测得很好，变异列表里却没有记录。所以这一段里“没有记录”一律算无法评估，已计入上面的“不可评估”。
              </>,
              <>
                Part of this gene is almost identical to the pseudogene {r.paralog} ({fmt.int(r.paralog_cds_bp ?? 0)} bp of coding region,{" "}
                {fmt.int(r.plp_in_paralog ?? 0)} pathogenic/likely pathogenic {r.plp_in_paralog === 1 ? "variant" : "variants"} known to ClinVar).
                Reads that carry a variant there may be placed on the pseudogene: the position looks well sequenced, yet the variant
                list has no record. So in this stretch “no record” always counts as could not be assessed, and is already included in
                “Could not be assessed” above.
              </>,
            )}
            {r.gene.symbol === "GBA1"
              ? t(
                  "GBA1 的这类变异另有从原始读段做的专项分析，结果在报告的“携带者状态”一节。",
                  " For GBA1, variants of this kind have a separate analysis from the raw sequencing reads; the result is in the report's “Carrier status” section.",
                )
              : r.gene.symbol === "CYP21A2"
                ? t(
                    "CYP21A2 另有从原始读段做的专项分析（拷贝数比较可靠，是否携带只能给线索），结果在报告的“携带者状态”一节。",
                    " CYP21A2 has a separate analysis from the raw sequencing reads (the copy number is fairly reliable, carrier status is a hint only); the result is in the report's “Carrier status” section.",
                  )
                : ""}
          </p>
        ) : null}
        {r.misread ? (
          <p className="callout callout-unknown">
            <Icon name="unknown" />{" "}
            {t(
              <>
                这个基因的 ORF15 外显子中段是很长的重复序列（编码区 {fmt.int(r.misread_cds_bp ?? 0)} bp，ClinVar 已知的致病/可能致病变异{" "}
                {fmt.int(r.plp_in_misread ?? 0)} 个），短读长测序在这里经常读错：变异列表给出的序列常常和本人实际的不一样。所以这一段里“没有记录”一律算无法评估，已计入上面的“不可评估”；这一段里读到的变异也要由临床实验室专门检测
                ORF15 才能确定。
              </>,
              <>
                The middle of this gene's exon ORF15 is a long repetitive stretch ({fmt.int(r.misread_cds_bp ?? 0)} bp of coding region,{" "}
                {fmt.int(r.plp_in_misread ?? 0)} pathogenic/likely pathogenic {r.plp_in_misread === 1 ? "variant" : "variants"} known to ClinVar)
                that short-read sequencing often misreads: the variant list often gives another sequence than the person really has. So
                in this stretch “no record” always counts as could not be assessed, and is already included in “Could not be assessed”
                above; a variant read in this stretch also needs a dedicated ORF15 test in a clinical laboratory to be sure.
              </>,
            )}
          </p>
        ) : null}
      </Section>

      <Section
        id="inheritance"
        title={t("遗传方式与相关疾病", "Inheritance and related diseases")}
        sub={t(
          "来自 GenCC 的基因-疾病策展（只列出确定、强、中等证据），以及 ACMG SF v3.3 次要发现基因列表。",
          "From GenCC's gene–disease curation (only Definitive, Strong and Moderate evidence is listed), and the ACMG SF v3.3 list of secondary-finding genes.",
        )}
      >
        {inh ? (
          <div className="kv-grid">
            <div>
              <div className="label">{t("遗传方式", "Inheritance")}</div>
              <div>
                {inh.moi_set?.length ? inh.moi_set.map(moiLabel).join(t("、", ", ")) : <span className="unknown-text">{t("没有策展的遗传方式", "No curated inheritance mode")}</span>}
              </div>
            </div>
            <div>
              <div className="label">ACMG SF v3.3</div>
              {inh.in_acmg_sf ? (
                <div>
                  <Pill tone="info">{t("在列表中", "On the list")}</Pill> {inh.acmg_conditions}
                  {inh.acmg_rules?.length ? <div className="small muted">
                      {t("报告规则：", "Reporting rule: ")}
                      {inh.acmg_rules.map((x) => ACMG_RULE[x] ?? x).join(t("；", "; "))}
                    </div> : null}
                </div>
              ) : (
                <div className="muted">{t("不在列表中", "Not on the list")}</div>
              )}
            </div>
            <div>
              <div className="label">{t("策展的疾病数", "Curated diseases")}</div>
              <div>{fmt.int(inh.n_diseases ?? null)}</div>
            </div>
          </div>
        ) : r.inheritance === null ? (
          <p className="muted">{t("GenCC 中没有这个基因的策展记录。", "GenCC has no curation record for this gene.")}</p>
        ) : null}
        {diseases.length ? (
          <div className="table-wrap">
            <table className="table">
              <thead>
                <tr>
                  <th scope="col">{t("疾病", "Disease")}</th>
                  <th scope="col">{t("遗传方式", "Inheritance")}</th>
                  <th scope="col">{t("证据", "Evidence")}</th>
                  <th scope="col">{t("策展来源", "Curated by")}</th>
                </tr>
              </thead>
              <tbody>
                {diseases.map((d) => (
                  <tr key={d.disease}>
                    <td>{d.disease}</td>
                    <td>{d.moi.length ? d.moi.map(moiLabel).join(t("、", ", ")) : "—"}</td>
                    <td>
                      <Pill tone={d.best === "Definitive" || d.best === "Strong" ? "strong" : "neutral"}>{GENCC_CLASS[d.best] ?? d.best}</Pill>
                    </td>
                    <td className="small muted">{d.submitters.join(t("、", ", "))}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        ) : r.diseases ? (
          <p className="muted">{t("没有证据为确定、强或中等的基因-疾病记录。", "No gene–disease record with Definitive, Strong or Moderate evidence.")}</p>
        ) : null}
      </Section>

      <Section
        id="carried"
        title={t("样本在这个基因中携带的变异", "Variants the sample carries in this gene")}
        sub={t(
          `该基因区间内共有 ${fmt.int(r.n_variants_in_gene)} 个变异记录。下面只列出改变蛋白或剪接、同义，或 ClinVar 有非良性注释的变异；内含子和 UTR 变异不在此列。`,
          `The gene's interval holds ${fmt.int(r.n_variants_in_gene)} variant ${r.n_variants_in_gene === 1 ? "record" : "records"} in total. Listed below are only variants that change the protein or splicing, synonymous ones, and those with a non-benign ClinVar annotation; intronic and UTR variants are not listed.`,
        )}
      >
        {r.variants.length ? <VariantTable rows={r.variants} /> : <Empty title={t("没有符合条件的变异记录", "No variant records match")}>
            {!r.has_callable_data ? (
              <p>
                {t(
                  "注意：没有可评估区域信息，“没有记录”不能读作“与参考相同”。",
                  "Note: there is no callable-region data, so “no record” cannot be read as “same as the reference”.",
                )}
              </p>
            ) : null}
          </Empty>}
      </Section>
    </div>
  );
}

function Outcome({ r, plpCarried }: { r: GeneReport; plpCarried: GeneVariant[] }) {
  if (!r.has_callable_data)
    return (
      <div className="outcome outcome-unknown">
        <Icon name="unknown" size={22} />
        <div>
          <strong>{t("无法判断是否携带致病变异", "Cannot tell whether a pathogenic variant is carried")}</strong>
          <p>{t("样本没有可评估区域信息，只能看到 VCF 中列出的变异。", "The sample has no callable-region data; only the variants listed in the VCF can be seen.")}</p>
        </div>
      </div>
    );
  if (plpCarried.length)
    return (
      <div className="outcome outcome-carried">
        <Icon name="look" size={22} />
        <div>
          <strong>
            {t(
              <>携带 {plpCarried.length} 个 ClinVar 致病/可能致病变异</>,
              <>
                Carries {plpCarried.length} ClinVar pathogenic/likely pathogenic {plpCarried.length === 1 ? "variant" : "variants"}
              </>,
            )}
          </strong>
          <p>
            {t(
              <>
                是否有临床意义取决于遗传方式、拷贝数和证据强度，请看
                <SLink to="/findings">临床发现</SLink>页中它所在的分级与原因。结果需经临床实验室确认。
              </>,
              <>
                Whether it matters clinically depends on the inheritance mode, the copy number and the strength of the evidence: see
                the level it was given, and why, on the <SLink to="/findings">Clinical findings</SLink> page. The result needs to be
                confirmed by a clinical laboratory.
              </>,
            )}
          </p>
        </div>
      </div>
    );
  const pct = r.cds_callable_pct;
  const known = r.plp_known ?? 0;
  const assess = r.plp_assessable ?? 0;
  // Nothing of the coding sequence and none of the known P/LP sites can be assessed: say so.
  if ((pct === null || pct < 1) && assess === 0)
    return (
      <div className="outcome outcome-unknown">
        <Icon name="unknown" size={22} />
        <div>
          <strong>{t("这个基因在本样本中基本无法评估", "This gene can hardly be assessed in this sample")}</strong>
          <p>
            {t(
              <>
                {r.cds_bp ? (
                  <>
                    编码区可评估 <strong>{fmt.pctValue(pct)}</strong>（共 {fmt.int(r.cds_bp)} bp）。
                  </>
                ) : null}
                {known ? `ClinVar 已知的 ${fmt.int(known)} 个致病/可能致病变异都不在可评估区域内。` : ""}
                “没有看到变异”在这里不代表与参考相同，只代表不知道。
              </>,
              <>
                {r.cds_bp ? (
                  <>
                    <strong>{fmt.pctValue(pct)}</strong> of the coding region could be assessed ({fmt.int(r.cds_bp)} bp in total).{" "}
                  </>
                ) : null}
                {known
                  ? known === 1
                    ? "The one pathogenic/likely pathogenic variant known to ClinVar is not in the callable regions. "
                    : `None of the ${fmt.int(known)} pathogenic/likely pathogenic variants known to ClinVar is in the callable regions. `
                  : ""}
                Here, “no variant seen” does not mean the same as the reference; it only means we do not know.
              </>,
            )}
          </p>
        </div>
      </div>
    );
  return (
    <div className={`outcome ${pct !== null && pct < 95 ? "outcome-partial" : "outcome-none"}`}>
      <Icon name={pct !== null && pct < 95 ? "unknown" : "equal"} size={22} />
      <div>
        <strong>
          {t(
            "在可评估的部分中，没有携带 ClinVar 致病/可能致病变异",
            "In the parts that could be assessed, no ClinVar pathogenic/likely pathogenic variant is carried",
          )}
        </strong>
        <p>
          {t(
            <>
              {r.cds_bp ? (
                <>
                  编码区可评估 <strong>{fmt.pctValue(pct)}</strong>（{fmt.int(r.cds_bp)} bp）；
                </>
              ) : null}
              {known ? (
                <>
                  ClinVar 已知的 {fmt.int(known)} 个致病/可能致病变异中，<strong>{fmt.int(assess)}</strong> 个位于可评估区域（{fmt.pct(assess, known)}），这些位点上都不是致病等位基因。
                </>
              ) : (
                "ClinVar 中没有这个基因的致病/可能致病变异记录，所以这里只能说明编码区的覆盖情况。"
              )}
            </>,
            <>
              {r.cds_bp ? (
                <>
                  <strong>{fmt.pctValue(pct)}</strong> of the coding region could be assessed ({fmt.int(r.cds_bp)} bp).{" "}
                </>
              ) : null}
              {known ? (
                <>
                  Of the {fmt.int(known)} pathogenic/likely pathogenic {known === 1 ? "variant" : "variants"} known to ClinVar,{" "}
                  <strong>{fmt.int(assess)}</strong> {assess === 1 ? "lies" : "lie"} in the callable regions ({fmt.pct(assess, known)}), and
                  none of these sites carries the pathogenic allele.
                </>
              ) : (
                "ClinVar has no pathogenic/likely pathogenic variant record for this gene, so only the coverage of the coding region can be described here."
              )}
            </>,
          )}
        </p>
        <p className="small muted">
          {t(
            "这不等于“这个基因没问题”：ClinVar 未收录的新变异、不可评估区域内的变异、大片段缺失/重复等结构变异都不在这次评估范围内。",
            "This does not mean “nothing is wrong with this gene”: new variants that ClinVar does not list, variants in regions that could not be assessed, and structural variants such as large deletions/duplications are all outside what was assessed here.",
          )}
        </p>
      </div>
    </div>
  );
}

function groupDiseases(rows: NonNullable<GeneReport["diseases"]>) {
  const m = new Map<string, { disease: string; moi: string[]; best: string; submitters: string[] }>();
  for (const r of rows) {
    const key = r.disease.toLowerCase();
    const d = m.get(key) ?? { disease: r.disease, moi: [], best: r.classification, submitters: [] };
    if (r.moi && !d.moi.includes(r.moi)) d.moi.push(r.moi);
    if (CLASS_RANK.indexOf(r.classification) < CLASS_RANK.indexOf(d.best)) d.best = r.classification;
    if (r.submitter && !d.submitters.includes(r.submitter)) d.submitters.push(r.submitter);
    m.set(key, d);
  }
  return [...m.values()].sort((a, b) => CLASS_RANK.indexOf(a.best) - CLASS_RANK.indexOf(b.best) || a.disease.localeCompare(b.disease));
}
