import { useEffect, useMemo, useState } from "react";
import { useLocation } from "react-router";
import { useApi, withQuery } from "../api/client";
import type { PgxDrug, PgxGene, PgxPosition, TableResponse } from "../api/types";
import { Icon } from "../components/Icon";
import { Term } from "../components/Term";
import { Collapsible, Empty, ErrorState, ExtLink, Loading, NotGenerated, PageHeader, Pill, Section } from "../components/ui";
import * as fmt from "../lib/format";
import { plural, t } from "../lib/i18n";
import {
  DRUG_CLASS,
  drugNoteText,
  funcLabel,
  humanize,
  notCalledReason,
  PGX_GENE_STATUS,
  pgxPositionStatus,
  pgxSourceLabel,
  phenoLabel,
  MITO_DOUBT,
  MITO_ORIGIN,
  mitoTool,
  readsDoubt,
  readsOrigin,
  readsTool,
} from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

// Phenotypes meaning "nothing unusual found" (mirrors DEFAULT_PHENOTYPES in pgx/parse.py).
const DEFAULT_PHENOTYPES = new Set(
  [
    "Normal Metabolizer",
    "Normal Function",
    "Normal",
    "Uncertain Susceptibility",
    "ivacaftor non-responsive in CF patients",
    "normal risk of aminoglycoside-induced hearing loss",
  ].map((s) => s.toLowerCase()),
);

function isReferenceAllele(h: string | null | undefined): boolean {
  if (!h) return false;
  return /^(\*1|Reference)$/i.test(h.trim()) || (/reference/i.test(h) && !/variant/i.test(h));
}

type GeneGroup = "notable" | "typical" | "uncalled";

function geneGroup(g: PgxGene): GeneGroup {
  if (g.status === "not_called") return "uncalled";
  if (g.phenotype) {
    const phenos = g.phenotype.split(" / ").map((p) => p.trim().toLowerCase());
    // "*57:01 negative" (HLA typed from the reads, allele absent) is a result, but nothing to act on.
    return phenos.every((p) => DEFAULT_PHENOTYPES.has(p) || /^\*\d+:\d+ negative$/.test(p)) ? "typical" : "notable";
  }
  // Genes reported by genotype alone (VKORC1, CYP4F2, F2, F5, IFNL3).
  if (g.haplotype1 && g.haplotype2) return isReferenceAllele(g.haplotype1) && isReferenceAllele(g.haplotype2) ? "typical" : "notable";
  return g.status === "ambiguous" ? "notable" : "typical";
}

function useTable<T>(sample: string, name: string) {
  return useApi<TableResponse<T>>(withQuery(`/api/samples/${sample}/table/${name}`, { limit: 20000 }));
}

export default function Pgx() {
  const { sample } = useSample();
  const id = sample!.id;
  const genes = useTable<PgxGene>(id, "pgx_genes");
  const drugs = useTable<PgxDrug>(id, "pgx_drugs");
  const positions = useTable<PgxPosition>(id, "pgx_positions");

  const recheck = () => {
    genes.reload();
    drugs.reload();
    positions.reload();
  };

  // Links such as /pgx#gene-NUDT15 (from the report) land on that gene once the data is in.
  const location = useLocation();
  useEffect(() => {
    if (!genes.data || !location.hash) return;
    const el = document.getElementById(decodeURIComponent(location.hash.slice(1)));
    if (el) requestAnimationFrame(() => el.scrollIntoView({ block: "start" }));
  }, [location.hash, genes.data]);

  const header = (
    <PageHeader
      title={t("用药（药物基因组）", "Drugs (pharmacogenomics)")}
      lead={t(
        "基因如何影响药物的代谢与反应。结果由 PharmCAT 生成：只有在位点可评估时，“没有记录”才被当作参考碱基，其余位点保持缺失并在下面标出。",
        'How genes affect the way your body handles drugs and how you respond to them. The results come from PharmCAT: "no record" is taken as the reference base only where the site could be assessed; other sites stay missing and are marked below.',
      )}
    >
      <p className="callout callout-act">
        <Icon name="shield" />
        <span>
          {t(
            <>
              <strong>不要据此自行开始、停止或调整任何药物。</strong>
              这里的建议来自 CPIC、DPWG 指南和 FDA 说明书，需要医生结合病情判断，并以临床实验室的检测为准。
            </>,
            <>
              <strong>Do not start, stop or change any drug on your own because of this.</strong> The recommendations here come
              from the CPIC and DPWG guidelines and FDA labels; a doctor has to weigh them against your condition, and a
              clinical laboratory's test is what counts.
            </>,
          )}
        </span>
      </p>
    </PageHeader>
  );

  if (genes.loading) return <div className="page">{header}<Loading rows={6} /></div>;
  if (genes.error?.isMissingTable)
    return (
      <div className="page">
        {header}
        <NotGenerated what={t("药物基因组结果", "Pharmacogenomic results")} command={`uv run genomemo pgx run ${id}`} onRecheck={recheck} />
      </div>
    );
  if (genes.error) return <div className="page">{header}<ErrorState error={genes.error} onRetry={genes.reload} /></div>;
  if (!genes.data) return null;
  if (!genes.data.rows.length)
    return (
      <div className="page">
        {header}
        <NotGenerated what={t(`${id} 的药物基因组结果`, `Pharmacogenomic results for ${id}`)} command={`uv run genomemo pgx run ${id}`} onRecheck={recheck} />
      </div>
    );

  const g0 = genes.data.rows[0];
  return (
    <div className="page">
      {header}
      <p className="meta-line">
        {t(
          <>
            PharmCAT {g0.pharmcat_version ?? "—"} · 等位基因定义 {g0.definitions_version ?? "—"} · {genes.data.rows.length} 个基因
          </>,
          <>
            PharmCAT {g0.pharmcat_version ?? "—"} · allele definitions {g0.definitions_version ?? "—"} ·{" "}
            {plural(genes.data.rows.length, "gene", "genes")}
          </>,
        )}
      </p>
      <GenesSection genes={genes.data.rows} positions={positions.data?.rows} positionsMissing={Boolean(positions.error?.isMissingTable)} />
      <Section
        id="drugs"
        title={t("药物建议", "Drug recommendations")}
        sub={t(
          "按药物分组；需要调整或信息不完整的排在前面。建议原文为英文，来自对应的指南或说明书。",
          "Grouped by drug; those that need a change or have incomplete information come first. The recommendation text is the original English of the guideline or label it comes from.",
        )}
      >
        {drugs.loading ? <Loading rows={4} /> : null}
        {drugs.error?.isMissingTable ? <NotGenerated what={t("药物建议表", "The drug recommendation table")} command={`uv run genomemo pgx run ${id}`} onRecheck={drugs.reload} /> : null}
        {drugs.error && !drugs.error.isMissingTable ? <ErrorState error={drugs.error} onRetry={drugs.reload} /> : null}
        {drugs.data ? <DrugsSection drugs={drugs.data.rows} genes={genes.data.rows} /> : null}
      </Section>
    </div>
  );
}

// ---------------------------------------------------------------- genes

function GenesSection({ genes, positions, positionsMissing }: { genes: PgxGene[]; positions?: PgxPosition[]; positionsMissing: boolean }) {
  const groups: Record<GeneGroup, PgxGene[]> = { notable: [], typical: [], uncalled: [] };
  for (const g of genes) groups[geneGroup(g)].push(g);
  const posByGene = useMemo(() => {
    const m = new Map<string, PgxPosition[]>();
    for (const p of positions ?? []) {
      if (!p.gene) continue;
      const l = m.get(p.gene) ?? [];
      l.push(p);
      m.set(p.gene, l);
    }
    return m;
  }, [positions]);
  const incomplete = genes.filter((g) => g.status === "incomplete" || g.status === "ambiguous").length;

  return (
    <Section
      id="genes"
      title={t("基因结果", "Gene results")}
      sub={t(
        <>
          每个基因的<Term k="diplotype">双倍型</Term>（两份拷贝各自的等位基因）、<Term k="metabolizer">代谢/功能表型</Term>，以及定义位点有多少被评估。
          {groups.uncalled.length ? ` ${groups.uncalled.length} 个基因未能判定${incomplete ? "，" : "。"}` : ""}
          {incomplete ? `${incomplete} 个基因有位点缺失。` : ""}
        </>,
        <>
          For each gene: the <Term k="diplotype">diplotype</Term> (the allele on each of the two copies), the{" "}
          <Term k="metabolizer">metabolizer/function phenotype</Term>, and how many of the defining sites were assessed.
          {groups.uncalled.length ? ` ${plural(groups.uncalled.length, "gene", "genes")} could not be called${incomplete ? "," : "."}` : ""}
          {incomplete ? ` ${plural(incomplete, "gene has", "genes have")} missing sites.` : ""}
        </>,
      )}
    >
      {positionsMissing ? <p className="note">
          {t(
            "位点明细表（pgx_positions）尚未生成，无法展开逐个位点。",
            "The site detail table (pgx_positions) has not been generated, so the sites cannot be listed one by one.",
          )}
        </p> : null}
      <GeneGroupBlock
        title={t("有提示的基因", "Genes with something to note")}
        sub={t(
          "表型不是“正常”，或携带了影响功能的等位基因。是否影响用药取决于具体药物，见下方药物建议。",
          'The phenotype is not "normal", or an allele that affects function is carried. Whether this matters for a drug depends on the drug; see the drug recommendations below.',
        )}
        genes={groups.notable}
        posByGene={posByGene}
        empty={t("在已评估的位点中，没有发现功能改变的等位基因。", "No allele that changes function was found among the sites that were assessed.")}
      />
      <GeneGroupBlock
        title={t("在已评估位点内未见功能改变", "No change in function seen at the assessed sites")}
        sub={t(
          "表型为正常（或等同于正常）。只代表已评估的位点：缺失的位点和结构变异不在其中。点击一行查看详情。",
          "The phenotype is normal (or equivalent to normal). This covers only the sites that were assessed: missing sites and structural variants are not included. Click a row for details.",
        )}
        genes={groups.typical}
        posByGene={posByGene}
        asTable
      />
      <GeneGroupBlock
        title={t("未能判定", "Could not be called")}
        sub={t(
          "这些基因没有结果——不是“正常”，而是“不知道”。依赖它们的药物建议会缺失或不完整。",
          'These genes have no result: not "normal", but "don\'t know". Drug recommendations that depend on them are missing or incomplete.',
        )}
        genes={groups.uncalled}
        posByGene={posByGene}
      />
    </Section>
  );
}

function GeneGroupBlock({
  title,
  sub,
  genes,
  posByGene,
  empty,
  asTable = false,
}: {
  title: string;
  sub: string;
  genes: PgxGene[];
  posByGene: Map<string, PgxPosition[]>;
  empty?: string;
  asTable?: boolean;
}) {
  if (!genes.length && !empty) return null;
  if (asTable && genes.length)
    return (
      <div className="gene-group">
        <h3 className="h3">
          {title} <span className="muted">{t(<>（{genes.length}）</>, <>({genes.length})</>)}</span>
        </h3>
        <p className="section-sub">{sub}</p>
        <div className="table-wrap">
          <table className="table pgx-table">
            <thead>
              <tr>
                <th scope="col">{t("基因", "Gene")}</th>
                <th scope="col">{t("双倍型", "Diplotype")}</th>
                <th scope="col">{t("表型", "Phenotype")}</th>
                <th scope="col">{t("定义位点", "Defining sites")}</th>
                <th scope="col">
                  <span className="sr-only">{t("展开", "Expand")}</span>
                </th>
              </tr>
            </thead>
            <tbody>
              {genes.map((g) => (
                <GeneTableRow key={g.gene} g={g} positions={posByGene.get(g.gene)} />
              ))}
            </tbody>
          </table>
        </div>
      </div>
    );
  return (
    <div className="gene-group">
      <h3 className="h3">
        {title} <span className="muted">{t(<>（{genes.length}）</>, <>({genes.length})</>)}</span>
      </h3>
      <p className="section-sub">{sub}</p>
      {genes.length ? (
        <div className="pgx-grid">
          {genes.map((g) => (
            <PgxGeneCard key={g.gene} g={g} positions={posByGene.get(g.gene)} />
          ))}
        </div>
      ) : (
        <Empty title={empty!} />
      )}
    </div>
  );
}

function GeneTableRow({ g, positions }: { g: PgxGene; positions?: PgxPosition[] }) {
  const [open, setOpen] = useState(false);
  const partial = g.status === "incomplete" || g.status === "ambiguous";
  const st = PGX_GENE_STATUS[g.status] ?? { label: humanize(g.status), explain: "" };
  return (
    <>
      <tr className={`pgx-row ${partial ? "row-unknown" : ""}`} onClick={() => setOpen(!open)}>
        <td>
          <span className="mono strong">{g.gene}</span>
        </td>
        <td className="mono small pgx-row-diplo">{(g.diplotypes?.length ? g.diplotypes : [g.diplotype ?? "—"]).join(t(" 或 ", " or "))}</td>
        <td>
          {phenoLabel(g.phenotype) ?? <span className="muted">{t("无表型分类", "No phenotype class")}</span>}
          {partial ? (
            <div>
              <Pill tone="uncertain" title={st.explain}>
                <Icon name="unknown" size={12} />
                {st.label}
              </Pill>
            </div>
          ) : null}
        </td>
        <td className="pgx-row-pos">
          <PositionsBar g={g} />
        </td>
        <td>
          <button type="button" className="icon-btn" aria-expanded={open} aria-label={t(`${g.gene} 详情`, `${g.gene} details`)} onClick={(e) => (e.stopPropagation(), setOpen(!open))}>
            <Icon name="chevron" className="chev" />
          </button>
        </td>
      </tr>
      {open ? (
        <tr className="pgx-row-detail">
          <td colSpan={5}>
            <PgxGeneCard g={g} positions={positions} />
          </td>
        </tr>
      ) : null}
    </>
  );
}

/** Thin bar over a gene's allele-defining positions: reference / carried / other / missing (hatched). */
function PositionsBar({ g }: { g: PgxGene }) {
  const n = g.n_positions ?? 0;
  if (!n) return <span className="muted small">{t("无定义位点", "No defining sites")}</span>;
  const ref = g.n_ref_callable ?? 0;
  const carried = g.n_carried ?? 0;
  const missing = g.n_missing ?? 0;
  const weak = g.n_ref_weak ?? 0;
  const other = Math.max(0, n - ref - carried - missing - weak);
  const parts = [
    { k: "ref", v: ref, c: "seg-ref", l: t("参考碱基", "reference base") },
    { k: "weak", v: weak, c: "seg-weak", l: t("按读段读成参考（线索）", "reference from the reads (a hint)") },
    { k: "carried", v: carried, c: "seg-1", l: t("携带变异", "variant carried") },
    { k: "other", v: other, c: "seg-3", l: t("其他", "other") },
    { k: "missing", v: missing, c: "seg-unknown", l: t("缺失", "missing") },
  ].filter((x) => x.v > 0);
  const text = parts.map((x) => `${x.l} ${x.v}`).join(" · ");
  return (
    <div className="posbar">
      <div className="posbar-track" role="img" aria-label={t(`${n} 个定义位点：${text}`, `${plural(n, "defining site", "defining sites")}: ${text}`)}>
        {parts.map((x) => (
          <span key={x.k} className={`posbar-part ${x.c}`} style={{ flexGrow: x.v }} title={t(`${x.l}：${x.v} 个`, `${x.l}: ${x.v}`)} />
        ))}
      </div>
      <div className="posbar-text">
        {missing ? (
          <span className="unknown-text">
            {t(<>{missing}/{n} 缺失</>, <>{missing}/{n} missing</>)}
          </span>
        ) : weak ? (
          <span className="unknown-text">
            {t(<>{weak}/{n} 仅是线索</>, <>{weak}/{n} a hint only</>)}
          </span>
        ) : (
          <span>{t(<>{n} 个全部已评估</>, <>All {n} assessed</>)}</span>
        )}
        <span className="muted"> · {text}</span>
      </div>
    </div>
  );
}

function statusTone(status: string): string {
  return status === "called" ? "neutral" : status === "not_called" ? "unknown" : "uncertain";
}

function PgxGeneCard({ g, positions }: { g: PgxGene; positions?: PgxPosition[] }) {
  const st = PGX_GENE_STATUS[g.status] ?? { label: humanize(g.status), explain: "" };
  const uncalled = g.status === "not_called";
  const n = g.n_positions ?? 0;
  const messages = (g.messages ?? "").split(" | ").filter(Boolean);
  const pheno = phenoLabel(g.phenotype);
  const diplotypes = g.diplotypes?.length ? g.diplotypes : g.diplotype ? [g.diplotype] : [];
  const fromReads = g.call_from === "reads";
  const fromMito = g.call_from === "mito";
  // called by PharmCAT, but resting on a position that was read as reference on a hint only
  const weakCall = g.status === "called" && !!g.n_ref_weak;

  return (
    <article id={`gene-${g.gene}`} className={`pgx-card ${uncalled ? "is-uncalled" : ""} ${g.status === "incomplete" || g.status === "ambiguous" || weakCall ? "is-partial" : ""}`}>
      <header className="pgx-card-head">
        <SLink className="gene-sym" to={`/gene/${encodeURIComponent(g.gene)}`}>
          {g.gene}
        </SLink>
        <Pill
          tone={weakCall ? "uncertain" : statusTone(g.status)}
          title={
            weakCall
              ? t(
                  "得到唯一的双倍型，但有定义位点是按测序读段读成参考碱基的（检测程序自己没有把握），所以只算线索。",
                  "A single diplotype was obtained, but some defining sites were read as the reference base from the sequencing reads (the variant caller itself was unsure), so it is a hint only.",
                )
              : st.explain
          }
        >
          {g.status === "called" && !weakCall ? null : <Icon name="unknown" size={12} />}
          {weakCall ? t("已判定 · 仅是线索", "Called · a hint only") : st.label}
        </Pill>
      </header>

      {uncalled ? (
        <p className="pgx-reason">
          <Icon name="unknown" /> {notCalledReason(g.not_called_reason) ?? t("没有得到双倍型。", "No diplotype was obtained.")}
        </p>
      ) : (
        <>
          <div className="pgx-diplo mono">{diplotypes.join(t(" 或 ", " or "))}</div>
          {pheno ? (
            <div className="pgx-pheno">
              {pheno}
              {pheno?.toLowerCase() !== g.phenotype?.toLowerCase() ? <span className="muted small"> · {g.phenotype}</span> : null}
            </div>
          ) : (
            <div className="pgx-pheno muted">
              {t("无表型分类（按基因型直接匹配指南）", "No phenotype class (the genotype is matched to the guideline directly)")}
            </div>
          )}
          {g.activity_score !== null && g.activity_score !== undefined ? <div className="small muted">{t(<>活性评分 {String(g.activity_score)}</>, <>Activity score {String(g.activity_score)}</>)}</div> : null}
          {g.haplotype1 ? (
            <ul className="haplos">
              {[
                [g.haplotype1, g.haplotype1_function],
                [g.haplotype2, g.haplotype2_function],
              ]
                .filter(([h]) => h)
                .map(([h, fn], i) => (
                  <li key={i}>
                    <span className="mono">{h}</span>
                    {fn ? <span className="muted"> — {funcLabel(fn)}</span> : null}
                  </li>
                ))}
            </ul>
          ) : null}
        </>
      )}

      {fromReads || fromMito ? (
        <div className="pgx-origin">
          <div className="label">{t("结果来源", "Source of the result")}</div>
          <p>
            {fromMito ? MITO_ORIGIN : readsOrigin(g.gene)}
            <span className="muted">
              {t(
                <>（{fromMito ? mitoTool(g.call_tool) : readsTool(g.call_tool)}）</>,
                <> ({fromMito ? mitoTool(g.call_tool) : readsTool(g.call_tool)})</>,
              )}
            </span>
          </p>
          {g.call_doubt ? (
            <p className="unknown-text">
              <Icon name="unknown" size={14} /> {fromMito ? MITO_DOUBT : readsDoubt(g.gene)}
            </p>
          ) : null}
          {g.call_note ? (
            <Collapsible summary={t("工具给出的说明（英文）", "The tool's note (in English)")} level={4}>
              <p className="small">{g.call_note}</p>
            </Collapsible>
          ) : null}
        </div>
      ) : n > 0 ? (
        <div className="pgx-positions">
          <div className="label">{t("定义位点", "Defining sites")}</div>
          <PositionsBar g={g} />
          {g.n_ref_weak ? (
            <p className="unknown-text small">
              <Icon name="unknown" size={14} />{" "}
              {t(
                <>
                  有 {g.n_ref_weak} 个位点检测程序自己没有把握（基因型质量分很低），这里按测序读段读成“和参考序列一样”。这类位置漏掉真实变异的机会比一般位置高得多，所以这个结果只算线索。
                </>,
                <>
                  At {g.n_ref_weak} of the sites the variant caller itself was unsure (a very low genotype quality), and the site is read here as “same as the reference” from the sequencing reads. Positions of this kind hide a real variant far more often than ordinary ones, so this result is a hint only.
                </>,
              )}
            </p>
          ) : null}
        </div>
      ) : null}

      {g.missing_positions?.length && !uncalled ? (
        <p className="pgx-missing">
          <Icon name="unknown" size={14} />{" "}
          {t(
            <>
              缺失位点：<span className="mono">{g.missing_positions.slice(0, 6).join("、")}</span>
              {g.missing_positions.length > 6 ? ` 等 ${g.missing_positions.length} 个` : ""}
            </>,
            <>
              Missing sites: <span className="mono">{g.missing_positions.slice(0, 6).join(", ")}</span>
              {g.missing_positions.length > 6 ? ` and others (${g.missing_positions.length} in all)` : ""}
            </>,
          )}
        </p>
      ) : null}
      {g.uncallable_haplotypes?.length && !uncalled ? (
        <p className="pgx-missing">
          {t(
            <>
              因位点缺失而无法排除的等位基因：<span className="mono">{g.uncallable_haplotypes.slice(0, 8).join("、")}</span>
              {g.uncallable_haplotypes.length > 8 ? ` 等 ${g.uncallable_haplotypes.length} 个` : ""}
            </>,
            <>
              Alleles that cannot be ruled out because sites are missing:{" "}
              <span className="mono">{g.uncallable_haplotypes.slice(0, 8).join(", ")}</span>
              {g.uncallable_haplotypes.length > 8 ? ` and others (${g.uncallable_haplotypes.length} in all)` : ""}
            </>,
          )}
        </p>
      ) : null}
      {g.undocumented_positions?.length ? (
        <p className="pgx-missing">
          {t(
            <>
              出现未定义等位基因的位点：<span className="mono">{g.undocumented_positions.join("、")}</span>
              {g.undocumented_as_reference ? "（按参考处理）" : ""}
            </>,
            <>
              Sites where an allele outside the definitions was seen:{" "}
              <span className="mono">{g.undocumented_positions.join(", ")}</span>
              {g.undocumented_as_reference ? " (treated as reference)" : ""}
            </>,
          )}
        </p>
      ) : null}

      {g.related_drugs?.length ? (
        <div className="pgx-drugs small">
          <span className="label">{t("相关药物", "Related drugs")}</span>{" "}
          {t(
            <>
              {g.related_drugs.slice(0, 8).join("、")}
              {g.related_drugs.length > 8 ? ` 等 ${g.related_drugs.length} 种` : ""}
            </>,
            <>
              {g.related_drugs.slice(0, 8).join(", ")}
              {g.related_drugs.length > 8 ? ` and others (${g.related_drugs.length} in all)` : ""}
            </>,
          )}
        </div>
      ) : null}

      {positions?.length && !fromReads ? <PositionTable positions={positions} /> : null}
      {messages.length ? (
        <Collapsible summary={t(`PharmCAT 说明（${messages.length}，英文）`, `PharmCAT messages (${messages.length}, in English)`)} level={4}>
          <ul className="messages">
            {messages.map((m, i) => (
              <li key={i}>{m}</li>
            ))}
          </ul>
        </Collapsible>
      ) : null}
    </article>
  );
}

function PositionTable({ positions }: { positions: PgxPosition[] }) {
  const [all, setAll] = useState(false);
  const notable = positions.filter((p) => p.status !== "ref_callable");
  const rows = all ? positions : notable;
  return (
    <Collapsible
      summary={t(
        `逐个位点（共 ${positions.length} 个${notable.length ? `，${notable.length} 个不是可评估的参考碱基` : "，均为参考碱基"}）`,
        `Site by site (${positions.length} in all${notable.length ? `, ${notable.length} of them not reference at a callable site` : ", all reference bases"})`,
      )}
      level={4}
    >
      <div className="table-wrap">
        <table className="table table-compact">
          <thead>
            <tr>
              <th scope="col">{t("位点", "Site")}</th>
              <th scope="col">{t("碱基", "Bases")}</th>
              <th scope="col">{t("状态", "Status")}</th>
              <th scope="col">{t("定义的等位基因", "Alleles defined")}</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((p) => {
              const st = pgxPositionStatus(p.status);
              return (
                <tr key={`${p.chrom}-${p.pos}-${p.alt}`} className={st.kind === "unknown" || st.kind === "weak" ? "row-unknown" : ""}>
                  <td>
                    <SLink to={p.rsid ? `/variant?rsid=${p.rsid}` : `/variant?chrom=${p.chrom}&pos=${p.pos}&ref=${p.ref ?? ""}&alt=${(p.alt ?? "").split(",")[0]}`} className="mono">
                      {p.rsid ?? fmt.locus(p.chrom, p.pos)}
                    </SLink>
                    {p.rsid ? <div className="mono muted small">{fmt.locus(p.chrom, p.pos)}</div> : null}
                  </td>
                  <td className="mono small">
                    {p.ref}&gt;{p.alt}
                    {p.pharmcat_call ? <div className="muted">{t(<>读到 {p.pharmcat_call}</>, <>Read as {p.pharmcat_call}</>)}</div> : null}
                  </td>
                  <td>
                    <span className={`pos-status pos-${st.kind}`}>
                      {st.kind === "unknown" || st.kind === "weak" ? <Icon name="unknown" size={12} /> : null}
                      {st.label}
                    </span>
                  </td>
                  <td className="small">{p.defines_alleles?.join(t("、", ", ")) || "—"}</td>
                </tr>
              );
            })}
            {!rows.length ? (
              <tr>
                <td colSpan={4} className="muted">
                  {t("所有位点都已评估且为参考碱基。", "Every site was assessed and is the reference base.")}
                </td>
              </tr>
            ) : null}
          </tbody>
        </table>
      </div>
      {positions.length !== notable.length ? (
        <button type="button" className="link-btn" onClick={() => setAll(!all)} aria-expanded={all}>
          {all ? t("只看非参考位点", "Show only non-reference sites") : t(`显示全部 ${positions.length} 个位点`, `Show all ${positions.length} sites`)}
        </button>
      ) : null}
    </Collapsible>
  );
}

// ---------------------------------------------------------------- drugs

type DrugCat = "adjust" | "calc" | "missing" | "standard" | "none";

const CAT_INFO: Record<DrugCat, { title: string; sub: string; open: boolean }> = {
  adjust: {
    title: t("建议调整用药或剂量", "A change of drug or dose is advised"),
    sub: t(
      "至少一个来源针对这个基因型给出了与常规不同的建议（减量、换药或额外监测）。“需调整”是本工具对 PharmCAT 结果的归纳。",
      'At least one source gives a recommendation for this genotype that differs from the usual one (a lower dose, another drug, or extra monitoring). "Adjust" is this tool\'s summary of the PharmCAT result.',
    ),
    open: true,
  },
  calc: {
    title: t("需要按指南的剂量算法计算", "Dose to be calculated with the guideline's algorithm"),
    sub: t(
      "指南没有给出单一建议，而是需要结合基因型和临床因素计算剂量（例如华法林）。",
      "The guideline gives no single recommendation; the dose has to be calculated from the genotype together with clinical factors (warfarin, for example).",
    ),
    open: true,
  },
  missing: {
    title: t("相关基因未能判定，建议不完整", "A gene involved could not be called; the recommendation is incomplete"),
    sub: t(
      "这些药物依赖的基因（如 CYP2D6、HLA-B、G6PD）没有结果。缺少建议不代表没有影响。",
      "The genes these drugs depend on (such as CYP2D6, HLA-B, G6PD) have no result. A missing recommendation does not mean there is no effect.",
    ),
    open: true,
  },
  standard: {
    title: t("按常规用药", "Standard use"),
    sub: t("指南对这个基因型给出的是常规用法（或明确无需调整）。", "For this genotype the guidelines give the standard use (or say clearly that no change is needed)."),
    open: false,
  },
  none: {
    title: t("这些来源对此基因型没有专门建议", "These sources have no specific recommendation for this genotype"),
    sub: t("通常意味着该基因型不在指南需要特别处理的范围内。", "This usually means the genotype is not among those the guideline handles specially."),
    open: false,
  },
};

const SOURCE_ORDER = ["CPIC:guideline", "DPWG:guideline", "FDA:label", "FDA:pgx_association"];

interface DrugGroup {
  drug: string;
  rows: PgxDrug[];
  cat: DrugCat;
  genes: string[];
  uncalledGenes: string[];
}

function rowRank(r: PgxDrug): number {
  if (r.actionable) return 0;
  if (r.matched && r.actionable === null) return 1;
  if (r.matched) return 2;
  return 3;
}

function DrugsSection({ drugs, genes }: { drugs: PgxDrug[]; genes: PgxGene[] }) {
  const [q, setQ] = useState("");
  const uncalled = new Set(genes.filter((g) => g.status === "not_called").map((g) => g.gene));

  const groups = useMemo(() => {
    const m = new Map<string, PgxDrug[]>();
    for (const r of drugs) {
      const l = m.get(r.drug) ?? [];
      l.push(r);
      m.set(r.drug, l);
    }
    const out: DrugGroup[] = [];
    for (const [drug, rows] of m) {
      const gs = [...new Set(rows.flatMap((r) => r.genes ?? []))].sort();
      const unc = gs.filter((g) => uncalled.has(g));
      let cat: DrugCat;
      if (rows.some((r) => r.actionable === true)) cat = "adjust";
      else if (rows.some((r) => r.matched && r.actionable === null)) cat = "calc";
      else if (unc.length) cat = "missing";
      else if (rows.some((r) => r.matched)) cat = "standard";
      else cat = "none";
      rows.sort(
        (a, b) =>
          rowRank(a) - rowRank(b) ||
          SOURCE_ORDER.indexOf(`${a.source}:${a.source_type}`) - SOURCE_ORDER.indexOf(`${b.source}:${b.source_type}`),
      );
      out.push({ drug, rows, cat, genes: gs, uncalledGenes: unc });
    }
    return out.sort((a, b) => a.drug.localeCompare(b.drug));
  }, [drugs, genes]);

  const needle = q.trim().toLowerCase();
  const filtered = needle ? groups.filter((g) => g.drug.toLowerCase().includes(needle) || g.genes.some((x) => x.toLowerCase().includes(needle))) : groups;
  const cats: DrugCat[] = ["adjust", "calc", "missing", "standard", "none"];

  if (!drugs.length) return <Empty title={t("没有药物建议记录", "No drug recommendation records")} />;

  return (
    <>
      <div className="toolbar">
        <label className="search-field">
          <Icon name="search" />
          <span className="sr-only">{t("搜索药物或基因", "Search drugs or genes")}</span>
          <input type="search" value={q} onChange={(e) => setQ(e.target.value)} placeholder={t("搜索药物（英文名）或基因", "Search a drug (English name) or a gene")} />
        </label>
        <span className="muted">
          {t(<>{filtered.length} / {groups.length} 种药物</>, <>{filtered.length} / {groups.length} drugs</>)}
        </span>
      </div>
      <div className="drug-summary">
        {cats.map((c) => {
          const n = filtered.filter((g) => g.cat === c).length;
          return (
            <a key={c} href={`#drugs-${c}`} className={`drug-chip cat-${c} ${n ? "" : "is-zero"}`}>
              <span>{CAT_INFO[c].title}</span>
              <strong>{n}</strong>
            </a>
          );
        })}
      </div>
      {cats.map((c) => {
        const list = filtered.filter((g) => g.cat === c);
        const info = CAT_INFO[c];
        const full = c === "adjust" || c === "calc";
        if (!list.length && c === "calc") return null;
        const body = !list.length ? (
          <p className="muted small">{c === "adjust"
              ? t(
                  "在已判定的基因中，没有需要调整的药物（未能判定的基因见下方）。",
                  "Among the genes that were called, no drug needs a change (the genes that could not be called are below).",
                )
              : t("无", "None")}</p>
        ) : c === "missing" ? (
          <MissingByGene list={list} uncalled={uncalled} />
        ) : (
          <div className={full ? "drug-list" : "drug-chips"}>
            {list.map((g) => (
              <DrugCard key={g.drug} g={g} uncalled={uncalled} compact={!full} />
            ))}
          </div>
        );
        return (
          <div key={c} id={`drugs-${c}`} className={`drug-cat cat-${c}`}>
            {info.open || needle ? (
              <>
                <h3 className="h3">
                  {c === "missing" ? <Icon name="unknown" /> : c === "adjust" ? <Icon name="look" /> : null} {info.title}{" "}
                  <span className="muted">{t(<>（{list.length}）</>, <>({list.length})</>)}</span>
                </h3>
                <p className="section-sub">{info.sub}</p>
                {body}
              </>
            ) : (
              <Collapsible
                level={3}
                summary={
                  <>
                    {info.title} <span className="muted">{t(<>（{list.length}）</>, <>({list.length})</>)}</span>
                  </>
                }
              >
                <p className="section-sub">{info.sub}</p>
                {body}
              </Collapsible>
            )}
          </div>
        );
      })}
    </>
  );
}

/** Drugs whose recommendation is missing or partial because a gene was not called, grouped by that gene. */
function MissingByGene({ list, uncalled }: { list: DrugGroup[]; uncalled: Set<string> }) {
  const by = new Map<string, DrugGroup[]>();
  for (const g of list) {
    for (const x of g.uncalledGenes) {
      const l = by.get(x) ?? [];
      l.push(g);
      by.set(x, l);
    }
  }
  return (
    <div className="missing-groups">
      {[...by.entries()]
        .sort((a, b) => b[1].length - a[1].length)
        .map(([gene, ds]) => (
          <div key={gene} className="missing-group">
            <div className="missing-gene">
              <Icon name="unknown" size={14} />
              {t(
                <>
                  <span className="mono strong">{gene}</span> 未能判定，涉及 {ds.length} 种药物
                </>,
                <>
                  <span className="mono strong">{gene}</span> could not be called; {plural(ds.length, "drug is", "drugs are")} affected
                </>,
              )}
            </div>
            <div className="drug-chips">
              {ds.map((g) => (
                <DrugCard key={g.drug} g={g} uncalled={uncalled} compact />
              ))}
            </div>
          </div>
        ))}
    </div>
  );
}

function DrugCard({ g, uncalled, compact = false }: { g: DrugGroup; uncalled: Set<string>; compact?: boolean }) {
  const [open, setOpen] = useState(!compact);
  if (!open)
    return (
      <button type="button" className={`drug-pill cat-${g.cat}`} onClick={() => setOpen(true)} aria-expanded={false} title={t(`${g.genes.join(", ")} · ${g.rows.length} 个来源`, `${g.genes.join(", ")} · ${plural(g.rows.length, "source", "sources")}`)}>
        {g.drug}
        <span className="drug-pill-n">{g.rows.length}</span>
      </button>
    );
  const important = (r: PgxDrug) => r.actionable === true || (r.matched === true && r.actionable === null);
  const hasImportant = g.rows.some(important);
  const primary = hasImportant ? g.rows.filter(important) : g.rows;
  const secondary = hasImportant ? g.rows.filter((r) => !important(r)) : [];
  const noteLists = g.rows.map((r) => (r.notes ?? "").split(" | ").filter(Boolean));
  const common = g.rows.length > 1 ? noteLists[0].filter((n) => noteLists.every((l) => l.includes(n))) : [];
  return (
    <article className={`drug-card cat-${g.cat}`}>
      <header className="drug-head">
        <span className="drug-name">{g.drug}</span>
        <span className="mono small">{g.genes.join(" · ")}</span>
        {compact ? (
          <button type="button" className="link-btn" onClick={() => setOpen(false)} aria-expanded>
            {t("收起", "Collapse")}
          </button>
        ) : null}
      </header>
      {g.uncalledGenes.length && g.cat !== "missing" ? (
        <p className="pgx-missing">
          <Icon name="unknown" size={14} />{" "}
          {t(
            <>注意：{g.uncalledGenes.join("、")} 未能判定，下面的建议没有考虑它。</>,
            <>
              Note: {g.uncalledGenes.join(", ")} could not be called; the recommendations below do not take{" "}
              {g.uncalledGenes.length === 1 ? "it" : "them"} into account.
            </>,
          )}
        </p>
      ) : null}
      {common.length ? (
        <ul className="drug-notes small">
          {common.map((n, i) => (
            <li key={i}>{drugNoteText(n)}</li>
          ))}
        </ul>
      ) : null}
      <ul className="drug-rows">
        {primary.map((r, i) => (
          <DrugRow key={i} r={r} uncalled={uncalled} hide={common} />
        ))}
      </ul>
      {secondary.length ? (
        <Collapsible
          summary={t(
            `其他来源（${secondary.length}）：${[...new Set(secondary.map((r) => (r.matched ? "常规" : "无专门建议")))].join("、")}`,
            `Other sources (${secondary.length}): ${[...new Set(secondary.map((r) => (r.matched ? "standard" : "no specific recommendation")))].join(", ")}`,
          )}
          level={4}
        >
          <ul className="drug-rows">
            {secondary.map((r, i) => (
              <DrugRow key={i} r={r} uncalled={uncalled} hide={common} />
            ))}
          </ul>
        </Collapsible>
      ) : null}
    </article>
  );
}

function DrugRow({ r, uncalled, hide = [] }: { r: PgxDrug; uncalled: Set<string>; hide?: string[] }) {
  const notes = (r.notes ?? "").split(" | ").filter((n) => n && !hide.includes(n));
  const missingGenes = (r.genes ?? []).filter((x) => uncalled.has(x));
  return (
    <li className={`drug-src ${r.actionable ? "is-actionable" : ""} ${!r.matched ? "is-unmatched" : ""}`}>
      <div className="drug-src-head">
        <span className="src-label">{pgxSourceLabel(r.source, r.source_type)}</span>
        {r.classification ? <Pill tone={r.classification === "Strong" ? "strong" : "neutral"}>{DRUG_CLASS[r.classification] ?? r.classification}</Pill> : null}
        {r.actionable ? (
          <Pill tone="look">
            <Icon name="look" size={12} />
            {t("需调整", "Adjust")}
          </Pill>
        ) : r.matched && r.actionable === null ? (
          <Pill tone="uncertain">{t("需计算", "Calculate")}</Pill>
        ) : r.matched ? (
          <Pill tone="neutral">{t("常规", "Standard")}</Pill>
        ) : missingGenes.length ? (
          <Pill tone="unknown">
            <Icon name="unknown" size={12} />
            {t("基因未判定", "Gene not called")}
          </Pill>
        ) : (
          <Pill tone="neutral">{t("无专门建议", "No specific recommendation")}</Pill>
        )}
        {r.url ? <ExtLink href={r.url}>ClinPGx</ExtLink> : null}
      </div>
      {r.phenotype || r.genotype ? (
        <div className="drug-src-gt small">
          {r.phenotype ? <span>{r.phenotype
                .split("; ")
                .map((p) => p.replace(/: (.+)$/, (_m, v: string) => t(`：${phenoLabel(v) ?? v}`, `: ${phenoLabel(v) ?? v}`)))
                .join(t("；", "; "))}</span> : null}
          {r.genotype ? (
            <span className="mono muted">
              {r.phenotype ? " · " : ""}
              {r.genotype}
            </span>
          ) : null}
        </div>
      ) : null}
      {r.recommendation ? <ClampText text={r.recommendation} className="drug-rec" /> : null}
      {r.implication ? (
        <Collapsible summary={t("含义（原文）", "Implication (original text)")} level={4}>
          <p className="pre">{r.implication}</p>
        </Collapsible>
      ) : null}
      {notes.length ? (
        <ul className="drug-notes small">
          {notes.map((n, i) => (
            <li key={i}>{drugNoteText(n)}</li>
          ))}
        </ul>
      ) : null}
    </li>
  );
}

function ClampText({ text, className }: { text: string; className?: string }) {
  const [open, setOpen] = useState(false);
  const long = text.length > 280 || text.split("\n").length > 4;
  return (
    <div className={className}>
      <p className={`pre ${long && !open ? "clamp" : ""}`} lang="en">
        {text}
      </p>
      {long ? (
        <button type="button" className="link-btn" onClick={() => setOpen(!open)} aria-expanded={open}>
          {open ? t("收起", "Collapse") : t("展开全文", "Show full text")}
        </button>
      ) : null}
    </div>
  );
}
