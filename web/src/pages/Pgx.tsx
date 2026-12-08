import { useEffect, useMemo, useState } from "react";
import { useLocation } from "react-router";
import { useApi, withQuery } from "../api/client";
import type { PgxDrug, PgxGene, PgxPosition, TableResponse } from "../api/types";
import { Icon } from "../components/Icon";
import { Term } from "../components/Term";
import { Collapsible, Empty, ErrorState, ExtLink, Loading, NotGenerated, PageHeader, Pill, Section } from "../components/ui";
import * as fmt from "../lib/format";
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
      title="用药（药物基因组）"
      lead="基因如何影响药物的代谢与反应。结果由 PharmCAT 生成：只有在位点可评估时，“没有记录”才被当作参考碱基，其余位点保持缺失并在下面标出。"
    >
      <p className="callout callout-act">
        <Icon name="shield" />
        <span>
          <strong>不要据此自行开始、停止或调整任何药物。</strong>
          这里的建议来自 CPIC、DPWG 指南和 FDA 说明书，需要医生结合病情判断，并以临床实验室的检测为准。
        </span>
      </p>
    </PageHeader>
  );

  if (genes.loading) return <div className="page">{header}<Loading rows={6} /></div>;
  if (genes.error?.isMissingTable)
    return (
      <div className="page">
        {header}
        <NotGenerated what="药物基因组结果" command={`uv run genomemo pgx run ${id}`} onRecheck={recheck} />
      </div>
    );
  if (genes.error) return <div className="page">{header}<ErrorState error={genes.error} onRetry={genes.reload} /></div>;
  if (!genes.data) return null;
  if (!genes.data.rows.length)
    return (
      <div className="page">
        {header}
        <NotGenerated what={`${id} 的药物基因组结果`} command={`uv run genomemo pgx run ${id}`} onRecheck={recheck} />
      </div>
    );

  const g0 = genes.data.rows[0];
  return (
    <div className="page">
      {header}
      <p className="meta-line">
        PharmCAT {g0.pharmcat_version ?? "—"} · 等位基因定义 {g0.definitions_version ?? "—"} · {genes.data.rows.length} 个基因
      </p>
      <GenesSection genes={genes.data.rows} positions={positions.data?.rows} positionsMissing={Boolean(positions.error?.isMissingTable)} />
      <Section id="drugs" title="药物建议" sub="按药物分组；需要调整或信息不完整的排在前面。建议原文为英文，来自对应的指南或说明书。">
        {drugs.loading ? <Loading rows={4} /> : null}
        {drugs.error?.isMissingTable ? <NotGenerated what="药物建议表" command={`uv run genomemo pgx run ${id}`} onRecheck={drugs.reload} /> : null}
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
      title="基因结果"
      sub={
        <>
          每个基因的<Term k="diplotype">双倍型</Term>（两份拷贝各自的等位基因）、<Term k="metabolizer">代谢/功能表型</Term>，以及定义位点有多少被评估。
          {groups.uncalled.length ? ` ${groups.uncalled.length} 个基因未能判定，` : ""}
          {incomplete ? `${incomplete} 个基因有位点缺失。` : ""}
        </>
      }
    >
      {positionsMissing ? <p className="note">位点明细表（pgx_positions）尚未生成，无法展开逐个位点。</p> : null}
      <GeneGroupBlock
        title="有提示的基因"
        sub="表型不是“正常”，或携带了影响功能的等位基因。是否影响用药取决于具体药物，见下方药物建议。"
        genes={groups.notable}
        posByGene={posByGene}
        empty="在已评估的位点中，没有发现功能改变的等位基因。"
      />
      <GeneGroupBlock
        title="在已评估位点内未见功能改变"
        sub="表型为正常（或等同于正常）。只代表已评估的位点：缺失的位点和结构变异不在其中。点击一行查看详情。"
        genes={groups.typical}
        posByGene={posByGene}
        asTable
      />
      <GeneGroupBlock
        title="未能判定"
        sub="这些基因没有结果——不是“正常”，而是“不知道”。依赖它们的药物建议会缺失或不完整。"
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
          {title} <span className="muted">（{genes.length}）</span>
        </h3>
        <p className="section-sub">{sub}</p>
        <div className="table-wrap">
          <table className="table pgx-table">
            <thead>
              <tr>
                <th scope="col">基因</th>
                <th scope="col">双倍型</th>
                <th scope="col">表型</th>
                <th scope="col">定义位点</th>
                <th scope="col">
                  <span className="sr-only">展开</span>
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
        {title} <span className="muted">（{genes.length}）</span>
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
        <td className="mono small pgx-row-diplo">{(g.diplotypes?.length ? g.diplotypes : [g.diplotype ?? "—"]).join(" 或 ")}</td>
        <td>
          {phenoLabel(g.phenotype) ?? <span className="muted">无表型分类</span>}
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
          <button type="button" className="icon-btn" aria-expanded={open} aria-label={`${g.gene} 详情`} onClick={(e) => (e.stopPropagation(), setOpen(!open))}>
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
  if (!n) return <span className="muted small">无定义位点</span>;
  const ref = g.n_ref_callable ?? 0;
  const carried = g.n_carried ?? 0;
  const missing = g.n_missing ?? 0;
  const other = Math.max(0, n - ref - carried - missing);
  const parts = [
    { k: "ref", v: ref, c: "seg-ref", l: "参考碱基" },
    { k: "carried", v: carried, c: "seg-1", l: "携带变异" },
    { k: "other", v: other, c: "seg-3", l: "其他" },
    { k: "missing", v: missing, c: "seg-unknown", l: "缺失" },
  ].filter((x) => x.v > 0);
  const text = parts.map((x) => `${x.l} ${x.v}`).join(" · ");
  return (
    <div className="posbar">
      <div className="posbar-track" role="img" aria-label={`${n} 个定义位点：${text}`}>
        {parts.map((x) => (
          <span key={x.k} className={`posbar-part ${x.c}`} style={{ flexGrow: x.v }} title={`${x.l}：${x.v} 个`} />
        ))}
      </div>
      <div className="posbar-text">
        {missing ? (
          <span className="unknown-text">
            {missing}/{n} 缺失
          </span>
        ) : (
          <span>{n} 个全部已评估</span>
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

  return (
    <article id={`gene-${g.gene}`} className={`pgx-card ${uncalled ? "is-uncalled" : ""} ${g.status === "incomplete" || g.status === "ambiguous" ? "is-partial" : ""}`}>
      <header className="pgx-card-head">
        <SLink className="gene-sym" to={`/gene/${encodeURIComponent(g.gene)}`}>
          {g.gene}
        </SLink>
        <Pill tone={statusTone(g.status)} title={st.explain}>
          {g.status === "called" ? null : <Icon name="unknown" size={12} />}
          {st.label}
        </Pill>
      </header>

      {uncalled ? (
        <p className="pgx-reason">
          <Icon name="unknown" /> {notCalledReason(g.not_called_reason) ?? "没有得到双倍型。"}
        </p>
      ) : (
        <>
          <div className="pgx-diplo mono">{diplotypes.join(" 或 ")}</div>
          {pheno ? (
            <div className="pgx-pheno">
              {pheno}
              {pheno !== g.phenotype ? <span className="muted small"> · {g.phenotype}</span> : null}
            </div>
          ) : (
            <div className="pgx-pheno muted">无表型分类（按基因型直接匹配指南）</div>
          )}
          {g.activity_score !== null && g.activity_score !== undefined ? <div className="small muted">活性评分 {String(g.activity_score)}</div> : null}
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
          <div className="label">结果来源</div>
          <p>
            {fromMito ? MITO_ORIGIN : readsOrigin(g.gene)}
            <span className="muted">（{fromMito ? mitoTool(g.call_tool) : readsTool(g.call_tool)}）</span>
          </p>
          {g.call_doubt ? (
            <p className="unknown-text">
              <Icon name="unknown" size={14} /> {fromMito ? MITO_DOUBT : readsDoubt(g.gene)}
            </p>
          ) : null}
          {g.call_note ? (
            <Collapsible summary="工具给出的说明（英文）" level={4}>
              <p className="small">{g.call_note}</p>
            </Collapsible>
          ) : null}
        </div>
      ) : n > 0 ? (
        <div className="pgx-positions">
          <div className="label">定义位点</div>
          <PositionsBar g={g} />
        </div>
      ) : null}

      {g.missing_positions?.length && !uncalled ? (
        <p className="pgx-missing">
          <Icon name="unknown" size={14} /> 缺失位点：<span className="mono">{g.missing_positions.slice(0, 6).join("、")}</span>
          {g.missing_positions.length > 6 ? ` 等 ${g.missing_positions.length} 个` : ""}
        </p>
      ) : null}
      {g.uncallable_haplotypes?.length && !uncalled ? (
        <p className="pgx-missing">
          因位点缺失而无法排除的等位基因：<span className="mono">{g.uncallable_haplotypes.slice(0, 8).join("、")}</span>
          {g.uncallable_haplotypes.length > 8 ? ` 等 ${g.uncallable_haplotypes.length} 个` : ""}
        </p>
      ) : null}
      {g.undocumented_positions?.length ? (
        <p className="pgx-missing">
          出现未定义等位基因的位点：<span className="mono">{g.undocumented_positions.join("、")}</span>
          {g.undocumented_as_reference ? "（按参考处理）" : ""}
        </p>
      ) : null}

      {g.related_drugs?.length ? (
        <div className="pgx-drugs small">
          <span className="label">相关药物</span> {g.related_drugs.slice(0, 8).join("、")}
          {g.related_drugs.length > 8 ? ` 等 ${g.related_drugs.length} 种` : ""}
        </div>
      ) : null}

      {positions?.length && !fromReads ? <PositionTable positions={positions} /> : null}
      {messages.length ? (
        <Collapsible summary={`PharmCAT 说明（${messages.length}，英文）`} level={4}>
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
    <Collapsible summary={`逐个位点（共 ${positions.length} 个${notable.length ? `，${notable.length} 个不是可评估的参考碱基` : "，均为参考碱基"}）`} level={4}>
      <div className="table-wrap">
        <table className="table table-compact">
          <thead>
            <tr>
              <th scope="col">位点</th>
              <th scope="col">碱基</th>
              <th scope="col">状态</th>
              <th scope="col">定义的等位基因</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((p) => {
              const st = pgxPositionStatus(p.status);
              return (
                <tr key={`${p.chrom}-${p.pos}-${p.alt}`} className={st.kind === "unknown" ? "row-unknown" : ""}>
                  <td>
                    <SLink to={p.rsid ? `/variant?rsid=${p.rsid}` : `/variant?chrom=${p.chrom}&pos=${p.pos}&ref=${p.ref ?? ""}&alt=${(p.alt ?? "").split(",")[0]}`} className="mono">
                      {p.rsid ?? fmt.locus(p.chrom, p.pos)}
                    </SLink>
                    {p.rsid ? <div className="mono muted small">{fmt.locus(p.chrom, p.pos)}</div> : null}
                  </td>
                  <td className="mono small">
                    {p.ref}&gt;{p.alt}
                    {p.pharmcat_call ? <div className="muted">读到 {p.pharmcat_call}</div> : null}
                  </td>
                  <td>
                    <span className={`pos-status pos-${st.kind}`}>
                      {st.kind === "unknown" ? <Icon name="unknown" size={12} /> : null}
                      {st.label}
                    </span>
                  </td>
                  <td className="small">{p.defines_alleles?.join("、") || "—"}</td>
                </tr>
              );
            })}
            {!rows.length ? (
              <tr>
                <td colSpan={4} className="muted">
                  所有位点都已评估且为参考碱基。
                </td>
              </tr>
            ) : null}
          </tbody>
        </table>
      </div>
      {positions.length !== notable.length ? (
        <button type="button" className="link-btn" onClick={() => setAll(!all)} aria-expanded={all}>
          {all ? "只看非参考位点" : `显示全部 ${positions.length} 个位点`}
        </button>
      ) : null}
    </Collapsible>
  );
}

// ---------------------------------------------------------------- drugs

type DrugCat = "adjust" | "calc" | "missing" | "standard" | "none";

const CAT_INFO: Record<DrugCat, { title: string; sub: string; open: boolean }> = {
  adjust: {
    title: "建议调整用药或剂量",
    sub: "至少一个来源针对这个基因型给出了与常规不同的建议（减量、换药或额外监测）。“需调整”是本工具对 PharmCAT 结果的归纳。",
    open: true,
  },
  calc: { title: "需要按指南的剂量算法计算", sub: "指南没有给出单一建议，而是需要结合基因型和临床因素计算剂量（例如华法林）。", open: true },
  missing: {
    title: "相关基因未能判定，建议不完整",
    sub: "这些药物依赖的基因（如 CYP2D6、HLA-B、G6PD）没有结果。缺少建议不代表没有影响。",
    open: true,
  },
  standard: { title: "按常规用药", sub: "指南对这个基因型给出的是常规用法（或明确无需调整）。", open: false },
  none: { title: "这些来源对此基因型没有专门建议", sub: "通常意味着该基因型不在指南需要特别处理的范围内。", open: false },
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

  if (!drugs.length) return <Empty title="没有药物建议记录" />;

  return (
    <>
      <div className="toolbar">
        <label className="search-field">
          <Icon name="search" />
          <span className="sr-only">搜索药物或基因</span>
          <input type="search" value={q} onChange={(e) => setQ(e.target.value)} placeholder="搜索药物（英文名）或基因" />
        </label>
        <span className="muted">
          {filtered.length} / {groups.length} 种药物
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
          <p className="muted small">{c === "adjust" ? "在已判定的基因中，没有需要调整的药物（未能判定的基因见下方）。" : "无"}</p>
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
                  <span className="muted">（{list.length}）</span>
                </h3>
                <p className="section-sub">{info.sub}</p>
                {body}
              </>
            ) : (
              <Collapsible
                level={3}
                summary={
                  <>
                    {info.title} <span className="muted">（{list.length}）</span>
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
              <span className="mono strong">{gene}</span> 未能判定，涉及 {ds.length} 种药物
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
      <button type="button" className={`drug-pill cat-${g.cat}`} onClick={() => setOpen(true)} aria-expanded={false} title={`${g.genes.join(", ")} · ${g.rows.length} 个来源`}>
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
            收起
          </button>
        ) : null}
      </header>
      {g.uncalledGenes.length && g.cat !== "missing" ? (
        <p className="pgx-missing">
          <Icon name="unknown" size={14} /> 注意：{g.uncalledGenes.join("、")} 未能判定，下面的建议没有考虑它。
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
        <Collapsible summary={`其他来源（${secondary.length}）：${[...new Set(secondary.map((r) => (r.matched ? "常规" : "无专门建议")))].join("、")}`} level={4}>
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
            需调整
          </Pill>
        ) : r.matched && r.actionable === null ? (
          <Pill tone="uncertain">需计算</Pill>
        ) : r.matched ? (
          <Pill tone="neutral">常规</Pill>
        ) : missingGenes.length ? (
          <Pill tone="unknown">
            <Icon name="unknown" size={12} />
            基因未判定
          </Pill>
        ) : (
          <Pill tone="neutral">无专门建议</Pill>
        )}
        {r.url ? <ExtLink href={r.url}>ClinPGx</ExtLink> : null}
      </div>
      {r.phenotype || r.genotype ? (
        <div className="drug-src-gt small">
          {r.phenotype ? <span>{r.phenotype.split("; ").map((p) => p.replace(/: (.+)$/, (_m, v: string) => `：${phenoLabel(v) ?? v}`)).join("；")}</span> : null}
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
        <Collapsible summary="含义（原文）" level={4}>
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
          {open ? "收起" : "展开全文"}
        </button>
      ) : null}
    </div>
  );
}
