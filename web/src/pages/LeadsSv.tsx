// 大片段变化线索: the provider's structural-variant calls read against disease genes (lake table `sv_leads`,
// `genomemo candidates sv <id>`). Every row is a lead, never a diagnosis. A server without the endpoint, or any
// error from it, reads as "not run": the owner's server may be older than this page.
import { useEffect, useMemo, useRef, useState } from "react";
import { useLocation } from "react-router";
import { useApi } from "../api/client";
import type { SvLead, SvLeadsResponse } from "../api/types";
import { Icon } from "../components/Icon";
import { Term } from "../components/Term";
import { Collapsible, Empty, Loading, MoreList, NotGenerated, Pill } from "../components/ui";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import {
  moiLabel,
  moiList,
  SV_COPIES_LOST,
  SV_EFFECT,
  SV_EXCLUDED,
  SV_FREQ_BASIS,
  SV_MECHANISM,
  SV_NOT_ASSESSED,
  SV_PATTERN,
  SV_SUPPORT,
  SV_TIERS,
  SV_TYPE,
  svLeadReasonText,
  type SvTierInfo,
} from "../lib/labels";
import { SLink } from "../lib/sample";

const DETECTION = t(
  "短读长测序找大片段变化的能力有限：在公开基因组的验证中，可信的调用只找到了 300 个碱基到 1 万个碱基的真实缺失的大约三分之二，1 万个碱基以上的约三分之一，插入不到四成。",
  /* i18n: numbers differ (1 万 = 10,000) */
  "Short-read sequencing is limited at finding large changes: in a validation on public genomes, the confident calls found only about two-thirds of the real deletions of 300 to 10,000 bases, about one-third of those over 10,000 bases, and fewer than four in ten insertions.",
);

function sizeText(n: number | null | undefined): string {
  if (!n) return t("长度不明", "length unknown");
  if (n >= 1_000_000) return t(`约 ${(n / 1e6).toFixed(1)} Mb`, `about ${(n / 1e6).toFixed(1)} Mb`);
  if (n >= 10_000) return t(`约 ${Math.round(n / 1000)} kb`, `about ${Math.round(n / 1000)} kb`);
  if (n >= 1000) return t(`约 ${(n / 1000).toFixed(1)} kb`, `about ${(n / 1000).toFixed(1)} kb`);
  return `${fmt.int(n)} bp`;
}

function freqText(r: SvLead): string {
  if (r.freq_basis === "matched" && r.af_max !== null && r.af_max !== undefined) {
    const a = fmt.af(r.af_max);
    return a.text;
  }
  return r.freq_basis === "matched_without_frequency" ? t("有记录，无频率", "listed, no frequency") : t("两库都没有", "in neither database");
}

/** The pattern sentence to show: a second hit that lies inside the deletion has no phase question. */
function patternKey(pattern: string, reasons: string[] | null | undefined): string {
  const inside = (reasons ?? []).some((x) => x.startsWith("second_hit_inside_deletion"));
  return pattern === "two_hits_phase_unknown" && inside ? "two_hits_inside_deletion" : pattern;
}

function matches(r: SvLead, q: string): boolean {
  if (!q) return true;
  const hay = [...(r.genes ?? []), r.region, ...(r.diseases ?? []), `${r.chrom}:${r.start_pos}`, SV_TYPE[r.svtype]]
    .filter(Boolean)
    .join(" ")
    .toLowerCase();
  return q
    .toLowerCase()
    .split(/\s+/)
    .every((w) => hay.includes(w));
}

export function SvLeadsSection({ id, q }: { id: string; q: string }) {
  const { data, error, loading, reload } = useApi<SvLeadsResponse>(`/api/samples/${id}/sv_leads`);
  const byTier = useMemo(() => {
    const m = new Map<string, SvLead[]>();
    for (const r of data?.rows ?? []) {
      if (!matches(r, q.trim())) continue;
      const list = m.get(r.tier) ?? [];
      list.push(r);
      m.set(r.tier, list);
    }
    return m;
  }, [data, q]);

  return (
    <section className="sv-leads" id="sv" aria-labelledby="sv-h">
      <h2 className="section-title" id="sv-h">
        {t(
          <>
            大片段变化（<Term k="cnv">结构变异</Term>）
          </>,
          <>
            Large DNA changes (<Term k="cnv">structural variants</Term>)
          </>,
        )}
      </h2>
      <p className="r-note">
        {t(
          <>
            测序服务商另给的结构变异文件记录了大段 DNA 的缺失、重复和插入。这里只列出其中落在已知致病基因的编码序列上（或盖住一个已知剂量敏感区域的大部分）、在人群中不常见、检测比较可靠的变化，一个变化一条（列出它碰到的所有致病基因）。
            它们同样只是线索：要用于医疗决定，需要临床实验室用染色体微阵列（CMA）、MLPA 或长读长测序复核。
          </>,
          <>
            The structural-variant files that the sequencing provider supplies separately record deletions, duplications and
            insertions of large stretches of DNA. Listed here are only the changes among them that fall on the coding sequence of a
            known disease gene (or cover most of a known dosage-sensitive region), are uncommon in the population and were detected fairly reliably, one entry per change (listing
            every disease gene it touches). They too are only leads: before any use in a medical decision, a clinical laboratory
            needs to confirm them with a chromosomal microarray (CMA), MLPA or long-read sequencing.
          </>,
        )}
      </p>
      {loading ? <Loading rows={2} /> : null}
      {error || (data && !data.available) ? (
        <SvNotRun id={id} data={error ? undefined : data} onRecheck={reload} />
      ) : null}
      {data?.available && !error ? (
        <>
          <SvRules data={data} />
          {SV_TIERS.map((x) => (
            <SvTierSection key={x.id} tier={x} rows={byTier.get(x.id) ?? []} filtering={Boolean(q.trim())} />
          ))}
        </>
      ) : null}
    </section>
  );
}

function SvNotRun({ id, data, onRecheck }: { id: string; data: SvLeadsResponse | undefined; onRecheck: () => void }) {
  if (data && data.files_registered === false && !data.imported) {
    return (
      <Empty title={t("这个样本没有登记结构变异文件", "No structural-variant files are registered for this sample")} icon="unknown">
        <p>
          {t(
            <>
              data/samples.toml 里没有 sv_vcf / cnv_vcf，所以大片段的缺失和重复这里看不到。这不是“没有发现”。如果测序服务商提供了这类文件，登记后运行{" "}
              <code>uv run genomemo ingest sv {id}</code> 和 <code>uv run genomemo candidates sv {id}</code>。
            </>,
            <>
              data/samples.toml has no sv_vcf / cnv_vcf, so large deletions and duplications cannot be seen here. This is not
              “nothing found”. If the sequencing provider supplied such files, register them and run{" "}
              <code>uv run genomemo ingest sv {id}</code> and <code>uv run genomemo candidates sv {id}</code>.
            </>,
          )}
        </p>
      </Empty>
    );
  }
  const cmd = data?.imported
    ? `uv run genomemo candidates sv ${id}`
    : `uv run genomemo ingest sv ${id} && uv run genomemo candidates sv ${id}`;
  return <NotGenerated what={t("大片段变化线索", "Structural-variant leads")} command={cmd} onRecheck={onRecheck} />;
}

function SvRules({ data }: { data: SvLeadsResponse }) {
  const run = data.run;
  const excluded = run?.excluded ?? {};
  const total = run?.n_events ?? 0;
  return (
    <Collapsible
      summary={t(
        <>挑选与分级规则、每一步排除了多少{run?.version ? <span className="muted">（{run.version}）</span> : null}</>,
        <>Selection and level rules, and how many each step set aside{run?.version ? <span className="muted"> ({run.version})</span> : null}</>,
      )}
      className="rules"
    >
      <ul className="rules-list">
        <li>
          {t(
            <>
              <strong>只看可靠的调用：</strong>通过检测软件的过滤，300 个碱基以上、长度已知；1 万个碱基以上的缺失和重复要读段断点和测序深度两种方法都看到。
            </>,
            /* i18n: numbers differ (1 万 = 10,000) */
            <>
              <strong>Reliable calls only:</strong> passed the calling software's filters, 300 bases or more, with a known length;
              deletions and duplications of 10,000 bases or more must be seen by both methods, breakpoints in the reads and
              sequencing depth.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>只看致病基因：</strong>碰到 GenCC 中有确定疾病关联和遗传方式的基因的编码序列，或覆盖 ClinGen 列出的反复出现的缺失 / 重复区域的 70% 以上。
            </>,
            <>
              <strong>Disease genes only:</strong> touches the coding sequence of a gene with an established disease association and
              inheritance mode in GenCC, or covers 70% or more of a recurrent deletion / duplication region that ClinGen lists.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>罕见：</strong>取 gnomAD-SV 和 1000 Genomes 中匹配位点的最高频率（东亚人群样本足够时也算上）。按显性解读要 ≤ 0.01%，按隐性解读要 ≤ 5%（东亚常见的隐性致病缺失，如东南亚型 α-地中海贫血缺失，频率在 1%–2%）。
              两个数据库都没有的变化不当作罕见的证据：只有一种方法看到时降一级。
            </>,
            <>
              <strong>Rare:</strong> the highest frequency of the matching site in gnomAD-SV and 1000 Genomes is taken (the East
              Asian population counts too when it has enough samples). A dominant reading needs ≤ 0.01%, a recessive reading ≤ 5%
              (recessive disease-causing deletions that are common in East Asians, such as the Southeast Asian α-thalassaemia
              deletion, are at 1%–2%). A change found in neither database is not taken as evidence that it is rare: when only one
              method saw it, it goes down one level.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>重复：</strong>只解读整个基因的重复，而且只在 ClinGen 认为这个基因多一份会致病时；只重复了一部分的不解读（短读长看不出多出的一段插在哪里）。
            </>,
            <>
              <strong>Duplications:</strong> only duplications of a whole gene are read, and only when ClinGen considers an extra
              copy of that gene to cause disease; a duplication of only part of a gene is not read (short reads cannot show where
              the extra piece was inserted).
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>降级因素：</strong>不打乱读码或只缺基因末端、插入、紧挨着一个大小相近的常见变化、只有一种方法看到且把握不高或两端都在重复片段里、人群中有两份都缺失的人、基因有相似的假基因。
            </>,
            <>
              <strong>What lowers the level:</strong> the reading frame is not disrupted or only the end of the gene is missing; an
              insertion; lying right next to a common change of similar size; seen by only one method with low certainty, or with
              both ends inside repeated segments; people in the population who lack both copies; the gene has a similar pseudogene.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>交给专门分析的基因：</strong>CYP2D6、SMN1 / SMN2、GBA1、HBA1 / HBA2、CYP2A6、GSTM1、GSTT1、UGT2B17 由各自的读段分析回答，这里不重复解读。
            </>,
            <>
              <strong>Genes left to dedicated analyses:</strong> CYP2D6, SMN1 / SMN2, GBA1, HBA1 / HBA2, CYP2A6, GSTM1, GSTT1 and
              UGT2B17 are answered by their own analyses of the reads and are not read again here.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>看不到的：</strong>
              {DETECTION}倒位、易位、只存在于部分细胞的变化，以及剪接和调控序列上的影响，都不在评估范围内。
            </>,
            <>
              <strong>What cannot be seen:</strong> {DETECTION} Inversions, translocations, changes present in only some cells, and
              effects on splicing and regulatory sequence are all outside what was assessed.
            </>,
          )}
        </li>
      </ul>
      {run ? (
        <>
          <p className="note">
            {t(
              <>这个样本的文件中共有 {fmt.int(total)} 个变化（同一变化被两种方法同时报告的只算一次），按规则依次排除：</>,
              <>
                This sample's files hold {fmt.int(total)} {total === 1 ? "change" : "changes"} in total (a change that both methods
                report counts once), set aside rule by rule:
              </>,
            )}
          </p>
          <div className="table-wrap">
            <table className="table table-compact">
              <thead>
                <tr>
                  <th>{t("排除原因（按规则顺序）", "Reason set aside (in rule order)")}</th>
                  <th>{t("个数", "Count")}</th>
                </tr>
              </thead>
              <tbody>
                {Object.entries(excluded).map(([k, n]) => (
                  <tr key={k}>
                    <td>{SV_EXCLUDED[k] ?? k}</td>
                    <td className="num">{fmt.int(n)}</td>
                  </tr>
                ))}
                <tr>
                  <td>
                    <strong>{t("留下的线索", "Leads left")}</strong>
                  </td>
                  <td className="num">
                    <strong>{fmt.int(run.n_rows ?? data.rows.length)}</strong>
                  </td>
                </tr>
              </tbody>
            </table>
          </div>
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

function SvTierSection({ tier, rows, filtering }: { tier: SvTierInfo; rows: SvLead[]; filtering: boolean }) {
  const location = useLocation();
  const anchor = `sv-${tier.id}`;
  const [open, setOpen] = useState(!tier.collapsed);
  const ref = useRef<HTMLElement>(null);
  useEffect(() => {
    if (location.hash === `#${anchor}`) {
      setOpen(true);
      requestAnimationFrame(() => ref.current?.scrollIntoView({ block: "start" }));
    }
  }, [location.hash, anchor]);
  const shown = open || (filtering && rows.length > 0);
  return (
    <section className={`tier-section tier-${tier.id}`} id={anchor} ref={ref} aria-labelledby={`${anchor}-h`}>
      <h3 className="tier-head" id={`${anchor}-h`}>
        <button type="button" aria-expanded={shown} onClick={() => setOpen(!shown)} className="tier-toggle">
          <Icon name="chevron" className="chev" />
          <span className="tier-icon">
            <Icon name={tier.id} size={20} />
          </span>
          <span className="tier-title">{tier.label}</span>
          <span className="tier-count">{rows.length ? t(`${rows.length} 项`, `${rows.length} ${rows.length === 1 ? "item" : "items"}`) : t("未发现", "None found")}</span>
        </button>
      </h3>
      <p className="tier-intro">{tier.intro}</p>
      {shown ? (
        rows.length ? (
          <div className="finding-list">
            {rows.map((r) => (
              <SvCard key={r.sv_id} r={r} />
            ))}
          </div>
        ) : (
          <Empty title={filtering ? t("没有符合筛选条件的条目", "No entries match the filter") : t("在能评估的范围内未发现此类线索", "Nothing of this kind found in what could be assessed")}>
            {/* the detection rates once, under the first tier, not repeated in every empty tier */}
            {filtering ? null : tier.id === "lead" ? (
              <p>{t(<>这不等于没有：{DETECTION}</>, <>This does not mean there are none: {DETECTION}</>)}</p>
            ) : (
              <p>{t("这不等于没有，见上面一类的说明。", "This does not mean there are none; see the note under the level above.")}</p>
            )}
          </Empty>
        )
      ) : null}
    </section>
  );
}

function SvCard({ r }: { r: SvLead }) {
  const genes = r.genes ?? [];
  const mois = moiList(r.moi);
  const reasons = r.reasons ?? [];
  const isRegion = r.pattern === "region_deletion" || r.pattern === "region_duplication";
  const others = (r.gene_calls ?? []).filter((g) => g.gene !== r.gene);
  return (
    <article className={`finding tier-${r.tier}`}>
      <header className="finding-head">
        <div className="finding-title">
          {isRegion ? (
            <span className="gene-sym">{r.region}</span>
          ) : r.gene ? (
            <SLink className="gene-sym" to={`/gene/${encodeURIComponent(r.gene)}`}>
              {r.gene}
            </SLink>
          ) : (
            <span className="gene-sym muted">{t("无基因注释", "No gene annotation")}</span>
          )}
          <span className="csq">
            {SV_TYPE[r.svtype] ?? r.svtype} · {sizeText(r.svlen)}
          </span>
          {genes.length > 1 ? <span className="muted small">{t(<>共波及 {genes.length} 个致病基因</>, <>Touches {genes.length} disease genes</>)}</span> : null}
        </div>
        <Pill tone="neutral">{SV_TYPE[r.svtype] ?? r.svtype}</Pill>
      </header>

      <div className="finding-conds">
        <span className="label">{t("相关疾病（GenCC）", "Related diseases (GenCC)")}</span>
        {(r.diseases ?? []).length ? <MoreList items={r.diseases ?? []} max={3} /> : <span className="muted">{isRegion ? t("见 ClinGen 区域说明", "See the ClinGen region description") : t("未注明", "Not stated")}</span>}
      </div>

      <div className="finding-grid">
        <div className="fcell">
          <div className="label">{t("影响", "Effect")}</div>
          <div className="fcell-main">
            {t(
              <>
                {r.svtype === "DUP" ? "多了一份" : SV_COPIES_LOST[r.copies_lost ?? ""] ?? "—"}：{SV_EFFECT[r.effect ?? ""] ?? r.effect ?? "—"}
              </>,
              <>
                {r.svtype === "DUP" ? "One extra copy" : SV_COPIES_LOST[r.copies_lost ?? ""] ?? "—"}: {SV_EFFECT[r.effect ?? ""] ?? r.effect ?? "—"}
              </>,
            )}
          </div>
          {r.pattern && SV_PATTERN[r.pattern] ? <p className="fcell-note">{SV_PATTERN[patternKey(r.pattern, r.reasons)]}</p> : null}
        </div>
        <div className="fcell">
          <div className="label">{t("遗传方式与致病机制", "Inheritance and mechanism")}</div>
          <div className="fcell-main">
            {mois.length ? (
              mois.map(moiLabel).join(t("、", ", "))
            ) : isRegion ? (
              t("ClinGen 剂量敏感区域", "ClinGen dosage-sensitive region")
            ) : (
              <span className="unknown-text">{t("没有策展的遗传方式", "No curated inheritance mode")}</span>
            )}
          </div>
          {r.mechanism ? <p className="fcell-note">{SV_MECHANISM[r.mechanism] ?? r.mechanism}</p> : null}
        </div>
        <div className="fcell">
          <div className="label">
            {t(<Term k="frequency">人群频率</Term>, <Term k="frequency">Population frequency</Term>)}
          </div>
          <div className="fcell-main">{freqText(r)}</div>
          <p className="fcell-note">{SV_FREQ_BASIS[r.freq_basis ?? ""] ?? r.freq_basis}</p>
        </div>
        <div className="fcell">
          <div className="label">{t("检测", "Detection")}</div>
          <div className="fcell-main">{SV_SUPPORT[r.support ?? ""] ?? r.support ?? "—"}</div>
          <p className="fcell-note">GQ {r.gq ?? "—"}</p>
        </div>
      </div>

      <div className="finding-block">
        <div className="label">{t("为什么在这一级", "Why it is at this level")}</div>
        {reasons.length ? (
          <ul className="reasons">
            {reasons.map((x, i) => (
              <li key={i} title={x}>
                {svLeadReasonText(x)}
              </li>
            ))}
          </ul>
        ) : (
          <p className="muted">{t("没有减弱或加强可信度的额外因素。", "No further factor weakens or strengthens the confidence.")}</p>
        )}
      </div>

      {others.length ? (
        <div className="finding-block">
          <div className="label">{t("同一个变化还碰到的致病基因", "Other disease genes the same change touches")}</div>
          <ul className="reasons">
            {others.map((g) => (
              <li key={g.gene}>
                {t(
                  <>
                    <span className="mono">{g.gene}</span>：{SV_EFFECT[g.effect ?? ""] ?? g.effect}；{SV_PATTERN[patternKey(g.pattern ?? "", g.reasons)] ?? g.pattern}
                  </>,
                  <>
                    <span className="mono">{g.gene}</span>: {SV_EFFECT[g.effect ?? ""] ?? g.effect}; {SV_PATTERN[patternKey(g.pattern ?? "", g.reasons)] ?? g.pattern}
                  </>,
                )}
              </li>
            ))}
          </ul>
        </div>
      ) : null}

      <Collapsible summary={t("技术细节与没有评估的方面", "Technical details and what was not assessed")} className="lead-tech" level={4}>
        <dl className="kv-tight">
          <dt>{t("位置（GRCh38）", "Position (GRCh38)")}</dt>
          <dd className="mono">
            {r.chrom}:{fmt.int(r.start_pos)}-{fmt.int(r.end_pos)}
          </dd>
          <dt>{t("文件中的写法", "As written in the file")}</dt>
          <dd className="mono small">
            {r.sv_id} · {r.zygosity ?? "—"}
            {r.copy_number !== null && r.copy_number !== undefined ? t(` · 拷贝数 ${r.copy_number}`, ` · copy number ${r.copy_number}`) : ""}
          </dd>
          <dt>{t("外显子", "Exons")}</dt>
          <dd>
            {(r.exons_hit ?? []).length && r.n_exons
              ? t(`第 ${(r.exons_hit ?? []).join("、")} / ${r.n_exons} 个`, `${(r.exons_hit ?? []).join(", ")} of ${r.n_exons}`)
              : "—"}
          </dd>
          <dt>{t("ClinGen 剂量评分", "ClinGen dosage scores")}</dt>
          <dd>
            {t(
              <>
                单倍剂量不足 {r.hi_score ?? "未评估"} · 三倍剂量敏感 {r.ts_score ?? "未评估"} · LOEUF {fmt.fixed(r.loeuf)}
              </>,
              <>
                Haploinsufficiency {r.hi_score ?? "not evaluated"} · Triplosensitivity {r.ts_score ?? "not evaluated"} · LOEUF{" "}
                {fmt.fixed(r.loeuf)}
              </>,
            )}
          </dd>
          <dt>{t("人群数据库", "Population databases")}</dt>
          <dd className="small">
            {t(
              <>
                gnomAD-SV：{r.gnomad_match ?? "—"}
                {r.gnomad_af_max !== null && r.gnomad_af_max !== undefined ? `，${fmt.af(r.gnomad_af_max).text}` : ""}
                {r.gnomad_af_eas !== null && r.gnomad_af_eas !== undefined ? `（东亚 ${fmt.af(r.gnomad_af_eas).text}）` : ""} · 1000 Genomes：
                {r.kg_match ?? "—"}
                {r.kg_af_max !== null && r.kg_af_max !== undefined ? `，${fmt.af(r.kg_af_max).text}` : ""}
              </>,
              <>
                gnomAD-SV: {r.gnomad_match ?? "—"}
                {r.gnomad_af_max !== null && r.gnomad_af_max !== undefined ? `, ${fmt.af(r.gnomad_af_max).text}` : ""}
                {r.gnomad_af_eas !== null && r.gnomad_af_eas !== undefined ? ` (East Asian ${fmt.af(r.gnomad_af_eas).text})` : ""} · 1000
                Genomes: {r.kg_match ?? "—"}
                {r.kg_af_max !== null && r.kg_af_max !== undefined ? `, ${fmt.af(r.kg_af_max).text}` : ""}
              </>,
            )}
          </dd>
          {(r.inside_deletion ?? []).length ? (
            <>
              <dt>{t("缺失范围内写成两份的小变异", "Small variants inside the deletion written as two copies")}</dt>
              <dd className="mono small">{(r.inside_deletion ?? []).join(t("、", ", "))}</dd>
            </>
          ) : null}
          <dt>{t("没有评估", "Not assessed")}</dt>
          <dd>{(r.not_assessed ?? []).map((k) => SV_NOT_ASSESSED[k] ?? k).join(t("；", "; ")) || "—"}</dd>
        </dl>
      </Collapsible>
    </article>
  );
}
