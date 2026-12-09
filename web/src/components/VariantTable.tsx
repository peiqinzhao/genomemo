import type { GeneVariant } from "../api/types";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import { aaShort, csqLabel, impactLabel, ZYGOSITY_SHORT } from "../lib/labels";
import { SLink } from "../lib/sample";
import { Icon } from "./Icon";
import { AfValue, GenotypeGlyph, SigBadge, VariantLinks } from "./ui";

/** Carried variants with consequence, ClinVar status, frequency and call quality. */
export function VariantTable({ rows, showGene = false }: { rows: GeneVariant[]; showGene?: boolean }) {
  const hasFreq = rows.some((r) => "af_gnomad" in r);
  return (
    <div className="table-wrap">
      <table className="table">
        <thead>
          <tr>
            <th scope="col">{t("位置与变化", "Position and change")}</th>
            {showGene ? <th scope="col">{t("基因", "Gene")}</th> : null}
            <th scope="col">{t("后果", "Consequence")}</th>
            <th scope="col">{t("合子", "Zygosity")}</th>
            <th scope="col">ClinVar</th>
            {hasFreq ? <th scope="col">{t("频率（gnomAD）", "Frequency (gnomAD)")}</th> : null}
            <th scope="col">{t("质量", "Quality")}</th>
            <th scope="col">{t("链接", "Links")}</th>
          </tr>
        </thead>
        <tbody>
          {rows.map((v) => {
            const lowQ = (v.filter && v.filter !== "PASS") || (v.gq ?? 99) < 20 || (v.dp ?? 99) < 10 || v.in_callable === false;
            return (
              <tr key={`${v.chrom}-${v.pos}-${v.ref}-${v.alt}-${v.transcript_id ?? ""}`}>
                <td>
                  <SLink to={`/variant?chrom=${v.chrom}&pos=${v.pos}&ref=${v.ref}&alt=${v.alt}`} className="mono">
                    {fmt.variantLabel(v)}
                  </SLink>
                  {v.rsid ? <div className="mono muted small">{v.rsid}</div> : null}
                </td>
                {showGene ? (
                  <td>
                    {v.gene ? (
                      <SLink to={`/gene/${encodeURIComponent(String(v.gene))}`} className="mono strong">
                        {String(v.gene)}
                      </SLink>
                    ) : (
                      "—"
                    )}
                  </td>
                ) : null}
                <td>
                  <div>{csqLabel(v.consequence)}</div>
                  <div className="small muted">
                    {v.impact ? <span className={`impact-dot impact-${v.impact}`}>{t(<>{impactLabel(v.impact)}影响</>, <>{impactLabel(v.impact)} impact</>)}</span> : null}
                    {aaShort(v.aa_change) ? (
                      <span className="mono" title={v.aa_change ?? undefined}>
                        {" "}
                        {aaShort(v.aa_change)}
                      </span>
                    ) : null}
                  </div>
                </td>
                <td>
                  <span className="nowrap">
                    <GenotypeGlyph status={v.zygosity} /> {ZYGOSITY_SHORT[v.zygosity] ?? v.zygosity}
                  </span>
                  {v.opposite_deletion ? (
                    <div className="muted small">
                      {t(
                        <>一份：另一条染色体上这一段缺失（{v.opposite_deletion}，从原始读段推断），变异列表里写成了纯合</>,
                        <>
                          One copy: this stretch is deleted on the other chromosome ({v.opposite_deletion}, inferred from the raw
                          reads); the variant list (VCF) wrote it as homozygous
                        </>,
                      )}
                    </div>
                  ) : null}
                </td>
                <td>
                  <SigBadge sig={v.clinvar_sig} stars={v.clinvar_stars} />
                </td>
                {hasFreq ? (
                  <td>
                    <AfValue value={v.af_gnomad} />
                    {v.af_gnomad_eas !== null && v.af_gnomad_eas !== undefined ? (
                      <div className="small muted">
                        {t("东亚", "East Asian")} <AfValue value={v.af_gnomad_eas} />
                      </div>
                    ) : null}
                  </td>
                ) : null}
                <td className={lowQ ? "q-bad small" : "small muted"}>
                  {lowQ ? <Icon name="unknown" size={12} /> : null} GQ {v.gq ?? "—"} · DP {v.dp ?? "—"}
                  {v.filter && v.filter !== "PASS" ? ` · ${v.filter}` : ""}
                  {v.in_callable === false ? t(" · 区域外", " · outside the callable regions") : ""}
                </td>
                <td>
                  <VariantLinks v={v} />
                </td>
              </tr>
            );
          })}
        </tbody>
      </table>
    </div>
  );
}
