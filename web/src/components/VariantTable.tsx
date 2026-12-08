import type { GeneVariant } from "../api/types";
import * as fmt from "../lib/format";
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
            <th scope="col">位置与变化</th>
            {showGene ? <th scope="col">基因</th> : null}
            <th scope="col">后果</th>
            <th scope="col">合子</th>
            <th scope="col">ClinVar</th>
            {hasFreq ? <th scope="col">频率（gnomAD）</th> : null}
            <th scope="col">质量</th>
            <th scope="col">链接</th>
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
                    {v.impact ? <span className={`impact-dot impact-${v.impact}`}>{impactLabel(v.impact)}影响</span> : null}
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
                      一份：另一条染色体上这一段缺失（{v.opposite_deletion}，从原始读段推断），变异列表里写成了纯合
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
                        东亚 <AfValue value={v.af_gnomad_eas} />
                      </div>
                    ) : null}
                  </td>
                ) : null}
                <td className={lowQ ? "q-bad small" : "small muted"}>
                  {lowQ ? <Icon name="unknown" size={12} /> : null} GQ {v.gq ?? "—"} · DP {v.dp ?? "—"}
                  {v.filter && v.filter !== "PASS" ? ` · ${v.filter}` : ""}
                  {v.in_callable === false ? " · 区域外" : ""}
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
