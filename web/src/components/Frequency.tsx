import * as fmt from "../lib/format";
import { t } from "../lib/i18n";

// Renders a row of the `freq` lake table (gnomAD + WBBC). NULL there means "absent from that
// source", which is evidence of rarity only where the source had coverage.

const ROWS: { label: string; af: string; an?: string; hom?: string; filter?: string }[] = [
  { label: t("gnomAD 全体", "gnomAD overall"), af: "af", an: "an", hom: "nhomalt" },
  { label: t("gnomAD 东亚", "gnomAD East Asian"), af: "af_eas", an: "an_eas", hom: "nhomalt_eas" },
  { label: t("gnomAD 外显子", "gnomAD exomes"), af: "af_exomes", filter: "filter_exomes" },
  { label: t("gnomAD 基因组", "gnomAD genomes"), af: "af_genomes", filter: "filter_genomes" },
  { label: t("WBBC 中国汉族", "WBBC Han Chinese"), af: "af_wbbc", an: "an_wbbc", hom: "nhomalt_wbbc" },
  { label: t("WBBC 北方", "WBBC North"), af: "af_wbbc_north" },
  { label: t("WBBC 中部", "WBBC Central"), af: "af_wbbc_central" },
  { label: t("WBBC 南方", "WBBC South"), af: "af_wbbc_south" },
  { label: t("WBBC 岭南", "WBBC Lingnan"), af: "af_wbbc_lingnan" },
];

function num(v: unknown): number | null {
  return typeof v === "number" && Number.isFinite(v) ? v : null;
}

export function FrequencyTable({ freq }: { freq: Record<string, unknown> }) {
  const used = new Set<string>();
  const rows = ROWS.filter((r) => r.af in freq).map((r) => {
    [r.af, r.an, r.hom, r.filter].forEach((k) => k && used.add(k));
    return r;
  });
  const extra = Object.keys(freq).filter((k) => !used.has(k) && /^af/.test(k));
  return (
    <div className="table-wrap">
      <table className="table table-compact">
        <thead>
          <tr>
            <th scope="col">{t("来源", "Source")}</th>
            <th scope="col">{t("等位基因频率", "Allele frequency")}</th>
            <th scope="col" className="num">
              {t("检测的染色体数", "Chromosomes tested")}
            </th>
            <th scope="col" className="num">
              {t("纯合人数", "Homozygous people")}
            </th>
          </tr>
        </thead>
        <tbody>
          {rows.map((r) => {
            const af = num(freq[r.af]);
            const an = r.an ? num(freq[r.an]) : null;
            const filter = r.filter ? freq[r.filter] : null;
            const a = fmt.af(af);
            return (
              <tr key={r.af} className={af === null ? "row-unknown" : ""}>
                <td>{r.label}</td>
                <td>
                  {af === null ? (
                    <span className="muted">{t("未收录", "Not listed")}</span>
                  ) : (
                    <>
                      <span className="mono">{af === 0 ? "0" : a.text}</span>
                      {a.hint && af > 0 ? <span className="muted small"> {a.hint}</span> : null}
                      {an !== null && an < 2000 ? <span className="unknown-text small">{t("（样本少，估计不稳定）", " (few samples, noisy estimate)")}</span> : null}
                    </>
                  )}
                  {typeof filter === "string" && filter && filter !== "PASS" ? <span className="q-bad small"> FILTER {filter}</span> : null}
                </td>
                <td className="num">{r.an ? fmt.int(an) : "—"}</td>
                <td className="num">{r.hom ? fmt.int(num(freq[r.hom])) : "—"}</td>
              </tr>
            );
          })}
          {extra.map((k) => (
            <tr key={k}>
              <td className="mono">{k}</td>
              <td className="mono">{num(freq[k]) === null ? t("未收录", "Not listed") : fmt.af(num(freq[k])).text}</td>
              <td className="num">—</td>
              <td className="num">—</td>
            </tr>
          ))}
        </tbody>
      </table>
      <p className="note">
        {t(
          "“未收录”表示该来源中没有这个等位基因：可能确实罕见，也可能该位置未被覆盖。",
          '"Not listed" means this source does not have the allele: it may truly be rare, or the position may not be covered.',
        )}
      </p>
    </div>
  );
}
