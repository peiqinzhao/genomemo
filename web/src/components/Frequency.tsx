import * as fmt from "../lib/format";

// Renders a row of the `freq` lake table (gnomAD + WBBC). NULL there means "absent from that
// source", which is evidence of rarity only where the source had coverage.

const ROWS: { label: string; af: string; an?: string; hom?: string; filter?: string }[] = [
  { label: "gnomAD 全体", af: "af", an: "an", hom: "nhomalt" },
  { label: "gnomAD 东亚", af: "af_eas", an: "an_eas", hom: "nhomalt_eas" },
  { label: "gnomAD 外显子", af: "af_exomes", filter: "filter_exomes" },
  { label: "gnomAD 基因组", af: "af_genomes", filter: "filter_genomes" },
  { label: "WBBC 中国汉族", af: "af_wbbc", an: "an_wbbc", hom: "nhomalt_wbbc" },
  { label: "WBBC 北方", af: "af_wbbc_north" },
  { label: "WBBC 中部", af: "af_wbbc_central" },
  { label: "WBBC 南方", af: "af_wbbc_south" },
  { label: "WBBC 岭南", af: "af_wbbc_lingnan" },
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
            <th scope="col">来源</th>
            <th scope="col">等位基因频率</th>
            <th scope="col" className="num">
              检测的染色体数
            </th>
            <th scope="col" className="num">
              纯合人数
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
                    <span className="muted">未收录</span>
                  ) : (
                    <>
                      <span className="mono">{af === 0 ? "0" : a.text}</span>
                      {a.hint && af > 0 ? <span className="muted small"> {a.hint}</span> : null}
                      {an !== null && an < 2000 ? <span className="unknown-text small">（样本少，估计不稳定）</span> : null}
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
              <td className="mono">{num(freq[k]) === null ? "未收录" : fmt.af(num(freq[k])).text}</td>
              <td className="num">—</td>
              <td className="num">—</td>
            </tr>
          ))}
        </tbody>
      </table>
      <p className="note">“未收录”表示该来源中没有这个等位基因：可能确实罕见，也可能该位置未被覆盖。</p>
    </div>
  );
}
