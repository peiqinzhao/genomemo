// 多基因评分: published polygenic scores placed among matched reference people (lake table `prs`,
// `genomemo prs run <id>`). The sentences come from the backend (prs.plain.prs_plain), so this page and the
// report say the same thing; this file lays them out and draws the figures. Every placed score is a
// hint; a score that could not be placed is drawn hatched with "?" and never reads as average.
import { useEffect, useId, useMemo, useRef, useState, type PointerEvent, type ReactNode, type RefObject } from "react";
import { useApi } from "../api/client";
import type { PrsResponse, PrsScore } from "../api/types";
import { Icon } from "../components/Icon";
import { Marked } from "../components/Term";
import { Collapsible, ErrorState, ExtLink, Loading, NotGenerated, PageHeader, Section } from "../components/ui";
import * as fmt from "../lib/format";
import { ANCESTRY_POP_ORDER, ANCESTRY_POPS, PRS_EVIDENCE, PRS_MATCH, PRS_METRIC, PRS_STATUS, prsLimits } from "../lib/labels";
import { useSample } from "../lib/sample";
import { ConfidenceChip } from "./Report";

// ---------------------------------------------------------------- small helpers

function useWidth<T extends HTMLElement>(): [RefObject<T | null>, number] {
  const ref = useRef<T>(null);
  const [width, setWidth] = useState(0);
  useEffect(() => {
    const el = ref.current;
    if (!el) return;
    const measure = () => setWidth(Math.round(el.getBoundingClientRect().width));
    measure();
    const ro = new ResizeObserver(measure);
    ro.observe(el);
    return () => ro.disconnect();
  }, []);
  return [ref, width];
}

/** Deterministic pseudo-random number in [0, 1) from an index: stable jitter. */
function hash01(i: number, salt = 0): number {
  let h = Math.imul(i + 1 + salt * 7919, 2654435761) >>> 0;
  h ^= h >>> 15;
  h = Math.imul(h, 2246822519) >>> 0;
  h ^= h >>> 13;
  return (h >>> 0) / 4294967296;
}

function pointer(e: PointerEvent<SVGSVGElement>): [number, number] {
  const box = e.currentTarget.getBoundingClientRect();
  return [e.clientX - box.left, e.clientY - box.top];
}

function signed(v: number, digits = 2): string {
  return `${v > 0 ? "+" : v < 0 ? "−" : ""}${Math.abs(v).toFixed(digits)}`;
}

function pctRank(p: number): string {
  if (p >= 99.95) return "高于全部参考者";
  if (p <= 0.05) return "低于全部参考者";
  if (p > 99) return "最高的 1% 里";
  if (p < 1) return "最低的 1% 里";
  return `第 ${Math.round(p)} 百分位`;
}

/** Percentile for a table cell: one decimal at the ends, where rounding would print 0 or 100. */
function pctCell(p: number): string {
  return p < 1 || p > 99 ? p.toFixed(1) : String(Math.round(p));
}

function shortName(s: PrsScore): string {
  return s.trait_zh.split("（")[0];
}

/** Hatching for "cannot tell", the SVG twin of the CSS --hatch used elsewhere. */
function Hatch({ id }: { id: string }) {
  return (
    <defs>
      <pattern id={id} width="8" height="8" patternUnits="userSpaceOnUse" patternTransform="rotate(135)">
        <rect className="prs-hatch-a" width="8" height="8" />
        <rect className="prs-hatch-b" width="4" height="8" />
      </pattern>
    </defs>
  );
}

interface Tip {
  x: number;
  y: number;
  body: ReactNode;
}

function TipBox({ tip, width }: { tip: Tip | null; width: number }) {
  if (!tip) return null;
  const left = tip.x > width / 2;
  return (
    <div
      className="anc-tip"
      role="status"
      style={left ? { right: Math.max(0, width - tip.x + 12), top: Math.max(0, tip.y - 14) } : { left: tip.x + 12, top: Math.max(0, tip.y - 14) }}
    >
      {tip.body}
    </div>
  );
}

/** A reference population's mark, as on the 祖源 page: colour and shape together. */
function PopMark({ pop, x, y, r = 4 }: { pop: string; x: number; y: number; r?: number }) {
  const info = ANCESTRY_POPS[pop];
  const cls = `anc-mark anc-slot-${info?.slot ?? 0}`;
  if (info?.shape === "triangle") {
    const h = r * 1.3;
    return <path className={cls} d={`M${x} ${y - h}L${x + h * 0.95} ${y + h * 0.7}L${x - h * 0.95} ${y + h * 0.7}Z`} />;
  }
  return <circle className={cls} cx={x} cy={y} r={r} />;
}

function PopKey({ pop }: { pop: string }) {
  return (
    <svg className="anc-key" width="14" height="14" viewBox="0 0 14 14" aria-hidden>
      <PopMark pop={pop} x={7} y={7} r={4} />
    </svg>
  );
}

// ---------------------------------------------------------------- 1. where the sample sits

const Z_MAX = 3.5;

function Strips({ a, sampleId }: { a: PrsResponse; sampleId: string }) {
  const [ref, width] = useWidth<HTMLDivElement>();
  const [hover, setHover] = useState<{ row: number; dot: number } | null>(null);
  const hatch = useId().replace(/[^a-zA-Z0-9_-]/g, "");
  const rows = (a.scores ?? []).filter((s) => s.status !== "not_applicable");
  const pops = a.reference_populations ?? [];

  const W = Math.max(300, width);
  const gutter = W < 520 ? 74 : 112;
  const padR = 16;
  const top = 8;
  const rowH = 52;
  const bottom = top + rowH * rows.length;
  const H = bottom + 40;
  const X = (z: number) => gutter + ((Math.max(-Z_MAX, Math.min(Z_MAX, z)) + Z_MAX) / (2 * Z_MAX)) * (W - gutter - padR);
  const rowMid = (k: number) => top + rowH * k + rowH / 2 + 4;

  const dots = useMemo(
    () =>
      rows.map((s, k) =>
        (s.ref_z ?? []).map((z, i) => ({ i, z, pop: pops[i], x: X(z), y: rowMid(k) + (hash01(i, k + 1) - 0.5) * 22 })),
      ),
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [a, W],
  );

  const onMove = (e: PointerEvent<SVGSVGElement>) => {
    const [px, py] = pointer(e);
    const k = Math.floor((py - top) / rowH);
    if (k < 0 || k >= rows.length) return setHover(null);
    const s = rows[k];
    if (!s.result) return setHover({ row: k, dot: -2 });
    if (Math.abs(X(s.result.z) - px) < 10) return setHover({ row: k, dot: -1 });
    let best = -1;
    let bestD = 12 * 12;
    dots[k].forEach((d, j) => {
      const dist = (d.x - px) ** 2 + (d.y - py) ** 2;
      if (dist < bestD) {
        bestD = dist;
        best = j;
      }
    });
    setHover(best >= 0 ? { row: k, dot: best } : null);
  };

  let tip: Tip | null = null;
  if (hover) {
    const s = rows[hover.row];
    const y = rowMid(hover.row) - 14;
    if (hover.dot === -2) {
      tip = { x: gutter + 40, y, body: (<><strong>无法判断</strong>：{PRS_STATUS[s.status]?.text ?? s.status}</>) }; // prettier-ignore
    } else if (hover.dot === -1 && s.result) {
      tip = {
        x: X(s.result.z),
        y,
        body: (
          <>
            <strong>{sampleId}</strong> {shortName(s)}评分 · {pctRank(s.result.percentile)} · 校正后 z {signed(s.result.z)}
          </>
        ),
      };
    } else if (hover.dot >= 0) {
      const d = dots[hover.row][hover.dot];
      tip = {
        x: d.x,
        y: d.y,
        body: (
          <>
            一位参考者（{ANCESTRY_POPS[d.pop]?.full ?? d.pop}） · z <strong>{signed(d.z)}</strong>
          </>
        ),
      };
    }
  }
  const hd = hover && hover.dot >= 0 ? dots[hover.row][hover.dot] : null;
  const ticks = [-3, -2, -1, 0, 1, 2, 3];

  return (
    <div className="anc-plot prs-plot" ref={ref}>
      {width ? (
        <svg
          width={W}
          height={H}
          role="img"
          aria-label={`${sampleId} 的各项多基因评分在 ${a.reference?.n ?? ""} 位参考者中的位置。数值见下方表格。`}
          onPointerMove={onMove}
          onPointerLeave={() => setHover(null)}
        >
          <Hatch id={hatch} />
          {ticks.map((t) => (
            <line key={t} className={t === 0 ? "prs-grid prs-grid-0" : "prs-grid"} x1={X(t)} x2={X(t)} y1={top} y2={bottom} />
          ))}
          {rows.map((s, k) => (
            <g key={s.key}>
              <text className="anc-row-label" x={gutter - 10} y={rowMid(k) + 4} textAnchor="end">
                {shortName(s)}
              </text>
              {k > 0 ? <line className="prs-row-rule" x1={gutter} x2={W - padR} y1={top + rowH * k} y2={top + rowH * k} /> : null}
              {s.result ? null : (
                <g>
                  <rect className="prs-unknown" style={{ fill: `url(#${hatch})` }} x={gutter + 2} y={rowMid(k) - 15} width={W - gutter - padR - 4} height={30} rx={4} />
                  <text className="prs-unknown-text" x={gutter + 14} y={rowMid(k) + 4}>
                    ? 无法判断 · {PRS_STATUS[s.status]?.text ?? s.status}
                  </text>
                </g>
              )}
            </g>
          ))}
          {dots.map((row, k) => row.map((d) => <circle key={`${k}-${d.i}`} className="prs-dot" cx={d.x} cy={d.y} r={2.6} />))}
          {hd ? <circle className="anc-hover" cx={hd.x} cy={hd.y} r={6} /> : null}
          {rows.map((s, k) => {
            if (!s.result) return null;
            const x = X(s.result.z);
            const right = x < W - 120;
            return (
              <g key={s.key}>
                <line className="anc-me-line" x1={x} x2={x} y1={rowMid(k) - 18} y2={rowMid(k) + 18} />
                <circle className="anc-me" cx={x} cy={rowMid(k)} r={5.5} />
                {hover?.row === k && hover.dot === -1 ? <circle className="anc-hover" cx={x} cy={rowMid(k)} r={10} /> : null}
                <text className="anc-label" x={x + (right ? 9 : -9)} y={rowMid(k) - 9} textAnchor={right ? "start" : "end"}>
                  {pctRank(s.result.percentile)}
                </text>
              </g>
            );
          })}
          <line className="anc-axis" x1={gutter} x2={W - padR} y1={bottom} y2={bottom} />
          {ticks.map((t) => (
            <text key={t} className="anc-axis-text prs-tick" x={X(t)} y={bottom + 15} textAnchor="middle">
              {t === 0 ? "0" : signed(t, 0)}
            </text>
          ))}
          <text className="anc-axis-text" x={gutter} y={H - 6}>
            ← 评分较低
          </text>
          <text className="anc-axis-text" x={(gutter + W - padR) / 2} y={H - 6} textAnchor="middle">
            {W < 520 ? "标准差" : "与参考人群中间值相差几个标准差（校正后）"}
          </text>
          <text className="anc-axis-text" x={W - padR} y={H - 6} textAnchor="end">
            评分较高 →
          </text>
        </svg>
      ) : null}
      <TipBox tip={tip} width={W} />
    </div>
  );
}

function StripLegend({ sampleId, n }: { sampleId: string; n: number | null | undefined }) {
  const hatch = useId().replace(/[^a-zA-Z0-9_-]/g, "");
  return (
    <div className="legend anc-legend">
      <span className="legend-item">
        <svg className="anc-key" width="14" height="14" viewBox="0 0 14 14" aria-hidden>
          <circle className="anc-me" cx="7" cy="7" r="5" />
        </svg>
        <strong>{sampleId}</strong>
        <span className="legend-val">这份基因组</span>
      </span>
      <span className="legend-item">
        <svg className="anc-key" width="14" height="14" viewBox="0 0 14 14" aria-hidden>
          <circle className="prs-dot" cx="7" cy="7" r="3.5" />
        </svg>
        <span>参考者</span>
        {n ? <span className="legend-val">{n} 人</span> : null}
      </span>
      <span className="legend-item">
        <svg className="anc-key" width="22" height="14" viewBox="0 0 22 14" aria-hidden>
          <Hatch id={hatch} />
          <rect className="prs-unknown" style={{ fill: `url(#${hatch})` }} x="1" y="2" width="20" height="10" rx="2" />
        </svg>
        <span>无法判断</span>
      </span>
    </div>
  );
}

function ResultTable({ a, sampleId }: { a: PrsResponse; sampleId: string }) {
  return (
    <div className="table-wrap">
      <table className="table table-compact prs-table">
        <thead>
          <tr>
            <th>评分</th>
            <th>{sampleId} 的结果</th>
            <th className="num">百分位</th>
            <th className="num" title="校正东亚内部位置后，与参考人群中间值相差几个标准差">校正后 z</th>
            <th className="num" title="没有校正时的 z，用来对照">未校正 z</th>
            <th className="num" title="能确定基因型的位点占评分总权重的比例">已评估权重</th>
            <th>研究中的效应（每 1 个标准差）</th>
            <th>证据</th>
          </tr>
        </thead>
        <tbody>
          {(a.scores ?? []).map((s) => (
            <tr key={s.key}>
              <td>
                {s.trait_zh}
                <div className="prs-sub">{s.pgs_id}</div>
              </td>
              <td>{s.status === "ok" ? "已比较" : `${PRS_STATUS[s.status]?.label ?? s.status}：${PRS_STATUS[s.status]?.text ?? ""}`}</td>
              <td className="num">{s.result ? pctCell(s.result.percentile) : "—"}</td>
              <td className="num">{s.result ? signed(s.result.z) : "—"}</td>
              <td className="num">{s.result ? signed(s.result.z_raw) : "—"}</td>
              <td className="num">{fmt.pctValue(100 * s.coverage.weight_share_assessed, 0)}</td>
              <td>{effectShort(s)}</td>
              <td title={PRS_EVIDENCE[s.evidence]?.text}>{PRS_EVIDENCE[s.evidence]?.label ?? s.evidence}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function effectShort(s: PrsScore): string {
  const e = s.effect;
  if (!e) return "—";
  if (e.metric === "R2") return `R² ${e.estimate}（${e.population_zh}）`;
  const ci = e.ci ? ` [${e.ci[0]}–${e.ci[1]}]` : "";
  return `${PRS_METRIC[e.metric]} ${e.estimate}${ci}（${e.population_zh}）`;
}

// ---------------------------------------------------------------- 2. method and validation

function Coverage({ a }: { a: PrsResponse }) {
  const min = a.min_weight_share ?? 0.75;
  return (
    <ul className="prs-cover">
      {(a.scores ?? []).map((s) => {
        const v = s.coverage.weight_share_assessed;
        const m = s.coverage.weight_share_matched;
        return (
          <li key={s.key} className="prs-cover-row">
            <span className="prs-cover-name">{shortName(s)}</span>
            <span className="prs-cover-track" title={`和参考人群对上的权重 ${Math.round(100 * m)}%；这份基因组能评估的 ${Math.round(100 * v)}%`}>
              <span className="prs-cover-matched" style={{ width: `${100 * m}%` }} />
              <span className="prs-cover-fill" style={{ width: `${100 * v}%` }} />
              <span className="prs-cover-min" style={{ left: `${100 * min}%` }} />
            </span>
            <span className="prs-cover-val">{Math.round(100 * v)}%</span>
          </li>
        );
      })}
    </ul>
  );
}

function PopShift({ a }: { a: PrsResponse }) {
  const [ref, width] = useWidth<HTMLDivElement>();
  const [hover, setHover] = useState<{ row: number; adj: boolean; pop: string } | null>(null);
  const rows = (a.scores ?? []).filter((s) => s.validation.by_population);
  const W = Math.max(300, width);
  const gutter = W < 520 ? 74 : 112;
  const sub = W < 520 ? 44 : 56;
  const padR = 16;
  const rowH = 46;
  const top = 6;
  const bottom = top + rowH * rows.length;
  const H = bottom + 34;
  const all = rows.flatMap((s) => Object.values(s.validation.by_population!).flatMap((p) => [p.mean_raw_z, p.mean_adjusted_z]));
  const lim = Math.max(0.5, Math.ceil(Math.max(...all.map(Math.abs), 0.1) * 10) / 10 + 0.05);
  const x0 = gutter + sub;
  const X = (v: number) => x0 + ((v + lim) / (2 * lim)) * (W - x0 - padR);
  const yOf = (k: number, adj: boolean) => top + rowH * k + (adj ? 31 : 14);

  const marks = rows.flatMap((s, k) =>
    ANCESTRY_POP_ORDER.filter((p) => s.validation.by_population![p]).flatMap((p) => {
      const v = s.validation.by_population![p];
      return [
        { k, adj: false, pop: p, x: X(v.mean_raw_z), y: yOf(k, false), v: v.mean_raw_z, n: v.n },
        { k, adj: true, pop: p, x: X(v.mean_adjusted_z), y: yOf(k, true), v: v.mean_adjusted_z, n: v.n },
      ];
    }),
  );

  const onMove = (e: PointerEvent<SVGSVGElement>) => {
    const [px, py] = pointer(e);
    let best: (typeof marks)[number] | null = null;
    let bestD = 12 * 12;
    for (const m of marks) {
      const d = (m.x - px) ** 2 + (m.y - py) ** 2;
      if (d < bestD) {
        bestD = d;
        best = m;
      }
    }
    setHover(best ? { row: best.k, adj: best.adj, pop: best.pop } : null);
  };
  const hm = hover ? marks.find((m) => m.k === hover.row && m.adj === hover.adj && m.pop === hover.pop) : null;
  const tip: Tip | null = hm
    ? {
        x: hm.x,
        y: hm.y,
        body: (
          <>
            {ANCESTRY_POPS[hm.pop]?.full ?? hm.pop}（{hm.n} 人）{hm.adj ? "校正后" : "校正前"}平均 <strong>{signed(hm.v)}</strong> 个标准差
          </>
        ),
      }
    : null;
  const ticks = [-lim + 0.05, 0, lim - 0.05].map((t) => Math.round(t * 10) / 10);

  return (
    <div className="anc-plot prs-plot" ref={ref}>
      {width ? (
        <svg
          width={W}
          height={H}
          role="img"
          aria-label="五组参考人群的平均评分在校正前后的位置。数值见下方表格。"
          onPointerMove={onMove}
          onPointerLeave={() => setHover(null)}
        >
          <line className="prs-grid prs-grid-0" x1={X(0)} x2={X(0)} y1={top} y2={bottom} />
          {rows.map((s, k) => (
            <g key={s.key}>
              {k > 0 ? <line className="prs-row-rule" x1={gutter - 100} x2={W - padR} y1={top + rowH * k} y2={top + rowH * k} /> : null}
              <text className="anc-row-label" x={gutter - 10} y={top + rowH * k + rowH / 2 + 4} textAnchor="end">
                {shortName(s)}
              </text>
              <text className="prs-subrow" x={x0 - 8} y={yOf(k, false) + 4} textAnchor="end">
                校正前
              </text>
              <text className="prs-subrow" x={x0 - 8} y={yOf(k, true) + 4} textAnchor="end">
                校正后
              </text>
            </g>
          ))}
          {marks.map((m) => (
            <PopMark key={`${m.k}-${m.adj}-${m.pop}`} pop={m.pop} x={m.x} y={m.y} r={4} />
          ))}
          {hm ? <circle className="anc-hover" cx={hm.x} cy={hm.y} r={8} /> : null}
          <line className="anc-axis" x1={x0} x2={W - padR} y1={bottom} y2={bottom} />
          {ticks.map((t) => (
            <text key={t} className="anc-axis-text prs-tick" x={X(t)} y={bottom + 15} textAnchor="middle">
              {t === 0 ? "0" : signed(t, 1)}
            </text>
          ))}
          <text className="anc-axis-text" x={(x0 + W - padR) / 2} y={H - 4} textAnchor="middle">
            各组平均与全体参考者相差几个标准差
          </text>
        </svg>
      ) : null}
      <TipBox tip={tip} width={W} />
    </div>
  );
}

function PopLegend({ a }: { a: PrsResponse }) {
  const counts = a.reference?.by_population ?? {};
  return (
    <div className="legend anc-legend">
      {ANCESTRY_POP_ORDER.map((p) => (
        <span key={p} className="legend-item" title={ANCESTRY_POPS[p].note}>
          <PopKey pop={p} />
          <span>{ANCESTRY_POPS[p].name}</span>
          {counts[p] ? <span className="legend-val">{counts[p]} 人</span> : null}
        </span>
      ))}
    </div>
  );
}

function ValidationTable({ a }: { a: PrsResponse }) {
  return (
    <div className="table-wrap">
      <table className="table table-compact prs-table">
        <thead>
          <tr>
            <th>评分</th>
            <th className="num" title="本程序两条计算路径与 plink2 --score 的最大差别，以标准差计">与 plink2 的差</th>
            <th className="num" title="把每位参考者当作新样本放进其余人中，十个十分位各有多少人；均匀时各约 51 人">留一法十分位人数</th>
            {ANCESTRY_POP_ORDER.map((p) => (
              <th key={p} className="num" title={`${ANCESTRY_POPS[p].full}：校正前 → 校正后的平均 z`}>
                {ANCESTRY_POPS[p].name}
              </th>
            ))}
            <th className="num" title="五组平均值中最高与最低之差">组间差 前→后</th>
            <th className="num" title="把参考者的人群标签随机打乱 2000 次，五组平均值的最大差：中间值 / 95% 的情况下不超过">
              单靠偶然
            </th>
          </tr>
        </thead>
        <tbody>
          {(a.scores ?? []).map((s) => {
            const v = s.validation;
            return (
              <tr key={s.key}>
                <td>{shortName(s)}</td>
                <td className="num">{v.exact_max_diff_sd == null ? "—" : v.exact_max_diff_sd.toExponential(0)}</td>
                <td className="num prs-deciles">{v.loo_decile_counts ? v.loo_decile_counts.join(" ") : "—"}</td>
                {ANCESTRY_POP_ORDER.map((p) => {
                  const q = v.by_population?.[p];
                  return (
                    <td key={p} className="num prs-nowrap">
                      {q ? `${signed(q.mean_raw_z)} → ${signed(q.mean_adjusted_z)}` : "—"}
                    </td>
                  );
                })}
                <td className="num prs-nowrap">
                  {v.pop_mean_range_raw == null ? "—" : `${v.pop_mean_range_raw.toFixed(2)} → ${v.pop_mean_range_adjusted?.toFixed(2)}`}
                </td>
                <td className="num prs-nowrap">
                  {v.pop_mean_range_chance ? `${v.pop_mean_range_chance.median.toFixed(2)} / ${v.pop_mean_range_chance.p95.toFixed(2)}` : "—"}
                </td>
              </tr>
            );
          })}
        </tbody>
      </table>
    </div>
  );
}

function Sources({ a }: { a: PrsResponse }) {
  const scores = a.scores ?? [];
  // Licence terms are long and usually the same for every score: list each distinct text once.
  const terms = new Map<string, string[]>();
  for (const s of scores) {
    const t = s.licence.terms ?? "（文件和元数据里都没有写条款）";
    terms.set(t, [...(terms.get(t) ?? []), s.pgs_id]);
  }
  return (
    <>
      <div className="table-wrap">
        <table className="table table-compact prs-table">
          <thead>
            <tr>
              <th>评分</th>
              <th>发表</th>
              <th>效应数字的出处</th>
              <th className="num">对上的位点</th>
              <th>没对上的原因</th>
              <th>条款</th>
            </tr>
          </thead>
          <tbody>
            {scores.map((s) => {
              const p = s.publication;
              const e = s.effect;
              const dropped = Object.entries(s.matching ?? {}).filter(([k, v]) => !k.startsWith("matched_") && v.n > 0);
              return (
                <tr key={s.key}>
                  <td>
                    {s.trait_zh}
                    <div className="prs-sub">
                      <ExtLink href={`https://www.pgscatalog.org/score/${s.pgs_id}/`} className="prs-nowrap">{s.pgs_id}</ExtLink>{" "}
                      <span className="prs-name">{s.pgs_name}</span>
                    </div>
                  </td>
                  <td>
                    {p ? (
                      <>
                        {p.first_author}, {p.journal} {p.year}
                        <div className="prs-sub">
                          <ExtLink href={`https://pubmed.ncbi.nlm.nih.gov/${p.pmid}/`} className="prs-nowrap">PMID {p.pmid}</ExtLink>
                        </div>
                      </>
                    ) : (
                      "—"
                    )}
                  </td>
                  <td>
                    {e ? `${e.ppm} / ${e.pss}：${e.cohorts}，${fmt.int(e.n)} 人${e.cases ? `，${fmt.int(e.cases)} 例` : ""}` : "—"}
                    {s.unconfirmed?.length ? <div className="prs-sub">未能核实（原文）：{s.unconfirmed.join(" ")}</div> : null}
                  </td>
                  <td className="num">
                    <span className="prs-nowrap">
                      {fmt.int(s.coverage.n_sites_matched)} / {fmt.int(s.coverage.n_variants)}
                    </span>
                    <div className="prs-sub">权重 {Math.round(100 * s.coverage.weight_share_matched)}%</div>
                  </td>
                  <td className="prs-sub-cell">
                    {dropped.length ? dropped.map(([k, v]) => `${PRS_MATCH[k] ?? k} ${fmt.int(v.n)}`).join("；") : "—"}
                  </td>
                  <td className="prs-nowrap">{s.licence.source === "header" ? "文件自带" : "目录默认"}</td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
      <ul className="anc-method prs-terms">
        {[...terms.entries()].map(([t, ids]) => (
          <li key={t}>
            <strong>使用条款（{ids.length === scores.length ? `全部 ${ids.length} 个评分` : ids.join("、")}）：</strong>
            {t}
          </li>
        ))}
      </ul>
    </>
  );
}

/** What chance alone gives for the range of the five group means, over all scores (the build's shuffles). */
function chanceText(a: PrsResponse): string | null {
  const scores = (a.scores ?? []).filter((s) => s.validation.pop_mean_range_chance && s.validation.pop_mean_range_adjusted != null);
  if (!scores.length) return null;
  const med = scores.map((s) => s.validation.pop_mean_range_chance!.median);
  const p95 = scores.map((s) => s.validation.pop_mean_range_chance!.p95);
  const span = (v: number[]) => {
    const lo = Math.min(...v).toFixed(2);
    const hi = Math.max(...v).toFixed(2);
    return lo === hi ? lo : `${lo} 到 ${hi}`;
  };
  const over = scores.filter((s) => s.validation.pop_mean_range_adjusted! > s.validation.pop_mean_range_chance!.p95);
  return (
    `每组只有约 100 人，即使各人群真实的平均值完全一样，五组平均值之间单靠偶然也会差出一截：把参考者的人群标签随机打乱再算，最大差的中间值约 ${span(med)} 个标准差，95% 的情况下不超过 ${span(p95)}。` +
    (over.length
      ? `校正后超过这条线的有${over.map(shortName).join("、")}；不过 ${scores.length} 个评分放在一起看，单靠偶然至少有一个超过的机会也有约 ${Math.round(100 * (1 - 0.95 ** scores.length))}%。`
      : "校正后每个评分都在这条线以内。")
  );
}

function Method({ a }: { a: PrsResponse }) {
  const n = a.reference?.n;
  const minPct = Math.round(100 * (a.min_weight_share ?? 0.75));
  const chance = chanceText(a);
  return (
    <Collapsible summary="方法、验证和数据来源" level={3}>
      <ul className="anc-method">
        <li>
          <strong>评分从哪里来。</strong>全部来自 PGS Catalog 公开发表的评分，用的是目录统一换算到 GRCh38 的版本，下载时只发送评分编号。每个评分都选在东亚人群中开发或验证过的；面板（panels/prs.yaml）里的每个数字都从目录的元数据或原文读出，未能核实的写在“未能核实”里。
        </li>
        <li>
          <strong>只用基因型确定的位点。</strong>直接检出的变异，或可评估区域内没有记录的位点才计入；其余位点不当作“和参考基因组相同”。参考者只在这份基因组能评估的同一批位点上计分，所以缺失的位点不会让结果偏高或偏低。能评估的位点合计不到评分总权重的 {minPct}% 时不给结果。
        </li>
        <li>
          <strong>碱基怎么对上。</strong>评分里的效应碱基按 GRCh38 正链和千人基因组的参考/变异碱基对齐；负链写法的换算到正链；碱基对不上的舍弃并计数。A/T、C/G 这类回文位点看不出链方向，只有评分文件给出亚洲人群频率、且与参考人群在哪个碱基较少上一致（两边较少碱基的频率都不超过 40%）时才保留，其余舍弃。
        </li>
        <li>
          <strong>和谁比。</strong>{a.reference?.text ? "千人基因组计划高覆盖度数据中的东亚个体，彼此之间没有近亲：家系记录里登记为子女的人不算在内，从基因组看出的近亲（到堂表兄弟姐妹这一层）每对只留一人，所以同一家人在参考人群里只算一次" : "参考人群"}
          {n ? `，共 ${n} 人` : ""}。东亚各人群之间评分的平均值本来就有差别，这些差别不等于患病风险的差别，所以先用祖源分析的前两个主成分对参考者的评分做回归，再把这份基因组放进回归后的余量里排位（PGS Catalog Calculator 文档中的主成分校正法）。百分位是在这 {n ?? ""} 人中的排位。
        </li>
        <li>
          <strong>为什么只用两个主成分。</strong>多用几个我们试过，用了两种办法：每次留出一部分参考者（八分之一，或者一个人）不参与计算，再把他们当作新样本放进去，看校正得准不准。去掉近亲之后，祖源分析的第 3、第 4 个主成分是两段总是整块遗传的染色体片段，第 5 个是一个真正的祖源方向（傣族和京族之间），再往后就分不出明确的方向了；把它们加进去都没有让校正更准。用两个主成分校正后，各组之间剩下的差别已经和单靠偶然会出现的一样大，没有再校正的余地，所以继续只用两个。
        </li>
        <li>
          <strong>验证。</strong>
          用两位参考者把本程序的两条计算路径与 plink2 --score 对照，差别都小于百万分之几个标准差。把每位参考者当作新样本放进其余人里排位，整体分布均匀（这几乎由排位本身保证，只能查出校正出错）；更有意义的是分组看：校正前各组平均分差得较多的评分，校正后差别缩小；剩下的差别里有多少是偶然，写在下图下面。
        </li>
      </ul>
      <h4 className="prs-h4">每个评分能评估的权重</h4>
      <p className="r-note">
        浅色是和参考人群对上的权重，深色是这份基因组能确定基因型的部分，竖线是 {minPct}% 的门槛。
      </p>
      <Coverage a={a} />
      <h4 className="prs-h4">校正前后，五组参考人群的平均评分</h4>
      <PopLegend a={a} />
      <PopShift a={a} />
      {chance ? <p className="r-note">{chance}</p> : null}
      <Collapsible summary="用表格看验证结果" level={4}>
        <ValidationTable a={a} />
      </Collapsible>
      <h4 className="prs-h4">数据来源与使用条款</h4>
      <Sources a={a} />
      <p className="r-note">
        {a.palindromic_rule ? `回文位点规则：${a.palindromic_rule}。` : ""}
        {a.reference?.version ? `参考数据版本：${a.reference.version}。` : ""}
        {a.panel_version ? `面板版本：${a.panel_version}。` : ""}
        {a.excluded?.length ? `因使用条款或文件问题未纳入：${a.excluded.map((x) => `${x.pgs_id}（${x.reason}）`).join("；")}。` : ""}
      </p>
    </Collapsible>
  );
}

// ---------------------------------------------------------------- page

export default function Prs() {
  const { sample } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<PrsResponse>(`/api/samples/${id}/prs`);
  const plain = data?.plain;
  const placed = (data?.scores ?? []).some((s) => s.status === "ok");

  return (
    <div className="page">
      <PageHeader
        title="多基因评分"
        lead="把成千上万个常见变异各自很小的作用加在一起，看这份基因组在祖源相近的参考人群里排在什么位置。"
      >
        <p className="callout callout-neutral">
          <Icon name="info" />
          <span>
            这些是人群里的统计倾向，不是诊断，也不能预测一个人会不会得病。每一项都只算“仅是线索”；评分高的人很多一辈子也不会得这个病，评分低的人也可能得。
          </span>
        </p>
      </PageHeader>

      {loading ? <Loading rows={5} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}

      {data && !data.available && data.reason === "reference_missing" ? (
        <div className="state state-pending">
          <Icon name="flask" size={22} />
          <div>
            <p className="state-title">参考数据还没有建立</p>
            <p>
              多基因评分需要先从 PGS Catalog 下载评分文件（约 65 MB），并在祖源分析的参考人群上算一遍（需要先建立祖源参考数据）。在那之前这里没有任何结果，这不是“查不出来”。
            </p>
            <pre className="cmd">{`uv run genomemo prs fetch\nuv run genomemo prs build\nuv run genomemo prs run ${id}`}</pre>
            <button type="button" className="btn btn-small" onClick={reload}>
              <Icon name="refresh" /> 重新检查
            </button>
          </div>
        </div>
      ) : null}
      {data && !data.available && data.reason !== "reference_missing" ? (
        <NotGenerated what="多基因评分" command={`uv run genomemo prs run ${id}`} onRecheck={reload} />
      ) : null}

      {data?.available && plain?.items ? (
        <Section id="prs-summary" title="结论" sub="每个评分一段：先说排在哪里，再说研究里这个差别有多大。">
          {!placed ? (
            <p className="callout callout-unknown">
              <Icon name="unknown" />
              <span>
                <strong>无法判断。</strong>没有一个评分能放进参考人群里比较，原因写在下面每一项里。这不是“正常”。
              </span>
            </p>
          ) : null}
          <div className="r-items">
            {plain.items.map((i) => (
              <article key={i.id} className={`r-item conf-${i.confidence ?? "unknown"}`}>
                <header className="r-item-head">
                  <h3 className="r-item-title">{i.title}</h3>
                  <ConfidenceChip c={i.confidence ?? "unknown"} />
                </header>
                <p className="r-what">
                  <Marked text={i.text} />
                </p>
                <p className="prs-meta">
                  研究证据：{PRS_EVIDENCE[i.evidence]?.label ?? i.evidence}（{PRS_EVIDENCE[i.evidence]?.text}） · {i.pgs_id}
                </p>
              </article>
            ))}
          </div>
          {plain.skipped?.length ? (
            <p className="r-note">
              不适用：{plain.skipped.map((s) => `${s.title}（${s.text}）`).join("；")}
            </p>
          ) : null}
          <p className="r-note">
            {plain.hint_reason} {plain.reference}
          </p>
        </Section>
      ) : null}

      {data?.available ? (
        <Section
          id="prs-strips"
          title="在参考人群里的位置"
          sub="每一行是一个评分，灰点是参考者，黑点和竖线是这份基因组。越靠右评分越高；中间的 0 是参考人群的中间值。"
        >
          <StripLegend sampleId={id} n={data.reference?.n} />
          <Strips a={data} sampleId={id} />
          <p className="r-note">
            横轴已按东亚内部的位置校正。身高一行用来检验流程：它不是健康结论。百分位以 {data.reference?.n ?? ""} 位参考者为准，本身有几个百分点的误差。
          </p>
          <Collapsible summary="用表格看这张图" level={4}>
            <ResultTable a={data} sampleId={id} />
          </Collapsible>
        </Section>
      ) : null}

      {data?.available ? (
        <Section id="prs-limits" title="这个结果不能说明什么">
          <ul className="anc-limits">
            {prsLimits(data.reference?.n).map((t) => (
              <li key={t}>{t}</li>
            ))}
          </ul>
        </Section>
      ) : null}

      {data?.available ? <Method a={data} /> : null}
    </div>
  );
}
