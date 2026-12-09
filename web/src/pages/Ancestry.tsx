// 祖源: which reference groups a genome resembles (lake table `ancestry`, `genomemo ancestry run <id>`).
// Three questions with three different certainties. The sentences come from the backend
// (report.ancestry_plain), so this page and the report say the same thing; this file lays them out
// and draws the figures. No sentence or figure names a province.
// The last block, 母系和父系, is a separate analysis (lake table `haplogroups`, `genomemo ancestry haplogroups <id>`):
// one line of ancestors each, worded by report.lineages_plain. It needs no ancestry reference, so it shows
// whatever the state of the rest of the page.
import { useEffect, useMemo, useRef, useState, type PointerEvent, type ReactNode, type RefObject } from "react";
import { useApi } from "../api/client";
import type {
  AncestryGroupCluster,
  AncestryGroups,
  AncestryPoint,
  AncestryResponse,
  AncestryValidation,
  LineageLine,
  LineagesPlain,
} from "../api/types";
import { Icon } from "../components/Icon";
import { Marked } from "../components/Term";
import { Collapsible, ErrorState, Loading, NotGenerated, PageHeader, Section } from "../components/ui";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import {
  ANCESTRY_GROUPS,
  ANCESTRY_LIMITS,
  ANCESTRY_POP_ORDER,
  ANCESTRY_POPS,
  ANCESTRY_REGION_ORDER,
  ANCESTRY_REGIONS,
} from "../lib/labels";
import { useSample } from "../lib/sample";
import { ConfidenceChip, LineageChip } from "./Report";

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

/** A share of a whole as text: tiny shares are not printed as a bare zero. */
function shareText(v: number, digits = 1): string {
  if (v <= 0) return "0%";
  const floor = 10 ** -digits;
  if (v * 100 < floor) return `< ${floor}%`;
  return `${(v * 100).toFixed(digits).replace(/\.0+$/, "")}%`;
}

function popName(code: string): string {
  return ANCESTRY_POPS[code]?.name ?? code;
}

/** Deterministic pseudo-random number in [0, 1) from an index: stable jitter and draw order. */
function hash01(i: number, salt = 0): number {
  let h = Math.imul(i + 1 + salt * 7919, 2654435761) >>> 0;
  h ^= h >>> 15;
  h = Math.imul(h, 2246822519) >>> 0;
  h ^= h >>> 13;
  return (h >>> 0) / 4294967296;
}

function mean(values: number[]): number {
  return values.length ? values.reduce((a, b) => a + b, 0) / values.length : 0;
}

function extent(values: number[], pad = 0.04): [number, number] {
  const lo = Math.min(...values);
  const hi = Math.max(...values);
  const span = hi - lo || 1;
  return [lo - span * pad, hi + span * pad];
}

/** One reference person's mark: colour and shape together say which group (see ANCESTRY_POPS). */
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

function Legend({ sampleId, counts }: { sampleId: string; counts: Record<string, number> }) {
  return (
    <div className="legend anc-legend">
      <span className="legend-item">
        <svg className="anc-key" width="14" height="14" viewBox="0 0 14 14" aria-hidden>
          <circle className="anc-me" cx="7" cy="7" r="5" />
        </svg>
        <strong>{sampleId}</strong>
        <span className="legend-val">{t("这份基因组", "this genome")}</span>
      </span>
      {ANCESTRY_POP_ORDER.map((p) => (
        <span key={p} className="legend-item" title={ANCESTRY_POPS[p].note}>
          <PopKey pop={p} />
          <span>{ANCESTRY_POPS[p].name}</span>
          {counts[p] ? <span className="legend-val">{t(<>{counts[p]} 人</>, <>{counts[p]} people</>)}</span> : null}
        </span>
      ))}
    </div>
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

function pointer(e: PointerEvent<SVGSVGElement>): [number, number] {
  const box = e.currentTarget.getBoundingClientRect();
  return [e.clientX - box.left, e.clientY - box.top];
}

// ---------------------------------------------------------------- 1. continental shares

function ContinentBars({ a }: { a: AncestryResponse }) {
  const shares = a.continental!.shares;
  const rows = Object.keys(ANCESTRY_GROUPS)
    .map((k) => ({ k, v: shares[k] ?? 0 }))
    .sort((x, y) => y.v - x.v);
  return (
    <figure
      className="anc-bars"
      aria-label={t(
        `大洲级别占比：${rows.map((r) => `${ANCESTRY_GROUPS[r.k]} ${shareText(r.v)}`).join("，")}`,
        `Continental shares: ${rows.map((r) => `${ANCESTRY_GROUPS[r.k]} ${shareText(r.v)}`).join(", ")}`,
      )}
    >
      <ul>
        {rows.map((r) => (
          <li key={r.k} className="anc-bar-row" title={t(`${ANCESTRY_GROUPS[r.k]}：${shareText(r.v, 2)}`, `${ANCESTRY_GROUPS[r.k]}: ${shareText(r.v, 2)}`)}>
            <span className="anc-bar-name">{ANCESTRY_GROUPS[r.k]}</span>
            <span className="anc-bar-track">
              <span className="anc-bar-fill" style={{ width: `${Math.min(100, r.v * 100)}%` }} />
            </span>
            <span className="anc-bar-val">{shareText(r.v)}</span>
          </li>
        ))}
      </ul>
    </figure>
  );
}

// ---------------------------------------------------------------- 2. East Asian reference people

interface Placed {
  i: number;
  pop: string;
  x: number;
  y: number;
}

function PcaScatter({ a, sampleId }: { a: AncestryResponse; sampleId: string }) {
  const [ref, width] = useWidth<HTMLDivElement>();
  const [hover, setHover] = useState<number | null>(null); // index into placed, -1 = the sample
  const pts = a.reference_points ?? [];
  const me = a.east_asia!;

  const geo = useMemo(() => {
    const of = (pop: string, key: "pc1" | "pc2") => mean(pts.filter((p) => p.population === pop).map((p) => p[key]));
    // The sign of a principal component is arbitrary: put the northern groups on the right, the Han groups on top.
    const sx = of("CHB", "pc1") >= of("CDX", "pc1") ? 1 : -1;
    const sy = of("CHS", "pc2") >= of("JPT", "pc2") ? 1 : -1;
    const [x0, x1] = extent([...pts.map((p) => sx * p.pc1), sx * me.pc1]);
    const [y0, y1] = extent([...pts.map((p) => sy * p.pc2), sy * me.pc2], 0.07);
    return { sx, sy, x0, x1, y0, y1 };
  }, [pts, me.pc1, me.pc2]);

  const W = Math.max(280, width);
  const pad = { l: 12, r: 12, t: 26, b: 30 };
  // Both components are in the same units, so one pixel is the same distance in both directions.
  let scale = (W - pad.l - pad.r) / (geo.x1 - geo.x0);
  let plotH = (geo.y1 - geo.y0) * scale;
  if (plotH > 400) {
    scale = 400 / (geo.y1 - geo.y0);
    plotH = 400;
  }
  const plotW = (geo.x1 - geo.x0) * scale;
  const left = pad.l + (W - pad.l - pad.r - plotW) / 2;
  const H = Math.round(plotH + pad.t + pad.b);
  const X = (pc1: number) => left + (geo.sx * pc1 - geo.x0) * scale;
  const Y = (pc2: number) => pad.t + (geo.y1 - geo.sy * pc2) * scale;

  const placed: Placed[] = useMemo(
    () =>
      pts
        .map((p, i) => ({ i, pop: p.population, x: X(p.pc1), y: Y(p.pc2) }))
        .sort((p, q) => hash01(p.i) - hash01(q.i)), // interleave the groups so that none sits on top of the others
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [pts, W, geo],
  );
  const mine = { x: X(me.pc1), y: Y(me.pc2) };

  // One name per group, next to the bulk of its cloud (stragglers ignored). Of the four sides, take the
  // one where the name covers the fewest points and touches no other name.
  const labelLeft = mine.x > W * 0.72;
  const labels = useMemo(() => {
    const out: { pop: string; x: number; y: number; w: number }[] = [];
    const quantile = (v: number[], q: number) => [...v].sort((p, r) => p - r)[Math.min(v.length - 1, Math.floor(q * v.length))];
    const meW = sampleId.length * 8.5 + 16;
    const meBox = { x: mine.x + (labelLeft ? -12 - meW / 2 : 12 + meW / 2), y: mine.y, w: meW };
    for (const pop of ANCESTRY_POP_ORDER) {
      const g = placed.filter((p) => p.pop === pop);
      if (!g.length) continue;
      const xs = g.map((p) => p.x);
      const ys = g.map((p) => p.y);
      const box = { l: quantile(xs, 0.08), r: quantile(xs, 0.92), t: quantile(ys, 0.08), b: quantile(ys, 0.92) };
      const cx = (box.l + box.r) / 2;
      const cy = (box.t + box.b) / 2;
      const w = popName(pop).length * 13 + 20;
      const candidates = [
        { x: cx, y: box.t - 12 },
        { x: cx, y: box.b + 20 },
        { x: box.r + 12 + w / 2, y: cy + 4 },
        { x: box.l - 12 - w / 2, y: cy + 4 },
      ];
      let best = candidates[0];
      let bestCost = Infinity;
      candidates.forEach((c, k) => {
        const inside = (px: number, py: number) => Math.abs(px - c.x) < w / 2 + 4 && py > c.y - 16 && py < c.y + 6;
        let cost = k * 0.5 + placed.filter((p) => inside(p.x, p.y)).length;
        if (c.x - w / 2 < pad.l || c.x + w / 2 > W - pad.r || c.y < 14 || c.y > pad.t + plotH + 2) cost += 1000;
        if ([...out, meBox].some((o) => Math.abs(o.x - c.x) < (o.w + w) / 2 + 6 && Math.abs(o.y - c.y) < 18)) cost += 1000;
        if (cost < bestCost) {
          bestCost = cost;
          best = c;
        }
      });
      out.push({ pop, x: best.x, y: best.y, w });
    }
    return out;
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [placed, W, H]);

  const onMove = (e: PointerEvent<SVGSVGElement>) => {
    const [px, py] = pointer(e);
    let best: number | null = null;
    let bestD = 24 * 24; // the pointer only has to be near a mark, not on it
    placed.forEach((p, k) => {
      const d = (p.x - px) ** 2 + (p.y - py) ** 2;
      if (d < bestD) {
        bestD = d;
        best = k;
      }
    });
    if ((mine.x - px) ** 2 + (mine.y - py) ** 2 <= Math.max(bestD, 14 * 14) && (mine.x - px) ** 2 + (mine.y - py) ** 2 < 24 * 24) best = -1;
    setHover(best);
  };

  const hp = hover === null ? null : hover === -1 ? mine : placed[hover];
  const tip: Tip | null =
    hp === null
      ? null
      : {
          x: hp.x,
          y: hp.y,
          body:
            hover === -1
              ? t(
                  <>
                    <strong>{sampleId}</strong> 这份基因组
                  </>,
                  <>
                    <strong>{sampleId}</strong> this genome
                  </>,
                )
              : t(
                  <>
                    <strong>{popName(placed[hover!].pop)}</strong> 的一位参考个体
                  </>,
                  <>
                    <strong>{popName(placed[hover!].pop)}</strong>: one reference person
                  </>,
                ),
        };
  return (
    <div className="anc-plot" ref={ref}>
      {width ? (
        <svg
          width={W}
          height={H}
          role="img"
          aria-label={t(
            `东亚参考人群的主成分图：${sampleId} 最接近${popName(me.nearest_pop)}，其次是${popName(me.second_pop)}。数值见下方表格。`,
            `Principal-component plot of the East Asian reference people: ${sampleId} is closest to ${popName(me.nearest_pop)}, then ${popName(me.second_pop)}. The numbers are in the table below.`,
          )}
          onPointerMove={onMove}
          onPointerLeave={() => setHover(null)}
        >
          <line className="anc-axis" x1={left} x2={left + plotW} y1={pad.t + plotH + 6} y2={pad.t + plotH + 6} />
          <text className="anc-axis-text" x={left} y={H - 8}>
            {t("← 偏南的人群", "← More southern groups")}
          </text>
          <text className="anc-axis-text" x={left + plotW} y={H - 8} textAnchor="end">
            {t("偏北的人群 →", "More northern groups →")}
          </text>
          {placed.map((p) => (
            <PopMark key={p.i} pop={p.pop} x={p.x} y={p.y} />
          ))}
          {labels.map((l) => (
            <g key={l.pop} transform={`translate(${l.x - l.w / 2}, ${l.y})`}>
              <PopMark pop={l.pop} x={7} y={-4} />
              <text className="anc-label" x={17} y={0}>
                {popName(l.pop)}
              </text>
            </g>
          ))}
          {hp && hover !== -1 ? <circle className="anc-hover" cx={hp.x} cy={hp.y} r={8} /> : null}
          <circle className="anc-me" cx={mine.x} cy={mine.y} r={7} />
          {hover === -1 ? <circle className="anc-hover" cx={mine.x} cy={mine.y} r={11} /> : null}
          <text className="anc-label anc-label-me" x={mine.x + (labelLeft ? -12 : 12)} y={mine.y + 4} textAnchor={labelLeft ? "end" : "start"}>
            {sampleId}
          </text>
        </svg>
      ) : null}
      <TipBox tip={tip} width={W} />
    </div>
  );
}

function NearestTable({ a, sampleId, counts }: { a: AncestryResponse; sampleId: string; counts: Record<string, number> }) {
  const ll = a.east_asia!.loglik_per_site;
  const best = Math.max(...Object.values(ll));
  const ranked = Object.keys(ll).sort((p, q) => ll[q] - ll[p]);
  const correct = a.validation?.nearest_pop_correct ?? {};
  return (
    <div className="table-wrap">
      <table className="table table-compact">
        <thead>
          <tr>
            <th>{t(<>与 {sampleId} 的相似度排名</>, <>Rank by similarity to {sampleId}</>)}</th>
            <th>{t("参考人群", "Reference group")}</th>
            <th>{t("是谁", "Who they are")}</th>
            <th className="num">{t("人数", "People")}</th>
            <th
              className="num"
              title={t(
                "每个位点平均的对数似然，与排名第一的一组之差。越接近 0 越相似。",
                "Mean log-likelihood per site, minus that of the top-ranked group. The closer to 0, the more similar.",
              )}
            >
              {t("与第一名的差距", "Gap to the top group")}
            </th>
            <th
              className="num"
              title={t(
                "把这一组的参考个体当作新样本来判断时，判回本组的比例（留一法）。",
                "When this group's reference people are judged as if they were new samples, the share assigned back to their own group (leave-one-out).",
              )}
            >
              {t("方法在这一组上的正确率", "Method's accuracy on this group")}
            </th>
          </tr>
        </thead>
        <tbody>
          {ranked.map((p, i) => (
            <tr key={p}>
              <td>{i + 1}</td>
              <td>
                <PopKey pop={p} /> {ANCESTRY_POPS[p]?.full ?? p}
              </td>
              <td>
                {t(
                  <>
                    {ANCESTRY_POPS[p]?.note ?? ""}（千人基因组计划 {p}）
                  </>,
                  /* i18n: numbers differ (千人基因组计划 is the 1000 Genomes Project) */
                  <>
                    {ANCESTRY_POPS[p]?.note ?? ""} (1000 Genomes Project {p})
                  </>,
                )}
              </td>
              <td className="num">{counts[p] ?? "—"}</td>
              <td className="num">{i === 0 ? "—" : (ll[p] - best).toFixed(4)}</td>
              <td className="num">{correct[p] == null ? "—" : shareText(correct[p], 0)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

// ---------------------------------------------------------------- 3. Han north-south direction

function ClineStrip({ a, sampleId }: { a: AncestryResponse; sampleId: string }) {
  const [ref, width] = useWidth<HTMLDivElement>();
  const [hover, setHover] = useState<{ kind: "ref" | "me" | "mark"; key: number | string } | null>(null);
  const c = a.han_cline!;
  const pts = a.reference_points ?? [];

  const W = Math.max(300, width);
  const gutter = W < 460 ? 66 : 84;
  const padR = 14;
  const markTop = 34; // room for one or two lines of mark names
  const meRow = 30;
  const rowH = 28;
  const gap = 12; // between the Han rows and the other groups
  const rows = ANCESTRY_POP_ORDER.filter((p) => pts.some((q) => q.population === p));
  const nHan = rows.filter((p) => ANCESTRY_POPS[p]?.han).length;
  const rowY = (k: number) => markTop + meRow + rowH * k + (k >= nHan ? gap : 0) + rowH / 2;
  const bottom = markTop + meRow + rowH * rows.length + gap;
  const H = bottom + 26;

  const [d0, d1] = extent([...pts.map((p) => p.cline), c.score, ...Object.values(c.marks)], 0.03);
  const X = (v: number) => gutter + ((v - d0) / (d1 - d0)) * (W - gutter - padR);

  const dots = useMemo(
    () =>
      pts
        .map((p: AncestryPoint, i) => {
          const k = rows.indexOf(p.population);
          return { i, pop: p.population, x: X(p.cline), y: rowY(k) + (hash01(i, 3) - 0.5) * (rowH - 12) };
        })
        .filter((d) => rows.includes(d.pop))
        .sort((p, q) => hash01(p.i) - hash01(q.i)),
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [pts, W],
  );

  // Region marks: names side by side; a name that would run into its neighbour moves to a second line.
  const marks = ANCESTRY_REGION_ORDER.filter((k) => c.marks[k] != null)
    .map((k) => ({ k, x: X(c.marks[k]) }))
    .sort((p, q) => p.x - q.x);
  let prev = -Infinity;
  let prevUp = false;
  const markLabels = marks.map((m) => {
    const up = m.x - prev < 34 && !prevUp;
    prev = m.x;
    prevUp = up;
    return { ...m, y: up ? 12 : 26 };
  });
  const meX = X(c.score);
  const meY = markTop + meRow / 2;

  const onMove = (e: PointerEvent<SVGSVGElement>) => {
    const [px, py] = pointer(e);
    if ((meX - px) ** 2 + (meY - py) ** 2 < 16 * 16) return setHover({ kind: "me", key: 0 });
    let best: number | null = null;
    let bestD = 20 * 20;
    dots.forEach((d, k) => {
      const dist = (d.x - px) ** 2 + (d.y - py) ** 2;
      if (dist < bestD) {
        bestD = dist;
        best = k;
      }
    });
    if (best !== null) return setHover({ kind: "ref", key: best });
    const near = markLabels.find((m) => Math.abs(m.x - px) < 9);
    setHover(near ? { kind: "mark", key: near.k } : null);
  };

  let tip: Tip | null = null;
  if (hover?.kind === "me") tip = { x: meX, y: meY, body: t(<><strong>{sampleId}</strong> 这份基因组</>, <><strong>{sampleId}</strong> this genome</>) }; // prettier-ignore
  else if (hover?.kind === "ref") {
    const d = dots[hover.key as number];
    tip = { x: d.x, y: d.y, body: t(<><strong>{popName(d.pop)}</strong> 的一位参考个体</>, <><strong>{popName(d.pop)}</strong>: one reference person</>) }; // prettier-ignore
  } else if (hover?.kind === "mark") {
    const m = markLabels.find((x) => x.k === hover.key)!;
    const n = c.mark_people?.[m.k];
    tip = {
      x: m.x,
      y: 30,
      body: (
        t(
          <>
            <strong>{ANCESTRY_REGIONS[m.k].name}</strong> 标记{n ? `：${n} 位汉族人的平均位置` : ""}
          </>,
          <>
            <strong>{ANCESTRY_REGIONS[m.k].name}</strong> mark{n ? `: the mean position of ${n} Han Chinese ${n === 1 ? "person" : "people"}` : ""}
          </>,
        )
      ),
    };
  }
  const hd = hover?.kind === "ref" ? dots[hover.key as number] : null;

  return (
    <div className="anc-plot" ref={ref}>
      {width ? (
        <svg
          width={W}
          height={H}
          role="img"
          aria-label={t(
            `汉族南北方向上的位置：${sampleId} 与四个地区标记和五组参考个体的比较。数值见下方表格。`,
            `Position on the Han Chinese north-south direction: ${sampleId} compared with the four regional marks and the five groups of reference people. The numbers are in the table below.`,
          )}
          onPointerMove={onMove}
          onPointerLeave={() => setHover(null)}
        >
          {rows.map((p, k) => (
            <text key={p} className="anc-row-label" x={gutter - 10} y={rowY(k) + 4} textAnchor="end">
              {popName(p)}
            </text>
          ))}
          <text className="anc-row-label anc-row-label-me" x={gutter - 10} y={meY + 4} textAnchor="end">
            {sampleId}
          </text>
          {markLabels.map((m) => (
            <g key={m.k}>
              <line className={`anc-markline ${hover?.kind === "mark" && hover.key === m.k ? "is-active" : ""}`} x1={m.x} x2={m.x} y1={m.y + 5} y2={bottom} />
              <text className="anc-mark-name" x={m.x} y={m.y} textAnchor="middle">
                {ANCESTRY_REGIONS[m.k].name}
              </text>
            </g>
          ))}
          <line className="anc-me-line" x1={meX} x2={meX} y1={meY} y2={bottom} />
          {dots.map((d) => (
            <PopMark key={d.i} pop={d.pop} x={d.x} y={d.y} r={3.5} />
          ))}
          {hd ? <circle className="anc-hover" cx={hd.x} cy={hd.y} r={7.5} /> : null}
          <circle className="anc-me" cx={meX} cy={meY} r={7} />
          {hover?.kind === "me" ? <circle className="anc-hover" cx={meX} cy={meY} r={11} /> : null}
          <line className="anc-axis" x1={gutter} x2={W - padR} y1={bottom} y2={bottom} />
          <text className="anc-axis-text" x={gutter} y={H - 8}>
            {t("← 更偏南", "← More southern")}
          </text>
          <text className="anc-axis-text" x={W - padR} y={H - 8} textAnchor="end">
            {t("更偏北 →", "More northern →")}
          </text>
        </svg>
      ) : null}
      <TipBox tip={tip} width={W} />
    </div>
  );
}

function ClineTables({ a, sampleId }: { a: AncestryResponse; sampleId: string }) {
  const c = a.han_cline!;
  const { north, south } = c.marks;
  // The same ruler as the figure, read as a number: the 南方 mark is 0 and the 北方 mark is 1.
  const rel = (v: number) => ((v - south) / (north - south)).toFixed(2);
  return (
    <>
      <div className="table-wrap">
        <table className="table table-compact">
          <thead>
            <tr>
              <th>{t("参考标记", "Reference mark")}</th>
              <th>{t("包含的省份", "Provinces included")}</th>
              <th className="num">{t("人数", "People")}</th>
              <th className="num" title={t("南方标记记为 0，北方标记记为 1。", "The southern mark counts as 0 and the northern mark as 1.")}>
                {t("尺上的位置", "Position on the scale")}
              </th>
            </tr>
          </thead>
          <tbody>
            {ANCESTRY_REGION_ORDER.filter((k) => c.marks[k] != null).map((k) => (
              <tr key={k}>
                <td>{ANCESTRY_REGIONS[k].name}</td>
                <td>{ANCESTRY_REGIONS[k].provinces}</td>
                <td className="num">{c.mark_people?.[k] ?? "—"}</td>
                <td className="num">{rel(c.marks[k])}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <Collapsible summary={t("用数字看这张图", "This figure in numbers")} level={4}>
        <div className="table-wrap">
          <table className="table table-compact">
            <thead>
              <tr>
                <th>&nbsp;</th>
                <th className="num">{t("人数", "People")}</th>
                <th className="num">{t("偏南的 10%", "Southern 10%")}</th>
                <th className="num">{t("中间值", "Median")}</th>
                <th className="num">{t("偏北的 10%", "Northern 10%")}</th>
              </tr>
            </thead>
            <tbody>
              <tr>
                <td>
                  {t(
                    <>
                      <strong>{sampleId}</strong>（这份基因组）
                    </>,
                    <>
                      <strong>{sampleId}</strong> (this genome)
                    </>,
                  )}
                </td>
                <td className="num">—</td>
                <td className="num">—</td>
                <td className="num">
                  <strong>{rel(c.score)}</strong>
                </td>
                <td className="num">—</td>
              </tr>
              {ANCESTRY_POP_ORDER.filter((p) => c.reference[p]).map((p) => (
                <tr key={p}>
                  <td>
                    <PopKey pop={p} /> {ANCESTRY_POPS[p].full}
                  </td>
                  <td className="num">{c.reference[p].n}</td>
                  <td className="num">{rel(c.reference[p].p10)}</td>
                  <td className="num">{rel(c.reference[p].median)}</td>
                  <td className="num">{rel(c.reference[p].p90)}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <p className="r-note">
          {t(
            "尺上的位置：南方标记记为 0，北方标记记为 1；小于 0 表示比南方标记更偏南。",
            "Position on the scale: the southern mark is 0 and the northern mark is 1; below 0 means further south than the southern mark.",
          )}
        </p>
      </Collapsible>
    </>
  );
}

// ---------------------------------------------------------------- page

const DEGREE_TEXT: [string, string][] = [
  ["first", t("一级亲属（亲兄弟姐妹或父母子女）", "first-degree relatives (full siblings, or parent and child)")],
  ["second", t("二级亲属（例如祖孙、叔侄、同父异母的兄弟姐妹）", "second-degree relatives (for example grandparent and grandchild, uncle and nephew, half-siblings)")],
  ["third", t("三级亲属（例如堂表兄弟姐妹）", "third-degree relatives (for example first cousins)")],
];

/** Who the reference people are, and the close relatives taken out (all numbers from the stored build). */
function ReferencePeople({ v }: { v: AncestryValidation }) {
  const n = v.n_reference_people;
  const r = v.relatives;
  if (!r) {
    return n ? (
      <li>
        {t(
          <>
            <strong>参考人群。</strong>千人基因组计划里东亚五个人群的个体，共 {fmt.int(n)} 人。
          </>,
          /* i18n: numbers differ (千人基因组计划 is the 1000 Genomes Project) */
          <>
            <strong>Reference people.</strong> People from the five East Asian populations of the 1000 Genomes Project,{" "}
            {fmt.int(n)} in all.
          </>,
        )}
      </li>
    ) : null;
  }
  const pairs = r.pairs_east_asian ?? {};
  const nPairs = Object.values(pairs).reduce((s, x) => s + x, 0);
  const removed = r.removed ?? {};
  const nRemoved = Object.values(removed).reduce((s, x) => s + x, 0);
  const byPop = ANCESTRY_POP_ORDER.filter((p) => (removed[p] ?? 0) > 0).map((p) => t(`${popName(p)} ${removed[p]} 人`, `${popName(p)}: ${removed[p]}`));
  const byDegree = DEGREE_TEXT.filter(([k]) => pairs[k]).map(([k, label]) =>
    t(`${label} ${pairs[k]} 对`, `${pairs[k]} ${pairs[k] === 1 ? "pair" : "pairs"} of ${label}`),
  );
  const others = (r.removed_all_groups ?? 0) - nRemoved;
  const text = t(
    [
      `千人基因组计划里东亚五个人群的个体${n ? `，共 ${fmt.int(n)} 人` : ""}，彼此之间没有近亲。`,
      "家系记录里登记为子女的人本来就不算在内；",
      nPairs
        ? `家系记录之外，从基因组还看出 ${nPairs} 对近亲（${byDegree.join("、")}），每对只留一人，因此又去掉了 ${nRemoved} 人（${byPop.join("、")}）。`
        : "家系记录之外，从基因组没有看出近亲（到堂表兄弟姐妹这一层）。",
      "这样同一家人在参考人群里只算一次，主成分也不会被某一家人单独撑起一个方向。",
      others > 0 ? `另外四个大洲的参考人群按同样的规则处理，共去掉 ${others} 人。` : "",
      r.estimator ? "判断亲缘用的是 KING-robust 亲缘系数，按位点逐一比较两个人的基因型。" : "",
    ].join(""),
    /* i18n: numbers differ (千人基因组计划 is the 1000 Genomes Project) */
    [
      `People from the five East Asian populations of the 1000 Genomes Project${n ? `, ${fmt.int(n)} in all` : ""}, with no close relatives among them.`,
      "People recorded as children in the pedigree records are not counted to begin with;",
      nPairs
        ? `beyond the pedigree records, the genomes showed ${nPairs} more ${nPairs === 1 ? "pair" : "pairs"} of close relatives (${byDegree.join("; ")}); only one person of each pair was kept, so ${nRemoved} more ${nRemoved === 1 ? "person was" : "people were"} taken out (${byPop.join(", ")}).`
        : "beyond the pedigree records, the genomes showed no close relatives (first cousins or closer).",
      "This way one family counts only once among the reference people, and no single family can hold up a principal-component direction on its own.",
      others > 0 ? `The reference people of the other four continents were handled by the same rule, and ${others} ${others === 1 ? "person was" : "people were"} taken out in all.` : "",
      r.estimator ? "Relatedness was judged with the KING-robust kinship coefficient, which compares two people's genotypes site by site." : "",
    ]
      .filter(Boolean)
      .join(" "),
  );
  return (
    <li>
      {t(
        <>
          <strong>参考人群。</strong>
          {text}
        </>,
        <>
          <strong>Reference people.</strong> {text}
        </>,
      )}
    </li>
  );
}

// ---------------------------------------------------------------- the wider reference groups
// A separate reference (gnomAD's HGDP + 1000 Genomes callset, `genomemo ancestry build-groups`): more
// groups, and an answer only at the level of a cluster of groups that the method cannot tell apart.
// The sentence comes from the backend (report.groups_plain); this block adds the table of what the
// reference holds, because "a group that is not in it cannot be recognised" needs that list to be read.

function GroupRows({ clusters, chosen }: { clusters: AncestryGroupCluster[]; chosen?: string }) {
  const byRegion = new Map<string, AncestryGroupCluster[]>();
  for (const c of clusters) byRegion.set(c.region, [...(byRegion.get(c.region) ?? []), c]);
  return (
    <div className="table-wrap">
      <table className="table table-compact">
        <thead>
          <tr>
            <th>{t("地区", "Region")}</th>
            <th>{t("参考人群（同一行的几个人群分不开）", "Reference groups (those in one row cannot be told apart)")}</th>
            <th className="num">{t("人数", "People")}</th>
          </tr>
        </thead>
        <tbody>
          {[...byRegion.values()].map((list) =>
            list.map((c, i) => (
              <tr key={c.cluster} className={c.cluster === chosen ? "row-mine" : undefined}>
                {i === 0 ? <th rowSpan={list.length}>{c.region_label}</th> : null}
                <td>
                  {c.label}
                  {c.cluster === chosen ? t(" ← 最接近这一组", " ← closest to this one") : null}
                </td>
                <td className="num">{c.n_people}</td>
              </tr>
            )),
          )}
        </tbody>
      </table>
    </div>
  );
}

function WiderGroups({ g, id, onRecheck }: { g: AncestryGroups; id: string; onRecheck: () => void }) {
  const p = g.plain;
  const v = g.validation ?? {};
  const pct = (x?: number | null) => fmt.pctValue(x == null ? null : 100 * x, 0);
  const known = v.known_answer;
  const same = known?.same_name_total;
  const fst = v.fst;
  const f5 = (x?: number) => (x == null ? "?" : x.toFixed(5));
  return (
    <Section
      id="anc-groups"
      title={t("更广的参考人群：最接近哪一组", "A wider set of reference groups: which one it is closest to")}
      sub={t(
        "上面三层结果的参考人群只有东亚五组。这里换一套公开数据，参考人群多得多，包括中国的一部分少数民族和周边地区的人群。",
        "The three levels above have only five East Asian reference groups. This block uses another public dataset with many more reference groups, including some of China's minority groups and populations of neighbouring regions.",
      )}
    >
      {p.status === "not_run" ? (
        <div className="state state-pending">
          <Icon name="flask" size={22} />
          <div>
            <p className="state-title">{t("这一项还没有算", "This has not been computed yet")}</p>
            <p>{p.text}</p>
            <pre className="cmd">{p.command}</pre>
            <button type="button" className="btn btn-small" onClick={onRecheck}>
              <Icon name="refresh" /> {t("重新检查", "Check again")}
            </button>
          </div>
        </div>
      ) : (
        <>
          <article className={`r-item conf-${p.confidence ?? "unknown"}`}>
            <header className="r-item-head">
              <h3 className="r-item-title">{t("最接近的参考人群", "The closest reference groups")}</h3>
              <ConfidenceChip c={p.confidence ?? "unknown"} />
            </header>
            <p className="r-what">
              <Marked text={p.text} />
            </p>
          </article>
          <p className="r-note">
            <Marked text={p.limits} />
          </p>
          {g.clusters?.length ? (
            <Collapsible
              summary={t(
                `这套数据里的参考人群（${v.n_groups ?? "?"} 个人群，归为 ${g.clusters.length} 组）`,
                `The reference groups of this dataset (${v.n_groups ?? "?"} groups in ${g.clusters.length} clusters)`,
              )}
              level={4}
            >
              <GroupRows clusters={g.clusters} chosen={g.cluster} />
            </Collapsible>
          ) : null}
          <Collapsible summary={t("这一项的方法和验证", "Method and validation of this block")} level={4}>
            <ul className="anc-method">
              <li>
                {t(
                  <>
                    <strong>怎么比。</strong>和上面用的是同一批位点（这套数据里有 {fmt.int(v.n_sites_used)} 个），把这份基因组和每个人群的参考个体的“中心”比远近，最近的就是结果。这份基因组有 {fmt.int(g.n_assessed)} 个位点的基因型是确定的，参与了计算。
                  </>,
                  <>
                    <strong>How the comparison is made.</strong> The same panel sites as above ({fmt.int(v.n_sites_used)} of
                    them are in this dataset): the genome is compared with the "centre" of each group of reference people,
                    and the nearest group is the answer. {fmt.int(g.n_assessed)} sites of this genome have a known genotype
                    and took part.
                  </>,
                )}
              </li>
              <li>
                {t(
                  <>
                    <strong>为什么只说“哪一组”而不说哪个人群。</strong>把每一位参考个体轮流拿出来、用其余的人重算一遍，单个人群只能认对 {pct(v.loo_group)}（东亚 {pct(v.loo_group_east_asia)}），分不开的人群合成一组之后是 {pct(v.loo_cluster)}
                    （东亚 {pct(v.loo_cluster_east_asia)}）。所以这里只报一组，组里的人群一起列出。
                  </>,
                  <>
                    <strong>Why only a cluster, not a single group.</strong> Holding out each reference person in turn and
                    recomputing from the others, a single group is right only {pct(v.loo_group)} of the time (East Asia{" "}
                    {pct(v.loo_group_east_asia)}); once the groups that cannot be told apart are merged, it is {pct(v.loo_cluster)}{" "}
                    (East Asia {pct(v.loo_cluster_east_asia)}). So only a cluster is reported, with its groups listed together.
                  </>,
                )}
              </li>
              <li>
                {t(
                  <>
                    <strong>差距太小就不说。</strong>最近的两组差距不到 {g.margin_min} 时结果是“无法判断”，参考个体里有 {pct(v.share_unclear)} 落在这种情况；说得出名字的那些人里，认对的是 {pct(v.loo_cluster_named)}。
                  </>,
                  <>
                    <strong>Too close to call.</strong> When the two nearest clusters are less than {g.margin_min} apart the
                    result is "cannot tell"; {pct(v.share_unclear)} of the reference people fall in that case. Among those
                    that were named, {pct(v.loo_cluster_named)} were right.
                  </>,
                )}
              </li>
              {known && same ? (
                <li>
                  {t(
                    <>
                      <strong>更严格的一次检验。</strong>上面的比例是在参考个体自己身上算的，哪些人群合成一组、差距多小算“无法判断”也是用他们定的，所以会偏乐观。另做了一次互不沾边的检验：参考人群只留 HGDP 的 {fmt.int(known.reference.people)} 人，再让千人基因组计划里与 HGDP 同名的 {Object.keys(known.same_name).length} 个人群（共 {fmt.int(same.n)} 人）来比。{fmt.int(same.named_right + same.named_wrong)} 人说得出名字，其中 {fmt.int(same.named_right)} 人落在对应的那一组；另外 {fmt.int(same.unclear)} 人是“无法判断”。HGDP 没有采样的{known.absent.label ?? known.absent.population}（{fmt.int(known.absent.n)} 人）里，{fmt.int(known.absent.unclear)} 人是“无法判断”，其余 {fmt.int(known.absent.n - known.absent.unclear)} 人被归到了邻近的 {known.absent.clusters_named} 组里。
                    </>,
                    <>
                      <strong>A stricter test.</strong> The shares above were measured on the reference people themselves, and the
                      same people decided which groups are merged and how small a gap counts as "cannot tell", so they are
                      on the optimistic side. A separate test shares nothing with them: the reference keeps only the{" "}
                      {fmt.int(known.reference.people)} HGDP people, and the {Object.keys(known.same_name).length} populations of
                      the 1000 Genomes Project that the HGDP sampled under the same name ({fmt.int(same.n)} people) are placed
                      in it. {fmt.int(same.named_right + same.named_wrong)} were named, {fmt.int(same.named_right)} of them in the
                      cluster of their namesake; another {fmt.int(same.unclear)} came out as "cannot tell". Of the{" "}
                      {fmt.int(known.absent.n)} people of {known.absent.label ?? known.absent.population}, a population the
                      HGDP did not sample, {fmt.int(known.absent.unclear)} came out as "cannot tell" and the other{" "}
                      {fmt.int(known.absent.n - known.absent.unclear)} were put in {known.absent.clusters_named} neighbouring
                      clusters.
                    </>,
                    /* i18n: numbers differ (千人基因组计划 is the 1000 Genomes Project) */
                  )}
                </li>
              ) : null}
              <li>
                {t(
                  <>
                    <strong>没有的人群认不出来。</strong>比较只能在上面那张表里的人群之间进行。表里没有的族群，结果会落到最近的一组，而且看不出哪里不对——这是这套方法最大的局限。
                  </>,
                  <>
                    <strong>A group that is not there cannot be recognised.</strong> The comparison can only choose among the
                    groups in the table above. A population that is not in it lands on the nearest group, and nothing in the
                    result shows that anything is wrong. That is this method's biggest limitation.
                  </>,
                )}
              </li>
              <li>
                {t(
                  <>
                    <strong>数据来源。</strong>
                    {g.reference_version ?? "gnomAD HGDP+1KGP"}，共 {fmt.int(v.n_reference_people)} 位参考个体（家系记录里的子女、从基因组看出的近亲、人数太少的人群都已排除）。
                    {fst?.same_name && fst.neighbours && fst.random_halves ? (
                      <>
                        两个计划都采样过日本人和南方汉族：两边样本之间的遗传差异（Fst）是 {f5(fst.same_name["JPT|Japanese"])} 和{" "}
                        {f5(fst.same_name["CHS|Han"])}，和把同一个人群随机分成两半的差异（{f5(fst.random_halves[0])} 到{" "}
                        {f5(fst.random_halves[1])}）一样小，远小于北京汉族与南方汉族之间的差异（{f5(fst.neighbours["CHB|CHS"])}）。所以两个计划的数据放在一起比，不会因为出处不同而走样。
                      </>
                    ) : null}
                  </>,
                  <>
                    <strong>Data source.</strong> {g.reference_version ?? "gnomAD HGDP+1KGP"}, {fmt.int(v.n_reference_people)}{" "}
                    reference people (children in the pedigree records, close relatives seen in the genomes, and groups with
                    too few people are all left out).{" "}
                    {fst?.same_name && fst.neighbours && fst.random_halves ? (
                      <>
                        Both projects sampled Japanese and southern Han people: the genetic difference (Fst) between the two
                        projects' samples is {f5(fst.same_name["JPT|Japanese"])} and {f5(fst.same_name["CHS|Han"])}, as small
                        as between random halves of one population ({f5(fst.random_halves[0])} to {f5(fst.random_halves[1])})
                        and far smaller than between Han Chinese in Beijing and southern Han Chinese (
                        {f5(fst.neighbours["CHB|CHS"])}). So comparing the two projects' data side by side is not distorted
                        by where the data came from.
                      </>
                    ) : null}
                  </>,
                )}
              </li>
            </ul>
          </Collapsible>
          <p className="r-note small">
            {t(
              <>
                这一项不计入健康统计，也不进“最值得注意”的清单。命令：<code>uv run genomemo ancestry groups {id}</code>
              </>,
              <>
                This block is not counted in the health totals and never enters the "most worth noting" list. Command:{" "}
                <code>uv run genomemo ancestry groups {id}</code>
              </>,
            )}
          </p>
        </>
      )}
    </Section>
  );
}

function Method({ a }: { a: AncestryResponse }) {
  const v = a.validation ?? {};
  const correct = v.nearest_pop_correct ?? {};
  const eas = v.own_continent_share?.EAS;
  return (
    <Collapsible summary={t("方法、验证和数据来源", "Method, validation and data sources")} level={3}>
      <ul className="anc-method">
        <li>
          {t(
            <>
              <strong>用了哪些位点。</strong>约 {fmt.int(a.n_panel)} 个常染色体上的常见单碱基位点，每 1 万个碱基最多取一个，并避开三个容易干扰结果的区域。挑选位点时不看地区之间的差异，以免结果被挑选本身带偏。
            </>,
            /* i18n: numbers differ (1 万 = 10,000) */
            <>
              <strong>Which sites were used.</strong> About {fmt.int(a.n_panel)} common single-base sites on the autosomes, at most
              one per 10,000 bases, avoiding three regions that easily disturb the result. The sites were chosen without looking at
              differences between regions, so that the choice itself cannot bias the result.
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>只用基因型确定的位点。</strong>直接检出的变异，或可评估区域内没有记录的位点才参与计算；这个样本是 {fmt.int(a.n_assessed)} 个（{fmt.pct(a.n_assessed ?? 0, a.n_panel ?? 1)}）。其余位点不会被当成“和参考基因组相同”。
            </>,
            <>
              <strong>Only sites whose genotype is known.</strong> Only variants called directly, or sites without a record inside
              the callable regions, take part; for this sample that is {fmt.int(a.n_assessed)} sites (
              {fmt.pct(a.n_assessed ?? 0, a.n_panel ?? 1)}). Other sites are never treated as “same as the reference genome”.
            </>,
          )}
        </li>
        <ReferencePeople v={v} />
        <li>
          {t(
            <>
              <strong>大洲占比。</strong>把基因组看成五个参考人群的混合，在各人群频率固定的前提下求最可能的比例。
              {eas ? `同样的方法用在 ${eas.n} 位东亚参考个体身上，东亚占比的中间值是 ${shareText(eas.median)}，最低 ${shareText(eas.min)}。` : ""}
            </>,
            <>
              <strong>Continental shares.</strong> The genome is treated as a mixture of five reference populations, and the most
              likely proportions are found with each population's frequencies held fixed.
              {eas
                ? ` The same method applied to ${eas.n} East Asian reference people gives a median East Asian share of ${shareText(eas.median)}, and a lowest of ${shareText(eas.min)}.`
                : ""}
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>最接近的东亚参考人群。</strong>按每组的等位基因频率，计算这份基因组出自该组的可能性，取最高的一组。把参考个体逐个拿出来当新样本检验，判回本组的比例是：
              {ANCESTRY_POP_ORDER.filter((p) => correct[p] != null)
                .map((p) => `${popName(p)} ${shareText(correct[p], 0)}`)
                .join("、")}
              。
            </>,
            <>
              <strong>The nearest East Asian reference group.</strong> From each group's allele frequencies, the likelihood that
              this genome comes from that group is computed, and the highest is taken. When the reference people are taken out one
              at a time and tested as new samples, the share assigned back to their own group is:{" "}
              {ANCESTRY_POP_ORDER.filter((p) => correct[p] != null)
                .map((p) => `${popName(p)} ${shareText(correct[p], 0)}`)
                .join(", ")}
              .
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>南北位置。</strong>方向由 WBBC 北方和南方汉族的频率差定义，四个标记是各地区汉族人群在这条方向上的平均位置。
              {v.cline_reliability != null ? `把位点随机分成两半分别计算，两次结果的一致性是 ${v.cline_reliability.toFixed(3)}（1 为完全一致）。` : ""}
              {v.cline_vs_pc1_r_han != null
                ? `它与另一种独立方法（主成分分析的第一主成分）在汉族参考个体中的相关系数是 ${Math.abs(v.cline_vs_pc1_r_han).toFixed(2)}。`
                : ""}
            </>,
            <>
              <strong>North-south position.</strong> The direction is defined by the frequency differences between northern and
              southern Han Chinese in WBBC, and the four marks are the mean positions of each region's Han Chinese group along this
              direction.
              {v.cline_reliability != null
                ? ` Splitting the sites at random into two halves and computing each, the two results agree at ${v.cline_reliability.toFixed(3)} (1 means complete agreement).`
                : ""}
              {v.cline_vs_pc1_r_han != null
                ? ` Its correlation with an independent method (the first principal component of a principal component analysis) among the Han Chinese reference people is ${Math.abs(v.cline_vs_pc1_r_han).toFixed(2)}.`
                : ""}
            </>,
          )}
        </li>
        <li>
          {t(
            <>
              <strong>数据来源。</strong>千人基因组计划高覆盖度测序数据（Byrska-Bishop 等，Cell 2022）；Westlake BioBank for Chinese（WBBC）的汉族人群频率（Cong 等，Nature Communications 2022）。
              {a.reference_version ? `参考数据版本：${a.reference_version}。` : ""}
            </>,
            /* i18n: numbers differ (千人基因组计划 is the 1000 Genomes Project) */
            <>
              <strong>Data sources.</strong> High-coverage sequencing data of the 1000 Genomes Project (Byrska-Bishop et al., Cell
              2022); Han Chinese population frequencies from the Westlake BioBank for Chinese (WBBC) (Cong et al., Nature
              Communications 2022).
              {a.reference_version ? ` Reference data version: ${a.reference_version}.` : ""}
            </>,
          )}
        </li>
      </ul>
    </Collapsible>
  );
}

// ---------------------------------------------------------------- maternal and paternal lines

function LineageCard({ l }: { l: LineageLine }) {
  const f = l.facts;
  const raw = [...f.reasons, ...f.notes];
  // Names are set in the text font, not the monospace one: there the letter O of a Y haplogroup reads as a zero.
  const facts: [string, string, ReactNode][] = [
    [t("大类", "Main branch"), t("这一支所属的大分支。", "The large branch this line belongs to."), f.clade],
    [
      t("在谱系树上的层数", "Depth in the tree"),
      t(
        "从谱系树的根数到这一支，一共分了多少次岔。层数越多，分得越细。",
        "How many times the tree branches between its root and this line. The more levels, the finer the division.",
      ),
      f.depth,
    ],
    [
      t("下面还有的分支", "Branches below"),
      t(
        "谱系树在这一支下面还分出了几支。0 表示已经到了树的末端。",
        "How many branches the tree still splits into below this one. 0 means the end of the tree has been reached.",
      ),
      f.subclades_below,
    ],
    [t("读自", "Read from"), t("这一条线是从哪种数据读出来的。", "Which kind of data this line was read from."), f.input],
    [t("工具", "Tool"), t("给出这个分类的软件和版本。", "The software and version that gave this classification."), f.tool],
    [
      t("谱系树", "Tree"),
      t(
        "分类所依据的谱系树和版本。同一支在不同版本里名字可能不同。",
        "The tree, and its version, that the classification follows. The same branch may have a different name in another version.",
      ),
      f.tree,
    ],
  ];
  const shown = l.haplogroup ? facts.filter(([, , v]) => v !== null && v !== undefined && v !== "") : [];
  return (
    <article className={`r-item ${l.confidence ? `conf-${l.confidence}` : "conf-na"}`}>
      <header className="r-item-head">
        <h3 className="r-item-title">
          {l.title}
          {l.haplogroup ? t(`：${l.haplogroup}`, `: ${l.haplogroup}`) : null}
        </h3>
        <LineageChip l={l} />
      </header>
      <p className="r-what">
        <Marked text={l.text} />
      </p>
      {l.hint ? <p className="r-what lin-hint">{l.hint}</p> : null}
      {l.note ? <p className="r-note">{l.note}</p> : null}
      {l.command ? <pre className="cmd">{l.command}</pre> : null}
      {shown.length ? (
        <dl className="kv kv-inline lin-facts">
          {shown.map(([k, tip, v]) => (
            <div key={k} className="kv-row">
              <dt title={tip}>{k}</dt>
              <dd>{v}</dd>
            </div>
          ))}
        </dl>
      ) : null}
      {f.path.length || raw.length ? (
        <Collapsible summary={t("技术细节", "Technical details")} level={4}>
          {f.path.length ? (
            <p className="lin-path">
              <span className="lin-path-label">{t("从谱系树的根到这一支：", "From the root of the tree to this line: ")}</span>
              {f.path.join(" → ")}
            </p>
          ) : null}
          {raw.length ? (
            <>
              <p className="r-note">{t("软件给出的原始说明（英文）：", "The software's original notes:")}</p>
              <ul className="lin-raw">
                {raw.map((x) => (
                  <li key={x}>{x}</li>
                ))}
              </ul>
            </>
          ) : null}
        </Collapsible>
      ) : null}
    </article>
  );
}

function Lineages({ p, onRecheck }: { p: LineagesPlain; onRecheck: () => void }) {
  return (
    <Section
      id="anc-lines"
      title={t("母系和父系", "Maternal and paternal lines")}
      sub={t(
        "两条单独的祖先线，和上面按全基因组算的结果是两回事：线粒体 DNA 只由母亲传给孩子，Y 染色体只由父亲传给儿子。",
        "Two separate lines of ancestors, a different matter from the whole-genome results above: mitochondrial DNA passes only from mother to child, and the Y chromosome only from father to son.",
      )}
    >
      {p.status === "not_run" ? (
        <NotGenerated what={t("母系和父系", "Maternal and paternal lines")} command={p.command} onRecheck={onRecheck} />
      ) : (
        <>
          <div className="r-items">
            {(p.lines ?? []).map((l) => (
              <LineageCard key={l.id} l={l} />
            ))}
          </div>
          <p className="r-note">
            <Marked text={p.limits} />
          </p>
        </>
      )}
    </Section>
  );
}

export default function Ancestry() {
  const { sample } = useSample();
  const id = sample!.id;
  const { data, error, loading, reload } = useApi<AncestryResponse>(`/api/samples/${id}/ancestry`);
  const counts = useMemo(() => {
    const m: Record<string, number> = {};
    for (const p of data?.reference_points ?? []) m[p.population] = (m[p.population] ?? 0) + 1;
    return m;
  }, [data]);
  const plain = data?.plain;
  const ok = data?.available && data.status === "ok";
  const eastAsian = ok && data.east_asia && data.han_cline;

  return (
    <div className="page">
      <PageHeader
        title={t("祖源", "Ancestry")}
        lead={t(
          "这份基因组在遗传上和哪些人群最像。方法是取二十多万个常见位点，和公开数据里来源已知的参考人群逐一比较。",
          "Which populations this genome most resembles genetically. The method takes over two hundred thousand common sites and compares them one by one with reference populations of known origin in public data.",
        )}
      >
        <p className="callout callout-neutral">
          <Icon name="info" />
          <span>
            {t(
              "这里说的是遗传上的相似，不是籍贯、民族或国籍，也与健康无关。结果分三层，把握程度各不相同；最细只能到“偏南还是偏北”，说不出省份。",
              "This is about genetic similarity, not your family's place of origin, ethnicity or nationality, and it has nothing to do with health. The result has three levels, each with its own certainty; the finest it can go is “more southern or more northern”, and it cannot name a province.",
            )}
          </span>
        </p>
      </PageHeader>

      {loading ? <Loading rows={5} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}

      {data && !data.available && data.reason === "reference_missing" ? (
        <div className="state state-pending">
          <Icon name="flask" size={22} />
          <div>
            <p className="state-title">{t("参考数据还没有建立", "The reference data has not been built yet")}</p>
            <p>
              {t(
                "祖源分析需要先下载并整理一次公开的参考人群数据（约 4 GB，之后所有样本共用）。在那之前这里没有任何结果，这不是“查不出来”。",
                "The ancestry analysis first needs the public reference population data downloaded and prepared once (about 4 GB, then shared by all samples). Until then there is no result here at all; this does not mean “nothing could be found”.",
              )}
            </p>
            <pre className="cmd">{`uv run genomemo fetch 1000g\nuv run genomemo fetch wbbc\nuv run genomemo ancestry build\nuv run genomemo ancestry run ${id}`}</pre>
            <button type="button" className="btn btn-small" onClick={reload}>
              <Icon name="refresh" /> {t("重新检查", "Check again")}
            </button>
          </div>
        </div>
      ) : null}
      {data && !data.available && data.reason !== "reference_missing" ? (
        <NotGenerated what={t("祖源分析", "Ancestry analysis")} command={`uv run genomemo ancestry run ${id}`} onRecheck={reload} />
      ) : null}

      {data?.available && data.status !== "ok" ? (
        <p className="callout callout-unknown">
          <Icon name="unknown" />
          <span>
            {t(
              <>
                <strong>无法判断。</strong>
                <Marked text={plain?.text} />
                {data.n_panel ? `（基因型确定的位点：${fmt.int(data.n_assessed)} / ${fmt.int(data.n_panel)}）` : ""}
              </>,
              <>
                <strong>Cannot tell.</strong> <Marked text={plain?.text} />
                {data.n_panel ? ` (sites whose genotype is known: ${fmt.int(data.n_assessed)} / ${fmt.int(data.n_panel)})` : ""}
              </>,
            )}
          </span>
        </p>
      ) : null}

      {ok && plain?.lines ? (
        <Section
          id="anc-summary"
          title={t("结论", "Conclusions")}
          sub={t("三句话各有各的把握程度，请分开读。", "Each of the three statements has its own certainty; please read them separately.")}
        >
          <div className="r-items">
            {plain.lines.map((l) => (
              <article key={l.id} className={`r-item conf-${l.confidence}`}>
                <header className="r-item-head">
                  <h3 className="r-item-title">{l.title}</h3>
                  <ConfidenceChip c={l.confidence} />
                </header>
                <p className="r-what">
                  <Marked text={l.text} />
                </p>
              </article>
            ))}
          </div>
          <p className="r-note">
            {t(
              <>
                {plain.limits} 计算用了 {plain.used} 个位点，其余位点的基因型无法确定，没有参与。
              </>,
              <>
                {plain.limits} The calculation used {plain.used} sites; the genotypes of the other sites could not be determined,
                so they took no part.
              </>,
            )}
          </p>
        </Section>
      ) : null}

      {ok ? (
        <Section
          id="anc-continental"
          title={t("大洲级别", "Continental level")}
          sub={t(
            "把这份基因组看成五个大洲级别参考人群的混合，各占多少。",
            "This genome seen as a mixture of five continental reference populations: how much of each.",
          )}
        >
          <ContinentBars a={data} />
          {data.continental?.reference_like_you ? (
            <p className="r-note">
              {t(
                <>
                  小于百分之几的占比在方法的误差之内。作为对照：{ANCESTRY_POPS[data.continental.reference_like_you.population]?.full}的参考个体用同样的方法，
                  {ANCESTRY_GROUPS[data.continental.top_group]}占比在 {shareText(data.continental.reference_like_you.p05)} 到{" "}
                  {shareText(data.continental.reference_like_you.p95)} 之间。
                </>,
                <>
                  Shares below a few percent are within the method's error. For comparison: with the same method, for the
                  reference people of {ANCESTRY_POPS[data.continental.reference_like_you.population]?.full}, the{" "}
                  {ANCESTRY_GROUPS[data.continental.top_group]} share lies between {shareText(data.continental.reference_like_you.p05)}{" "}
                  and {shareText(data.continental.reference_like_you.p95)}.
                </>,
              )}
            </p>
          ) : null}
        </Section>
      ) : null}

      {eastAsian ? (
        <Section
          id="anc-east-asia"
          title={t("东亚内部：最像哪一组参考人群", "Within East Asia: which reference group it most resembles")}
          sub={t(
            "每个点是一位参考个体，两个点离得越近，遗传上越相似。同一群体的人聚在一起，相邻的群体互相重叠。",
            "Each dot is one reference person; the closer two dots are, the more similar they are genetically. People of the same group cluster together, and neighbouring groups overlap.",
          )}
        >
          <Legend sampleId={id} counts={counts} />
          <PcaScatter a={data} sampleId={id} />
          <p className="r-note">
            {t(
              "横向是东亚人群之间差别最大的方向，大致对应南北；纵向是第二大的方向。五组参考人群都来自千人基因组计划，“北京汉族”指在北京采样的汉族，并不代表祖籍都在北京。",
              /* i18n: numbers differ (千人基因组计划 is the 1000 Genomes Project) */
              "The horizontal direction is the one with the largest difference between East Asian populations, roughly north to south; the vertical direction is the second largest. All five reference groups come from the 1000 Genomes Project; “Han Chinese in Beijing” means Han Chinese sampled in Beijing, not that their families all come from Beijing.",
            )}
          </p>
          <Collapsible summary={t("用表格看这张图", "This figure as a table")} level={4}>
            <NearestTable a={data} sampleId={id} counts={counts} />
          </Collapsible>
        </Section>
      ) : null}

      {eastAsian ? (
        <Section
          id="anc-cline"
          title={t("汉族内部：南北方向上的位置", "Within Han Chinese: position on the north-south direction")}
          sub={t(
            "汉族内部最主要的遗传差别是一条从北到南的渐变。竖线是四个地区汉族人群的平均位置，每一行的点是一组参考个体。",
            "The main genetic difference within Han Chinese is a gradual change from north to south. The vertical lines are the mean positions of the Han Chinese groups of four regions; the dots in each row are one group of reference people.",
          )}
        >
          <ClineStrip a={data} sampleId={id} />
          <ClineTables a={data} sampleId={id} />
          <p className="r-note">
            {t(
              "四个标记来自 Westlake BioBank for Chinese（WBBC）的汉族人群；“中部”和“岭南”两组人数较少，位置不如另外两组稳。日本人、越南京族和傣族不是汉族，放在这里只作对照：这条方向本身分不出人群。",
              "The four marks come from the Han Chinese groups of the Westlake BioBank for Chinese (WBBC); the “Central” and “Lingnan” groups have fewer people, and their positions are less stable than those of the other two. Japanese, Kinh Vietnamese and Dai are not Han Chinese and are shown here only for comparison: this direction by itself cannot tell populations apart.",
            )}
          </p>
        </Section>
      ) : null}

      {ok && !eastAsian ? (
        <p className="callout callout-neutral">
          <Icon name="info" />
          <span>
            {t(
              "东亚内部的比较和汉族南北位置，只对以东亚血统为主的基因组有意义，这里没有计算。",
              "The comparison within East Asia and the Han Chinese north-south position mean something only for a genome of mainly East Asian ancestry, so they were not computed here.",
            )}
          </span>
        </p>
      ) : null}

      {data?.groups ? <WiderGroups g={data.groups} id={id} onRecheck={reload} /> : null}

      {data?.lineages ? <Lineages p={data.lineages} onRecheck={reload} /> : null}

      {ok ? (
        <Section id="anc-limits" title={t("上面按全基因组算的结果不能说明什么", "What the whole-genome results above cannot tell you")}>
          <ul className="anc-limits">
            {ANCESTRY_LIMITS.map((x) => (
              <li key={x}>{x}</li>
            ))}
          </ul>
        </Section>
      ) : null}

      {ok ? <Method a={data} /> : null}
    </div>
  );
}
