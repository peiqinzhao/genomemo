import { useState, type ReactNode } from "react";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";

// Small, dependency-free figures. Every figure has a text equivalent (legend, labels, or a table).

export interface Segment {
  key: string;
  label: string;
  value: number;
  /** CSS class providing the fill; "seg-unknown" draws the hatched "cannot tell" texture. */
  className: string;
  note?: string;
}

/** One whole split into parts (tall segmented bar with a legend). */
export function SegmentedBar({ segments, total, label, unit = "" }: { segments: Segment[]; total?: number; label: string; unit?: string }) {
  const sum = total ?? segments.reduce((a, s) => a + s.value, 0);
  const visible = segments.filter((s) => s.value > 0);
  return (
    <figure className="segbar">
      <div
        className="segbar-track"
        role="img"
        aria-label={t(
          `${label}：${segments.map((s) => `${s.label} ${fmt.int(s.value)}${unit}（${fmt.pct(s.value, sum)}）`).join("，")}`,
          `${label}: ${segments.map((s) => `${s.label} ${fmt.int(s.value)}${unit} (${fmt.pct(s.value, sum)})`).join(", ")}`,
        )}
      >
        {visible.map((s) => {
          const share = s.value / sum;
          return (
            <div
              key={s.key}
              className={`segbar-part ${s.className}`}
              style={{ flexGrow: s.value, flexBasis: 0 }}
              title={t(
                `${s.label}：${fmt.int(s.value)}${unit}（${fmt.pct(s.value, sum)}）`,
                `${s.label}: ${fmt.int(s.value)}${unit} (${fmt.pct(s.value, sum)})`,
              )}
            >
              {share >= 0.12 ? <span className="segbar-in">{fmt.pct(s.value, sum, share >= 0.995 ? 0 : 1)}</span> : null}
            </div>
          );
        })}
      </div>
      <figcaption className="legend">
        {segments.map((s) => (
          <span key={s.key} className="legend-item">
            <span className={`legend-swatch ${s.className}`} aria-hidden />
            <span>{s.label}</span>
            <span className="legend-val">
              {fmt.int(s.value)}
              {unit} · {fmt.pct(s.value, sum)}
            </span>
            {s.note ? <span className="legend-note">{s.note}</span> : null}
          </span>
        ))}
      </figcaption>
    </figure>
  );
}

/** Proportion meter: solid = assessable, hatched = cannot be assessed. */
export function CoverageMeter({ part, whole, partLabel, restLabel, format = fmt.int }: { part: number; whole: number; partLabel: string; restLabel: string; format?: (n: number) => string }) {
  const share = whole ? Math.max(0, Math.min(1, part / whole)) : 0;
  return (
    <div
      className="meter"
      role="img"
      aria-label={t(
        `${partLabel} ${format(part)}，占 ${fmt.pct(part, whole)}；${restLabel} ${format(whole - part)}`,
        `${partLabel} ${format(part)}, ${fmt.pct(part, whole)} of the whole; ${restLabel} ${format(whole - part)}`,
      )}
    >
      <div className="meter-track">
        <div className="meter-fill" style={{ width: `${share * 100}%` }} />
        <div className="meter-rest seg-unknown" style={{ width: `${(1 - share) * 100}%` }} />
      </div>
      <div className="meter-labels">
        <span>
          <span className="legend-swatch meter-swatch" aria-hidden /> {partLabel} <strong>{format(part)}</strong>
          {t(<>（{fmt.pct(part, whole)}）</>, <> ({fmt.pct(part, whole)})</>)}
        </span>
        <span>
          <span className="legend-swatch seg-unknown" aria-hidden /> {restLabel} {format(whole - part)}
          {t(<>（{fmt.pct(whole - part, whole)}）</>, <> ({fmt.pct(whole - part, whole)})</>)}
        </span>
      </div>
    </div>
  );
}

export interface Column {
  key: string;
  label: string;
  value: number | null;
  tip: ReactNode;
}

function niceTicks(max: number): number[] {
  if (max <= 0) return [0];
  const rough = max / 3;
  const pow = 10 ** Math.floor(Math.log10(rough));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * pow).find((s) => s >= rough) ?? pow * 10;
  const ticks = [];
  for (let tick = 0; tick <= max + step * 0.001; tick += step) ticks.push(tick);
  if (ticks[ticks.length - 1] < max) ticks.push(ticks[ticks.length - 1] + step);
  return ticks;
}

function tickLabel(tick: number): string {
  if (tick >= 1e6) return `${tick / 1e6}M`;
  if (tick >= 1e3) return `${tick / 1e3}K`;
  return String(tick);
}

/** Single-series column chart. A null value is drawn as a hatched "no data" stub, never as zero. */
export function ColumnChart({ columns, label, height = 150 }: { columns: Column[]; label: string; height?: number }) {
  const [active, setActive] = useState<string | null>(null);
  const max = Math.max(1, ...columns.map((c) => c.value ?? 0));
  const ticks = niceTicks(max);
  const top = ticks[ticks.length - 1];
  const act = columns.find((c) => c.key === active);
  return (
    <figure className="colchart" aria-label={label}>
      <div className="colchart-plot" style={{ height }}>
        <div className="colchart-grid" aria-hidden>
          {ticks.map((tick) => (
            <div key={tick} className="colchart-gridline" style={{ bottom: `${(tick / top) * 100}%` }}>
              <span>{tickLabel(tick)}</span>
            </div>
          ))}
        </div>
        <div className="colchart-cols" onMouseLeave={() => setActive(null)}>
          {columns.map((c) => (
            <button
              type="button"
              key={c.key}
              className={`colchart-col ${c.key === active ? "is-active" : ""}`}
              onMouseEnter={() => setActive(c.key)}
              onFocus={() => setActive(c.key)}
              onBlur={() => setActive(null)}
              aria-label={typeof c.tip === "string" ? c.tip : `${c.label}: ${c.value === null ? t("无数据", "no data") : fmt.int(c.value)}`}
            >
              {c.value === null ? (
                <span className="colchart-bar colchart-nodata seg-unknown" style={{ height: "28%" }} />
              ) : (
                <span className="colchart-bar" style={{ height: `${(c.value / top) * 100}%` }} />
              )}
            </button>
          ))}
        </div>
        {act ? (
          <div className="colchart-tip" role="status">
            {act.tip}
          </div>
        ) : null}
      </div>
      <div className="colchart-axis" aria-hidden>
        {columns.map((c) => (
          <span key={c.key}>{c.label}</span>
        ))}
      </div>
    </figure>
  );
}
