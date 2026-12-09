import { useId, useState, type HTMLAttributes, type ReactNode } from "react";
import { ApiError } from "../api/client";
import * as fmt from "../lib/format";
import { t } from "../lib/i18n";
import { reviewLabel, sigLabel, sigTone, TIER_BY_ID } from "../lib/labels";
import { Icon } from "./Icon";

// ---------------------------------------------------------------- layout pieces

export function PageHeader({ title, lead, children }: { title: string; lead?: ReactNode; children?: ReactNode }) {
  return (
    <header className="page-header">
      <h1>{title}</h1>
      {lead ? <p className="lead">{lead}</p> : null}
      {children}
    </header>
  );
}

export function Section({
  title,
  id,
  sub,
  actions,
  children,
  className,
}: {
  title: ReactNode;
  id?: string;
  sub?: ReactNode;
  actions?: ReactNode;
  children: ReactNode;
  className?: string;
}) {
  return (
    <section className={`section ${className ?? ""}`} id={id} aria-labelledby={id ? `${id}-h` : undefined}>
      <div className="section-head">
        <div>
          <h2 id={id ? `${id}-h` : undefined}>{title}</h2>
          {sub ? <p className="section-sub">{sub}</p> : null}
        </div>
        {actions ? <div className="section-actions">{actions}</div> : null}
      </div>
      {children}
    </section>
  );
}

export function Card({ children, className, ...rest }: { children: ReactNode; className?: string } & HTMLAttributes<HTMLDivElement>) {
  return (
    <div className={`card ${className ?? ""}`} {...rest}>
      {children}
    </div>
  );
}

/** A disclosure whose header is a real button (keyboard and screen-reader friendly). */
export function Collapsible({
  summary,
  defaultOpen = false,
  children,
  className,
  level = 3,
}: {
  summary: ReactNode;
  defaultOpen?: boolean;
  children: ReactNode;
  className?: string;
  level?: 2 | 3 | 4;
}) {
  const [open, setOpen] = useState(defaultOpen);
  const id = useId();
  const H = `h${level}` as "h2" | "h3" | "h4";
  return (
    <div className={`collapsible ${open ? "is-open" : ""} ${className ?? ""}`}>
      <H className="collapsible-h">
        <button type="button" className="collapsible-btn" aria-expanded={open} aria-controls={id} onClick={() => setOpen(!open)}>
          <Icon name="chevron" className="chev" />
          <span className="collapsible-summary">{summary}</span>
        </button>
      </H>
      <div id={id} className="collapsible-body" hidden={!open}>
        {open ? children : null}
      </div>
    </div>
  );
}

// ---------------------------------------------------------------- states

export function Loading({ label = t("正在加载…", "Loading…"), rows = 3 }: { label?: string; rows?: number }) {
  return (
    <div className="loading" role="status" aria-live="polite">
      <span className="sr-only">{label}</span>
      {Array.from({ length: rows }, (_, i) => (
        <div key={i} className="skeleton" style={{ width: `${92 - i * 14}%` }} />
      ))}
      <p className="loading-label" aria-hidden>
        {label}
      </p>
    </div>
  );
}

export function ErrorState({ error, onRetry, title }: { error: ApiError | Error | undefined; onRetry?: () => void; title?: string }) {
  const api = error instanceof ApiError ? error : undefined;
  return (
    <div className="state state-error" role="alert">
      <Icon name="alert" size={22} />
      <div>
        <p className="state-title">{title ?? (api?.network ? t("无法连接本地 API", "Cannot connect to the local API") : t("加载失败", "Failed to load"))}</p>
        {api?.network ? (
          <p>
            {t(
              <>
                后端没有响应。请在项目根目录运行 <code>uv run genomemo serve --port 8765</code>，然后重试。
              </>,
              <>
                The backend is not responding. Run <code>uv run genomemo serve --port 8765</code> in the project's root folder, then
                try again.
              </>,
            )}
          </p>
        ) : (
          <p>
            {api?.status ? <span className="mono">HTTP {api.status}</span> : null} {error?.message}
          </p>
        )}
        {onRetry ? (
          <button type="button" className="btn btn-small" onClick={onRetry}>
            <Icon name="refresh" /> {t("重试", "Retry")}
          </button>
        ) : null}
      </div>
    </div>
  );
}

export function Empty({ title, children, icon = "info" }: { title: string; children?: ReactNode; icon?: string }) {
  return (
    <div className="state state-empty">
      <Icon name={icon} size={22} />
      <div>
        <p className="state-title">{title}</p>
        {children}
      </div>
    </div>
  );
}

/** A module whose lake table does not exist yet. Says so plainly and offers a re-check. */
export function NotGenerated({ what, command, onRecheck }: { what: string; command: string; onRecheck: () => void }) {
  return (
    <div className="state state-pending">
      <Icon name="flask" size={22} />
      <div>
        <p className="state-title">{t(<>{what}尚未生成</>, <>{what}: not generated yet</>)}</p>
        <p>
          {t(
            "对应的分析还没有为这个样本运行，所以这里没有任何结果——这既不是“正常”，也不是“异常”。生成后刷新即可：",
            'The analysis behind it has not been run for this sample yet, so there is no result here at all: this is neither "normal" nor "abnormal". Refresh once it has been generated:',
          )}
        </p>
        <pre className="cmd">{command}</pre>
        <button type="button" className="btn btn-small" onClick={onRecheck}>
          <Icon name="refresh" /> {t("重新检查", "Check again")}
        </button>
      </div>
    </div>
  );
}

// ---------------------------------------------------------------- small badges

export function Stars({ n, max = 4 }: { n: number | null | undefined; max?: number }) {
  const v = Math.max(0, Math.min(max, n ?? 0));
  return (
    <span
      className="stars"
      role="img"
      aria-label={t(`ClinVar 评审星级 ${v}/${max}`, `ClinVar review: ${v} of ${max} stars`)}
      title={t(`ClinVar 评审星级 ${v}/${max}`, `ClinVar review: ${v} of ${max} stars`)}
    >
      {Array.from({ length: max }, (_, i) => (
        <span key={i} className={i < v ? "star on" : "star"} aria-hidden>
          {i < v ? "★" : "☆"}
        </span>
      ))}
    </span>
  );
}

export function SigBadge({ sig, stars, review }: { sig: string | null | undefined; stars?: number | null; review?: string | null }) {
  if (!sig) return <span className="muted">{t("无 ClinVar 记录", "No ClinVar record")}</span>;
  return (
    <span className="sig">
      <span className={`badge sig-${sigTone(sig)}`}>{sigLabel(sig)}</span>
      {stars !== undefined && stars !== null ? <Stars n={stars} /> : null}
      {review ? <span className="sig-review">{reviewLabel(review)}</span> : null}
    </span>
  );
}

export function TierBadge({ tier }: { tier: string }) {
  const info = TIER_BY_ID[tier];
  return (
    <span className={`tier-badge tier-${tier}`}>
      <Icon name={tier} size={14} />
      {info?.short ?? tier}
    </span>
  );
}

export function Pill({ children, tone = "neutral", title }: { children: ReactNode; tone?: string; title?: string }) {
  return (
    <span className={`pill pill-${tone}`} title={title}>
      {children}
    </span>
  );
}

export function ExtLink({ href, children, className }: { href: string; children: ReactNode; className?: string }) {
  return (
    <a className={`ext ${className ?? ""}`} href={href} target="_blank" rel="noopener noreferrer">
      {children}
      <Icon name="external" size={12} />
      <span className="sr-only">{t("（在新标签页打开外部网站）", " (opens an external website in a new tab)")}</span>
    </a>
  );
}

/** ClinVar · dbSNP · gnomAD for one variant. Only public identifiers leave the machine, and only on click. */
export function VariantLinks({
  v,
}: {
  v: { chrom: string; pos: number; ref: string; alt: string; rsid?: string | null; variation_id?: number | null };
}) {
  return (
    <span className="links">
      {v.variation_id ? (
        <ExtLink href={fmt.clinvarUrl(v.variation_id)}>ClinVar</ExtLink>
      ) : v.rsid ? (
        <ExtLink href={fmt.clinvarSearchUrl(v.rsid)}>ClinVar</ExtLink>
      ) : null}
      {v.rsid ? <ExtLink href={fmt.dbsnpUrl(v.rsid)}>dbSNP</ExtLink> : null}
      <ExtLink href={fmt.gnomadUrl(v)}>gnomAD</ExtLink>
    </span>
  );
}

// ---------------------------------------------------------------- genotype glyph

/**
 * Two circles = two copies. Filled = carries the queried allele, ring = reference,
 * half = a different allele, dashed with hatching = cannot tell.
 */
export function GenotypeGlyph({ status, size = 14 }: { status: string; size?: number }) {
  const cells: ("alt" | "ref" | "other" | "unk")[] =
    status === "het"
      ? ["alt", "ref"]
      : status === "hom"
        ? ["alt", "alt"]
        : status === "hemi"
          ? ["alt"]
          : status === "het_alt"
            ? ["alt", "other"]
            : status === "hom_ref"
              ? ["ref", "ref"]
              : status === "other_allele"
                ? ["other", "other"]
                : ["unk", "unk"];
  return (
    <span className="gt-glyph" aria-hidden style={{ ["--g" as string]: `${size}px` }}>
      {cells.map((c, i) => (
        <span key={i} className={`gt-cell gt-${c}`} />
      ))}
    </span>
  );
}

// ---------------------------------------------------------------- numbers

export function Stat({ label, value, unit, hint, tone }: { label: string; value: ReactNode; unit?: string; hint?: ReactNode; tone?: string }) {
  return (
    <div className={`stat ${tone ? `stat-${tone}` : ""}`}>
      <div className="stat-label">{label}</div>
      <div className="stat-value">
        {value}
        {unit ? <span className="stat-unit">{unit}</span> : null}
      </div>
      {hint ? <div className="stat-hint">{hint}</div> : null}
    </div>
  );
}

export function AfValue({ value, label }: { value: number | null | undefined; label?: string }) {
  const a = fmt.af(value);
  return (
    <span className={`af ${a.observed ? "" : "af-none"}`} title={a.hint}>
      {label ? <span className="af-label">{label}</span> : null}
      <span className="af-num">{a.text}</span>
      {a.hint && a.observed ? <span className="af-hint">{a.hint}</span> : null}
    </span>
  );
}

/** One line of call quality with the thresholds the screen uses. */
export function QualityLine({
  q,
  minGq = 30,
  minDp = 10,
}: {
  q: { filter?: string | null; gq?: number | null; dp?: number | null; vaf?: number | null; in_callable?: boolean | null; gt?: string | null; phased?: boolean | null };
  minGq?: number;
  minDp?: number;
}) {
  const filterOk = !q.filter || q.filter === "PASS";
  const gqOk = q.gq === null || q.gq === undefined || q.gq >= minGq;
  const dpOk = q.dp === null || q.dp === undefined || q.dp >= minDp;
  const callOk = q.in_callable !== false;
  return (
    <span className="quality">
      <span className={filterOk ? "q-ok" : "q-bad"} title={t("VCF FILTER 字段", "VCF FILTER field")}>
        FILTER {q.filter ?? "—"}
      </span>
      <span className={gqOk ? "q-ok" : "q-bad"} title={t(`基因型质量（≥ ${minGq} 视为可信）`, `Genotype quality (≥ ${minGq} is taken as reliable)`)}>
        GQ {q.gq ?? "—"}
      </span>
      <span className={dpOk ? "q-ok" : "q-bad"} title={t(`测序深度（≥ ${minDp} 视为可信）`, `Sequencing depth (≥ ${minDp} is taken as reliable)`)}>
        DP {q.dp ?? "—"}
      </span>
      {q.vaf !== undefined && q.vaf !== null ? (
        <span
          title={t(
            "变异等位基因比例（杂合约 50%，纯合约 100%）",
            "Share of reads with the variant allele (about 50% if heterozygous, about 100% if homozygous)",
          )}
        >
          VAF {fmt.vaf(q.vaf)}
        </span>
      ) : null}
      {q.gt ? (
        <span className="mono" title={q.phased ? t("已定相（| 分隔）", "Phased (separated by |)") : t("未定相", "Not phased")}>
          GT {q.gt}
        </span>
      ) : null}
      <span className={callOk ? "q-ok" : "q-bad"}>
        {q.in_callable === null || q.in_callable === undefined
          ? t("可评估区域：未知", "Callable regions: unknown")
          : callOk
            ? t("在可评估区域内", "Inside the callable regions")
            : t("在可评估区域外", "Outside the callable regions")}
      </span>
    </span>
  );
}

export function Mono({ children, title }: { children: ReactNode; title?: string }) {
  return (
    <span className="mono" title={title}>
      {children}
    </span>
  );
}

/** A long list shown short, with the rest one click away. */
export function MoreList({ items, max = 3, render }: { items: string[]; max?: number; render?: (s: string) => ReactNode }) {
  const [all, setAll] = useState(false);
  if (!items.length) return <span className="muted">—</span>;
  const shown = all ? items : items.slice(0, max);
  return (
    <span className="more-list">
      {shown.map((s, i) => (
        <span key={i} className="more-item">
          {render ? render(s) : s}
        </span>
      ))}
      {items.length > max ? (
        <button type="button" className="link-btn" onClick={() => setAll(!all)} aria-expanded={all}>
          {all ? t("收起", "Collapse") : t(`另外 ${items.length - max} 项`, `${items.length - max} more`)}
        </button>
      ) : null}
    </span>
  );
}
