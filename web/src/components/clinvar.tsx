import * as fmt from "../lib/format";
import { plural, t } from "../lib/i18n";
import { csqLabel, parseConflicts, reviewLabel } from "../lib/labels";
import type { ClinvarHit } from "../api/types";
import { ExtLink, MoreList, SigBadge } from "./ui";

/** Submitter disagreement drawn as a small stacked bar plus counts (conflict is a first-class state). */
export function ConflictBar({ raw }: { raw: string | null | undefined }) {
  const parts = parseConflicts(raw);
  if (!parts.length) return null;
  const total = parts.reduce((a, p) => a + p.n, 0);
  return (
    <div className="conflict">
      <div
        className="conflict-bar"
        role="img"
        aria-label={t(
          `提交者分类：${parts.map((p) => `${p.label} ${p.n}`).join("，")}`,
          `Submitters' classifications: ${parts.map((p) => `${p.label} ${p.n}`).join(", ")}`,
        )}
      >
        {parts.map((p, i) => (
          <span key={i} className={`conflict-part conf-${p.tone}`} style={{ flexGrow: p.n }} title={t(`${p.label}：${p.n} 个提交者`, `${p.label}: ${plural(p.n, "submitter", "submitters")}`)} />
        ))}
      </div>
      <div className="conflict-legend">
        {parts.map((p, i) => (
          <span key={i} className="conflict-item">
            <span className={`legend-swatch conf-${p.tone}`} aria-hidden />
            {p.label} <strong>{p.n}</strong>
          </span>
        ))}
        <span className="muted small">{t(<>共 {total} 个提交</>, <>{plural(total, "submission", "submissions")} in all</>)}</span>
      </div>
    </div>
  );
}

export function ClinvarEntry({ c }: { c: ClinvarHit }) {
  const conds = fmt.conditions(c.conditions);
  return (
    <div className="clinvar-entry">
      <div className="clinvar-head">
        <SigBadge sig={c.sig} stars={c.stars} />
        {c.gene ? <span className="mono strong">{c.gene}</span> : null}
        {c.variation_id ? <ExtLink href={fmt.clinvarUrl(c.variation_id)}>ClinVar {c.variation_id}</ExtLink> : null}
      </div>
      <dl className="kv kv-tight">
        <dt>{t("评审状态", "Review status")}</dt>
        <dd>{reviewLabel(c.review_status)}</dd>
        {c.clnsig ? (
          <>
            <dt>{t("原始分类", "Original classification")}</dt>
            <dd className="mono small">{c.clnsig}</dd>
          </>
        ) : null}
        {c.consequence ? (
          <>
            <dt>{t("ClinVar 记录的后果", "Consequence recorded in ClinVar")}</dt>
            <dd>{csqLabel(c.consequence)}</dd>
          </>
        ) : null}
        <dt>{t("相关疾病/性状", "Related diseases/traits")}</dt>
        <dd>
          <MoreList items={conds} max={4} />
        </dd>
      </dl>
      {c.clnsigconf ? <ConflictBar raw={c.clnsigconf} /> : null}
    </div>
  );
}
