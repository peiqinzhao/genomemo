import { useParams } from "react-router";
import { useApi } from "../api/client";
import type { NotebookEntry as Entry } from "../api/types";
import { Icon } from "../components/Icon";
import Markdown from "../components/Markdown";
import { Empty, ErrorState, Loading, PageHeader, Pill } from "../components/ui";
import { asList } from "../lib/format";
import { t } from "../lib/i18n";
import { CONFIDENCE } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

const KNOWN = new Set(["slug", "title", "date", "question", "samples", "genes", "variants", "confidence", "sources", "body"]);

export default function NotebookEntry() {
  const { slug = "" } = useParams();
  const { sampleId } = useSample();
  const { data, error, loading, reload } = useApi<Entry>(`/api/notebook/${encodeURIComponent(slug)}`);

  if (loading) return <div className="page"><Loading rows={6} /></div>;
  if (error?.status === 404)
    return (
      <div className="page">
        <PageHeader title={t("找不到这条记录", "Entry not found")} />
        <Empty title={t(`没有名为 “${slug}” 的笔记`, `There is no note named "${slug}"`)}>
          <p>
            {t(
              <>
                返回<SLink to="/notebook">已回答的问题</SLink>列表。
              </>,
              <>
                Back to the list of <SLink to="/notebook">Answered questions</SLink>.
              </>,
            )}
          </p>
        </Empty>
      </div>
    );
  if (error) return <div className="page"><ErrorState error={error} onRetry={reload} /></div>;
  if (!data) return null;

  const samples = asList(data.samples, /[,|]/);
  const genes = asList(data.genes, /[,|]/);
  const variants = asList(data.variants, /[,|]/);
  const sources = asList(data.sources, /[|]/);
  // Links from a note open the note's own sample when it names exactly one.
  const noteSample = samples.length === 1 ? samples[0] : sampleId;
  const extra = Object.entries(data).filter(([k, v]) => !KNOWN.has(k) && v !== null && v !== "");

  return (
    <div className="page page-narrow">
      <p className="crumbs">
        <SLink to="/notebook">{t("已回答的问题", "Answered questions")}</SLink> <Icon name="chevron" size={12} /> <span className="muted">{data.date}</span>
      </p>
      <PageHeader title={data.title ?? data.slug} lead={data.question ? t(`问题：${String(data.question)}`, `Question: ${String(data.question)}`) : undefined} />
      <dl className="nb-meta card">
        {data.date ? (
          <div>
            <dt>{t("日期", "Date")}</dt>
            <dd>{data.date}</dd>
          </div>
        ) : null}
        {data.confidence ? (
          <div>
            <dt>{t("可信度", "Confidence")}</dt>
            <dd>
              <Pill tone="neutral">{CONFIDENCE[String(data.confidence).toLowerCase()] ?? String(data.confidence)}</Pill>
            </dd>
          </div>
        ) : null}
        {samples.length ? (
          <div>
            <dt>{t("样本", "Samples")}</dt>
            <dd>
              {samples.map((s) => (
                <SLink key={s} to={`/?s=${encodeURIComponent(s)}`} className="tag">
                  {s}
                </SLink>
              ))}
            </dd>
          </div>
        ) : null}
        {genes.length ? (
          <div>
            <dt>{t("基因", "Genes")}</dt>
            <dd>
              {genes.map((g) => (
                <SLink key={g} to={`/gene/${encodeURIComponent(g)}?s=${noteSample ?? ""}`} className="tag mono">
                  {g}
                </SLink>
              ))}
            </dd>
          </div>
        ) : null}
        {variants.length ? (
          <div>
            <dt>{t("位点", "Sites")}</dt>
            <dd>
              {variants.map((v) =>
                /^rs\d+$/i.test(v) ? (
                  <SLink key={v} to={`/variant?rsid=${v}&s=${noteSample ?? ""}`} className="tag mono">
                    {v}
                  </SLink>
                ) : (
                  <span key={v} className="tag mono">
                    {v}
                  </span>
                ),
              )}
            </dd>
          </div>
        ) : null}
        {sources.length ? (
          <div className="nb-meta-wide">
            <dt>{t("来源", "Sources")}</dt>
            <dd>
              <ul className="plain-list">
                {sources.map((s) => (
                  <li key={s}>{s}</li>
                ))}
              </ul>
            </dd>
          </div>
        ) : null}
        {extra.map(([k, v]) => (
          <div key={k}>
            <dt className="mono">{k}</dt>
            <dd>{Array.isArray(v) ? v.join(t("、", ", ")) : typeof v === "object" ? JSON.stringify(v) : String(v)}</dd>
          </div>
        ))}
      </dl>
      <article className="card nb-body">
        <Markdown source={data.body} />
      </article>
    </div>
  );
}
