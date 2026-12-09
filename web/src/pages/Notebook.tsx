import { useApi } from "../api/client";
import type { NotebookMeta } from "../api/types";
import { Empty, ErrorState, Loading, PageHeader, Pill } from "../components/ui";
import { asList } from "../lib/format";
import { t } from "../lib/i18n";
import { CONFIDENCE } from "../lib/labels";
import { SLink } from "../lib/sample";

export default function Notebook() {
  const { data, error, loading, reload } = useApi<NotebookMeta[]>("/api/notebook");
  return (
    <div className="page">
      <PageHeader
        title={t("已回答的问题", "Answered questions")}
        lead={t(
          <>
            这里是存档，只能回看。想问问题，去<SLink to="/chat">提问</SLink>页，或在这个项目的 Claude Code
            对话里直接问（能做更深入的分析）。保存下来的回答是一篇笔记（data/notebook/），写明结论、证据、局限和复现方法。
          </>,
          <>
            This is an archive, for reading back only. To ask a question, go to the <SLink to="/chat">Ask</SLink> page, or
            ask directly in a Claude Code conversation in this project (it can go deeper). A saved answer is a note
            (data/notebook/) that sets out the conclusion, the evidence, the limits and how to reproduce it.
          </>,
        )}
      />
      {loading ? <Loading rows={3} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data && !data.length ? (
        <Empty title={t("还没有记录", "No entries yet")}>
          <p>
            {t(
              "回答问题后，把答案保存为 data/notebook/YYYY-MM-DD-slug.md（带 front matter），这里就会出现。",
              "After answering a question, save the answer as data/notebook/YYYY-MM-DD-slug.md (with front matter) and it will appear here.",
            )}
          </p>
        </Empty>
      ) : null}
      {data?.length ? (
        <ul className="nb-list">
          {data.map((e) => (
            <li key={e.slug}>
              <SLink to={`/notebook/${encodeURIComponent(e.slug)}`} className="nb-card">
                <div className="nb-top">
                  <span className="nb-date">{e.date ?? ""}</span>
                  {e.confidence ? <Pill tone="neutral">{t("可信度：", "Confidence: ")}{CONFIDENCE[String(e.confidence).toLowerCase()] ?? String(e.confidence)}</Pill> : null}
                </div>
                <h2 className="nb-title">{e.title ?? e.slug}</h2>
                {e.question ? <p className="nb-q">{String(e.question)}</p> : null}
                <div className="nb-tags">
                  {asList(e.samples, /[,|]/).map((s) => (
                    <span key={`s-${s}`} className="tag">
                      {s}
                    </span>
                  ))}
                  {asList(e.genes, /[,|]/).map((g) => (
                    <span key={`g-${g}`} className="tag mono">
                      {g}
                    </span>
                  ))}
                  {asList(e.variants, /[,|]/).map((v) => (
                    <span key={`v-${v}`} className="tag mono">
                      {v}
                    </span>
                  ))}
                </div>
              </SLink>
            </li>
          ))}
        </ul>
      ) : null}
    </div>
  );
}
