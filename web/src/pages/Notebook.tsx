import { useApi } from "../api/client";
import type { NotebookMeta } from "../api/types";
import { Empty, ErrorState, Loading, PageHeader, Pill } from "../components/ui";
import { asList } from "../lib/format";
import { CONFIDENCE } from "../lib/labels";
import { SLink } from "../lib/sample";

export default function Notebook() {
  const { data, error, loading, reload } = useApi<NotebookMeta[]>("/api/notebook");
  return (
    <div className="page">
      <PageHeader
        title="已回答的问题"
        lead={
          <>
            这里是存档，只能回看。想问问题，去<SLink to="/chat">提问</SLink>页，或在这个项目的 Claude Code
            对话里直接问（能做更深入的分析）。保存下来的回答是一篇笔记（data/notebook/），写明结论、证据、局限和复现方法。
          </>
        }
      />
      {loading ? <Loading rows={3} /> : null}
      {error ? <ErrorState error={error} onRetry={reload} /> : null}
      {data && !data.length ? (
        <Empty title="还没有记录">
          <p>回答问题后，把答案保存为 data/notebook/YYYY-MM-DD-slug.md（带 front matter），这里就会出现。</p>
        </Empty>
      ) : null}
      {data?.length ? (
        <ul className="nb-list">
          {data.map((e) => (
            <li key={e.slug}>
              <SLink to={`/notebook/${encodeURIComponent(e.slug)}`} className="nb-card">
                <div className="nb-top">
                  <span className="nb-date">{e.date ?? ""}</span>
                  {e.confidence ? <Pill tone="neutral">可信度：{CONFIDENCE[String(e.confidence).toLowerCase()] ?? String(e.confidence)}</Pill> : null}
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
