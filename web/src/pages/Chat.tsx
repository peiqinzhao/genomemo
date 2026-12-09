import { LANG_HEADERS, t } from "../lib/i18n";
import { useCallback, useEffect, useRef, useState, type KeyboardEvent } from "react";
import { useSearchParams } from "react-router";
import { ApiError, apiGet, apiSend, forgetCached, withQuery } from "../api/client";
import { Icon } from "../components/Icon";
import Markdown from "../components/Markdown";
import { Loading, PageHeader } from "../components/ui";
import { CHAT_ERRORS, TOOL_LABELS } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

// The chat page. Questions go to the local API (/api/chat), which calls Claude with the same
// tools the MCP server offers and streams the reply back as server-sent events. Nothing here
// talks to another host; the credentials never reach the browser.

interface TextPart {
  type: "text";
  text: string;
}
interface ToolPart {
  type: "tool";
  id: string;
  name: string;
  input?: Record<string, unknown>;
  ok?: boolean;
  summary?: string;
  pending?: boolean;
}
type Part = TextPart | ToolPart;

interface Usage {
  input_tokens: number;
  output_tokens: number;
  cache_read_tokens: number;
  cache_write_tokens: number;
  requests: number;
  cost_usd: number | null;
}
interface Turn {
  question: string;
  parts: Part[];
  at: string;
  model: string;
  served_by: string[];
  stop_reason: string;
  usage: Usage;
  note?: string;
}
interface Conversation {
  id: string;
  sample: string;
  model: string;
  effort?: string;
  title: string | null;
  updated: string;
  turns: Turn[];
  cost_usd: number | null;
}
interface ConversationRow {
  id: string;
  title: string | null;
  updated: string;
  turns: number;
}
interface ModelInfo {
  id: string;
  label: string;
  note: string;
}
interface ChatStatus {
  available: boolean;
  reason?: string;
  models: ModelInfo[];
  default_model: string;
  efforts?: string[];
  default_effort?: string;
}
type ChatEvent =
  | { type: "thinking" }
  | { type: "text"; text: string }
  | { type: "tool_start"; id: string; name: string }
  | { type: "tool_input"; id: string; input: Record<string, unknown> }
  | { type: "tool_end"; id: string; ok: boolean; summary: string }
  | { type: "reset"; keep: number }
  | { type: "done"; turn: Turn; conversation: Conversation }
  | { type: "error"; kind: string; message: string; category?: string | null };

interface Live {
  question: string;
  parts: Part[];
  thinking: boolean;
}
interface Failure {
  kind: string;
  message: string;
}

const MODEL_NOTES: Record<string, string> = {
  "claude-opus-5-5": t("最强（默认）", "Strongest (default)"),
  "claude-sonnet-5-5": t("约一半价格", "About half the price"),
  "claude-haiku-5-5": t("最快最便宜", "Fastest and cheapest"),
};

// How hard the model works on one question (the API's `effort`). Fixed when a conversation starts.
const EFFORT_LABELS: Record<string, string> = {
  low: t("快速（想得少，最省）", "Quick (thinks less, cheapest)"),
  medium: t("标准（默认）", "Standard (default)"),
  high: t("深入（更慢、更贵）", "Thorough (slower, costs more)"),
  xhigh: t("很深入", "Very thorough"),
  max: t("最深入", "Most thorough"),
};

const SUGGESTIONS = t(
  ["我对哪些药物需要特别注意？", "我是哪些遗传病的携带者？这对生育意味着什么？", "我喝酒会脸红吗？", "这份数据看不到什么？"],
  [
    "Which drugs do I need to be especially careful with?",
    "Which inherited diseases am I a carrier of? What does that mean for having children?",
    "Will my face turn red when I drink alcohol?",
    "What can these data not see?",
  ],
);

const currentKey = (sample: string) => `lg.chat.current.${sample}`;

function remember(sample: string, id: string | null) {
  try {
    if (id) localStorage.setItem(currentKey(sample), id);
    else localStorage.removeItem(currentKey(sample));
  } catch {
    /* storage unavailable */
  }
}

function remembered(sample: string): string | null {
  try {
    return localStorage.getItem(currentKey(sample));
  } catch {
    return null;
  }
}

function money(usd: number | null | undefined): string | null {
  if (usd === null || usd === undefined) return null;
  return t(`约 $${usd < 0.1 ? usd.toFixed(3) : usd.toFixed(2)}`, `about $${usd < 0.1 ? usd.toFixed(3) : usd.toFixed(2)}`);
}

/** The one argument worth showing next to a tool's name. */
function toolArg(part: ToolPart): string {
  const i = part.input ?? {};
  if (part.name === "genotype_site" && i.chrom) return `${i.chrom}:${i.pos} ${i.ref}>${i.alt}`;
  for (const key of ["rsid", "gene", "drug", "table", "slug", "category", "tier", "query"]) {
    const v = i[key];
    if (typeof v === "string" && v) return v.length > 70 ? `${v.slice(0, 70)}…` : v;
  }
  return "";
}

function applyEvent(live: Live, e: ChatEvent): Live {
  switch (e.type) {
    case "thinking":
      return { ...live, thinking: true };
    case "text": {
      const parts = live.parts.slice();
      const last = parts[parts.length - 1];
      if (last?.type === "text") parts[parts.length - 1] = { ...last, text: last.text + e.text };
      else parts.push({ type: "text", text: e.text });
      return { ...live, parts, thinking: false };
    }
    case "tool_start":
      return { ...live, thinking: false, parts: [...live.parts, { type: "tool", id: e.id, name: e.name, pending: true }] };
    case "tool_input":
      return { ...live, parts: live.parts.map((p) => (p.type === "tool" && p.id === e.id ? { ...p, input: e.input } : p)) };
    case "tool_end":
      return {
        ...live,
        thinking: true, // the model reads the results next
        parts: live.parts.map((p) => (p.type === "tool" && p.id === e.id ? { ...p, ok: e.ok, summary: e.summary, pending: false } : p)),
      };
    case "reset":
      return { ...live, parts: live.parts.slice(0, e.keep) };
    default:
      return live;
  }
}

function ToolChip({ part }: { part: ToolPart }) {
  const arg = toolArg(part);
  const state = part.pending ? "pending" : part.ok === false ? "failed" : "ok";
  return (
    <details className={`chat-tool chat-tool-${state}`}>
      <summary>
        <Icon name="search" size={12} />
        <span className="chat-tool-name">{TOOL_LABELS[part.name] ?? part.name}</span>
        {arg ? <span className="chat-tool-arg mono">{arg}</span> : null}
        {part.pending ? <span className="chat-tool-state">{t("查询中…", "Looking up…")}</span> : null}
        {part.ok === false ? <span className="chat-tool-state">{t("未成功", "Failed")}</span> : null}
      </summary>
      <div className="chat-tool-body">
        <div>
          <span className="chat-tool-key">{t("工具", "Tool")}</span>
          <span className="mono">{part.name}</span>
        </div>
        {part.input ? (
          <div>
            <span className="chat-tool-key">{t("参数", "Input")}</span>
            <span className="mono">{JSON.stringify(part.input)}</span>
          </div>
        ) : null}
        {part.summary ? (
          <div>
            <span className="chat-tool-key">{t("返回", "Result")}</span>
            <span>{part.summary}</span>
          </div>
        ) : null}
      </div>
    </details>
  );
}

function Parts({ parts }: { parts: Part[] }) {
  // Consecutive tool calls sit on one row; text renders as Markdown.
  const blocks: (TextPart | ToolPart[])[] = [];
  for (const p of parts) {
    const last = blocks[blocks.length - 1];
    if (p.type === "tool" && Array.isArray(last)) last.push(p);
    else blocks.push(p.type === "tool" ? [p] : p);
  }
  return (
    <>
      {blocks.map((b, i) =>
        Array.isArray(b) ? (
          <div className="chat-tools" key={`tools-${i}`}>
            {b.map((t) => (
              <ToolChip key={t.id} part={t} />
            ))}
          </div>
        ) : (
          <Markdown key={`text-${i}`} source={b.text} />
        ),
      )}
    </>
  );
}

function TurnFooter({
  turn,
  modelLabel,
  noteState,
  onSaveNote,
}: {
  turn: Turn;
  modelLabel: (id: string) => string;
  noteState: "saving" | Failure | undefined;
  onSaveNote: () => void;
}) {
  const cost = money(turn.usage.cost_usd);
  const u = turn.usage;
  const tokens = t(
    `输入 ${u.input_tokens + u.cache_read_tokens + u.cache_write_tokens}（其中缓存命中 ${u.cache_read_tokens}）· 输出 ${u.output_tokens} · ${u.requests} 次请求`,
    `Input ${u.input_tokens + u.cache_read_tokens + u.cache_write_tokens} (${u.cache_read_tokens} of them cache hits) · output ${u.output_tokens} · ${u.requests} ${u.requests === 1 ? "request" : "requests"}`,
  );
  const others = turn.served_by.filter((m) => m !== turn.model);
  return (
    <footer className="chat-foot">
      <span className="chat-meta" title={tokens}>
        {modelLabel(turn.model)}
        {cost ? ` · ${cost}` : ` · ${u.input_tokens + u.output_tokens} tokens`}
      </span>
      {others.length ? (
        <span className="chat-meta chat-warn">
          {t(
            <>这一轮由备用模型 {others.map(modelLabel).join("、")} 回答</>,
            <>
              This turn was answered by the fallback {others.length === 1 ? "model" : "models"} {others.map(modelLabel).join(", ")}
            </>,
          )}
        </span>
      ) : null}
      {turn.stop_reason === "max_tokens" ? <span className="chat-meta chat-warn">{t("回答达到长度上限，可能不完整", "The answer reached the length limit and may be incomplete")}</span> : null}
      <span className="chat-foot-gap" />
      {turn.note ? (
        <SLink to={`/notebook/${encodeURIComponent(turn.note)}`} className="chat-note-link">
          <Icon name="book" size={13} /> {t("已存为笔记", "Saved as a note")}
        </SLink>
      ) : noteState === "saving" ? (
        <span className="chat-meta">{t("正在整理成笔记，约半分钟…", "Writing it up as a note, about half a minute…")}</span>
      ) : (
        <button
          type="button"
          className="btn btn-small btn-ghost"
          onClick={onSaveNote}
          title={t(
            "让模型把这条回答整理成一篇笔记（结论、证据、局限、复现），存到“已回答的问题”。会再花一点费用。",
            'Ask the model to write this answer up as a note (conclusion, evidence, limits, how to reproduce) and save it under "Answered questions". This costs a little more.',
          )}
        >
          <Icon name="book" size={13} /> {t("存为笔记", "Save as note")}
        </button>
      )}
      {noteState && noteState !== "saving" ? <span className="chat-meta chat-warn">{t(<>没存成：{CHAT_ERRORS[noteState.kind] ?? noteState.message}</>, <>Not saved: {CHAT_ERRORS[noteState.kind] ?? noteState.message}</>)}</span> : null}
    </footer>
  );
}

function Setup({ status }: { status: ChatStatus }) {
  return (
    <div className="callout callout-unknown chat-setup">
      <Icon name="unknown" size={16} />
      <div>
        <p>
          <strong>{t("还不能提问：", "You cannot ask questions yet: ")}</strong>
          {status.reason === "sdk_missing"
            ? t("没有安装 anthropic 包，运行 uv sync 后重启 genomemo serve。", "The anthropic package is not installed: run uv sync, then restart genomemo serve.")
            : t("这台电脑上没有 Claude API 的凭证。", "There are no Claude API credentials on this computer.")}
        </p>
        {status.reason === "sdk_missing" ? null : (
          <>
            <p>{t("任选一种方式，然后刷新本页：", "Choose either way, then reload this page:")}</p>
            <ul>
              <li>
                {t(
                  <>
                    在终端运行 <code>ant auth login</code>，用浏览器登录 Claude Console（不用手动创建密钥）。
                  </>,
                  <>
                    Run <code>ant auth login</code> in a terminal and sign in to the Claude Console in the browser (no need to
                    create a key by hand).
                  </>,
                )}
              </li>
              <li>
                {t(
                  <>
                    或者设置环境变量 <code>ANTHROPIC_API_KEY</code> 后重启 <code>uv run genomemo serve</code>。
                  </>,
                  <>
                    Or set the environment variable <code>ANTHROPIC_API_KEY</code>, then restart <code>uv run genomemo serve</code>.
                  </>,
                )}
              </li>
            </ul>
            <p className="muted">
              {t(
                "Claude API 按用量计费，记在 Claude Console 账户上，和 claude.ai 的订阅是分开的。凭证只留在本机，不会进入浏览器，也不会写进这个项目。",
                "The Claude API is billed by usage, to your Claude Console account, separately from a claude.ai subscription. The credentials stay on this machine only: they never reach the browser and are never written into this project.",
              )}
            </p>
          </>
        )}
      </div>
    </div>
  );
}

export default function Chat() {
  const { sample } = useSample();
  const sampleId = sample?.id ?? "";
  const [params, setParams] = useSearchParams();
  const asked = params.get("q") ?? "";

  const [status, setStatus] = useState<ChatStatus | null>(null);
  const [statusError, setStatusError] = useState<string | null>(null);
  const [conv, setConv] = useState<Conversation | null>(null);
  const [recent, setRecent] = useState<ConversationRow[]>([]);
  const [model, setModel] = useState("");
  const [effort, setEffort] = useState("");
  const [draft, setDraft] = useState(asked);
  const [live, setLive] = useState<Live | null>(null);
  const [failure, setFailure] = useState<Failure | null>(null);
  const [notes, setNotes] = useState<Record<number, "saving" | Failure>>({});
  const abort = useRef<AbortController | null>(null);
  const end = useRef<HTMLDivElement | null>(null);
  const box = useRef<HTMLTextAreaElement | null>(null);

  const modelLabel = useCallback((id: string) => status?.models.find((m) => m.id === id)?.label ?? id, [status]);

  useEffect(() => {
    apiGet<ChatStatus>("/api/chat/status")
      .then((s) => {
        setStatus(s);
        setModel((m) => m || s.default_model);
        setEffort((e) => e || s.default_effort || "medium");
      })
      .catch((e: unknown) => setStatusError(e instanceof ApiError ? e.detail : String(e)));
  }, []);

  const loadRecent = useCallback(() => {
    if (!sampleId) return;
    apiGet<ConversationRow[]>(withQuery("/api/chat/conversations", { sample: sampleId }))
      .then(setRecent)
      .catch(() => setRecent([]));
  }, [sampleId]);

  const open = useCallback(
    (id: string | null) => {
      setFailure(null);
      setNotes({});
      if (!id) {
        setConv(null);
        remember(sampleId, null);
        return;
      }
      apiGet<Conversation>(`/api/chat/conversations/${id}`)
        .then((c) => {
          setConv(c);
          remember(sampleId, c.id);
        })
        .catch(() => {
          setConv(null);
          remember(sampleId, null);
        });
    },
    [sampleId],
  );

  // On arrival or when the sample changes: a question passed in the URL starts a new
  // conversation; otherwise pick up the one this browser was last in for this sample.
  useEffect(() => {
    if (!sampleId) return;
    loadRecent();
    open(asked ? null : remembered(sampleId));
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [sampleId]);

  useEffect(() => {
    if (asked) box.current?.focus();
  }, [asked]);

  // Follow the answer while it streams, unless the reader has scrolled up to read.
  useEffect(() => {
    const nearBottom = window.innerHeight + window.scrollY >= document.documentElement.scrollHeight - 240;
    if (live && nearBottom) end.current?.scrollIntoView({ block: "end" });
  }, [live]);

  const send = useCallback(async () => {
    const text = draft.trim();
    if (!text || live || !sampleId) return;
    setFailure(null);
    setDraft("");
    setLive({ question: text, parts: [], thinking: true });
    if (asked) {
      setParams(
        (p) => {
          const n = new URLSearchParams(p);
          n.delete("q");
          return n;
        },
        { replace: true },
      );
    }
    const ctl = new AbortController();
    abort.current = ctl;
    let finished = false;
    const fail = (f: Failure) => {
      finished = true;
      setFailure(f);
      setDraft((d) => d || text); // nothing was saved: give the question back
    };
    try {
      let c = conv;
      if (!c) {
        c = await apiSend<Conversation>("POST", "/api/chat/conversations", { sample: sampleId, model: model || undefined, effort: effort || undefined });
        setConv(c);
        remember(sampleId, c.id);
      }
      const res = await fetch(`/api/chat/conversations/${c.id}/messages`, {
        method: "POST",
        headers: { "Content-Type": "application/json", Accept: "text/event-stream", ...LANG_HEADERS },
        body: JSON.stringify({ text }),
        signal: ctl.signal,
      });
      if (!res.ok || !res.body) {
        fail({ kind: res.status === 404 ? "not_found" : "internal", message: `${res.status} ${res.statusText}` });
        return;
      }
      const reader = res.body.getReader();
      const decoder = new TextDecoder();
      let buffer = "";
      for (;;) {
        const { done, value } = await reader.read();
        if (done) break;
        buffer += decoder.decode(value, { stream: true });
        let cut = buffer.indexOf("\n\n");
        while (cut >= 0) {
          const chunk = buffer.slice(0, cut);
          buffer = buffer.slice(cut + 2);
          cut = buffer.indexOf("\n\n");
          for (const line of chunk.split("\n")) {
            if (!line.startsWith("data: ")) continue;
            const e = JSON.parse(line.slice(6)) as ChatEvent;
            if (e.type === "done") {
              finished = true;
              setConv(e.conversation);
            } else if (e.type === "error") {
              fail({ kind: e.kind, message: e.message });
            } else {
              setLive((l) => (l ? applyEvent(l, e) : l));
            }
          }
        }
      }
      if (!finished) fail({ kind: "connection", message: "The stream ended early." });
    } catch (e) {
      if (ctl.signal.aborted) fail({ kind: "stopped", message: "stopped" });
      else if (e instanceof ApiError) fail({ kind: e.status === 404 ? "not_found" : "internal", message: e.detail });
      else fail({ kind: "internal", message: t("无法连接本地 API", "Cannot connect to the local API") });
    } finally {
      abort.current = null;
      setLive(null);
      loadRecent();
    }
  }, [asked, conv, draft, effort, live, loadRecent, model, sampleId, setParams]);

  const saveNote = useCallback(
    async (index: number) => {
      if (!conv) return;
      setNotes((n) => ({ ...n, [index]: "saving" }));
      try {
        const r = await apiSend<{ slug: string }>("POST", `/api/chat/conversations/${conv.id}/turns/${index}/note`);
        forgetCached("/api/notebook");
        setConv((c) => (c ? { ...c, turns: c.turns.map((t, i) => (i === index ? { ...t, note: r.slug } : t)) } : c));
        setNotes((n) => {
          const { [index]: _done, ...rest } = n;
          return rest;
        });
      } catch (e) {
        const detail = e instanceof ApiError ? e.detail : String(e);
        setNotes((n) => ({ ...n, [index]: { kind: "note", message: detail } }));
      }
    },
    [conv],
  );

  const onKey = (e: KeyboardEvent<HTMLTextAreaElement>) => {
    // Enter sends; Shift+Enter is a new line. Never send while an input method is composing
    // (the Enter that confirms a Chinese candidate must not submit the question).
    if (e.key === "Enter" && !e.shiftKey && !e.nativeEvent.isComposing) {
      e.preventDefault();
      void send();
    }
  };

  if (statusError)
    return (
      <div className="page">
        <PageHeader title={t("提问", "Ask")} />
        <div className="callout callout-act">{t(<>无法读取聊天状态：{statusError}</>, <>Cannot read the chat status: {statusError}</>)}</div>
      </div>
    );
  if (!status) return <div className="page"><PageHeader title={t("提问", "Ask")} /><Loading rows={2} /></div>;

  const turns = conv?.turns ?? [];
  const empty = !turns.length && !live;
  const total = money(conv?.cost_usd);

  return (
    <div className="page chat-page">
      <PageHeader
        title={t("提问", "Ask")}
        lead={t(
          "用大白话问关于这份基因组的问题。它会先查这台电脑上的数据再回答，同一个对话里可以接着追问。",
          "Ask questions about this genome in plain words. It looks up the data on this computer before it answers, and you can ask follow-up questions in the same conversation.",
        )}
      />

      <div className="callout callout-neutral chat-notice">
        <Icon name="shield" size={16} />
        <span>
          {t(
            <>
              回答由 Claude（Anthropic 的模型）生成。它查到的结果（包括基因型）会发送给 Anthropic，费用记在你的 Claude Console 账户上；对话保存在本机的
              data/chats/。<strong>这不是临床检测</strong>，任何医疗决定之前都要先在临床实验室确认。
            </>,
            <>
              Answers are written by Claude (Anthropic's model). The results it looks up (genotypes included) are sent to
              Anthropic, and the cost goes to your Claude Console account; conversations are saved on this machine in
              data/chats/. <strong>This is not a clinical test</strong>: confirm in a clinical laboratory before any medical
              decision.
            </>,
          )}
        </span>
      </div>

      {!status.available ? (
        <Setup status={status} />
      ) : (
        <>
          <div className="chat-bar">
            <button type="button" className="btn btn-small" onClick={() => open(null)} disabled={Boolean(live) || !conv}>
              {t("新对话", "New conversation")}
            </button>
            {recent.length ? (
              <label className="chat-pick">
                <span>{t("最近的对话", "Recent conversations")}</span>
                <select value={conv?.id ?? ""} onChange={(e) => open(e.target.value || null)} disabled={Boolean(live)}>
                  <option value="">{t("（新对话）", "(new conversation)")}</option>
                  {recent.map((r) => (
                    <option key={r.id} value={r.id}>
                      {(r.title ?? t("未命名", "Untitled")) + ` · ${r.updated.slice(0, 10)}`}
                    </option>
                  ))}
                </select>
              </label>
            ) : null}
            <span className="chat-foot-gap" />
            {conv ? (
              <span className="chat-meta">
                {modelLabel(conv.model)}
                {conv.effort && conv.effort !== "medium" ? ` · ${EFFORT_LABELS[conv.effort] ?? conv.effort}` : ""}
                {total ? t(` · 本对话累计 ${total}`, ` · ${total} for this conversation so far`) : ""}
              </span>
            ) : (
              <>
                <label className="chat-pick">
                  <span>{t("模型", "Model")}</span>
                  <select value={model} onChange={(e) => setModel(e.target.value)}>
                    {status.models.map((m) => (
                      <option key={m.id} value={m.id}>
                        {m.label}
                        {MODEL_NOTES[m.id] ? ` · ${MODEL_NOTES[m.id]}` : ""}
                      </option>
                    ))}
                  </select>
                </label>
                <label
                  className="chat-pick"
                  title={t(
                    "模型在一个问题上花多少力气：想得多深、查多少次数据。一个对话开始后不能再改。",
                    "How much effort the model puts into one question: how deeply it thinks and how many times it looks up the data. It cannot be changed once a conversation has started.",
                  )}
                >
                  <span>{t("思考深度", "Thinking depth")}</span>
                  <select value={effort} onChange={(e) => setEffort(e.target.value)}>
                    {(status.efforts ?? ["medium"]).map((e) => (
                      <option key={e} value={e}>
                        {EFFORT_LABELS[e] ?? e}
                      </option>
                    ))}
                  </select>
                </label>
              </>
            )}
          </div>

          <div className="chat-log" aria-live="polite">
            {empty ? (
              <div className="chat-empty">
                <p>{t("可以这样问（点一下填进输入框）：", "You could ask, for example (click one to put it in the box):")}</p>
                <div className="chat-suggest">
                  {SUGGESTIONS.map((s) => (
                    <button key={s} type="button" className="btn btn-small btn-ghost" onClick={() => { setDraft(s); box.current?.focus(); }}>
                      {s}
                    </button>
                  ))}
                </div>
                <p className="muted">
                  {t(
                    "它能查基因型、基因、临床发现、用药和性状，也能读已保存的笔记；它不能联网查文献。需要更深入的分析（新的数据源、写代码）时，在 Claude Code 里问。",
                    "It can look up genotypes, genes, clinical findings, drugs and traits, and read saved notes; it cannot search the literature online. For deeper analysis (new data sources, writing code), ask in Claude Code.",
                  )}
                </p>
              </div>
            ) : null}

            {turns.map((t, i) => (
              <article className="chat-turn" key={`${t.at}-${i}`}>
                <div className="chat-q">{t.question}</div>
                <div className="chat-a">
                  <Parts parts={t.parts} />
                  <TurnFooter turn={t} modelLabel={modelLabel} noteState={notes[i]} onSaveNote={() => void saveNote(i)} />
                </div>
              </article>
            ))}

            {live ? (
              <article className="chat-turn chat-live">
                <div className="chat-q">{live.question}</div>
                <div className="chat-a">
                  <Parts parts={live.parts} />
                  {live.thinking ? <p className="chat-thinking">{t("正在思考…", "Thinking…")}</p> : null}
                </div>
              </article>
            ) : null}

            {failure ? (
              <div className="callout callout-act chat-failure" role="alert">
                <Icon name="alert" size={16} />
                <span>{CHAT_ERRORS[failure.kind] ?? failure.message}</span>
              </div>
            ) : null}
            <div ref={end} />
          </div>

          <form
            className="chat-compose"
            onSubmit={(e) => {
              e.preventDefault();
              void send();
            }}
          >
            <textarea
              ref={box}
              value={draft}
              onChange={(e) => setDraft(e.target.value)}
              onKeyDown={onKey}
              rows={Math.min(8, Math.max(2, draft.split("\n").length))}
              maxLength={8000}
              placeholder={
                turns.length
                  ? t("接着问…（Enter 发送，Shift+Enter 换行）", "Ask a follow-up… (Enter sends, Shift+Enter for a new line)")
                  : t("输入你的问题…（Enter 发送，Shift+Enter 换行）", "Type your question… (Enter sends, Shift+Enter for a new line)")
              }
              aria-label={t("问题", "Question")}
            />
            {live ? (
              <button type="button" className="btn" onClick={() => abort.current?.abort()} title={t("停止这一轮；不会保存", "Stop this turn; it will not be saved")}>
                <Icon name="stop" size={14} /> {t("停止", "Stop")}
              </button>
            ) : (
              <button type="submit" className="btn btn-primary" disabled={!draft.trim()}>
                <Icon name="send" size={14} /> {t("发送", "Send")}
              </button>
            )}
          </form>
        </>
      )}
    </div>
  );
}
