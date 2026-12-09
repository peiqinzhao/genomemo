"""Chat inside the web UI: Claude answers questions about one sample through `tools.py`.

How it works
  - One conversation is one JSON file under data/chats/ (git-ignored with the rest of data/).
    It holds `messages`, the history exactly as it is sent to the API, and `turns`, what the
    page shows. `messages` is append-only: thinking blocks are valid only while everything
    before them is byte-identical, so a turn is added whole or not at all, and nothing earlier
    is ever edited. A conversation keeps the model it was started with for the same reason.
  - A question runs a loop: stream a reply; if it asks for tools, run them through
    `tools.run_tool` (same typed tools as the MCP server, input validated there) and send the
    results back; stop when the reply has no tool call. Events go to the browser as
    server-sent events while this happens.
  - Nothing is saved for a turn that fails, is refused or is cut off inside a tool call.
  - "Save as note" asks the model, in a side request that is not added to the history, to
    rewrite one answer as a notebook entry (structured output), and writes data/notebook/.

Privacy: what the tools return (genotypes included) is sent to the Claude API under the
credentials found on this machine (`ant auth login` profile, or ANTHROPIC_API_KEY). No key is
stored by this project and none reaches the browser.
"""

from __future__ import annotations

import datetime as dt
import json
import logging
import os
import re
import secrets
import threading
from collections.abc import Iterator
from pathlib import Path
from typing import Any
from urllib.parse import urlsplit

import yaml
from fastapi import APIRouter, Depends, HTTPException, Request
from fastapi.responses import StreamingResponse
from pydantic import BaseModel, Field

from . import tools
from .config import DATA, NOTEBOOK, load_samples
from .i18n import keep

log = logging.getLogger(__name__)

CHATS = DATA / "chats"

# Prices in USD per million tokens (input, output, cache read, 1-hour cache write), as
# published when this was written; they only feed the cost estimate shown under an answer.
PRICES: dict[str, tuple[float, float, float, float]] = {
    "claude-opus-5-5": (4.0, 20.0, 0.20, 8.0),
    "claude-sonnet-5-5": (2.0, 10.0, 0.10, 4.0),
    "claude-haiku-5-5": (0.10, 0.50, 0.01, 0.20),  # prompts up to 100K tokens; 5x above that
    "claude-opus-5": (5.0, 25.0, 0.50, 10.0),  # the two below can serve a fallback turn
    "claude-opus-4-8": (5.0, 25.0, 0.50, 10.0),
}
# A person reads an answer for minutes before the next question, so the cache lives one hour:
# a write costs 2x input instead of 1.25x, and a follow-up 5 to 60 minutes later reads the
# whole history at the cache-read price instead of paying for it again.
CACHE = {"type": "ephemeral", "ttl": "1h"}
MODELS: dict[str, dict[str, str]] = {
    "claude-opus-5-5": {"label": "Claude Opus 5.5", "note": "most capable"},
    "claude-sonnet-5-5": {"label": "Claude Sonnet 5.5", "note": "about half the price"},
    "claude-haiku-5-5": {"label": "Claude Haiku 5.5", "note": "fastest and cheapest"},
}
DEFAULT_MODEL = os.environ.get("GENOMEMO_CHAT_MODEL") or "claude-opus-5-5"

# server-side-fallback: a request declined by a safety classifier is re-run on another model
# inside the same call (biology questions can be false positives). thinking-binding-controls:
# if the prefix of an old conversation no longer matches (tool descriptions changed after an
# update), drop its old thinking blocks instead of failing the request.
BETAS = ["server-side-fallback-2026-07-01", "thinking-binding-controls-2026-08-01"]
MAX_TOKENS = 32_000  # thinking counts toward it
# How hard the model works on a question (depth of thinking, number of tool calls). Fixed per
# conversation, like the model: changing it between turns would restart the prompt cache.
EFFORTS = ("low", "medium", "high")
DEFAULT_EFFORT = os.environ.get("GENOMEMO_CHAT_EFFORT") or "medium"
MAX_ROUNDS = 24  # model requests per question; the last one may not call tools
MAX_QUESTION_CHARS = 8_000
SUMMARY_CHARS = 300

CHAT_RULES = """\
You are the assistant inside genomemo's local web page. The person asking is the one whose \
genome this is, or someone they showed it to.

- The page is showing sample {sample}. Use it in every tool call unless the person names another sample.
- Reply in the language the person writes in. Keep gene names, rsIDs, star alleles and other \
technical terms in English.
- Assume no genetics background: say what a term means in a few words the first time you use it.
- Anything about this genome comes from the tools, never from memory: look it up before you \
answer, and say which result you rely on.
- You cannot browse the web. Effect sizes, guideline statements and paper findings you recall \
from training are from memory: say so, and that they should be checked against the source.
- Earlier answers are kept in the notebook (notebook_list, notebook_read). Look there when a \
question may have been asked before.
- Short paragraphs. Markdown is rendered; a small table is fine for comparing several sites. \
No images and no raw HTML.
"""

# written for the model, the same in both languages (it names the Chinese headings a Chinese note uses)
NOTE_REQUEST = keep("""\
Turn the answer you gave to the question quoted below into a notebook entry that can be read \
later without this conversation. Use only what the tool results in this conversation support; \
add no new claims. Write in the language the question was asked in.

Question: <<<{question}>>>

Fields:
- title: short, in the reader's language.
- slug: 3 to 6 lowercase English words joined by hyphens (a-z, 0-9 only) naming the topic.
- question: the question as asked.
- genes, variants: the gene symbols and the rsIDs (or chr:pos ref>alt) the answer rests on.
- confidence: "high" only if every conclusion rests on a direct call or a callable-reference \
genotype and on strong evidence; "low" if anything central is unknown, inferred or from \
memory; otherwise "medium".
- sources: dataset names with versions as the tool results gave them, plus any paper or \
guideline named, marked "(from memory)" when it did not come from a tool result.
- body: Markdown with four sections, headings in the reader's language (in Chinese: 结论, 证据, \
局限, 复现): what it means and how sure; the genotypes with status, known_by, and GQ / DP / \
FILTER where a call exists; what could not be assessed (blind spots, unknown sites, anything \
from memory); the tool calls used, as a list. If the answer could bear on medical care, end \
with one line saying this is not a clinical test and needs confirmation in a clinical lab.

Do not call any tool. Reply with one JSON object holding exactly these eight keys and nothing \
else: no text before or after it.
""")

NOTE_SCHEMA: dict[str, Any] = {
    "type": "object",
    "properties": {
        "title": {"type": "string"},
        "slug": {"type": "string"},
        "question": {"type": "string"},
        "genes": {"type": "array", "items": {"type": "string"}},
        "variants": {"type": "array", "items": {"type": "string"}},
        "confidence": {"type": "string", "enum": ["high", "medium", "low"]},
        "sources": {"type": "array", "items": {"type": "string"}},
        "body": {"type": "string"},
    },
    "required": ["title", "slug", "question", "genes", "variants", "confidence", "sources", "body"],
    "additionalProperties": False,
}


class ChatError(Exception):
    """Something the page should show. `kind` is a stable code the frontend translates."""

    def __init__(self, kind: str, message: str):
        super().__init__(message)
        self.kind = kind


# ---------------------------------------------------------------------------------------------
# Client and request shape


def get_client() -> Any:
    """Zero-argument client: credentials come from the environment or the `ant` profile."""
    import anthropic

    return anthropic.Anthropic()


def status() -> dict[str, Any]:
    """Whether a question could be sent, without sending anything."""
    models = [{"id": k, **v, "priced": k in PRICES} for k, v in MODELS.items()]
    if DEFAULT_MODEL not in MODELS:
        models.insert(0, {"id": DEFAULT_MODEL, "label": DEFAULT_MODEL, "note": "GENOMEMO_CHAT_MODEL", "priced": False})
    efforts = [*EFFORTS, *([] if DEFAULT_EFFORT in EFFORTS else [DEFAULT_EFFORT])]
    out: dict[str, Any] = {"available": False, "models": models, "default_model": DEFAULT_MODEL,
                           "efforts": efforts, "default_effort": DEFAULT_EFFORT}  # fmt: skip
    try:
        client = get_client()
    except ImportError:
        return {**out, "reason": "sdk_missing"}
    except Exception as e:  # noqa: BLE001  (a broken profile file, for example: report it, do not crash the page)
        return {**out, "reason": "no_credentials", "detail": f"{type(e).__name__}"}
    has = getattr(client, "api_key", None) or getattr(client, "auth_token", None) or getattr(client, "credentials", None)
    if not has:
        return {**out, "reason": "no_credentials"}
    return {**out, "available": True}


def system_prompt(sample: str) -> str:
    """Fixed per conversation: no date, no ids, so the cached prefix and the thinking blocks stay valid."""
    return tools.INSTRUCTIONS + "\n\n" + CHAT_RULES.format(sample=sample)


def tool_definitions() -> list[dict[str, Any]]:
    # eager_input_streaming: inputs arrive as they are generated; the server then no longer
    # validates them, which is fine because tools.run_tool validates every input itself.
    return [{**t, "eager_input_streaming": True} for t in tools.anthropic_tools()]


def _effort(conv: dict[str, Any]) -> str:
    """A conversation saved before the setting existed ran at medium; it keeps that."""
    return conv.get("effort") or "medium"


def _request(conv: dict[str, Any], messages: list[dict[str, Any]], *, allow_tools: bool = True) -> dict[str, Any]:
    request: dict[str, Any] = {
        "model": conv["model"],
        "max_tokens": MAX_TOKENS,
        "betas": BETAS,
        "fallbacks": "default",
        # One breakpoint after tools + system (shared by every conversation on this sample),
        # and automatic caching for the growing tail of the conversation.
        "system": [{"type": "text", "text": system_prompt(conv["sample"]), "cache_control": CACHE}],
        "cache_control": CACHE,
        "tools": tool_definitions(),
        "thinking": {"type": "adaptive", "block_binding": {"prefix_mismatch_behavior": "drop_block"}},
        "output_config": {"effort": _effort(conv)},
        "messages": messages,
    }
    if not allow_tools:
        request["tool_choice"] = {"type": "none"}
    return request


class Usage:
    def __init__(self) -> None:
        self.input = self.output = self.cache_read = self.cache_write = 0
        self.cost: float | None = 0.0
        self.requests = 0

    def add(self, message: Any, requested_model: str) -> None:
        u = message.usage
        i, o = u.input_tokens or 0, u.output_tokens or 0
        cr, cw = u.cache_read_input_tokens or 0, u.cache_creation_input_tokens or 0
        self.input += i
        self.output += o
        self.cache_read += cr
        self.cache_write += cw
        self.requests += 1
        price = PRICES.get(getattr(message, "model", None) or requested_model) or PRICES.get(requested_model)
        if price is None or self.cost is None:
            self.cost = None  # a model whose price we do not know: show tokens only
        else:
            self.cost += (i * price[0] + o * price[1] + cr * price[2] + cw * price[3]) / 1e6

    def as_dict(self) -> dict[str, Any]:
        return {
            "input_tokens": self.input, "output_tokens": self.output, "cache_read_tokens": self.cache_read,
            "cache_write_tokens": self.cache_write, "requests": self.requests,
            "cost_usd": None if self.cost is None else round(self.cost, 5),
        }  # fmt: skip


# ---------------------------------------------------------------------------------------------
# Conversations on disk

_ID = re.compile(r"^[0-9a-f]{16}$")
_busy: set[str] = set()
_busy_lock = threading.Lock()


def _now() -> str:
    return dt.datetime.now(dt.UTC).isoformat(timespec="seconds")


def _path(cid: str) -> Path:
    if not _ID.match(cid):  # also keeps a caller from naming a path
        raise KeyError(cid)
    return CHATS / f"{cid}.json"


def load(cid: str) -> dict[str, Any]:
    path = _path(cid)
    if not path.exists():
        raise KeyError(cid)
    return json.loads(path.read_text(encoding="utf-8"))


def save(conv: dict[str, Any]) -> None:
    CHATS.mkdir(parents=True, exist_ok=True)
    path = _path(conv["id"])
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(conv, ensure_ascii=False, indent=1), encoding="utf-8")
    tmp.replace(path)  # never leave a half-written history behind


def create(sample: str, model: str | None = None, effort: str | None = None) -> dict[str, Any]:
    if sample not in load_samples():
        raise ChatError("unknown_sample", f"Unknown sample {sample!r}")
    model = model or DEFAULT_MODEL
    if model not in MODELS and model != DEFAULT_MODEL:
        raise ChatError("unknown_model", f"Unknown model {model!r}")
    effort = effort or DEFAULT_EFFORT
    if effort not in EFFORTS and effort != DEFAULT_EFFORT:
        raise ChatError("unknown_effort", f"Unknown effort {effort!r}")
    now = _now()
    conv = {"id": secrets.token_hex(8), "sample": sample, "model": model, "effort": effort, "created": now,
            "updated": now, "title": None, "messages": [], "turns": []}  # fmt: skip
    save(conv)
    return conv


def public(conv: dict[str, Any]) -> dict[str, Any]:
    """What the page needs: everything except the raw API history."""
    out = {k: v for k, v in conv.items() if k != "messages"}
    costs = [t.get("usage", {}).get("cost_usd") for t in conv["turns"]]
    out["cost_usd"] = None if any(c is None for c in costs) else round(sum(costs) + conv.get("notes_cost_usd", 0.0), 5)
    return out


def listing(sample: str | None = None) -> list[dict[str, Any]]:
    rows = []
    for path in CHATS.glob("*.json") if CHATS.exists() else []:
        try:
            conv = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if sample and conv.get("sample") != sample:
            continue
        rows.append({"id": conv["id"], "sample": conv["sample"], "model": conv["model"], "title": conv.get("title"),
                     "created": conv["created"], "updated": conv["updated"], "turns": len(conv["turns"])})  # fmt: skip
    return sorted(rows, key=lambda r: r["updated"], reverse=True)


def delete(cid: str) -> None:
    path = _path(cid)
    if not path.exists():
        raise KeyError(cid)
    path.unlink()


# ---------------------------------------------------------------------------------------------
# One question


def _with_sample(name: str, args: Any, sample: str) -> Any:
    """Fill in the conversation's sample when the model left it out of a tool that takes one."""
    spec = tools.TOOLS.get(name)
    if spec and isinstance(args, dict) and "sample" in spec.input_schema.get("properties", {}) and "sample" not in args:
        return {**args, "sample": sample}
    return args


def _summary(payload: dict[str, Any], is_error: bool) -> str:
    if is_error:
        return tools.clip(str(payload.get("error", "error")), SUMMARY_CHARS)
    notes = payload.get("notes")
    bits = [f"{k}: {len(v)}" for k, v in payload.items() if isinstance(v, list) and k != "notes"]
    if payload.get("truncated"):
        bits.append("truncated")
    return tools.clip(", ".join(bits) or (notes[0] if isinstance(notes, list) and notes else "ok"), SUMMARY_CHARS)


def _api_error(e: Exception) -> ChatError:
    """Map SDK errors to codes the page can explain. Never includes request content."""
    import anthropic

    text = str(getattr(e, "message", None) or e)
    if isinstance(e, TypeError) and "authentication" in text:
        return ChatError("no_credentials", "No Claude API credentials on this machine.")
    if isinstance(e, anthropic.AuthenticationError):
        return ChatError("auth", "The Claude API rejected the credentials (expired sign-in or wrong key).")
    if isinstance(e, anthropic.PermissionDeniedError):
        return ChatError("auth", "The credentials are not allowed to use this model.")
    if isinstance(e, anthropic.RateLimitError):
        return ChatError("rate_limit", "Rate limited by the Claude API. Try again in a minute.")
    if isinstance(e, anthropic.APIConnectionError):
        return ChatError("connection", "Could not reach the Claude API. Check the network connection.")
    if isinstance(e, anthropic.APIStatusError):
        if "credit balance" in text or e.status_code == 402:
            return ChatError("credit", "The Claude Console organization has no credit left.")
        if e.status_code >= 500:
            return ChatError("overloaded", f"The Claude API had a problem ({e.status_code}). Try again.")
        return ChatError("api", tools.clip(f"Claude API error {e.status_code}: {text}", 400))
    return ChatError("internal", f"{type(e).__name__}: {tools.clip(text, 300)}")


def run_turn(conv: dict[str, Any], question: str) -> Iterator[dict[str, Any]]:
    """Answer one question. Yields events for the page; saves the conversation only on success.

    Events: thinking | text {text} | tool_start {id, name} | tool_input {id, input} |
    tool_end {id, ok, summary} | reset {keep} (drop streamed parts after the first `keep`) |
    done {turn, conversation} | error {kind, message}.
    """
    import anthropic

    client = get_client()
    working = [*conv["messages"], {"role": "user", "content": question}]
    parts: list[dict[str, Any]] = []  # what the page shows for this turn, in order
    usage = Usage()
    served_by: set[str] = set()
    bad_json = 0
    rounds = 0
    message: Any = None

    while True:
        rounds += 1
        kept = len(parts)
        try:
            with client.beta.messages.stream(**_request(conv, working, allow_tools=rounds < MAX_ROUNDS)) as stream:
                for event in stream:
                    if event.type == "text":
                        yield {"type": "text", "text": event.text}
                    elif event.type == "content_block_start":
                        block = event.content_block
                        if block.type == "thinking":
                            yield {"type": "thinking"}
                        elif block.type == "tool_use":
                            yield {"type": "tool_start", "id": block.id, "name": block.name}
                message = stream.get_final_message()
        except ValueError:
            # A tool input the SDK could not parse at all: there is no tool_use id to answer,
            # so ask again (bounded). API errors are not ValueError and are handled below.
            bad_json += 1
            yield {"type": "reset", "keep": kept}
            if bad_json > 2:
                yield {"type": "error", "kind": "internal", "message": "The model kept sending unreadable tool input."}
                return
            rounds -= 1
            continue
        except (anthropic.AnthropicError, TypeError) as e:
            err = _api_error(e)
            log.warning("chat request failed: %s", err.kind)
            yield {"type": "reset", "keep": 0}
            yield {"type": "error", "kind": err.kind, "message": str(err)}
            return
        bad_json = 0
        usage.add(message, conv["model"])
        served_by.add(getattr(message, "model", None) or conv["model"])
        tool_uses = [b for b in message.content if b.type == "tool_use"]

        if message.stop_reason == "refusal":
            # Declined by a safety classifier, fallback included. Discard the partial reply.
            details = getattr(message, "stop_details", None)
            yield {"type": "reset", "keep": 0}
            yield {"type": "error", "kind": "refusal", "message": "The model declined this request.",
                   "category": getattr(details, "category", None), "usage": usage.as_dict()}  # fmt: skip
            return
        if message.stop_reason == "max_tokens" and tool_uses:
            # A tool input cut off mid-way parses as a valid partial object: never run it.
            yield {"type": "reset", "keep": 0}
            yield {"type": "error", "kind": "truncated", "message": "The reply was cut off inside a tool call.",
                   "usage": usage.as_dict()}  # fmt: skip
            return

        # The assistant turn goes back exactly as received (thinking blocks included).
        working.append({"role": "assistant", "content": message.to_dict(mode="json")["content"]})
        for block in message.content:
            if block.type == "text" and block.text.strip():
                parts.append({"type": "text", "text": block.text})
        if message.stop_reason == "pause_turn":  # only server-side tools pause; resume as documented
            if rounds >= MAX_ROUNDS:
                break
            continue
        if not tool_uses:
            break

        results = []
        for block in tool_uses:
            args = _with_sample(block.name, block.input, conv["sample"])
            yield {"type": "tool_input", "id": block.id, "input": args}
            payload, is_error = tools.run_tool(block.name, args if isinstance(args, dict) else None)
            result: dict[str, Any] = {"type": "tool_result", "tool_use_id": block.id, "content": tools.to_json(payload)}
            if is_error:
                result["is_error"] = True
            results.append(result)
            summary = _summary(payload, is_error)
            parts.append({"type": "tool", "id": block.id, "name": block.name, "input": args, "ok": not is_error,
                          "summary": summary})  # fmt: skip
            yield {"type": "tool_end", "id": block.id, "ok": not is_error, "summary": summary}
        working.append({"role": "user", "content": results})

    now = _now()
    turn = {
        "question": question, "parts": parts, "at": now, "model": conv["model"],
        "served_by": sorted(served_by), "stop_reason": message.stop_reason, "usage": usage.as_dict(),
    }  # fmt: skip
    conv["messages"] = working
    conv["turns"].append(turn)
    conv["updated"] = now
    if not conv.get("title"):
        conv["title"] = tools.clip(" ".join(question.split()), 60)
    save(conv)
    yield {"type": "done", "turn": turn, "conversation": public(conv)}


def guarded_turn(cid: str, question: str) -> Iterator[dict[str, Any]]:
    """`run_turn` for one conversation at a time: a second question while one runs is refused."""
    with _busy_lock:
        if cid in _busy:
            yield {"type": "error", "kind": "busy", "message": "This conversation is still answering."}
            return
        _busy.add(cid)
    try:
        try:
            conv = load(cid)
        except KeyError:
            yield {"type": "error", "kind": "not_found", "message": "No such conversation."}
            return
        try:
            yield from run_turn(conv, question)
        except Exception as e:  # a bug must not leave the page waiting on an open stream
            log.exception("chat turn failed")
            yield {"type": "error", "kind": "internal", "message": f"{type(e).__name__}"}
    finally:
        with _busy_lock:
            _busy.discard(cid)


# ---------------------------------------------------------------------------------------------
# Save one answer as a notebook entry


def _slug(text: str, fallback: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "-", str(text).lower()).strip("-")[:60].strip("-")
    return slug if len(slug) >= 3 else fallback


def _parse_note(message: Any) -> dict[str, Any] | None:
    """The note as a checked dict, or None when the reply is not one."""
    text = "".join(b.text for b in message.content if b.type == "text")
    found = re.search(r"\{.*\}", text, re.DOTALL)  # tolerate a code fence around the object
    try:
        note = json.loads(found.group(0)) if found else None
    except ValueError:
        return None
    if not isinstance(note, dict) or set(NOTE_SCHEMA["required"]) - set(note):
        return None
    strings = all(isinstance(note[k], str) for k in ("title", "slug", "question", "confidence", "body"))
    lists = all(isinstance(note[k], list) for k in ("genes", "variants", "sources"))
    if not (strings and lists and note["body"].strip() and note["confidence"] in ("high", "medium", "low")):
        return None
    return note


def save_note(conv: dict[str, Any], index: int) -> dict[str, Any]:
    """Ask the model for a notebook entry about turn `index` and write it. Returns {slug, usage}.

    First with the same request shape as a question, so the cached history is read rather than
    paid for again; if that reply is not a usable JSON object (or calls a tool), once more with
    structured output, which guarantees the shape but shares no cache with the conversation.
    """
    import anthropic

    if not 0 <= index < len(conv["turns"]):
        raise ChatError("not_found", "No such answer.")
    turn = conv["turns"][index]
    if turn.get("note"):
        return {"slug": turn["note"], "existing": True}
    messages = [*conv["messages"], {"role": "user", "content": NOTE_REQUEST.format(question=turn["question"])}]
    plain = _request(conv, messages)
    structured = _request(conv, messages, allow_tools=False)
    structured["output_config"] = {"effort": _effort(conv), "format": {"type": "json_schema", "schema": NOTE_SCHEMA}}
    del structured["cache_control"]  # nothing will read this prefix again: do not pay to write it
    structured["system"] = [{"type": "text", "text": system_prompt(conv["sample"])}]

    usage = Usage()
    note = None
    for request in (plain, structured):
        try:
            with get_client().beta.messages.stream(**request) as stream:
                message = stream.get_final_message()
        except (anthropic.AnthropicError, TypeError) as e:
            raise _api_error(e) from e
        usage.add(message, conv["model"])
        if message.stop_reason == "refusal":
            raise ChatError("refusal", "The model declined to write the note.")
        if message.stop_reason == "end_turn":
            note = _parse_note(message)
        if note:
            break
    cost = usage.as_dict()["cost_usd"]
    conv["notes_cost_usd"] = round(conv.get("notes_cost_usd", 0.0) + (cost or 0.0), 5)
    if note is None:
        save(conv)  # the attempts were paid for either way
        raise ChatError("internal", "The model did not return a usable note.")
    body, confidence = note["body"].strip(), note["confidence"]

    today = dt.date.today().isoformat()
    front = {
        "title": str(note.get("title") or turn["question"])[:200], "date": today,
        "question": str(note.get("question") or turn["question"])[:2000], "samples": [conv["sample"]],
        "genes": [str(g)[:40] for g in note.get("genes", [])][:50],
        "variants": [str(v)[:80] for v in note.get("variants", [])][:100],
        "confidence": confidence, "sources": [str(s)[:200] for s in note.get("sources", [])][:40],
        "origin": "chat", "model": conv["model"],
    }  # fmt: skip
    NOTEBOOK.mkdir(parents=True, exist_ok=True)
    stem = f"{today}-{_slug(note.get('slug', ''), conv['id'])}"
    path, n = NOTEBOOK / f"{stem}.md", 1
    while path.exists():  # never overwrite an entry
        n += 1
        path = NOTEBOOK / f"{stem}-{n}.md"
    path.write_text("---\n" + yaml.safe_dump(front, allow_unicode=True, sort_keys=False) + "---\n\n" + body + "\n",
                    encoding="utf-8")  # fmt: skip
    turn["note"] = path.stem
    save(conv)
    return {"slug": path.stem, "existing": False, "usage": usage.as_dict()}


# ---------------------------------------------------------------------------------------------
# HTTP

LOCAL_HOSTS = {"127.0.0.1", "localhost", "[::1]", "::1"}


def local_origin_only(request: Request) -> None:
    """Refuse requests another website makes the browser send: each question costs money and
    reads the genome. A browser attaches Origin to cross-site requests; ours is same-origin."""
    origin = request.headers.get("origin")
    if origin and (urlsplit(origin).hostname or "") not in LOCAL_HOSTS:
        raise HTTPException(403, "Requests from other sites are not accepted.")


router = APIRouter(prefix="/api/chat", dependencies=[Depends(local_origin_only)])


class NewConversation(BaseModel):
    sample: str = Field(min_length=1, max_length=64)
    model: str | None = Field(default=None, max_length=64)
    effort: str | None = Field(default=None, max_length=16)


class Question(BaseModel):
    text: str = Field(min_length=1, max_length=MAX_QUESTION_CHARS)


def _conv(cid: str) -> dict[str, Any]:
    try:
        return load(cid)
    except KeyError:
        raise HTTPException(404, "No such conversation") from None


def _http(e: ChatError) -> HTTPException:
    code = {"not_found": 404, "unknown_sample": 404, "unknown_model": 400, "unknown_effort": 400, "busy": 409}.get(e.kind, 502)
    return HTTPException(code, {"kind": e.kind, "message": str(e)})


@router.get("/status")
def chat_status() -> dict[str, Any]:
    return status()


@router.get("/conversations")
def conversations(sample: str | None = None) -> list[dict[str, Any]]:
    return listing(sample)


@router.post("/conversations")
def new_conversation(body: NewConversation) -> dict[str, Any]:
    try:
        return public(create(body.sample, body.model, body.effort))
    except ChatError as e:
        raise _http(e) from e


@router.get("/conversations/{cid}")
def conversation(cid: str) -> dict[str, Any]:
    return public(_conv(cid))


@router.delete("/conversations/{cid}")
def remove_conversation(cid: str) -> dict[str, Any]:
    try:
        delete(cid)
    except KeyError:
        raise HTTPException(404, "No such conversation") from None
    return {"deleted": cid}


@router.post("/conversations/{cid}/messages")
def ask(cid: str, body: Question) -> StreamingResponse:
    _conv(cid)  # 404 before the stream opens

    def events() -> Iterator[str]:
        for event in guarded_turn(cid, body.text.strip()):
            yield "data: " + json.dumps(event, ensure_ascii=False) + "\n\n"

    return StreamingResponse(events(), media_type="text/event-stream",
                             headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})  # fmt: skip


@router.post("/conversations/{cid}/turns/{index}/note")
def note(cid: str, index: int) -> dict[str, Any]:
    conv = _conv(cid)
    with _busy_lock:
        if cid in _busy:
            raise HTTPException(409, {"kind": "busy", "message": "This conversation is still answering."})
        _busy.add(cid)
    try:
        return save_note(conv, index)
    except ChatError as e:
        raise _http(e) from e
    finally:
        with _busy_lock:
            _busy.discard(cid)
