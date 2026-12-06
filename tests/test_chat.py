"""The in-app chat loop, with a scripted stand-in for the Claude API (no network, no real data)."""

from __future__ import annotations

import copy
import datetime as dt
import json
from types import SimpleNamespace

import pytest
import yaml
from anthropic.types.beta import BetaMessage
from fastapi import FastAPI
from fastapi.testclient import TestClient

from genomemo import chat

USAGE = {"input_tokens": 10, "output_tokens": 20, "cache_read_input_tokens": 1000, "cache_creation_input_tokens": 100}
THINKING = {"type": "thinking", "thinking": "", "signature": "sig-1"}


def message(content, stop_reason="end_turn", model="claude-opus-5-5", **extra) -> BetaMessage:
    return BetaMessage.model_validate({
        "id": "msg_1", "type": "message", "role": "assistant", "model": model, "content": content,
        "stop_reason": stop_reason, "stop_sequence": None, "usage": USAGE, **extra,
    })  # fmt: skip


def text(value: str) -> dict:
    return {"type": "text", "text": value}


def tool_use(name: str, tool_input: dict, block_id: str = "toolu_1") -> dict:
    return {"type": "tool_use", "id": block_id, "name": name, "input": tool_input}


class FakeStream:
    def __init__(self, msg: BetaMessage):
        self.msg = msg

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def __iter__(self):
        for block in self.msg.content:
            yield SimpleNamespace(type="content_block_start", content_block=block)
            if block.type == "text":
                yield SimpleNamespace(type="text", text=block.text)

    def get_final_message(self):
        return self.msg


class FakeClient:
    """`client.beta.messages.stream(**request)` answering from a script; records every request."""

    def __init__(self, *script):
        self.script = list(script)
        self.requests: list[dict] = []
        self.beta = SimpleNamespace(messages=SimpleNamespace(stream=self.stream))
        self.api_key = "test"

    def stream(self, **request):
        self.requests.append(copy.deepcopy(request))
        item = self.script.pop(0)
        if isinstance(item, Exception):
            raise item
        return FakeStream(item)


@pytest.fixture
def env(tmp_path, monkeypatch):
    """Chats and notebook in a temp folder, one synthetic sample, tools replaced by a recorder."""
    calls: list[tuple[str, dict]] = []

    def run_tool(name, arguments=None):
        calls.append((name, arguments))
        if name == "broken":
            return {"error": "no such tool"}, True
        return {"sample": (arguments or {}).get("sample"), "alleles": [{"status": "hom_ref"}], "notes": []}, False

    monkeypatch.setattr(chat, "CHATS", tmp_path / "chats")
    monkeypatch.setattr(chat, "NOTEBOOK", tmp_path / "notebook")
    monkeypatch.setattr(chat, "load_samples", lambda: {"S1": object()})
    monkeypatch.setattr(chat.tools, "run_tool", run_tool)
    chat._busy.clear()

    def use(*script) -> FakeClient:
        client = FakeClient(*script)
        monkeypatch.setattr(chat, "get_client", lambda: client)
        return client

    return SimpleNamespace(calls=calls, use=use, tmp=tmp_path)


def ask(cid: str, question: str) -> list[dict]:
    return list(chat.guarded_turn(cid, question))


def test_tool_loop_runs_tools_and_saves_the_whole_turn(env):
    client = env.use(
        message([THINKING, tool_use("genotype_rsid", {"rsid": "rs1"})], "tool_use"),
        message([THINKING, text("You do not carry it.")]),
    )
    cid = chat.create("S1")["id"]
    events = ask(cid, "Do I carry rs1?")

    kinds = [e["type"] for e in events]
    assert kinds == ["thinking", "tool_start", "tool_input", "tool_end", "thinking", "text", "done"]
    # the conversation's sample is filled in when the model leaves it out
    assert env.calls == [("genotype_rsid", {"rsid": "rs1", "sample": "S1"})]

    saved = chat.load(cid)
    assert [m["role"] for m in saved["messages"]] == ["user", "assistant", "user", "assistant"]
    assert saved["messages"][1]["content"][0] == THINKING  # thinking goes back exactly as received
    assert saved["messages"][2]["content"][0]["tool_use_id"] == "toolu_1"
    turn = saved["turns"][0]
    assert [p["type"] for p in turn["parts"]] == ["tool", "text"]
    assert turn["usage"]["requests"] == 2 and turn["usage"]["cost_usd"] > 0
    assert saved["title"] == "Do I carry rs1?"
    # the second request is the first one plus the assistant turn and the tool results, nothing edited
    first, second = client.requests
    assert second["messages"][: len(first["messages"])] == first["messages"]
    assert json.loads(second["messages"][2]["content"][0]["content"])["alleles"][0]["status"] == "hom_ref"


def test_a_follow_up_sends_the_saved_history_unchanged(env):
    env.use(message([THINKING, text("First answer.")]))
    cid = chat.create("S1")["id"]
    ask(cid, "First?")
    history = copy.deepcopy(chat.load(cid)["messages"])

    client = env.use(message([text("Second answer.")]))
    ask(cid, "Second?")
    sent = client.requests[0]["messages"]
    assert sent[: len(history)] == history  # byte-identical prefix: thinking blocks stay valid
    assert sent[len(history)] == {"role": "user", "content": "Second?"}
    assert chat.load(cid)["messages"][: len(history)] == history


def test_request_is_the_same_every_time_and_holds_nothing_volatile(env):
    conv = chat.create("S1")
    a = chat._request(conv, [{"role": "user", "content": "q"}])
    b = chat._request(conv, [{"role": "user", "content": "q"}])
    assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)
    system = a["system"][0]["text"]
    assert conv["id"] not in system and dt.date.today().isoformat() not in system
    assert "sample S1" in system and "not a clinical test" in system.lower()
    assert a["system"][0]["cache_control"] == a["cache_control"] == {"type": "ephemeral", "ttl": "1h"}
    assert [t["name"] for t in a["tools"]] == list(chat.tools.TOOLS)
    assert all(t["eager_input_streaming"] is True for t in a["tools"])
    assert "tool_choice" not in a and a["fallbacks"] == "default"


def test_effort_is_fixed_per_conversation(env, monkeypatch):
    request = lambda conv: chat._request(conv, [{"role": "user", "content": "q"}])
    assert request(chat.create("S1"))["output_config"] == {"effort": "medium"}
    deep = chat.create("S1", effort="high")
    assert request(deep)["output_config"] == {"effort": "high"}
    assert chat.load(deep["id"])["effort"] == "high" and chat.public(deep)["effort"] == "high"
    # a conversation saved before the setting existed keeps the effort it ran at
    old = {k: v for k, v in chat.create("S1").items() if k != "effort"}
    assert request(old)["output_config"] == {"effort": "medium"}
    with pytest.raises(chat.ChatError, match="Unknown effort"):
        chat.create("S1", effort="extreme")
    monkeypatch.setattr(chat, "DEFAULT_EFFORT", "xhigh")  # what GENOMEMO_CHAT_EFFORT sets
    assert request(chat.create("S1"))["output_config"] == {"effort": "xhigh"}
    monkeypatch.setattr(chat, "get_client", lambda: (_ for _ in ()).throw(ImportError()))
    assert chat.status()["efforts"] == ["low", "medium", "high", "xhigh"] and chat.status()["default_effort"] == "xhigh"


def test_refusal_saves_nothing(env):
    env.use(message([text("partial")], "refusal", stop_details={"type": "refusal", "category": "bio"}))
    cid = chat.create("S1")["id"]
    events = ask(cid, "q")
    assert [e["type"] for e in events][-2:] == ["reset", "error"]
    assert events[-1]["kind"] == "refusal" and events[-2]["keep"] == 0
    saved = chat.load(cid)
    assert saved["messages"] == [] and saved["turns"] == []


def test_a_tool_call_cut_off_by_max_tokens_is_never_run(env):
    env.use(message([tool_use("genotype_rsid", {"rs": "partial"})], "max_tokens"))
    cid = chat.create("S1")["id"]
    events = ask(cid, "q")
    assert events[-1]["kind"] == "truncated"
    assert env.calls == [] and chat.load(cid)["messages"] == []


def test_api_failure_saves_nothing_and_is_named(env):
    env.use(TypeError("Could not resolve authentication method. Expected one of api_key, auth_token"))
    cid = chat.create("S1")["id"]
    events = ask(cid, "q")
    assert events[-1] == {"type": "error", "kind": "no_credentials", "message": events[-1]["message"]}
    assert chat.load(cid)["messages"] == []


def test_a_failed_tool_is_reported_to_the_model_as_an_error(env):
    client = env.use(message([tool_use("broken", {})], "tool_use"), message([text("Could not look that up.")]))
    cid = chat.create("S1")["id"]
    events = ask(cid, "q")
    assert next(e for e in events if e["type"] == "tool_end")["ok"] is False
    assert client.requests[1]["messages"][-1]["content"][0]["is_error"] is True


def test_the_last_round_may_not_call_tools(env, monkeypatch):
    monkeypatch.setattr(chat, "MAX_ROUNDS", 2)
    client = env.use(message([tool_use("genotype_rsid", {"rsid": "rs1"})], "tool_use"), message([text("Done.")]))
    cid = chat.create("S1")["id"]
    assert ask(cid, "q")[-1]["type"] == "done"
    assert "tool_choice" not in client.requests[0]
    assert client.requests[1]["tool_choice"] == {"type": "none"}


def test_one_question_at_a_time(env):
    env.use()
    cid = chat.create("S1")["id"]
    chat._busy.add(cid)
    assert ask(cid, "q") == [{"type": "error", "kind": "busy", "message": "This conversation is still answering."}]
    assert cid in chat._busy  # the refused call must not release the running one's lock


def test_conversation_id_cannot_name_a_path(env):
    env.use()
    for bad in ("../../etc/passwd", "..", "abc", "0123456789abcdeg", "0123456789ABCDEF"):
        with pytest.raises(KeyError):
            chat.load(bad)
    with pytest.raises(chat.ChatError):
        chat.create("NOPE")
    with pytest.raises(chat.ChatError):
        chat.create("S1", model="some-other-model")


def test_cost_uses_the_price_of_the_model_that_answered():
    usage = chat.Usage()
    usage.add(message([text("x")]), "claude-opus-5-5")
    # 10 in, 20 out, 1000 cache read, 100 cache write (1 h) at 4 / 20 / 0.20 / 8 USD per million
    assert usage.as_dict()["cost_usd"] == pytest.approx((10 * 4 + 20 * 20 + 1000 * 0.2 + 100 * 8) / 1e6)
    usage.add(message([text("x")], model="a-model-with-no-price"), "another-unknown")
    assert usage.as_dict()["cost_usd"] is None  # unknown price: show tokens, not a made-up cost


NOTE = {
    "title": "Alcohol flush", "slug": "Alcohol Flush / ALDH2", "question": "Do I flush?", "genes": ["ALDH2"],
    "variants": ["rs671"], "confidence": "high", "sources": ["ClinVar 2026-11-29"], "body": "## Conclusion\n\nNo.",
}  # fmt: skip


def answered(env) -> str:
    env.use(message([THINKING, text("No.")]))
    cid = chat.create("S1")["id"]
    ask(cid, "Do I flush?")
    return cid


def test_save_note_writes_an_entry_and_does_not_touch_the_history(env):
    cid = answered(env)
    history = copy.deepcopy(chat.load(cid)["messages"])
    client = env.use(message([text("```json\n" + json.dumps(NOTE) + "\n```")]))
    result = chat.save_note(chat.load(cid), 0)

    today = dt.date.today().isoformat()
    assert result["slug"] == f"{today}-alcohol-flush-aldh2" and len(client.requests) == 1
    request = client.requests[0]
    assert request["messages"][: len(history)] == history and "tool_choice" not in request  # same shape: cache hit
    front, body = (env.tmp / "notebook" / f"{result['slug']}.md").read_text().split("---\n", 2)[1:]
    meta = yaml.safe_load(front)
    assert meta["samples"] == ["S1"] and meta["origin"] == "chat" and meta["confidence"] == "high"
    assert body.strip() == "## Conclusion\n\nNo."
    saved = chat.load(cid)
    assert saved["messages"] == history and saved["turns"][0]["note"] == result["slug"]
    assert chat.save_note(saved, 0) == {"slug": result["slug"], "existing": True}  # no second request, no second file


def test_save_note_falls_back_to_structured_output_and_never_overwrites(env):
    cid = answered(env)
    today = dt.date.today().isoformat()
    (env.tmp / "notebook").mkdir()
    (env.tmp / "notebook" / f"{today}-alcohol-flush-aldh2.md").write_text("an earlier entry")
    client = env.use(message([text("Sure, here is a summary without JSON.")]), message([text(json.dumps(NOTE))]))
    result = chat.save_note(chat.load(cid), 0)

    assert result["slug"] == f"{today}-alcohol-flush-aldh2-2"
    assert (env.tmp / "notebook" / f"{today}-alcohol-flush-aldh2.md").read_text() == "an earlier entry"
    plain, structured = client.requests
    assert structured["output_config"]["format"]["type"] == "json_schema"
    assert structured["tool_choice"] == {"type": "none"} and "cache_control" not in structured
    assert "format" not in plain["output_config"]
    assert result["usage"]["requests"] == 2


def test_save_note_reports_an_unusable_reply(env):
    cid = answered(env)
    env.use(message([text("no")]), message([text('{"title": "only one key"}')]))
    with pytest.raises(chat.ChatError):
        chat.save_note(chat.load(cid), 0)
    assert not (env.tmp / "notebook").exists() or not list((env.tmp / "notebook").iterdir())


def test_http_refuses_other_sites_and_streams_events(env):
    app = FastAPI()
    app.include_router(chat.router)
    web = TestClient(app)
    env.use(message([text("Hello.")]))

    assert web.post("/api/chat/conversations", json={"sample": "S1"},
                    headers={"Origin": "https://evil.example"}).status_code == 403  # fmt: skip
    created = web.post("/api/chat/conversations", json={"sample": "S1"}, headers={"Origin": "http://127.0.0.1:8765"})
    assert created.status_code == 200 and "messages" not in created.json()
    cid = created.json()["id"]
    assert web.post("/api/chat/conversations", json={"sample": "NOPE"}).status_code == 404
    assert web.get("/api/chat/conversations/..%2F..%2Fsecrets").status_code == 404

    reply = web.post(f"/api/chat/conversations/{cid}/messages", json={"text": "hi"})
    assert reply.headers["content-type"].startswith("text/event-stream")
    events = [json.loads(line[6:]) for line in reply.text.splitlines() if line.startswith("data: ")]
    assert [e["type"] for e in events] == ["text", "done"] and events[-1]["conversation"]["id"] == cid
    assert web.get(f"/api/chat/conversations/{cid}").json()["turns"][0]["question"] == "hi"
    assert [c["id"] for c in web.get("/api/chat/conversations", params={"sample": "S1"}).json()] == [cid]
    assert web.post(f"/api/chat/conversations/{cid}/messages", json={"text": ""}).status_code == 422
    assert web.delete(f"/api/chat/conversations/{cid}").json() == {"deleted": cid}
    assert web.get(f"/api/chat/conversations/{cid}").status_code == 404


def test_status_without_credentials(monkeypatch):
    monkeypatch.setattr(chat, "get_client", lambda: SimpleNamespace(api_key=None, auth_token=None, credentials=None))
    status = chat.status()
    assert status["available"] is False and status["reason"] == "no_credentials"
    assert status["default_model"] in [m["id"] for m in status["models"]]
