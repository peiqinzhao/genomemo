"""The two-language mechanism (genomemo.i18n) and the rule that no reader-facing Chinese sits outside T()."""

from __future__ import annotations

from pathlib import Path

import pytest

from genomemo import i18n
from genomemo.i18n import T, find_untranslated, missing_english, numbers_differ, overlay, use_lang

SRC = Path(__file__).resolve().parents[1] / "src" / "genomemo"

# Modules whose text is not written in both languages yet. A module leaves this set when its
# last Chinese string is paired; the test below then holds it to the rule for good. Empty since the report was
# done: a new module starts outside it.
PENDING: set[str] = set()


def test_default_is_chinese_and_env_can_change_it(monkeypatch):
    monkeypatch.delenv("GENOMEMO_LANG", raising=False)
    assert i18n.get_lang() == "zh"
    assert T("中文", "English") == "中文"
    monkeypatch.setenv("GENOMEMO_LANG", "en-US")
    assert i18n.get_lang() == "en"
    monkeypatch.setenv("GENOMEMO_LANG", "fr")
    assert i18n.get_lang() == "zh"


def test_use_lang_is_scoped_and_ignores_unknown_values(monkeypatch):
    monkeypatch.delenv("GENOMEMO_LANG", raising=False)
    with use_lang("en"):
        assert T("中文", "English") == "English"
        with use_lang("zh-CN"):
            assert T("中文", "English") == "中文"
        assert i18n.get_lang() == "en"
    assert i18n.get_lang() == "zh"
    with use_lang("klingon") as chosen:
        assert chosen == "zh"
    with use_lang(None) as chosen:
        assert chosen == "zh"


def test_t_passes_any_value_through():
    with use_lang("en"):
        assert T(["甲"], ["a"]) == ["a"]
        assert T({"k": "值"}, {"k": "value"}) == {"k": "value"}


def test_numbers_and_glossary_keys_must_agree():
    assert numbers_differ("约每 20 人中 1 人", "about 1 in 20 people") is None
    assert numbers_differ("12,915 例患者", "12915 patients") is None
    assert "numbers" in numbers_differ("约每 20 人中 1 人", "about 1 in 25 people")
    assert "numbers" in numbers_differ("到 80 岁约 10%", "about 10% by old age")
    assert numbers_differ("[[carrier|携带者]]", "[[carrier|carrier]]") is None
    assert "glossary" in numbers_differ("[[carrier|携带者]]", "carrier")


def test_checker_accepts_paired_text_and_tables():
    ok = '''
"""文档字符串里的中文不算。"""
from genomemo.i18n import T
GROUPS = {"EAS": ("东亚", "East Asian")}
def f(n):
    """也不算。"""
    return T(f"约每 {n} 人中 1 人", f"about 1 in {n}") + T(*GROUPS["EAS"])
'''
    assert find_untranslated(ok) == []


def test_checker_reports_each_kind_of_breach():
    bad = '''
from genomemo.i18n import T
A = "裸露的中文"
B = T("中文", "英文 mixed")
C = T("中文", "")
D = T("到 80 岁约 10%", "about 12% by 80")
E = T("四分之一", "1 in 4", numbers=False)
'''
    problems = [what for _, what in find_untranslated(bad)]
    assert any(p.startswith("Chinese outside T()") for p in problems)
    assert any(p.startswith("Chinese on the English side") for p in problems)
    assert any(p.startswith("empty English side") for p in problems)
    assert sum(p.startswith("numbers") for p in problems) == 1  # D only: E opted out


def test_checker_leaves_regexes_and_kept_strings_alone():
    src = '''
import re
from genomemo.i18n import keep
CJK = re.compile("[一-龥]")
PROMPT = keep("Use the report's own words: 确定, 比较确定, 仅是线索.")  # for the model, both languages
'''
    assert find_untranslated(src) == []


ZH_PANEL = {
    "panel": {"id": "traits", "title": "性状"},
    "categories": {"health": "健康"},
    "entries": [
        {"id": "a", "gene": "ABO", "pmids": [1, 2],
         "readings": {"het": {"label": "携带一份", "text": "约每 20 人中 1 人"}}, "notes": ["第一条", "第二条"]},
        {"id": "b", "gene": "FUT2", "readings": {"het": {"label": "一份", "text": "没有影响"}}},
    ],
}
EN_PANEL = {
    "panel": {"title": "Traits"},
    "categories": {"health": "Health"},
    "entries": [
        {"id": "b", "readings": {"het": {"label": "One copy", "text": "No effect"}}},
        {"id": "a", "readings": {"het": {"label": "One copy carried", "text": "about 1 in 20 people"}},
         "notes": ["First", "Second"]},
    ],
}


def test_overlay_merges_by_key_and_by_id_and_keeps_the_rest():
    merged = overlay(ZH_PANEL, EN_PANEL)
    assert merged["panel"] == {"id": "traits", "title": "Traits"}
    assert [e["id"] for e in merged["entries"]] == ["a", "b"]  # the Chinese file's order
    a = merged["entries"][0]
    assert a["readings"]["het"] == {"label": "One copy carried", "text": "about 1 in 20 people"}
    assert a["gene"] == "ABO" and a["pmids"] == [1, 2] and a["notes"] == ["First", "Second"]
    assert overlay(ZH_PANEL, {}) == ZH_PANEL
    assert missing_english(ZH_PANEL, EN_PANEL) == []


def test_missing_english_names_every_gap():
    import copy

    en = copy.deepcopy(EN_PANEL)
    del en["entries"][0]["readings"]["het"]["text"]            # b: no English text
    en["entries"][1]["readings"]["het"]["text"] = "about 1 in 25 people"  # a: a figure changed
    en["entries"][1]["notes"] = ["First"]                      # a: list lengths differ
    en["categories"]["helth"] = "Health"                       # a key the Chinese file does not have
    en["categories"]["health"] = "健康 Health"                  # Chinese left in the English text
    en["entries"].append({"id": "zzz", "readings": {}})        # an id the Chinese file does not have
    problems = "\n".join(missing_english(ZH_PANEL, en))
    assert "entries[b].readings.het.text: no English text" in problems
    assert "entries[a].readings.het.text: numbers" in problems
    assert "entries[a].notes: 2 item(s) in Chinese, 1 in English" in problems
    assert "categories.helth: not in the Chinese file" in problems
    assert "categories.health: Chinese in the English text" in problems
    assert "entries[zzz]: not in the Chinese file" in problems
    assert len(missing_english(ZH_PANEL, None)) == 8  # every Chinese text, nothing else


def test_numbers_in_units_of_ten_thousand_compare_as_figures():
    assert numbers_differ("约 16 万人，其中 1.5 万例", "about 160,000 people, 15,000 of them cases") is None
    assert numbers_differ("每 1 万个碱基", "per 10,000 bases") is None
    assert numbers_differ("3 亿", "300,000,000") is None
    assert numbers_differ("16 万人", "16,000 people") is not None


def test_lists_match_by_their_identity_key_not_by_position():
    zh = {"genes": [{"symbol": "HBB", "name": "地中海贫血"}, {"symbol": "CFTR", "name": "囊性纤维化"}],
          "scores": [{"key": "cad", "trait": "冠心病"}]}
    en = {"genes": [{"symbol": "CFTR", "name": "Cystic fibrosis"}, {"symbol": "HBB", "name": "Thalassaemia"}],
          "scores": [{"key": "cad", "trait": "Coronary artery disease"}]}
    merged = overlay(zh, en)
    assert [g["name"] for g in merged["genes"]] == ["Thalassaemia", "Cystic fibrosis"]  # by symbol, Chinese order
    assert merged["scores"][0]["trait"] == "Coronary artery disease"
    assert missing_english(zh, en) == []
    # an English list without the key is not trusted: the Chinese stands and the checker says why
    by_position = {"genes": [{"name": "Cystic fibrosis"}, {"name": "Thalassaemia"}]}
    assert overlay(zh, by_position)["genes"] == zh["genes"]
    assert any("needs `symbol`" in p for p in missing_english(zh, by_position))
    # a gene added to the Chinese list is reported, one the Chinese list lacks too
    en["genes"].append({"symbol": "XYZ", "name": "Unknown"})
    zh["genes"].append({"symbol": "SMN1", "name": "脊髓性肌萎缩症"})
    problems = "\n".join(missing_english(zh, en))
    assert "genes[SMN1].name: no English text" in problems and "genes[XYZ]: not in the Chinese file" in problems


def test_english_file_changes_words_and_nothing_else(tmp_path):
    import yaml

    zh = {"version": "1", "entries": [{"id": "a", "title": "乳糖", "pos": 100, "grade": "strong", "notes": ["一", "二"]}]}
    path = tmp_path / "x.yaml"
    path.write_text(yaml.safe_dump(zh, allow_unicode=True), encoding="utf-8")
    (tmp_path / "en").mkdir()

    def english(data):
        (tmp_path / "en" / "x.yaml").write_text(yaml.safe_dump(data, allow_unicode=True), encoding="utf-8")

    assert i18n.localise(path, zh, "en") is zh  # no English file: the Chinese stands
    english({"version": "9", "entries": [{"id": "a", "title": "Lactose", "pos": 999, "grade": "limited", "notes": ["one", ""]}]})
    assert i18n.localise(path, zh, "zh") is zh
    entry = i18n.localise(path, zh, "en")["entries"][0]
    assert entry == {"id": "a", "title": "Lactose", "pos": 100, "grade": "strong", "notes": ["one", "二"]}
    problems = "\n".join(i18n.panel_problems(path))
    assert "entries[a].pos: 999 in the English file, 100 in the Chinese file" in problems
    assert "entries[a].grade" in problems and "version" in problems and "entries[a].notes[1]: no English text" in problems

    # a file that does not fit: left out without `error`, refused with it
    english({"entries": [{"id": "a", "title": "Lactose", "extra": "x"}, {"id": "b", "title": "Other"}]})
    assert i18n.localise(path, zh, "en")["entries"][0]["title"] == "Lactose"
    with pytest.raises(ValueError, match="en/x.yaml does not fit x.yaml.*not in the Chinese file"):
        i18n.localise(path, zh, "en", ValueError)

    # an empty English list where the Chinese has items is reported
    assert any("2 item(s) in Chinese, 0 in English" in p for p in missing_english({"notes": ["一", "二"]}, {"notes": []}))


def test_a_panel_without_chinese_text_needs_no_english_file(tmp_path):
    import yaml

    plain = tmp_path / "coords.yaml"
    plain.write_text(yaml.safe_dump({"loci": [{"id": "A", "chrom": "chr1", "source": "PMID 1"}]}), encoding="utf-8")
    assert i18n.panel_problems(plain) == []
    worded = tmp_path / "worded.yaml"
    worded.write_text(yaml.safe_dump({"loci": [{"id": "A", "title": "标题"}]}, allow_unicode=True), encoding="utf-8")
    assert any("missing" in p for p in i18n.panel_problems(worded))


def test_every_panel_has_its_english():
    """Each curated panel is complete in English, or holds no Chinese text at all."""
    panels = sorted((SRC.parents[1] / "panels").glob("*.yaml"))
    assert len(panels) >= 5
    assert {p.name: i18n.panel_problems(p) for p in panels} == {p.name: [] for p in panels}


def test_the_language_reaches_a_streamed_response():
    """The chat endpoint streams from a plain generator that runs the tools: they must see the request's language."""
    from fastapi import FastAPI
    from fastapi.responses import StreamingResponse
    from fastapi.testclient import TestClient

    app = FastAPI()

    @app.get("/stream")
    def stream() -> StreamingResponse:
        def events():
            yield i18n.get_lang()
            yield "," + T("中文", "English")

        return StreamingResponse(events(), media_type="text/plain")

    client = TestClient(i18n.LangMiddleware(app))
    assert client.get("/stream", headers={"X-Genomemo-Lang": "en"}).text == "en,English"
    assert client.get("/stream", headers={"X-Genomemo-Lang": "zh"}).text == "zh,中文"
    assert client.get("/stream?lang=en").text == "en,English"


def test_what_the_model_is_given_does_not_vary_with_the_language():
    """A conversation keeps its thinking blocks only while the system prompt and the tools are byte-identical,
    so neither may follow the language of the page."""
    import json

    from genomemo import chat, tools

    def given():
        return json.dumps(tools.anthropic_tools(), ensure_ascii=False, sort_keys=True), chat.system_prompt("S1"), chat.NOTE_REQUEST

    with use_lang("zh"):
        zh = given()
    with use_lang("en"):
        en = given()
    assert zh == en


def test_middleware_sets_the_language_from_header_or_query():
    import asyncio

    seen = []

    async def app(scope, receive, send):
        seen.append(i18n.get_lang())

    mw = i18n.LangMiddleware(app)

    def call(headers=(), query=b""):
        asyncio.run(mw({"type": "http", "headers": list(headers), "query_string": query}, None, None))
        return seen[-1]

    assert call() == i18n.default_lang()
    assert call(headers=[(b"x-genomemo-lang", b"en")]) == "en"
    assert call(query=b"limit=5&lang=en") == "en"
    assert call(headers=[(b"x-genomemo-lang", b"zh")], query=b"lang=en") == "zh"
    assert call(headers=[(b"x-genomemo-lang", b"??")]) == i18n.default_lang()
    assert i18n.get_lang() == i18n.default_lang()  # nothing leaks out of a request


def _modules() -> list[str]:
    return sorted(str(p.relative_to(SRC)) for p in SRC.rglob("*.py"))


@pytest.mark.parametrize("module", _modules())
def test_no_chinese_outside_t(module):
    problems = find_untranslated((SRC / module).read_text(encoding="utf-8"))
    if module in PENDING:
        if problems:
            pytest.xfail(f"{len(problems)} string(s) not in both languages yet")
        pytest.fail(f"{module} is clean: remove it from PENDING")
    assert problems == [], "\n".join(f"{module}:{line}: {what}" for line, what in problems[:20])
