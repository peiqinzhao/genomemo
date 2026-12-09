"""Two languages for the text a reader sees: Chinese (zh, the default) and English (en).

Both versions of a sentence sit side by side where the sentence is built::

    T("没有发现", "Nothing found")
    T(f"约每 {n} 人中 1 人", f"about 1 in {n}")

``T`` returns the one for the language of the current request. The language is a context
variable: the API sets it per request (header ``X-Genomemo-Lang`` or query ``lang``), everything
else runs in the default, which is ``GENOMEMO_LANG`` or Chinese. Nothing is translated at run
time and no model is involved: the English text is written and reviewed like the Chinese.

Rules (checked by ``find_untranslated`` and ``tests/test_i18n.py``)

- Reader-facing Chinese appears only as the first argument of ``T(...)``, or as the first item
  of a ``(zh, en)`` pair in a module-level table that is resolved with ``T(*TABLE[key])`` when
  the sentence is built (a table is filled at import time, before any request has a language).
- The English side holds no Chinese. Gene names, rsIDs, HGVS names, units and PMIDs are the
  same on both sides.
- Numbers written as digits agree on both sides (``numbers_differ``): a translation must not
  change a figure. Write "one in four" for 四分之一, not "1 in 4"; where the digits really must
  differ, pass ``numbers=False`` and say why in a comment.
- Glossary marks ``[[key|text]]`` keep the same keys on both sides.
- Not translated: what the owner wrote (notebook entries, sample labels) and guideline text
  quoted in its original language. A string that must hold Chinese in both languages (a model
  instruction quoting the report's words) is wrapped in ``keep(...)``; regular expressions
  passed to ``re`` functions are left alone.

Curated panels (``panels/*.yaml``) keep their Chinese text where it is; the English text of
``panels/<name>.yaml`` lives in ``panels/en/<name>.yaml``, a file of the same shape that holds
only the text fields. ``localise`` lays it over the Chinese (``overlay``), and
``missing_english`` lists every Chinese text without an English counterpart, every English text
without a Chinese one, and every pair whose figures differ; each panel's test calls it.

Check a file with ``uv run python -m genomemo.i18n src/genomemo/report.py`` (Python source) or
``uv run python -m genomemo.i18n panels/traits.yaml`` (a panel against its English file).
"""

from __future__ import annotations

import ast
import os
import re
import sys
from collections import Counter
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from decimal import Decimal
from pathlib import Path

LANGS = ("zh", "en")
HEADER = "x-genomemo-lang"

_current: ContextVar[str | None] = ContextVar("genomemo_lang", default=None)
_CJK = re.compile(r"[㐀-鿿豈-﫿]")
_NUMBER = re.compile(r"\d+(?:[.,]\d+)*")
_TERM = re.compile(r"\[\[([^|\]]+)\|")


def normalise(value: object) -> str | None:
    """'en', 'EN', 'en-US' -> 'en'; 'zh', 'zh-CN', 'zh_Hans' -> 'zh'; anything else -> None."""
    if not isinstance(value, str):
        return None
    head = re.split(r"[-_,;]", value.strip().lower(), maxsplit=1)[0]
    return head if head in LANGS else None


def default_lang() -> str:
    return normalise(os.environ.get("GENOMEMO_LANG")) or "zh"


def get_lang() -> str:
    return _current.get() or default_lang()


@contextmanager
def use_lang(lang: object) -> Iterator[str]:
    """Run a block in one language; an unknown value means the default."""
    chosen = normalise(lang) or default_lang()
    token = _current.set(chosen)
    try:
        yield chosen
    finally:
        _current.reset(token)


def T[V](zh: V, en: V, *, numbers: bool = True) -> V:
    """The Chinese or the English version, by the language of the current request.

    ``numbers=False`` only tells the checker that the digits of the two sides differ on purpose.
    """
    return en if get_lang() == "en" else zh


def plural(n: float, one: str, many: str) -> str:
    """'1 copy', '2 copies': the count with the right English noun form."""
    return f"{n} {one if n == 1 else many}"


def keep[V](text: V) -> V:
    """Marks a string that is the same in both languages on purpose although it holds Chinese:
    instructions written for a model that quote the report's Chinese words, a test of what
    script a text is in. Say why in a comment. Never for a sentence a reader sees."""
    return text


def has_cjk(text: str) -> bool:
    return bool(_CJK.search(text))


_WAN = re.compile("(\\d+(?:[.,]\\d+)*)\\s*([\u4e07\u4ebf])")  # a figure followed by 万 or 亿
_WAN_FACTOR = {chr(0x4E07): 10_000, chr(0x4EBF): 100_000_000}  # 万, 亿 (built from code points: no text here)


def _expand_wan(text: str) -> str:
    """Chinese counts in units of ten thousand (万) or a hundred million (亿) as plain figures: "16 万" is 160000,
    so that it compares equal to the English "160,000"."""

    def repl(m: re.Match) -> str:
        value = Decimal(m.group(1).replace(",", "")) * _WAN_FACTOR[m.group(2)]
        return format(value.quantize(Decimal(1)) if value == value.to_integral_value() else value.normalize(), "f")

    return _WAN.sub(repl, text)


def _figures(text: str) -> Counter[str]:
    return Counter(m.group(0).replace(",", "") for m in _NUMBER.finditer(_expand_wan(text)))


def numbers_differ(zh: str, en: str) -> str | None:
    """None when both sides carry the same figures and glossary keys, else what differs."""
    a, b = _figures(zh), _figures(en)
    if a != b:
        return f"numbers: zh only {sorted((a - b).elements())}, en only {sorted((b - a).elements())}"
    ka, kb = Counter(_TERM.findall(zh)), Counter(_TERM.findall(en))
    if ka != kb:
        return f"glossary keys: zh only {sorted((ka - kb).elements())}, en only {sorted((kb - ka).elements())}"
    return None


class LangMiddleware:
    """ASGI middleware: the request's language for everything the endpoint builds."""

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        lang = None
        for key, value in scope.get("headers") or []:
            if key == HEADER.encode():
                lang = value.decode("latin-1")
        if normalise(lang) is None:
            for part in (scope.get("query_string") or b"").decode("latin-1").split("&"):
                if part.startswith("lang="):
                    lang = part[5:]
        with use_lang(lang):
            await self.app(scope, receive, send)


# --- panels ------------------------------------------------------------------------------


def english_path(path: Path) -> Path:
    """panels/traits.yaml -> panels/en/traits.yaml."""
    return path.parent / "en" / path.name


IDENTITY_KEYS = ("id", "symbol", "key")


def _identity(items: list) -> str | None:
    """The key that names each item of a list of mappings (`id`, `symbol` or `key`, distinct values), if any.
    Such a list is matched item by item through that key, never by position."""
    if items and all(isinstance(x, dict) for x in items):
        for name in IDENTITY_KEYS:
            if all(name in x for x in items) and len({str(x[name]) for x in items}) == len(items):
                return name
    return None


def _index(items: list, name: str) -> dict | None:
    """`items` by their `name` value; None when an item is not a mapping or lacks the key."""
    if all(isinstance(x, dict) and name in x for x in items):
        return {x[name]: x for x in items}
    return None


def overlay(base: object, over: object) -> object:
    """`base` with every value `over` also holds taken from `over`.

    Mappings merge key by key; lists of mappings that carry an identity key (`id`, `symbol` or `key`)
    merge through it; other lists merge by position when their lengths agree, else `over` replaces the list. Anything `over` does not
    mention stays as it is in `base`, so a missing English text shows the Chinese one.
    """
    if isinstance(base, dict) and isinstance(over, dict):
        return {k: overlay(v, over[k]) if k in over else v for k, v in base.items()}
    if isinstance(base, list) and isinstance(over, list):
        if (name := _identity(base)) is not None:
            o = _index(over, name)
            if o is None:  # an English list without the identity key is not trusted to be in step
                return base
            return [overlay(item, o[item[name]]) if item[name] in o else item for item in base]
        if len(base) == len(over):
            return [overlay(x, y) for x, y in zip(base, over, strict=True)]
        return over
    return base if over is None else over


def missing_english(base: object, over: object, path: str = "") -> list[str]:
    """What keeps `over` from being a complete, faithful English version of `base`.

    One line per problem: a Chinese text of `base` with no counterpart, a counterpart that still
    holds Chinese, a pair whose figures or glossary keys differ, a key or id of `over` that
    `base` does not have. Text without Chinese (a gene name, a PMID list) needs no counterpart.
    """
    out: list[str] = []
    if isinstance(base, dict):
        o = over if isinstance(over, dict) else {}
        if over is not None and not isinstance(over, dict):
            out.append(f"{path or '<root>'}: expected a mapping in the English file")
        for k, v in base.items():
            out += missing_english(v, o.get(k), f"{path}.{k}" if path else str(k))
        out += [f"{path}.{k}: not in the Chinese file" if path else f"{k}: not in the Chinese file"
                for k in o if k not in base]
        return out
    if isinstance(base, list):
        if over is not None and not isinstance(over, list):
            return [f"{path}: expected a list in the English file"]
        o_list = over or []
        if (name := _identity(base)) is not None:
            o = _index(o_list, name)
            if o is None:
                return [f"{path}: every item of the English list needs `{name}`, the key the Chinese list is matched by"]
            keys = [item[name] for item in base]
            for item in base:
                out += missing_english({k: v for k, v in item.items() if k != name},
                                       {k: v for k, v in o[item[name]].items() if k != name} if item[name] in o else None,
                                       f"{path}[{item[name]}]")
            out += [f"{path}[{key}]: not in the Chinese file" for key in o if key not in keys]
            return out
        if over is not None and len(o_list) != len(base):
            return [f"{path}: {len(base)} item(s) in Chinese, {len(o_list)} in English"]
        for i, item in enumerate(base):
            out += missing_english(item, o_list[i] if o_list else None, f"{path}[{i}]")
        return out
    if isinstance(base, str) and has_cjk(base):
        if not isinstance(over, str) or not over.strip():
            return [f"{path}: no English text"]
        if has_cjk(over):
            return [f"{path}: Chinese in the English text"]
        if why := numbers_differ(base, over):
            return [f"{path}: {why}"]
    return out


# The lines of `missing_english` that mean the English file would lay its text over the wrong place.
_STRUCTURE = ("not in the Chinese file", "expected a mapping in the English file", "expected a list in the English file",
              "item(s) in Chinese", "every item of the English list needs")  # fmt: skip


def english_structure(base: object, over: object) -> list[str]:
    """What in an English panel file does not fit the Chinese one: a key, id or reading key the Chinese file lacks,
    a mapping or list where the Chinese has the other, a list of another length, a list item without the key the
    Chinese list is matched by. A missing or untranslated text is not among them: there the Chinese stands."""
    return [p for p in missing_english(base, over) if any(m in p for m in _STRUCTURE)]


def _is_text(value: object) -> bool:
    """A value the English file may replace: Chinese text (`missing_english` asks a counterpart for exactly these)."""
    return isinstance(value, str) and has_cjk(value)


def changed_values(base: object, over: object, path: str = "") -> list[str]:
    """Values of `over` that differ from a value of `base` that is not Chinese text (a position, an allele, a
    grade, a flag, a number). `localise` never takes them; `panel_problems` reports them. Lists are walked the way
    `overlay` matches them."""
    if over is None:
        return []
    if isinstance(base, dict) and isinstance(over, dict):
        return [p for k in over if k in base for p in changed_values(base[k], over[k], f"{path}.{k}" if path else k)]
    if isinstance(base, list) and isinstance(over, list):
        if (name := _identity(base)) is not None:
            o = _index(over, name) or {}
            return [p for item in base if item[name] in o
                    for p in changed_values(item, o[item[name]], f"{path}[{item[name]}]")]  # fmt: skip
        if len(base) != len(over):
            return []  # a structure problem
        return [p for i, (x, y) in enumerate(zip(base, over, strict=True)) for p in changed_values(x, y, f"{path}[{i}]")]
    if isinstance(base, dict | list) or isinstance(over, dict | list) or _is_text(base):
        return []
    if isinstance(over, str) and not over.strip():
        return []  # an empty text counts as missing
    return [] if over == base else [f"{path}: {over!r} in the English file, {base!r} in the Chinese file (not text)"]


def _words_only(base: object, over: object) -> object:
    """`over` with nothing but the counterparts of Chinese texts of `base` (and the keys lists are matched by); an
    empty text counts as missing. Laid over `base`, it can change words and nothing else."""
    if over is None:
        return None
    if isinstance(base, dict) and isinstance(over, dict):
        return {k: _words_only(base[k], v) for k, v in over.items() if k in base}
    if isinstance(base, list) and isinstance(over, list):
        if (name := _identity(base)) is not None:
            known = {item[name]: item for item in base}
            return [{**_words_only(known[x[name]], x), name: x[name]} for x in over
                    if isinstance(x, dict) and x.get(name) in known]  # fmt: skip
        if len(base) != len(over):
            return None
        return [_words_only(x, y) for x, y in zip(base, over, strict=True)]
    if _is_text(base) and isinstance(over, str) and over.strip():
        return over
    return None


def localise(path: Path, data: object, lang: str | None = None, error: type[Exception] | None = None) -> object:
    """The panel `data` read from `path`, in `lang` (default: the language of the current request).

    Chinese, or no ``panels/en/<name>.yaml``: `data` itself. English: the English file's texts laid over `data`.
    The English file can change words and nothing else: only the counterpart of a Chinese text is taken, so a
    position, an allele, a grade or a flag always comes from the Chinese file (`changed_values` lists what would
    differ), and a text the English file lacks or leaves empty stays Chinese. With `error` (a loader that checks
    its schema), a file that does not fit (`english_structure`) raises it with the first problems; without, what
    does not fit is left out. Callers that cache a loaded panel must cache per language.
    """
    if (normalise(lang) or get_lang()) != "en":
        return data
    path = Path(path)
    en = english_path(path)
    if not en.exists():
        return data
    import yaml

    over = yaml.safe_load(en.read_text(encoding="utf-8")) or {}
    if error is not None and (problems := english_structure(data, over)):
        more = f" (and {len(problems) - 5} more)" if len(problems) > 5 else ""
        raise error(f"{en.parent.name}/{en.name} does not fit {path.name}: {'; '.join(problems[:5])}{more}")
    return overlay(data, _words_only(data, over))


def panel_problems(path: Path) -> list[str]:
    """What keeps panels/en/<name>.yaml (which must exist) from being a complete English version of `path`:
    every line of `missing_english`, and every value that is not text but differs from the Chinese file."""
    import yaml

    en = english_path(path)
    base = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not en.exists():
        # A panel without Chinese text (repeats.yaml: coordinates, ranges and sources) has nothing to translate.
        return [f"{en}: missing"] if missing_english(base, {}) else []
    over = yaml.safe_load(en.read_text(encoding="utf-8")) or {}
    return missing_english(base, over) + changed_values(base, over)


# --- the checker -------------------------------------------------------------------------


def _literal_text(node: ast.AST) -> str:
    """The literal characters of an expression: string constants and the fixed parts of f-strings."""
    return "".join(n.value for n in ast.walk(node) if isinstance(n, ast.Constant) and isinstance(n.value, str))


def _is_t_call(node: ast.AST) -> bool:
    return (isinstance(node, ast.Call) and len(node.args) == 2
            and ((isinstance(node.func, ast.Name) and node.func.id == "T")
                 or (isinstance(node.func, ast.Attribute) and node.func.attr == "T")))


def _is_exempt_call(node: ast.AST) -> bool:
    """keep(...) and calls into the re module: their strings are not reader-facing text."""
    if not isinstance(node, ast.Call):
        return False
    f = node.func
    if isinstance(f, ast.Name):
        return f.id == "keep"
    return isinstance(f, ast.Attribute) and (
        f.attr == "keep" or (isinstance(f.value, ast.Name) and f.value.id == "re"))


def _is_pair(node: ast.AST) -> bool:
    """A (zh, en) pair of a table: a 2-tuple whose first item holds Chinese and whose second holds none."""
    return (isinstance(node, ast.Tuple) and len(node.elts) == 2
            and has_cjk(_literal_text(node.elts[0])) and not has_cjk(_literal_text(node.elts[1]))
            and bool(_literal_text(node.elts[1]).strip()))


def find_untranslated(source: str) -> list[tuple[int, str]]:
    """(line, problem) for every breach of the rules above in one Python source file."""
    tree = ast.parse(source)
    problems: list[tuple[int, str]] = []
    covered: set[int] = set()  # ids of string constants that are a Chinese side or an English side
    docstrings: set[int] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            body = node.body
            if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant):
                docstrings.add(id(body[0].value))
        if _is_exempt_call(node):
            covered.update(id(n) for n in ast.walk(node) if isinstance(n, ast.Constant))
        if _is_t_call(node) or _is_pair(node):
            zh, en = node.args if isinstance(node, ast.Call) else node.elts
            for side in (zh, en):
                covered.update(id(n) for n in ast.walk(side) if isinstance(n, ast.Constant))
            zh_text, en_text = _literal_text(zh), _literal_text(en)
            if has_cjk(en_text):
                problems.append((node.lineno, f"Chinese on the English side: {en_text[:60]!r}"))
            if has_cjk(zh_text) and not en_text.strip():
                problems.append((node.lineno, f"empty English side for {zh_text[:60]!r}"))
            unchecked = isinstance(node, ast.Call) and any(
                k.arg == "numbers" and isinstance(k.value, ast.Constant) and k.value.value is False
                for k in node.keywords)
            if not unchecked and (why := numbers_differ(zh_text, en_text)):
                problems.append((node.lineno, f"{why} in {zh_text[:50]!r}"))
    for node in ast.walk(tree):
        if (isinstance(node, ast.Constant) and isinstance(node.value, str) and has_cjk(node.value)
                and id(node) not in covered and id(node) not in docstrings):
            problems.append((node.lineno, f"Chinese outside T(): {node.value[:60]!r}"))
    return sorted(set(problems))


def main(argv: list[str]) -> int:
    total = 0
    for name in argv:
        if name.endswith((".yaml", ".yml")):
            problems = [(0, what) for what in panel_problems(Path(name))]
        else:
            problems = find_untranslated(Path(name).read_text(encoding="utf-8"))
        total += len(problems)
        for line, what in problems:
            print(f"{name}:{line}: {what}" if line else f"{name}: {what}")
    print(f"{total} problem(s) in {len(argv)} file(s)")
    return 1 if total else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
