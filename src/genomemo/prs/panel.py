"""The polygenic-score panel (panels/prs.yaml) and the PGS Catalog files it refers to.

The panel is curated by hand and holds no genotype. Every number in it was read from the PGS
Catalog's metadata (performance metric PPM, sample set PSS) or from the paper; `validate`
re-reads the downloaded metadata files and reports any number that no longer agrees.

Scoring files are never in the repository: `genomemo prs fetch` downloads the GRCh38-harmonised file
of each score and its metadata from the PGS Catalog FTP into data/sources/pgs_catalog/GRCh38/,
sending only the public PGS identifier.

Licence rule. A scoring file's header carries `#license=` only when the authors set terms other
than the catalog's default; the per-score metadata repeats the terms in "License/Terms of Use".
Allowed: the catalog's default terms (cite the publication; EBI Terms of Use) and Creative Commons
licences (CC0, CC BY, including NonCommercial and NoDerivatives: the score is used locally for
one person, not sold, changed or redistributed). Left out: terms limited to research or academic
use (reading one's own genome is neither) and any wording the rule does not recognise.

Evaluation numbers. A hazard or odds ratio is read from the catalog's HR / OR column, or from the column named by
`evaluation.catalog_column` (only "Beta": a few papers' per-SD odds ratios were entered there, without the confidence
interval). Such an entry takes its `ci` from the paper, marked `ci_source: paper`, and `unit_note` quotes the paper's
interval: validate checks that both bounds are written there and that the catalog still lists none. R2 is read from "Other
Metric(s)". `group` (cardiometabolic | cancer | other | check) places a score on the page and in the report, and the
panel lists its scores group by group; `measurement_zh` names what a routine check measures for a score of such a
trait (prs/plain.py then says that the measurement, not the score, is the answer).

Two languages. The schema is checked on the Chinese file. `load_panel(lang="en")` (default: the language of the
current request) lays panels/en/prs.yaml over it, matched by `key` (`i18n.localise`), and parses the
result again: `trait_zh`, `measurement_zh`, `evaluation.population_zh` and `evaluation.design_zh` then hold the English text where the
English file has it, the Chinese elsewhere. An English file that adds a score or a key, or changes anything but
text, is a PanelError. Everything that builds or checks (`build`, `fetch`, `validate`, `catalog_files`) reads the
Chinese file; `prs build` stores the English version beside it (`prs_scores.panel_json_en`, `english_scores`).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from .. import config
from ..config import ROOT
from ..i18n import english_path, localise

PANEL_PATH = ROOT / "panels" / "prs.yaml"
FTP = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores"
SOURCE_NAME = "pgs_catalog"
SOURCE_VERSION = "GRCh38"
METADATA = ("scores", "performance_metrics", "evaluation_sample_sets", "publications")

SCORE_FIELDS = {
    "key", "pgs_id", "pgs_name", "trait_en", "trait_zh", "group", "kind", "sex", "n_variants", "why", "publication",
    "development", "evaluation", "context", "measurement_zh", "evidence", "unconfirmed",
}  # fmt: skip
OPTIONAL_FIELDS = {"context", "measurement_zh"}
PUBLICATION_FIELDS = {"first_author", "year", "journal", "pmid", "doi"}
DEVELOPMENT_FIELDS = {"method", "gwas_ancestry", "training"}
EVALUATION_FIELDS = {
    "ppm", "pss", "cohorts", "population", "population_zh", "design", "design_zh", "n", "cases", "follow_up",
    "metric", "estimate", "ci", "per_sd", "unit_note", "covariates", "discrimination", "independent", "catalog_column",
    "ci_source", "caveat_zh",
}  # fmt: skip
EVALUATION_OPTIONAL = {"follow_up", "discrimination", "catalog_column", "ci_source", "caveat_zh"}
# Where the catalog puts a hazard or odds ratio that is not in its HR / OR column. Only "Beta": some papers' per-SD
# odds ratios were entered there (the paper's table then has to say that it is an odds ratio; unit_note quotes it).
CATALOG_COLUMNS = {"Beta"}
CONTEXT_FIELDS = {"kind", "top", "bottom", "to_age", "source"}
METRICS = {"HR", "OR", "R2"}
KINDS = {"disease", "quantitative"}
SEXES = {"any", "female", "male"}
EVIDENCE = ("strong", "moderate", "limited")
# Groups of the page and the report, in the order they are shown; the panel lists its scores in this order, so the
# stored `position` is already grouped. `check` holds the pipeline check (height), never a health item.
GROUPS = ("cardiometabolic", "cancer", "other", "check")

DEFAULT_TERMS = "PGS obtained from the Catalog should be cited appropriately"
RESTRICTED = re.compile(r"research (use|purposes?|only)|academic|non-?profit|not-for-profit", re.IGNORECASE)
CREATIVE_COMMONS = re.compile(r"creative commons|\bCC[- ]?(BY|0)\b", re.IGNORECASE)


class PanelError(ValueError):
    """The panel file does not follow the schema."""


@dataclass(frozen=True)
class Score:
    key: str
    pgs_id: str
    pgs_name: str
    trait_en: str
    trait_zh: str
    group: str
    kind: str
    sex: str
    n_variants: int
    why: str
    publication: dict[str, Any]
    development: dict[str, Any]
    evaluation: dict[str, Any]
    evidence: str
    unconfirmed: list[str] = field(default_factory=list)
    context: dict[str, Any] | None = None
    measurement_zh: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return {k: getattr(self, k) for k in self.__dataclass_fields__}


def _keys(where: str, entry: dict[str, Any], allowed: set[str], optional: set[str] = frozenset()) -> None:
    if not isinstance(entry, dict):
        raise PanelError(f"{where}: expected a mapping")
    unknown = set(entry) - allowed
    missing = allowed - optional - set(entry)
    if unknown:
        raise PanelError(f"{where}: unknown field(s) {sorted(unknown)}")
    if missing:
        raise PanelError(f"{where}: missing field(s) {sorted(missing)}")


def parse_panel(raw: dict[str, Any]) -> tuple[dict[str, Any], list[Score]]:
    """(panel header, scores) from the parsed YAML, with the schema checked strictly."""
    if not isinstance(raw, dict) or raw.get("schema") != 1 or not isinstance(raw.get("scores"), list):
        raise PanelError("expected `schema: 1` and a `scores:` list")
    scores: list[Score] = []
    seen: set[str] = set()
    last_group = 0
    for i, e in enumerate(raw["scores"]):
        where = f"scores[{i}] ({e.get('key', '?') if isinstance(e, dict) else '?'})"
        _keys(where, e, SCORE_FIELDS, OPTIONAL_FIELDS)
        if not re.fullmatch(r"PGS\d{6}", str(e["pgs_id"])):
            raise PanelError(f"{where}: pgs_id {e['pgs_id']!r} is not a PGS Catalog identifier")
        for k in ("key", "pgs_id"):
            if e[k] in seen:
                raise PanelError(f"{where}: duplicate {k} {e[k]!r}")
            seen.add(e[k])
        if e["kind"] not in KINDS or e["sex"] not in SEXES or e["evidence"] not in EVIDENCE:
            raise PanelError(f"{where}: kind must be one of {sorted(KINDS)}, sex one of {sorted(SEXES)}, "
                             f"evidence one of {list(EVIDENCE)}")  # fmt: skip
        if e["group"] not in GROUPS:
            raise PanelError(f"{where}: group must be one of {list(GROUPS)}")
        if GROUPS.index(e["group"]) < last_group:
            raise PanelError(f"{where}: scores are listed group by group, in the order {list(GROUPS)}")
        last_group = GROUPS.index(e["group"])
        if e["group"] == "check" and e["kind"] != "quantitative":
            raise PanelError(f"{where}: the pipeline check is a quantitative trait")
        m = e.get("measurement_zh")
        if m is not None and (not isinstance(m, str) or not m.strip()):
            raise PanelError(f"{where}: measurement_zh names what a routine check measures (text), or is left out")
        _keys(f"{where}.publication", e["publication"], PUBLICATION_FIELDS)
        _keys(f"{where}.development", e["development"], DEVELOPMENT_FIELDS)
        ev = e["evaluation"]
        _keys(f"{where}.evaluation", ev, EVALUATION_FIELDS, EVALUATION_OPTIONAL)
        if ev["metric"] not in METRICS:
            raise PanelError(f"{where}: evaluation.metric must be one of {sorted(METRICS)}")
        if ev["metric"] in ("HR", "OR") and not ev["per_sd"]:
            raise PanelError(f"{where}: a hazard or odds ratio is shown per standard deviation; set per_sd")
        if ev["ci"] is not None and (len(ev["ci"]) != 2 or not ev["ci"][0] <= ev["estimate"] <= ev["ci"][1]):
            raise PanelError(f"{where}: evaluation.ci must be [low, high] around the estimate")
        if ev.get("catalog_column") is not None and (ev["catalog_column"] not in CATALOG_COLUMNS
                                                     or ev["metric"] not in ("HR", "OR")):
            raise PanelError(f"{where}: evaluation.catalog_column is one of {sorted(CATALOG_COLUMNS)}, "
                             "for a hazard or odds ratio only")  # fmt: skip
        if ev.get("ci_source") is not None and (ev["ci_source"] != "paper" or not ev.get("catalog_column") or ev["ci"] is None):
            raise PanelError(f"{where}: evaluation.ci_source is 'paper', with a ci, for an entry with catalog_column only")
        if ev.get("caveat_zh") is not None and (not isinstance(ev["caveat_zh"], str) or not ev["caveat_zh"].strip()):
            raise PanelError(f"{where}: evaluation.caveat_zh is a sentence for the reader, or is left out")
        if e["kind"] == "disease" and ev["metric"] == "R2":
            raise PanelError(f"{where}: a disease score needs a hazard or odds ratio")
        if e.get("context") is not None:
            _keys(f"{where}.context", e["context"], CONTEXT_FIELDS)
        if not isinstance(e["unconfirmed"], list):
            raise PanelError(f"{where}: unconfirmed must be a list")
        scores.append(Score(**{k: e.get(k) for k in SCORE_FIELDS}))
    header = {k: raw.get(k) for k in ("version", "catalog_release")}
    return header, scores


def load_panel(path: Path = PANEL_PATH, lang: str | None = None) -> tuple[dict[str, Any], list[Score]]:
    """(header, scores) in `lang` (default: the language of the current request); module docstring, "Two languages"."""
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    parsed = parse_panel(raw)  # the Chinese file, checked as it always was
    english = localise(path, raw, lang, PanelError)
    return parsed if english is raw else parse_panel(english)


def english_scores(path: Path = PANEL_PATH) -> dict[str, Score] | None:
    """The scores with the English text, by key; None when there is no English file (then nothing English is stored)."""
    if not english_path(path).exists():
        return None
    return {s.key: s for s in load_panel(path, lang="en")[1]}


# --- files ---------------------------------------------------------------------------------


def source_dir() -> Path:
    return config.SOURCES / SOURCE_NAME / SOURCE_VERSION


def scoring_file(pgs_id: str, root: Path | None = None) -> Path:
    return (root or source_dir()) / pgs_id / f"{pgs_id}_hmPOS_GRCh38.txt.gz"


def metadata_file(pgs_id: str, name: str, root: Path | None = None) -> Path:
    return (root or source_dir()) / pgs_id / f"{pgs_id}_metadata_{name}.csv"


def catalog_files(path: Path = PANEL_PATH) -> dict[str, str]:
    """Relative path -> URL of everything the panel needs from the PGS Catalog (for `genomemo fetch`)."""
    _, scores = load_panel(path, lang="zh")
    out: dict[str, str] = {}
    for s in scores:
        p = s.pgs_id
        out[f"{p}/{p}_hmPOS_GRCh38.txt.gz"] = f"{FTP}/{p}/ScoringFiles/Harmonized/{p}_hmPOS_GRCh38.txt.gz"
        out[f"{p}/{p}_hmPOS_GRCh38.txt.gz.md5"] = f"{FTP}/{p}/ScoringFiles/Harmonized/{p}_hmPOS_GRCh38.txt.gz.md5"
        for name in METADATA:
            out[f"{p}/{p}_metadata_{name}.csv"] = f"{FTP}/{p}/Metadata/{p}_metadata_{name}.csv"
    return out


def md5_ok(pgs_id: str, root: Path | None = None) -> bool | None:
    """True / False when the published digest is there to compare with, None when it is not."""
    f = scoring_file(pgs_id, root)
    digest = f.with_name(f.name + ".md5")
    if not f.exists() or not digest.exists():
        return None
    want = digest.read_text().split()[0].strip().lower()
    h = hashlib.md5(usedforsecurity=False)
    with open(f, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest() == want


def read_header(path: Path) -> dict[str, str]:
    """The `#key=value` lines at the top of a PGS Catalog scoring file."""
    out: dict[str, str] = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if "=" in line and not line.startswith("##"):
                k, v = line[1:].rstrip("\n").split("=", 1)
                out[k.strip()] = v.strip()
    return out


def read_metadata(pgs_id: str, name: str, root: Path | None = None) -> list[dict[str, str]]:
    f = metadata_file(pgs_id, name, root)
    if not f.exists():
        return []
    with open(f, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def licence_of(pgs_id: str, root: Path | None = None) -> tuple[str | None, str | None]:
    """(terms, where they were read): the header's `#license=` first, then the catalog metadata."""
    f = scoring_file(pgs_id, root)
    if f.exists():
        text = read_header(f).get("license")
        if text:
            return text, "header"
    for row in read_metadata(pgs_id, "scores", root):
        if row.get("Polygenic Score (PGS) ID") == pgs_id and row.get("License/Terms of Use"):
            return row["License/Terms of Use"], "metadata"
    return None, None


def licence_verdict(text: str | None) -> tuple[bool, str]:
    """(allowed, why) under the rule in the module docstring."""
    if not text:
        return False, "no terms of use found in the header or the catalog metadata"
    if RESTRICTED.search(text):
        return False, "restricted to research or academic use; reading one's own genome is neither"
    if text.startswith(DEFAULT_TERMS):
        return True, "PGS Catalog default terms: cite the publication, EBI Terms of Use"
    if CREATIVE_COMMONS.search(text):
        return True, "Creative Commons licence: cited, used locally and not redistributed"
    return False, "terms not recognised by the licence rule in prs/panel.py"


# --- validate ------------------------------------------------------------------------------

_METRIC_COLUMN = {"HR": "Hazard Ratio (HR)", "OR": "Odds Ratio (OR)"}
_DISCRIMINATION_COLUMN = {"C-index": "Concordance Statistic (C-index)", "AUROC": "Area Under the Receiver-Operating "
                          "Characteristic Curve (AUROC)"}  # fmt: skip
_NUM = re.compile(r"-?\d+(?:\.\d+)?(?:[eE]-?\d+)?")


def _numbers(text: str | None) -> list[float]:
    return [float(x) for x in _NUM.findall(text or "")]


def _same(panel_value: float, catalog_value: float) -> bool:
    """Equal at the precision the panel quotes (the panel rounds, the catalog may not)."""
    s = repr(float(panel_value))
    digits = len(s.split(".")[1]) if "." in s else 0
    return abs(round(catalog_value, digits) - panel_value) < 10 ** (-digits) / 2 + 1e-12


def check_score(s: Score, root: Path | None = None) -> tuple[list[str], list[str]]:
    """(problems, notes) for one score against its downloaded files."""
    problems: list[str] = []
    notes: list[str] = []
    f = scoring_file(s.pgs_id, root)
    if not f.exists():
        return [f"{s.pgs_id}: scoring file missing (run: genomemo prs fetch)"], notes
    ok = md5_ok(s.pgs_id, root)
    if ok is False:
        problems.append(f"{s.pgs_id}: md5 differs from the published digest (delete the file and fetch again)")
    elif ok is None:
        notes.append(f"{s.pgs_id}: no published md5 to compare with")
    h = read_header(f)
    for k, want in (("pgs_id", s.pgs_id), ("pgs_name", s.pgs_name), ("HmPOS_build", "GRCh38")):
        if h.get(k) != want:
            problems.append(f"{s.pgs_id}: header {k} is {h.get(k)!r}, panel/expected {want!r}")
    if h.get("variants_number") and int(h["variants_number"]) != s.n_variants:
        problems.append(f"{s.pgs_id}: header variants_number {h['variants_number']}, panel n_variants {s.n_variants}")
    terms, where = licence_of(s.pgs_id, root)
    allowed, why = licence_verdict(terms)
    if not allowed:
        problems.append(f"{s.pgs_id}: licence not usable here ({why}): {terms!r}")
    else:
        notes.append(f"{s.pgs_id}: licence from {where}: {why}")
    meta = {name: read_metadata(s.pgs_id, name, root) for name in METADATA}
    if not all(meta.values()):
        problems.append(f"{s.pgs_id}: metadata files missing (run: genomemo prs fetch)")
        return problems, notes
    sc = next((r for r in meta["scores"] if r.get("Polygenic Score (PGS) ID") == s.pgs_id), None)
    if sc is None:
        problems.append(f"{s.pgs_id}: not in its own metadata_scores file")
    else:
        if sc.get("Publication (PMID)") and int(sc["Publication (PMID)"]) != int(s.publication["pmid"]):
            problems.append(f"{s.pgs_id}: catalog PMID {sc['Publication (PMID)']}, panel {s.publication['pmid']}")
        if sc.get("Number of Variants") and int(sc["Number of Variants"]) != s.n_variants:
            problems.append(f"{s.pgs_id}: catalog has {sc['Number of Variants']} variants, panel {s.n_variants}")
    ev = s.evaluation
    pm = next((r for r in meta["performance_metrics"] if r.get("PGS Performance Metric (PPM) ID") == ev["ppm"]), None)
    if pm is None:
        problems.append(f"{s.pgs_id}: performance metric {ev['ppm']} not found in the catalog metadata")
        return problems, notes
    if pm.get("Evaluated Score") != s.pgs_id or pm.get("PGS Sample Set (PSS)") != ev["pss"]:
        problems.append(f"{s.pgs_id}: {ev['ppm']} evaluates {pm.get('Evaluated Score')} on {pm.get('PGS Sample Set (PSS)')}")
    if ev["metric"] in _METRIC_COLUMN:
        column = ev.get("catalog_column") or _METRIC_COLUMN[ev["metric"]]
        got = _numbers(pm.get(column))
        if ev.get("catalog_column"):
            notes.append(f"{s.pgs_id}: {ev['metric']} read from the catalog's {column} column (catalog_column)")
            if _numbers(pm.get(_METRIC_COLUMN[ev["metric"]])):
                problems.append(f"{s.pgs_id}: the catalog now has an {ev['metric']} in its own column; drop catalog_column")
        if not got:
            problems.append(f"{s.pgs_id}: {ev['ppm']} has no {ev['metric']}" + (f" in its {column} column" if ev.get("catalog_column") else ""))
        else:
            if not _same(ev["estimate"], got[0]):
                problems.append(f"{s.pgs_id}: {ev['metric']} panel {ev['estimate']}, catalog {got[0]}")
            if ev.get("ci_source") == "paper":
                if len(got) >= 3:
                    problems.append(f"{s.pgs_id}: the catalog now gives a CI {got[1:3]}; drop ci_source and compare")
                elif not all(f"{b:.2f}" in ev["unit_note"] for b in ev["ci"]):
                    problems.append(f"{s.pgs_id}: CI {ev['ci']} is marked as the paper's, but unit_note does not quote it")
                else:
                    notes.append(f"{s.pgs_id}: CI {ev['ci']} from the paper (unit_note); the catalog lists none")
            elif ev["ci"] is not None and (len(got) < 3 or not (_same(ev["ci"][0], got[1]) and _same(ev["ci"][1], got[2]))):
                problems.append(f"{s.pgs_id}: CI panel {ev['ci']}, catalog {got[1:3]}")
            if ev["ci"] is None and len(got) >= 3:
                notes.append(f"{s.pgs_id}: the catalog now gives a CI {got[1:3]}; the panel has none")
    else:
        m = re.search(r"R²\s*=\s*([0-9.eE-]+)", pm.get("Other Metric(s)") or "")
        if not m or not _same(ev["estimate"], float(m.group(1))):
            problems.append(f"{s.pgs_id}: R2 panel {ev['estimate']}, catalog {m.group(1) if m else None}")
    disc = ev.get("discrimination")
    if disc:
        col = next((c for k, c in _DISCRIMINATION_COLUMN.items() if disc["metric"].startswith(k)), None)
        got = _numbers(pm.get(col)) if col else []
        if not got or not _same(disc["value"], got[0]):
            problems.append(f"{s.pgs_id}: {disc['metric']} panel {disc['value']}, catalog {got[:1]}")
    rows = [r for r in meta["evaluation_sample_sets"] if r.get("PGS Sample Set (PSS)") == ev["pss"]]
    if not rows:
        problems.append(f"{s.pgs_id}: sample set {ev['pss']} not found")
    else:
        n = sum(int(float(r["Number of Individuals"])) for r in rows if r.get("Number of Individuals"))
        if n != ev["n"]:
            problems.append(f"{s.pgs_id}: {ev['pss']} has {n} people, panel {ev['n']}")
        cases = [int(float(r["Number of Cases"])) for r in rows if r.get("Number of Cases")]
        if cases and ev["cases"] is not None and sum(cases) != ev["cases"]:
            problems.append(f"{s.pgs_id}: {ev['pss']} has {sum(cases)} cases, panel {ev['cases']}")
        if not cases and ev["cases"] is not None:
            notes.append(f"{s.pgs_id}: the catalog lists no case count; the panel's {ev['cases']} is from the paper")
    pub = next((r for r in meta["publications"]), {})
    if pub and pub.get("First Author") != s.publication["first_author"]:
        problems.append(f"{s.pgs_id}: first author {pub.get('First Author')!r}, panel {s.publication['first_author']!r}")
    return problems, notes


def validate(path: Path = PANEL_PATH, root: Path | None = None) -> dict[str, Any]:
    """Check the panel's schema and every number against the downloaded catalog files."""
    header, scores = load_panel(path, lang="zh")
    problems: list[str] = []
    notes: list[str] = []
    try:  # the English file may change the words only
        load_panel(path, lang="en")
    except PanelError as e:
        problems.append(str(e))
    for s in scores:
        p, n = check_score(s, root)
        problems += p
        notes += n
    return {"panel_version": header["version"], "n_scores": len(scores), "problems": problems, "notes": notes}
