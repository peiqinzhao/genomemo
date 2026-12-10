"""ClinGen expert panels' variant classifications -> lake table `panel_moi`.

What the source is
  ClinGen's variant curation expert panels classify a variant against one disease they name, and with each
  classification they state the mode of inheritance of that disease. The ClinGen Evidence Repository (ERepo)
  publishes every classification in one tab-separated export, republished under one URL
  (`genomemo fetch clingen_erepo`: data/sources/clingen_erepo/<download date>/erepo.tabbed.txt; ClinGen's terms
  of use: curated content is CC0 1.0, with a request to cite ClinGen and the date accessed).

What the table holds
  One row per classification that is Pathogenic or Likely Pathogenic, not retracted, and names a numeric ClinVar
  variation id: `variation_id` (BIGINT), `gene` (ERepo's HGNC symbol), `disease`, `mondo_id`, `moi` (below),
  `moi_text` (ERepo's own words), `assertion` (Pathogenic | Likely Pathogenic), `panel` (the expert panel),
  `approval_date`, `published_date`, `uuid` (the classification's id in ERepo). One variation id can have several
  rows (several panels, or one panel and several diseases).

What a row says, and what it does not
  `moi` is the mode of inheritance of the disease the panel classified the variant FOR: the panel judged the variant
  pathogenic for a disease that is inherited that way. That is a statement about this allele, which the conditions
  of a ClinVar record are not (they name what each submitter looked at). It is not a statement that one copy is
  harmless (an AR row), that the variant causes nothing else, or that the panel looked at the gene's other
  diseases: each panel classifies against its own disease. The clinical screen reads it that narrowly (rule and
  counts in the docstring of `screen.py`, "inheritance").

Mode mapping (ERepo text -> `moi`)
  The text is read as a base, optionally followed by one bracketed qualifier: "Base (qualifier)". The base alone
  decides, compared whole, without regard to case or runs of spaces:
    Autosomal dominant inheritance    AD   also with a qualifier ("(mosaic)", "(with paternal imprinting (...))")
    Autosomal recessive inheritance   AR   also with a qualifier ("(with genetic anticipation)")
    X-linked inheritance              XL   plain, "(recessive (HP:0001419))", "(dominant (HP:0001423))",
                                           "(primarily recessive with milder female expression)"
    Semidominant inheritance          SD
    Mitochondrial inheritance         MT   also with a qualifier
    anything else                     other   "Undetermined mode of inheritance", an empty text, a text that does
                                              not parse
  The X-linked sub-forms all map to XL, as the gene-level modes do (`ingest/genelists.py`: GenCC's "X-linked" and
  "X-linked recessive" are both XL). `moi_text` keeps the qualifier.

Defensive parsing (downloaded data, never evaluated)
  Read line by line as UTF-8 text (bad bytes replaced), split on tabs, no quoting. The header must hold every
  column read, by name and in any order, or nothing is written. A line with another number of fields than the
  header is dropped (malformed). Text fields lose control characters, runs of white space become one space, and
  are cut at 500 characters. A MONDO id that is not "MONDO:" and digits is NULL; a date that is not YYYY-MM-DD is
  NULL. A variation id is 1 to 12 digits.

Dropped rows, each counted under the first reason that applies (`sources` row `clingen_erepo`, details.dropped):
  malformed, not_plp (any other assertion; details.dropped_assertions counts them by value), retracted (Retracted
  "true"), retracted_unclear (neither "true" nor "false"), no_variation_id ("-" or empty), bad_variation_id.

Counts on the export downloaded 2026-12-10: 14,160 rows read, 5,745 kept (3,176 Pathogenic, 2,569 Likely
Pathogenic; 49 panels; 5,739 variation ids), 8,415 dropped: 7,319 not P/LP (4,232 Uncertain Significance, 1,676
Likely Benign, 1,411 Benign), 1,096 without a variation id; no P/LP row is retracted (the export has 6 retracted
rows, none P/LP) and none is malformed. Kept by mode: AR 2,506, AD 2,053, XL 580, SD 495, MT 108, other 3. Six
variation ids have two rows, all in RYR1, one from the Congenital Myopathies and one from the Malignant
Hyperthermia Susceptibility panel; four of them are stated AR by the first and AD by the second.
"""

from __future__ import annotations

import datetime as dt
import re
from collections import Counter
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from .. import db, staging
from ..config import LAKE, SOURCES

URL = "https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed"
FILENAME = "erepo.tabbed.txt"

# ERepo column -> the name it is read under
COLUMNS = {
    "ClinVar Variation Id": "variation_id", "HGNC Gene Symbol": "gene", "Disease": "disease", "Mondo Id": "mondo_id",
    "Mode of Inheritance": "moi_text", "Assertion": "assertion", "Expert Panel": "panel",
    "Approval Date": "approval_date", "Published Date": "published_date", "Retracted": "retracted", "Uuid": "uuid",
}  # fmt: skip
PLP = ("Pathogenic", "Likely Pathogenic")
MOI_BASE = {
    "autosomal dominant inheritance": "AD",
    "autosomal recessive inheritance": "AR",
    "x-linked inheritance": "XL",
    "semidominant inheritance": "SD",
    "mitochondrial inheritance": "MT",
}
MODES = ("AR", "AD", "XL", "SD", "MT", "other")
MAX_TEXT = 500

SCHEMA = pa.schema([
    ("variation_id", pa.int64()), ("gene", pa.string()), ("disease", pa.string()), ("mondo_id", pa.string()),
    ("moi", pa.string()), ("moi_text", pa.string()), ("assertion", pa.string()), ("panel", pa.string()),
    ("approval_date", pa.date32()), ("published_date", pa.date32()), ("uuid", pa.string()),
])  # fmt: skip

_CONTROL = re.compile(r"[\x00-\x1f\x7f-\x9f]")
_SPACES = re.compile(r"\s+")
# "Base" or "Base (qualifier)"; the qualifier may hold brackets of its own
_MOI = re.compile(r"^([^()]+?)(?:\s*\((.*)\))?$")
_MONDO = re.compile(r"^MONDO:\d{1,10}$")
_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_VARIATION_ID = re.compile(r"^\d{1,12}$")


class ExportError(ValueError):
    """The export is not the file this module reads (a column is missing)."""


def latest_export() -> Path:
    """The newest download (`genomemo fetch clingen_erepo`)."""
    files = sorted((SOURCES / "clingen_erepo").glob(f"*/{FILENAME}"))
    if not files:
        raise FileNotFoundError(f"No {FILENAME} under data/sources/clingen_erepo/<date>/. "
                                "Run: genomemo fetch clingen_erepo")  # fmt: skip
    return files[-1]


def clean(text: str | None) -> str | None:
    """A text field as stored: no control characters, single spaces, at most MAX_TEXT characters; empty is None."""
    if text is None:
        return None
    out = _SPACES.sub(" ", _CONTROL.sub(" ", text)).strip()[:MAX_TEXT].strip()
    return out or None


def moi_code(text: str | None) -> str:
    """ERepo's mode of inheritance -> AR | AD | XL | SD | MT | other (mapping in the module docstring)."""
    m = _MOI.match(clean(text) or "")
    if m is None:
        return "other"
    return MOI_BASE.get(m.group(1).strip().lower(), "other")


def _date(text: str | None) -> dt.date | None:
    text = clean(text)
    if not text or not _DATE.match(text):
        return None
    try:
        return dt.date.fromisoformat(text)
    except ValueError:
        return None


def parse(path: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """The kept rows of one export and the counts (read, kept, dropped by reason)."""
    dropped: Counter[str] = Counter()
    dropped_assertions: Counter[str] = Counter()
    rows: list[dict[str, Any]] = []
    n_read = 0
    with open(path, encoding="utf-8-sig", errors="replace", newline="") as f:
        header = f.readline().rstrip("\r\n").split("\t")
        names = [h.strip() for h in header]
        missing = [c for c in COLUMNS if c not in names]
        if missing:
            raise ExportError(f"{path.name}: the header lacks {', '.join(missing)}; is this ClinGen's ERepo export?")
        at = {COLUMNS[c]: names.index(c) for c in COLUMNS}
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            n_read += 1
            fields = line.split("\t")
            if len(fields) != len(names):
                dropped["malformed"] += 1
                continue
            raw = {k: fields[i] for k, i in at.items()}
            assertion = clean(raw["assertion"])
            if assertion not in PLP:
                dropped["not_plp"] += 1
                dropped_assertions[assertion or ""] += 1
                continue
            retracted = (clean(raw["retracted"]) or "").lower()
            if retracted != "false":
                dropped["retracted" if retracted == "true" else "retracted_unclear"] += 1
                continue
            vid = clean(raw["variation_id"]) or ""
            if vid in ("", "-"):
                dropped["no_variation_id"] += 1
                continue
            if not _VARIATION_ID.match(vid) or int(vid) == 0:
                dropped["bad_variation_id"] += 1
                continue
            mondo = clean(raw["mondo_id"])
            rows.append({
                "variation_id": int(vid), "gene": clean(raw["gene"]), "disease": clean(raw["disease"]),
                "mondo_id": mondo if mondo and _MONDO.match(mondo) else None,
                "moi": moi_code(raw["moi_text"]), "moi_text": clean(raw["moi_text"]), "assertion": assertion,
                "panel": clean(raw["panel"]), "approval_date": _date(raw["approval_date"]),
                "published_date": _date(raw["published_date"]), "uuid": clean(raw["uuid"]),
            })  # fmt: skip
    rows.sort(key=lambda r: (r["variation_id"], r["uuid"] or ""))
    by_vid: dict[int, set[str]] = {}
    for r in rows:
        by_vid.setdefault(r["variation_id"], set()).add(r["moi"])
    stats = {
        "rows_read": n_read,
        "rows_kept": len(rows),
        "dropped": dict(sorted(dropped.items())),
        "dropped_assertions": dict(sorted(dropped_assertions.items())),
        "kept_by_moi": {m: sum(r["moi"] == m for r in rows) for m in MODES},
        "kept_by_assertion": {a: sum(r["assertion"] == a for r in rows) for a in PLP},
        "variation_ids": len(by_vid),
        "variation_ids_with_several_rows": sum(1 for r in Counter(r["variation_id"] for r in rows).values() if r > 1),
        "variation_ids_with_several_modes": sum(len(m) > 1 for m in by_vid.values()),
        "panels": len({r["panel"] for r in rows if r["panel"]}),
    }
    return rows, stats


def ingest_erepo(path: Path | None = None) -> dict[str, Any]:
    """Write `panel_moi` from the newest download (or `path`) and record its provenance."""
    src = Path(path) if path is not None else latest_export()
    rows, stats = parse(src)
    with staging.replacing(LAKE / "panel_moi") as out_dir:
        pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), out_dir / "panel_moi.parquet", compression="zstd")
    downloaded = src.parent.name if re.match(r"^\d{4}-\d{2}-\d{2}$", src.parent.name) else None
    details = {**stats, "downloaded": downloaded, "licence": "ClinGen CC0 1.0 (terms of use: cite ClinGen and the "
                                                             "date accessed)"}  # fmt: skip
    db.record_source("clingen_erepo", "annotation", version=downloaded, source=src, url=URL, n_rows=len(rows),
                     details=details)  # fmt: skip
    return details
