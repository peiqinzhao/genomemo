"""Load and validate the traits panel (panels/traits.yaml).

The panel is sample-independent: it lists variants and the reading for every genotype, never
a genotype of anyone. The loader checks the schema strictly so a typo cannot turn into a
silent default reading at evaluation time.

Two kinds of entry:
  single-site  one variant; readings keyed hom_ref / het / hom_alt
               (+ hemi_alt for chrX outside the pseudo-autosomal regions)
  haplotype    several variants read together; `haplotypes` gives one allele per site for
               each named haplotype, readings are keyed by diplotype "A/B" for every
               unordered pair of named haplotypes (names in declaration order). Optional
               keys "A/B|C/D" give the text for an unphased result that fits several pairs.

Two languages. The schema is checked on the Chinese file. In English (`load_panel(lang="en")`, default: the
language of the current request) panels/en/traits.yaml is laid over it (`genomemo.i18n.localise`) and the result is
parsed again, so the English file can change the words and nothing else: a key, entry id or reading key the Chinese
file lacks, or a list of another shape, is a PanelError; a value that is not Chinese text in the Chinese file (a
position, an allele, a grade) is never taken from the English file (`traits validate` reports one that differs); a
text the English file lacks, or leaves empty, stays Chinese. Nothing here is cached, so no panel is ever served in
the wrong language.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from itertools import combinations_with_replacement
from pathlib import Path
from typing import Any

import yaml

from ..config import CHROMS, PAR, ROOT
from ..i18n import keep, localise

PANEL_PATH = ROOT / "panels" / "traits.yaml"

SINGLE_KEYS = ("hom_ref", "het", "hom_alt")
HEMI_KEY = "hemi_alt"
ENTRY_FIELDS = {
    "id", "category", "title", "gene", "sites", "haplotypes", "readings", "evidence", "effect",
    "population", "eas_af", "caveat", "pmids", "sensitive",
}  # fmt: skip
SITE_FIELDS = {"rsid", "chrom", "pos", "ref", "alt", "name"}


class PanelError(ValueError):
    """The panel file does not follow the schema."""


_CJK = keep("⺀-鿿＀-￯“”‘’")  # a character class for the regex below, not text
_CJK_GAP = re.compile(f"(?<=[{_CJK}])\\s+(?=[{_CJK}])")


def clean_text(value: str) -> str:
    """Collapse YAML line folding: single spaces, none between two CJK characters."""
    return _CJK_GAP.sub("", " ".join(value.split()))


@dataclass(frozen=True)
class Reading:
    label: str
    text: str


@dataclass(frozen=True)
class PanelSite:
    rsid: str
    chrom: str
    pos: int
    ref: str
    alt: str
    name: str | None = None

    @property
    def is_haploid_in_males(self) -> bool:
        if self.chrom == "chrY":
            return True
        if self.chrom != "chrX":
            return False
        return not any(a <= self.pos <= b for a, b in PAR["chrX"])

    def label(self) -> str:
        return f"{self.chrom}:{self.pos} {self.ref}>{self.alt}"


@dataclass(frozen=True)
class Entry:
    id: str
    category: str
    title: str
    gene: str
    sites: tuple[PanelSite, ...]
    readings: dict[str, Reading]
    evidence: str
    effect: str
    population: str
    pmids: tuple[int, ...]
    sensitive: bool
    haplotypes: dict[str, tuple[str, ...]] | None = None
    # unphased results that fit several diplotypes: frozenset of diplotype keys -> reading
    ambiguous: dict[frozenset[str], Reading] = field(default_factory=dict)
    eas_af: dict[str, float] = field(default_factory=dict)
    caveat: str | None = None

    @property
    def is_rule(self) -> bool:
        return self.haplotypes is not None

    @property
    def rsids(self) -> list[str]:
        return [s.rsid for s in self.sites]

    def diplotype_key(self, a: str, b: str) -> str:
        """Canonical "A/B" with haplotype names in declaration order."""
        assert self.haplotypes is not None
        order = list(self.haplotypes)
        x, y = sorted((a, b), key=order.index)
        return f"{x}/{y}"


@dataclass(frozen=True)
class Panel:
    id: str
    version: str
    title: str
    evidence_grades: dict[str, str]
    categories: dict[str, str]
    entries: tuple[Entry, ...]
    path: Path
    sha256: str

    def entry(self, entry_id: str) -> Entry:
        for e in self.entries:
            if e.id == entry_id:
                return e
        raise KeyError(entry_id)


def _req(d: dict[str, Any], key: str, where: str, kind: type | tuple[type, ...] = str) -> Any:
    if key not in d or d[key] is None:
        raise PanelError(f"{where}: missing '{key}'")
    value = d[key]
    if not isinstance(value, kind) or (kind is str and not value.strip()):
        raise PanelError(f"{where}: '{key}' must be a non-empty {getattr(kind, '__name__', kind)}")
    return value


def _reading(raw: Any, where: str) -> Reading:
    if not isinstance(raw, dict) or set(raw) != {"label", "text"}:
        raise PanelError(f"{where}: a reading needs exactly 'label' and 'text'")
    return Reading(clean_text(_req(raw, "label", where)), clean_text(_req(raw, "text", where)))


def _site(raw: Any, where: str) -> PanelSite:
    if not isinstance(raw, dict):
        raise PanelError(f"{where}: a site must be a mapping")
    extra = set(raw) - SITE_FIELDS
    if extra:
        raise PanelError(f"{where}: unknown site field(s) {sorted(extra)}")
    rsid = _req(raw, "rsid", where)
    if not re.fullmatch(r"rs\d+", rsid):
        raise PanelError(f"{where}: bad rsid {rsid!r}")
    chrom = _req(raw, "chrom", where)
    if chrom not in CHROMS:
        raise PanelError(f"{where}: chrom {chrom!r} is not one of chr1..chr22, chrX, chrY, chrM")
    pos = _req(raw, "pos", where, int)
    if isinstance(pos, bool) or pos < 1:
        raise PanelError(f"{where}: pos must be a positive integer")
    ref, alt = str(_req(raw, "ref", where)), str(_req(raw, "alt", where))
    for allele in (ref, alt):
        if not re.fullmatch(r"[ACGT]+", allele):
            raise PanelError(f"{where}: allele {allele!r} must be A/C/G/T only")
    if ref == alt:
        raise PanelError(f"{where}: ref equals alt")
    name = raw.get("name")
    return PanelSite(rsid, chrom, pos, ref, alt, str(name) if name else None)


def _entry(raw: Any, idx: int, grades: dict[str, str], categories: dict[str, str]) -> Entry:
    where = f"entries[{idx}]"
    if not isinstance(raw, dict):
        raise PanelError(f"{where}: an entry must be a mapping")
    eid = _req(raw, "id", where)
    where = f"entry {eid!r}"
    if not re.fullmatch(r"[a-z0-9_]+", eid):
        raise PanelError(f"{where}: id must be lower-case letters, digits and underscores")
    extra = set(raw) - ENTRY_FIELDS
    if extra:
        raise PanelError(f"{where}: unknown field(s) {sorted(extra)}")
    category = _req(raw, "category", where)
    if category not in categories:
        raise PanelError(f"{where}: category {category!r} is not declared under 'categories'")
    evidence = _req(raw, "evidence", where)
    if evidence not in grades:
        raise PanelError(f"{where}: evidence {evidence!r} must be one of {sorted(grades)}")
    sites_raw = _req(raw, "sites", where, list)
    if not sites_raw:
        raise PanelError(f"{where}: no sites")
    sites = tuple(_site(s, f"{where} site {i}") for i, s in enumerate(sites_raw))
    if len({(s.chrom, s.pos, s.ref, s.alt) for s in sites}) != len(sites):
        raise PanelError(f"{where}: duplicate site")
    sensitive = raw.get("sensitive", False)
    if not isinstance(sensitive, bool):
        raise PanelError(f"{where}: sensitive must be true or false")
    pmids = _req(raw, "pmids", where, list)
    if not pmids or not all(
        isinstance(p, int) and not isinstance(p, bool) and p > 0 for p in pmids
    ):
        raise PanelError(f"{where}: pmids must be a non-empty list of integers")
    eas_af_raw = raw.get("eas_af") or {}
    if not isinstance(eas_af_raw, dict):
        raise PanelError(f"{where}: eas_af must map rsID -> ALT allele frequency")
    eas_af: dict[str, float] = {}
    for rs, af in eas_af_raw.items():
        if (
            rs not in {s.rsid for s in sites}
            or not isinstance(af, (int, float))
            or not 0 <= af <= 1
        ):
            raise PanelError(
                f"{where}: eas_af entry {rs!r}: {af!r} is not a frequency of one of its sites"
            )
        eas_af[rs] = float(af)
    readings_raw = _req(raw, "readings", where, dict)
    readings_raw = {str(k): v for k, v in readings_raw.items()}

    haplotypes: dict[str, tuple[str, ...]] | None = None
    ambiguous: dict[frozenset[str], Reading] = {}
    if len(sites) == 1:
        if raw.get("haplotypes") is not None:
            raise PanelError(
                f"{where}: a single-site entry takes readings by genotype, not haplotypes"
            )
        need = set(SINGLE_KEYS) | ({HEMI_KEY} if sites[0].is_haploid_in_males else set())
        if set(readings_raw) != need:
            raise PanelError(
                f"{where}: readings must be exactly {sorted(need)}; got {sorted(readings_raw)}"
            )
        readings = {k: _reading(v, f"{where} reading {k}") for k, v in readings_raw.items()}
    else:
        if any(s.is_haploid_in_males or s.chrom == "chrM" for s in sites):
            raise PanelError(f"{where}: haplotype rules are only supported on autosomes")
        hap_raw = _req(raw, "haplotypes", where, dict)
        haplotypes = {}
        for name, alleles in hap_raw.items():
            name = str(name)
            if not re.fullmatch(r"[A-Za-z0-9*+._-]+", name):
                raise PanelError(f"{where}: bad haplotype name {name!r}")
            if not isinstance(alleles, list) or len(alleles) != len(sites):
                raise PanelError(
                    f"{where}: haplotype {name!r} needs one allele per site ({len(sites)})"
                )
            alleles = tuple(str(a) for a in alleles)
            for a, s in zip(alleles, sites):
                if a not in (s.ref, s.alt):
                    raise PanelError(
                        f"{where}: haplotype {name!r} allele {a!r} is neither REF nor ALT of {s.rsid}"
                    )
            haplotypes[name] = alleles
        if len(set(haplotypes.values())) != len(haplotypes):
            raise PanelError(f"{where}: two haplotypes have the same alleles")
        order = list(haplotypes)
        pairs = {f"{a}/{b}" for a, b in combinations_with_replacement(order, 2)}

        def canon(key: str) -> str:
            parts = key.split("/")
            if len(parts) != 2 or not all(p in haplotypes for p in parts):
                raise PanelError(
                    f"{where}: reading key {key!r} is not a pair of declared haplotypes"
                )
            x, y = sorted(parts, key=order.index)
            return f"{x}/{y}"

        readings = {}
        for key, value in readings_raw.items():
            if "|" in key:
                alts = frozenset(canon(k.strip()) for k in key.split("|"))
                if len(alts) < 2:
                    raise PanelError(f"{where}: ambiguity key {key!r} needs two or more diplotypes")
                ambiguous[alts] = _reading(value, f"{where} reading {key}")
            else:
                ck = canon(key)
                if ck in readings:
                    raise PanelError(f"{where}: diplotype {ck} given twice")
                readings[ck] = _reading(value, f"{where} reading {key}")
        missing = pairs - set(readings)
        if missing:
            raise PanelError(f"{where}: no reading for diplotype(s) {sorted(missing)}")
    caveat = raw.get("caveat")
    return Entry(
        id=eid,
        category=category,
        title=_req(raw, "title", where).strip(),
        gene=_req(raw, "gene", where).strip(),
        sites=sites,
        readings=readings,
        evidence=evidence,
        effect=clean_text(_req(raw, "effect", where)),
        population=clean_text(_req(raw, "population", where)),
        pmids=tuple(pmids),
        sensitive=sensitive,
        haplotypes=haplotypes,
        ambiguous=ambiguous,
        eas_af=eas_af,
        caveat=clean_text(str(caveat)) if caveat else None,
    )


def parse_panel(data: Any, path: Path = PANEL_PATH, sha256: str = "") -> Panel:
    if not isinstance(data, dict):
        raise PanelError("the panel must be a mapping")
    extra = set(data) - {"panel", "evidence_grades", "categories", "entries"}
    if extra:
        raise PanelError(f"unknown top-level field(s) {sorted(extra)}")
    meta = _req(data, "panel", "panel", dict)
    grades = _req(data, "evidence_grades", "evidence_grades", dict)
    if set(grades) != {"strong", "moderate", "limited"}:
        raise PanelError("evidence_grades must define exactly strong, moderate and limited")
    categories = _req(data, "categories", "categories", dict)
    entries_raw = _req(data, "entries", "entries", list)
    entries = tuple(_entry(e, i, grades, categories) for i, e in enumerate(entries_raw))
    ids = [e.id for e in entries]
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    if dupes:
        raise PanelError(f"duplicate entry id(s): {dupes}")
    unused = set(categories) - {e.category for e in entries}
    if unused:
        raise PanelError(f"declared but unused categories: {sorted(unused)}")
    return Panel(
        id=_req(meta, "id", "panel"),
        version=str(_req(meta, "version", "panel", (str, int))),
        title=_req(meta, "title", "panel"),
        evidence_grades={k: clean_text(str(v)) for k, v in grades.items()},
        categories={str(k): str(v) for k, v in categories.items()},
        entries=entries,
        path=path,
        sha256=sha256,
    )


def load_panel(path: Path | str = PANEL_PATH, lang: str | None = None) -> Panel:
    """The panel in `lang` (default: the language of the current request); module docstring, "Two languages"."""
    path = Path(path)
    blob = path.read_bytes()
    data, sha256 = yaml.safe_load(blob), hashlib.sha256(blob).hexdigest()
    panel = parse_panel(data, path, sha256)  # the Chinese file, checked as it always was
    english = localise(path, data, lang, PanelError)
    return panel if english is data else parse_panel(english, path, sha256)
