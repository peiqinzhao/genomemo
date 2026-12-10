"""Known mild alleles: the list in panels/mild_alleles.yaml, its loader and checks, and its wording.

A mild allele here is a variant that an expert panel or a professional standard calls pathogenic while saying that
it is common, gives a mild condition and does not affect everyone who has the genotype: GJB2 p.Val37Ile and
p.Met34Thr (ClinGen Hearing Loss Expert Panel, PMID 31160754), and the 5T alleles of CFTR's intron 9 with 11, 12 or
13 TG repeats (ACMG technical standard, PMID 32404922). The general rules of the clinical screen misread them: a
frequency of a few percent makes one "too common for a variant that usually causes disease", one copy in CFTR reads
as a plain cystic fibrosis carrier, two copies as the genotype of the disease, and GJB2's dominant conditions (which
other variants cause) make one copy of p.Val37Ile "dominant or recessive". ClinVar's own low-penetrance label marks
none of them. The list is sample-independent and holds no genotype; nothing is added to it from memory.

Who reads it
  screen.py        applies the rule ("mild alleles" in its docstring) and writes `findings.mild_allele` (the entry
                   a row stands for), `mild_case` and `mild_partner` (on the other P/LP rows of the gene).
  report.py        `_finding_item` words such a row from `wording`, never from the general sentences.
  carrier.py       reads the rows by their level; `mild_allele` is a reason of the gene's row.
  api.py, tools.py attach `wording` to the rows they return.
  reads/cftr_tract.py  counts the 5T tract in the reads, whatever a caller's spelling; the screen reads it beside the
                   forms below (`findings.mild_evidence`; `row_wording` adds where the allele was read).

Cases (`mild_case`, one per gene)
  one_copy       one copy of one listed allele and no other P/LP variant in the gene. Always the level 携带者,
                 for TG11-5T too: the ACMG standard says that 5T with 11 TG repeats rarely adds a risk even beside
                 a cystic fibrosis variant, while the study of 548,300 people quotes earlier data with 35%-55% of
                 such men affected. The entry names both; the milder position is not taken as the consensus.
  two_copies     both copies carry the listed allele
  with_another   a listed allele and another P/LP variant of the gene that is not on the list
  with_mild      two different listed alleles and nothing else

How the forms of the CFTR alleles were checked (2026-12-10; scripts and per-person tables in
data/results/mild_alleles/, which is not in git)
  The three alleles differ from GRCh38 inside one repeat, chr7:117,548,607-117,548,635: (TG)11 followed by T7. A
  caller can write one sequence there in more than one way, so the records were read off the public DRAGEN 4.2.7
  calls of the 1000 Genomes people (the cohort-wide file, 3,202 genomes) and held against the reads of the same
  people: reads with mapping quality 20 or more that span the whole repeat, counted by their TG and T numbers; an
  allele counts as seen with 3 or more such reads that are at least 20% of the spanning reads.
    * Every one of the 512 East Asian people whose parents are not in the set (2 of them with fewer than 8 spanning
      reads): the records give a 5T allele in 28 people and the reads in the same 28, allele by allele (TG12-5T 21,
      TG13-5T 8, TG11-5T 0; one person carries two). Nobody has one in the records only or in the reads only.
    * 90 people picked by the combination of records they carry in the repeat (up to four for each combination
      that holds a 5T-like record, East Asians first, and two each of six combinations without one): TG11-5T in
      the records of 46 and the reads of 44, TG12-5T 15 and 14, TG13-5T 10 and 10. In the 3 people where the reads
      do not show the allele of the records, they show fewer alleles than the records imply; no allele is in the
      reads only. This set is chosen for odd combinations, so 3 of 70 is not a rate for people at large.
    * Among the people whose parents are not in the set, by continental group (records only): East Asian 28 of
      512 carry a 5T allele; European 45 of 525 (TG11-5T 30, TG12-5T 15); African 75 of 681 (TG11-5T 72, TG12-5T 3;
      3 people with two); South Asian 18 of 512 (TG11-5T 9, TG12-5T 6, TG13-5T 3); American 20 of 353 (TG11-5T 9,
      TG12-5T 10, TG13-5T 1).
    * The two GJB2 alleles are single base changes: p.Val37Ile is in the cohort file 90 times in 6,404
      chromosomes, p.Met34Thr 37 times.
  What this does and does not show: records and reads come from the same sequencing, so the check says that the
  records describe the reads faithfully, not that the reads are right (no assembly or laboratory result was used).
  One caller, one version. A record the list does not hold (the repeat as TG12 with six T, written as
  chr7:117548629 T>TG alone, exists and has no established meaning) is not read as a mild allele; a sequence that
  another caller writes in a form the list lacks matches nothing, and nothing is said: that is not a statement
  that the allele is absent. Where the reads are at hand, `genomemo reads cftr-tract` counts the repeat in them
  instead (rule and validation on 281 people with assembled haplotypes: `reads/cftr_tract.py`). No local sample carries a listed allele, so the screen's rule rests on synthetic rows.
"""

from __future__ import annotations

import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import typer
import yaml

from . import i18n
from .config import REF_FASTA, ROOT
from .i18n import T, keep
from .queries import _rows, has_table
from .traits.panel import clean_text

PANEL_PATH = ROOT / "panels" / "mild_alleles.yaml"
CASES = ("one_copy", "two_copies", "with_another", "with_mild")
TEXT_FIELDS = ("condition", "what", "frequency", "one_copy", "two_copies", "with_another", "todo")
EVIDENCE = ("strong", "moderate", "limited")
READ = ("full_text", "abstract")
# said with every allele that lies inside a repeat (`in_repeat`): how far its reading was checked
REPEAT_CAVEAT = (
    ("这个变异在一段重复序列里，检测程序可以把同一段序列写成不同的记录。这里的读法只在一种检测程序（DRAGEN 4.2.7）的结果上、"
     "对照同一批人的测序读段核对过；确认需要临床实验室专门检测这一段。"),
    ("This variant lies in a repeat, where a caller can write one sequence as different records. The reading used "
     "here was checked only on the calls of one caller (DRAGEN 4.2.7), against the sequencing reads of the same "
     "people; confirming it takes a clinical laboratory test of this stretch."),
)
# said with a 5T allele that was counted in the reads (`findings.mild_evidence` reads or vcf+reads): how far that
# count was checked (numbers: the docstring of `reads/cftr_tract.py`)
READS_CAVEAT = (
    ("这段重复另外是从原始测序读段里直接数的：这个方法的规则先在 126 个公开样本上定好，再在另外 155 个有完整组装结果可以对照的"
     "公开样本上检验，152 人得到结果，其中 145 人两个等位基因都和组装一致；带清单上 5T 的 9 人全部读出，"
     "143 名不带的人没有一个被读成 5T。它仍是推断，不是临床检测。"),
    ("This repeat was also counted directly in the raw sequencing reads: the method's rule was fixed on 126 public "
     "samples and then checked on another 155 public samples with complete assemblies to compare against; 152 got a "
     "result, and in 145 of them both alleles matched the assembly; all 9 people with a listed 5T were read as such, "
     "and none of the 143 without one was read as 5T. It is still an inference, not a clinical test."),
)
EVIDENCE_ROUTES = ("vcf", "reads", "vcf+reads", "differ")
BASES = set("ACGT")

Key = tuple[str, int, str, str]  # (chrom, pos, ref, alt), normalised as in `calls`
# a folded line that ends in a full-width mark and goes on with a figure or a Latin word leaves a space after the mark
_MARK_GAP = re.compile(keep("(?<=[，。；：、）」])\\s+"))


class PanelError(ValueError):
    pass


@dataclass(frozen=True)
class Form:
    records: tuple[Key, ...]  # all of them must be carried; the last one is the row that stands for the allele
    seen: str


@dataclass(frozen=True)
class Allele:
    id: str
    gene: str
    name: str
    hgvs: str
    clinvar: int
    inheritance: str
    evidence: str
    in_repeat: bool
    forms: tuple[Form, ...]
    text: dict[str, str]
    sources: tuple[dict[str, Any], ...]


@dataclass(frozen=True)
class Panel:
    version: str
    alleles: tuple[Allele, ...] = field(default_factory=tuple)

    def by_id(self) -> dict[str, Allele]:
        return {a.id: a for a in self.alleles}

    def record_keys(self) -> list[Key]:
        return sorted({k for a in self.alleles for f in a.forms for k in f.records})


@dataclass(frozen=True)
class Match:
    allele: Allele
    standing: Key  # the record whose row stands for the allele
    helpers: tuple[Key, ...]  # the other records of the form
    copies: int  # 1 or 2


# --------------------------------------------------------------------------- the panel


def load_panel(path: Path | None = None, lang: str | None = None) -> Panel:
    """Read and check the list (default PANEL_PATH). `lang` (default: the language of the current request): in
    English panels/en/mild_alleles.yaml is laid over the checked Chinese file, matched by `id` (`i18n.localise`),
    so only words can differ; the screen always reads the Chinese file, since it uses no text of it."""
    path = Path(path or PANEL_PATH)
    raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    panel = _parse_panel(raw, path)
    english = i18n.localise(path, raw, lang, PanelError)
    return panel if english is raw else _parse_panel(english, path)


def _key(rec: Any, where: str) -> Key:
    if not isinstance(rec, dict) or {"chrom", "pos", "ref", "alt"} - set(rec):
        raise PanelError(f"{where}: a record needs chrom, pos, ref and alt")
    chrom, ref, alt = str(rec["chrom"]), str(rec["ref"]).upper(), str(rec["alt"]).upper()
    if not chrom.startswith("chr") or not isinstance(rec["pos"], int) or rec["pos"] < 1:
        raise PanelError(f"{where}: {chrom}:{rec['pos']} is not a GRCh38 position")
    if not ref or not alt or set(ref) - BASES or set(alt) - BASES or ref == alt:
        raise PanelError(f"{where}: alleles {ref}>{alt}")
    return (chrom, rec["pos"], ref, alt)


def _parse_panel(raw: dict[str, Any], path: Path) -> Panel:
    if raw.get("schema") != 1:
        raise PanelError(f"{path}: schema must be 1")
    alleles: list[Allele] = []
    for i, a in enumerate(raw.get("alleles") or []):
        where = f"{path}: allele #{i + 1} ({a.get('id')})"
        missing = [k for k in ("id", "gene", "name", "hgvs", "clinvar", "inheritance", "evidence", "forms",
                               "sources", *TEXT_FIELDS) if not a.get(k)]  # fmt: skip
        if missing:
            raise PanelError(f"{where}: lacks {', '.join(missing)}")
        if a["inheritance"] != "AR":
            raise PanelError(f"{where}: inheritance {a['inheritance']} (the screen's rule reads recessive alleles only)")
        if a["evidence"] not in EVIDENCE or not isinstance(a["clinvar"], int):
            raise PanelError(f"{where}: evidence {a['evidence']}, clinvar {a['clinvar']}")
        forms = []
        for j, f in enumerate(a["forms"]):
            records = tuple(_key(r, f"{where}, form {j + 1}") for r in (f or {}).get("records") or [])
            if not records or not (f or {}).get("seen") or len(set(records)) != len(records):
                raise PanelError(f"{where}, form {j + 1}: needs its records (each once) and how it was seen")
            forms.append(Form(records=records, seen=str(f["seen"])))
        sources = []
        for s in a["sources"]:
            if not isinstance(s.get("pmid"), int) or s.get("read") not in READ or not s.get("what"):
                raise PanelError(f"{where}: a source needs a pmid, read ({' | '.join(READ)}) and what it is used for")
            sources.append(dict(s))
        alleles.append(Allele(
            id=str(a["id"]), gene=str(a["gene"]), name=str(a["name"]), hgvs=str(a["hgvs"]), clinvar=a["clinvar"],
            inheritance=str(a["inheritance"]), evidence=str(a["evidence"]),
            in_repeat=bool(a.get("in_repeat")), forms=tuple(forms),
            text={k: _MARK_GAP.sub("", clean_text(str(a[k]))) for k in TEXT_FIELDS}, sources=tuple(sources),
        ))  # fmt: skip
    ids = [a.id for a in alleles]
    if len(set(ids)) != len(ids):
        raise PanelError(f"{path}: an id is listed more than once")
    # a row can stand for one allele only, and one set of records can spell one allele only
    standing = [f.records[-1] for a in alleles for f in a.forms]
    spelled = [frozenset(f.records) for a in alleles for f in a.forms]
    if len(set(standing)) != len(standing) or len(set(spelled)) != len(spelled):
        raise PanelError(f"{path}: two forms end in the same record, or hold the same records")
    return Panel(version=str(raw.get("version") or ""), alleles=tuple(alleles))


def check_reference(panel: Panel, fasta: Path = REF_FASTA) -> list[str]:
    """Problems with the records against the reference: a REF that the FASTA does not have at that position."""
    problems = []
    for chrom, pos, ref, alt in panel.record_keys():
        region = f"{chrom}:{pos}-{pos + len(ref) - 1}"
        got = subprocess.run(["samtools", "faidx", str(fasta), region], capture_output=True, text=True, check=True)
        bases = "".join(got.stdout.splitlines()[1:]).upper()
        if bases != ref:
            problems.append(f"{chrom}:{pos} {ref}>{alt}: the reference has {bases}")
    return problems


def clinvar_records(con, panel: Panel) -> dict[str, dict[str, Any]]:
    """The ClinVar record each entry names (`clinvar`), by entry id; an entry whose record the table lacks is
    left out."""
    if not has_table(con, "clinvar"):
        return {}
    rows = _rows(con, """SELECT variation_id, rsid, gene, sig, is_plp, stars, clnsig, clnsigconf, review_status,
                                conditions, chrom, pos, ref, alt
                         FROM clinvar WHERE variation_id IN (SELECT unnest($ids))""",
                 {"ids": [a.clinvar for a in panel.alleles]})  # fmt: skip
    by_id = {r["variation_id"]: r for r in rows}
    return {a.id: by_id[a.clinvar] for a in panel.alleles if a.clinvar in by_id}


def active(records: dict[str, dict[str, Any]], panel: Panel) -> dict[str, dict[str, Any]]:
    """The entries the screen applies: ClinVar still lists the allele's own record as P or LP with at least one
    star, under the entry's gene. The rest are skipped and named in the run's details: the list says how a
    pathogenic allele is to be read, it does not make one."""
    return {a.id: records[a.id] for a in panel.alleles
            if a.id in records and records[a.id]["is_plp"] and (records[a.id]["stars"] or 0) >= 1
            and records[a.id]["gene"] == a.gene}  # fmt: skip


def check_lake(con, panel: Panel) -> list[str]:
    """Problems with the list against the lake: an entry whose ClinVar record is missing or no longer P/LP, a form
    record ClinVar does not hold under the gene (its row would never reach the screen), a gene on the ACMG
    secondary-findings list (the screen's rule has no reading for that)."""
    records = clinvar_records(con, panel)
    live = active(records, panel)
    problems = [f"{a.id}: ClinVar variation {a.clinvar} is missing, not P/LP, without stars or not in {a.gene}"
                for a in panel.alleles if a.id not in live]  # fmt: skip
    keys = panel.record_keys()
    held = {(r["chrom"], r["pos"], r["ref"], r["alt"]): r for r in _rows(con, """
        SELECT chrom, pos, ref, alt, gene, is_plp, conflicting_with_plp FROM clinvar
        WHERE (chrom, pos, ref, alt) IN (SELECT (k.chrom, k.pos, k.ref, k.alt) FROM (SELECT unnest($keys) AS k))""",
        {"keys": [{"chrom": c, "pos": p, "ref": r, "alt": a} for c, p, r, a in keys]})}  # fmt: skip
    for a in panel.alleles:
        for n, f in enumerate(a.forms, 1):
            row = held.get(f.records[-1])
            if row is None or row["gene"] != a.gene or not (row["is_plp"] or row["conflicting_with_plp"]):
                problems.append(f"{a.id}, form {n}: ClinVar holds no P/LP or disputed record of "
                                f"{_show(f.records[-1])} in {a.gene}, so the screen never sees its row")
    if has_table(con, "acmg_sf"):
        listed = {r[0] for r in con.execute("SELECT gene FROM acmg_sf").fetchall()}
        problems += [f"{a.id}: {a.gene} is on the ACMG secondary-findings list" for a in panel.alleles if a.gene in listed]
    return problems


def _show(key: Key) -> str:
    return f"{key[0]}:{key[1]} {key[2]}>{key[3]}"


# --------------------------------------------------------------------------- matching


def carried(con, sample: str, panel: Panel) -> dict[Key, int]:
    """Copies the sample carries of each record of the list (records it does not carry are absent). Read from
    `calls` as it is: the rows the screen then builds on are checked for quality by the screen itself."""
    keys = panel.record_keys()
    if not keys:
        return {}
    rows = _rows(con, """
        SELECT chrom, pos, ref, alt, zygosity FROM calls
        WHERE sample = $s AND (chrom, pos, ref, alt) IN (
            SELECT (k.chrom, k.pos, k.ref, k.alt) FROM (SELECT unnest($keys) AS k))""",
        {"s": sample, "keys": [{"chrom": c, "pos": p, "ref": r, "alt": a} for c, p, r, a in keys]})  # fmt: skip
    return {(r["chrom"], r["pos"], r["ref"], r["alt"]): (2 if r["zygosity"] in ("hom", "hemi") else 1) for r in rows}


def match(panel: Panel, copies: dict[Key, int]) -> list[Match]:
    """The listed alleles a set of carried records spells: for each entry the first form whose records are all
    carried, with the fewest copies among them. A record can take part in two entries (none does today)."""
    out = []
    for a in panel.alleles:
        for f in a.forms:
            if all(k in copies for k in f.records):
                out.append(Match(a, f.records[-1], f.records[:-1], min(copies[k] for k in f.records)))
                break
    return out


def gene_case(mild_copies: list[int], n_other: int) -> str:
    """The case of a gene (module docstring): `mild_copies` the copies of each listed allele carried in it, `n_other`
    the number of its other P/LP rows."""
    if len(mild_copies) == 1 and mild_copies[0] >= 2:
        return "two_copies"
    if n_other:
        return "with_another"
    return "with_mild" if len(mild_copies) >= 2 or max(mild_copies) >= 2 else "one_copy"


# --------------------------------------------------------------------------- wording


def wording(entry_id: str | None, case: str | None, *, other: str | None = None,
            same_repeat: bool = False) -> dict[str, Any] | None:
    """What the list says about an entry in one case, in the language of the request: {id, gene, name, hgvs, case,
    condition, what, frequency, meaning, todo, evidence, in_repeat, caveat, sources, label}. `other`: the name of
    the second listed allele (case with_mild); `same_repeat`: the two are versions of one repeat (CFTR's tract), so
    each copy of the gene carries one. None when the entry is unknown or the list cannot be read."""
    try:
        entry = load_panel().by_id().get(entry_id or "")
    except (OSError, PanelError):
        return None
    if entry is None or case not in CASES:
        return None
    t = entry.text
    both = ""
    if case == "with_mild":
        both = T(f"{entry.name} 和 {other}", f"{entry.name} and {other}") if other else entry.name
    if case == "with_mild" and same_repeat:
        meaning = T(f"你的 {entry.gene} 两份拷贝各带一个轻型变异（{both}），没有发现其他致病变异。它们是同一段重复的两种版本，"
                    "所以必然分别在两份拷贝上。这种组合在这里引用的研究里没有单独的数字：它不是典型的致病基因型，也不能当作没有影响。",
                    f"Each of your two copies of {entry.gene} carries a mild variant ({both}), and no other "
                    "pathogenic variant was found. They are two versions of the same repeat, so they are "
                    "necessarily on different copies. The studies quoted here give no separate figure for this "
                    "combination: it is not the typical disease genotype, nor can it be taken as having no effect.")
    elif case == "with_mild":
        meaning = T(f"你的 {entry.gene} 里带有两个不同的轻型变异（{both}），没有发现其他致病变异。这种组合在这里引用的研究里没有单独的数字："
                    "它不是典型的致病基因型，也不能当作没有影响。如果两个变异在同一份拷贝上，相当于只带一份。",
                    f"Your {entry.gene} carries two different mild variants ({both}), and no other pathogenic variant "
                    "was found. The studies quoted here give no separate figure for this combination: it is not the "
                    "typical disease genotype, nor can it be taken as having no effect. If the two variants are on "
                    "the same copy, it amounts to carrying one copy.")  # fmt: skip
    else:
        meaning = t[case]
    return {
        "id": entry.id, "gene": entry.gene, "name": entry.name, "hgvs": entry.hgvs, "case": case,
        "condition": t["condition"], "what": t["what"], "frequency": t["frequency"], "meaning": meaning,
        "todo": t["todo"], "evidence": entry.evidence, "in_repeat": entry.in_repeat,
        "caveat": T(*REPEAT_CAVEAT) if entry.in_repeat else None,
        "sources": [{"pmid": s["pmid"], "read": s["read"]} for s in entry.sources],
        "label": T("轻型致病变异", "Mild pathogenic variant"),
    }  # fmt: skip


def evidence_wording(row: dict[str, Any]) -> dict[str, Any] | None:
    """Where a listed 5T row's allele was read (`findings.mild_evidence`; rule: screen.py, "5T tract"), in the language of
    the request: {route: vcf | reads | vcf+reads | differ, text, fragments, of}. `fragments` of `of` are the fragments
    over the repeat that carry the allele, out of those used (NULL for vcf). None for any other row. Two routes that
    agree are the same reads read twice: never worded as confirmed."""
    how = row.get("mild_evidence")
    if how not in EVIDENCE_ROUTES:
        return None
    n, m = row.get("tract_allele_fragments"), row.get("tract_fragments")
    text = {
        "vcf": T("这个等位基因是从变异列表（VCF）的记录里读出来的；这段重复没有另外从原始测序读段里直接数过"
                 "（那一步没有运行，或者没有得到结果）。",
                 "This allele was read from the variant list's (VCF's) records; the repeat was not also counted directly "
                 "in the raw sequencing reads (that step was not run, or gave no result)."),
        "vcf+reads": T(f"这个等位基因在变异列表（VCF）里读到；从原始测序读段直接数这段重复，也是同一个等位基因、同样的份数"
                       f"（{m} 个片段里有 {n} 个带它）。两者用的是同一批读段，这是第二种读法，不是第二次独立的检测。",
                       "This allele was read in the variant list (VCF); counting the repeat directly in the raw "
                       f"sequencing reads gives the same allele in the same number of copies ({n} of {m} fragments "
                       "carry it). Both use the same reads: this is a second reading, not a second, independent test."),
        "reads": T(f"这个等位基因是从原始测序读段里直接数出来的（这段重复上 {m} 个片段里有 {n} 个带它）；变异列表（VCF）里没有清单所列写法的记录，"
                   "所以位点查询页按变异列表读这个位置时，可能显示为与参考序列相同。",
                   f"This allele was counted directly in the raw sequencing reads ({n} of {m} fragments over the repeat "
                   "carry it); the variant list (VCF) has no record in a form the list knows, so the site look-up, "
                   "which reads the variant list, may show this position as the same as the reference."),
        "differ": T("变异列表（VCF）的记录和从原始测序读段直接数这段重复，得到的结果不一样，两者都不采信：无法判断。",
                    "The variant list's (VCF's) records and the count of this repeat in the raw sequencing reads give "
                    "different results, and neither is relied on: cannot tell."),
    }[how]
    return {"route": how, "text": text, "fragments": n if how != "vcf" else None, "of": m if how != "vcf" else None}


def row_wording(row: dict[str, Any], rows: list[dict[str, Any]] | None = None) -> dict[str, Any] | None:
    """`wording` for a `findings` row that stands for a listed allele or has one as its partner; `rows`: the
    sample's other rows, to name the second listed allele of a gene. None for any other row. A row of a listed 5T
    allele also carries `found_by` (`evidence_wording`), and a caveat that says how far the count in the reads was
    checked when the reads counted it."""
    entry_id = row.get("mild_allele") or row.get("mild_partner")
    if not entry_id:
        return None
    other = None
    if row.get("mild_case") == "with_mild":
        ids = [r.get("mild_allele") for r in rows or [] if r.get("gene") == row.get("gene") and r.get("mild_allele")]
        try:
            names = load_panel().by_id()
        except (OSError, PanelError):
            names = {}
        other = next((names[i].name for i in ids if i != entry_id and i in names), None)
    out = wording(entry_id, row.get("mild_case"), other=other, same_repeat=row.get("phase_source") == "same_repeat")
    found = evidence_wording(row) if out is not None and row.get("mild_allele") else None
    if out is not None:
        out["found_by"] = found
    if found is not None and found["route"] == "reads":
        out["caveat"] = T(*READS_CAVEAT)  # type: ignore[index]
    elif found is not None and found["route"] == "vcf+reads":
        out["caveat"] = T(REPEAT_CAVEAT[0] + READS_CAVEAT[0], f"{REPEAT_CAVEAT[1]} {READS_CAVEAT[1]}")  # type: ignore[index]
    return out


# --------------------------------------------------------------------------- command line

app = typer.Typer(add_completion=False, no_args_is_help=True, help="The list of known mild alleles (panels/mild_alleles.yaml).")


@app.callback()
def _main() -> None:
    """The list of known mild alleles."""


@app.command("validate")
def validate_cmd() -> None:
    """Check the list: its fields, the English text, every REF against the FASTA, every entry against ClinVar."""
    from . import db

    panel = load_panel(lang="zh")
    problems = i18n.panel_problems(PANEL_PATH)
    load_panel(lang="en")
    if REF_FASTA.exists():
        problems += check_reference(panel)
    else:
        print(f"reference FASTA not found ({REF_FASTA.name}): REF bases not checked")
    con = db.connect()
    if has_table(con, "clinvar"):
        problems += check_lake(con, panel)
    else:
        print("no clinvar table in the lake: entries not checked against ClinVar")
    con.close()
    n_forms = sum(len(a.forms) for a in panel.alleles)
    print(f"{len(panel.alleles)} alleles, {n_forms} forms, {len(panel.record_keys())} records (version {panel.version})")
    for p in problems:
        print(f"  problem: {p}")
    if problems:
        raise typer.Exit(1)
    print("ok")
