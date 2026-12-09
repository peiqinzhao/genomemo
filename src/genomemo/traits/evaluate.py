"""Turn genotype_sites output into readings.

Everything here is a pure function of (panel entry, genotype dicts as returned by
`genomemo.genotype.genotype_sites`), so it can be tested with synthetic inputs.

Result status values
  read             one reading follows from the genotypes
  phase_assumed    multi-site rule, two or more heterozygous sites, phase unknown: exactly one
                   pair of the panel's haplotypes fits; the other arrangements would need a
                   haplotype the panel does not list. The reading is given and the
                   assumption is stated in the notes.
  ambiguous        several pairs of the panel's haplotypes fit (classic case: APOE with both
                   sites heterozygous: e2/e4 or e1/e3). All candidates are shown; no single
                   reading is chosen.
  other_haplotype  no pair of the panel's haplotypes fits the genotypes: cannot read
  unknown          a site has no record and is not callable: cannot read
  other_allele     a different allele sits at a site (het_alt / other_allele): cannot read
  low_confidence   a call exists but is flagged (GQ, DP, FILTER, outside callable, ploidy):
                   cannot read

Phase. When every heterozygous site of a multi-site rule is phased in one phase set and that phase can be
relied on (`phasing.together`: the VCF's own phased genotypes, or the reads for SNVs that span less than 500
bases), the two haplotypes are known: the status is `read` with a note saying where the phase comes from, or
`other_haplotype` when one of the two is not in the panel. Nothing is assumed then. Without such phase the
rules above apply unchanged; read-backed phase that is not relied on (an insertion or deletion among the
sites, or a wider span) only adds a note.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from itertools import product
from typing import Any

from .. import phasing
from ..i18n import T, plural
from .panel import Entry, PanelSite, Reading


class _InLanguage(Mapping[str, str]):
    """A table of (Chinese, English) pairs that reads as plain text in the language of the current request."""

    def __init__(self, pairs: dict[str, tuple[str, str]]):
        self._pairs = pairs

    def __getitem__(self, key: str) -> str:
        return T(*self._pairs[key])

    def __iter__(self) -> Iterator[str]:
        return iter(self._pairs)

    def __len__(self) -> int:
        return len(self._pairs)


CANNOT_READ = _InLanguage({
    "unknown": ("无法判读：该位点没有可信数据", "Cannot read: no reliable data at this site"),
    "other_allele": ("无法判读：检测到其他等位基因", "Cannot read: a different allele was detected"),
    "low_confidence": ("无法判读：检测质量不足", "Cannot read: the quality of the call is too low"),
    "other_haplotype": ("无法判读：不符合已知单倍型组合", "Cannot read: does not fit a known combination of haplotypes"),
})
# When several sites of one rule cannot be used, report the most basic problem first.
SEVERITY = ("unknown", "other_allele", "low_confidence")


@dataclass(frozen=True)
class SiteCall:
    """One site's genotype as alleles, or why it cannot be used."""

    site: PanelSite
    status: str  # genotype_sites status, or "hemi_ref" for a male X without the ALT
    alleles: tuple[str, ...] | None  # ("G", "A"); ("A",) when haploid; None when unusable
    problem: str | None = None  # None | unknown | other_allele | low_confidence
    reason: str | None = None  # for the reader, in the language of the request
    notes: tuple[str, ...] = ()
    fraction: float | None = None  # chrM: share of reads carrying the ALT, when the VCF gives it

    @property
    def display(self) -> str:
        if self.alleles:
            return "/".join(self.alleles)
        if self.problem == "other_allele":
            return "other"
        return "./."


@dataclass
class Result:
    status: str
    label: str
    text: str
    confident: bool
    genotype: str
    diplotype: str | None = None
    notes: list[str] = field(default_factory=list)


def site_call(site: PanelSite, g: dict[str, Any], *, sex: str | None = None,
              chrom_covered: bool | None = None) -> SiteCall:  # fmt: skip
    """Map one genotype_sites dict to alleles, never defaulting an unusable call to a reading."""
    status = g["status"]
    notes = tuple(g.get("notes") or ())
    ref, alt = site.ref, site.alt
    if status == "unknown":
        if chrom_covered is False:
            reason = T(f"本样本的数据不包含 {site.chrom}，无法判断这个位点。",
                       f"This sample's data does not include {site.chrom}, so this site cannot be read.")
        else:
            reason = T("这个位点不在本样本的可评估区域内；没有变异记录不能当作“正常”。",
                       "This site is outside this sample's callable regions; the lack of a variant record cannot be "
                       "taken as \"normal\".")  # fmt: skip
        return SiteCall(site, status, None, "unknown", reason, notes)
    if status in ("other_allele", "het_alt"):
        reason = T("这个位置检测到的是另一种变异，而不是本条目解读的等位基因，需要人工核对。",
                   "A different variant was detected at this position, not the allele this entry reads; it needs to be "
                   "checked by hand.")  # fmt: skip
        return SiteCall(site, status, None, "other_allele", reason, notes)
    if status not in ("hom_ref", "het", "hom", "hemi"):
        return SiteCall(
            site, status, None, "low_confidence", T(f"未知的基因型状态 {status!r}。", f"Unknown genotype status {status!r}."),
            notes,
        )

    haploid = site.is_haploid_in_males and sex == "male"
    ploidy_problem = None
    if haploid:
        alleles: tuple[str, ...] | None = {"hom_ref": (ref,), "hom": (alt,), "hemi": (alt,)}.get(
            status
        )
        if status == "het":
            ploidy_problem = T(
                "男性 X 染色体（非 PAR 区）只有一个拷贝，却出现杂合调用，可能是检测伪影。",
                "A man's X chromosome (outside the PAR) has only one copy, yet a heterozygous call appears; it may be "
                "a testing artefact.",
            )
        status = "hemi_ref" if status == "hom_ref" else status
    else:
        alleles = {"hom_ref": (ref, ref), "het": (ref, alt), "hom": (alt, alt), "hemi": (alt,)}[
            status
        ]
        if status == "hemi" and not (site.is_haploid_in_males and sex is None):
            ploidy_problem = T("这个位点在本样本中应为两个拷贝，却出现单倍体调用，需要人工核对。",
                               "This site should have two copies in this sample, yet a single-copy (haploid) call "
                               "appears; it needs to be checked by hand.")  # fmt: skip
    if ploidy_problem:
        return SiteCall(site, status, None, "low_confidence", ploidy_problem, notes)
    if not g.get("confident", False):
        detail = T("；".join(notes), "; ".join(notes)) if notes else T("未通过质量标准", "did not pass the quality standards")
        genotype = "/".join(alleles or ())
        reason = T(f"检测到基因型 {genotype}，但质量不足（{detail}），不据此给出解读。",
                   f"Genotype {genotype} was detected, but the quality is too low ({detail}), so no reading is given "
                   "from it.")  # fmt: skip
        return SiteCall(site, status, alleles, "low_confidence", reason, notes)
    return SiteCall(site, status, alleles, None, None, notes, g.get("vaf") if site.chrom == "chrM" else None)


def _cannot_read(calls: Sequence[SiteCall], multi: bool) -> Result:
    bad = [c for c in calls if c.problem]
    status = min((c.problem for c in bad), key=SEVERITY.index)  # type: ignore[arg-type]
    if multi:
        text = " ".join(T(f"{c.site.rsid}：{c.reason}", f"{c.site.rsid}: {c.reason}") for c in bad)
        text += T(" 多位点组合需要每个位点都可读，因此不给出结果。",
                  " A multi-site combination needs every site to be readable, so no result is given.")
    else:
        text = bad[0].reason or ""
    notes = [f"{c.site.rsid}: {n}" for c in bad for n in c.notes]
    return Result(status, CANNOT_READ[status], text, False, _genotype(calls), None, notes)


def _genotype(calls: Sequence[SiteCall]) -> str:
    if len(calls) == 1:
        return calls[0].display
    return " · ".join(f"{c.site.rsid} {c.display}" for c in calls)


def evaluate_single(entry: Entry, call: SiteCall) -> Result:
    if call.problem:
        return _cannot_read([call], multi=False)
    ref, alt = call.site.ref, call.site.alt
    key = {(ref, ref): "hom_ref", (ref, alt): "het", (alt, ref): "het", (alt, alt): "hom_alt",
           (ref,): "hom_ref", (alt,): "hemi_alt"}[call.alleles]  # type: ignore[index]  # fmt: skip
    if key not in entry.readings:  # e.g. haploid call at a site with no hemizygous reading
        return Result("low_confidence", CANNOT_READ["low_confidence"],
                      T("这个位点出现了不应有的单倍体调用，需要人工核对。",
                        "A single-copy (haploid) call appears at this site where it should not; it needs to be checked "
                        "by hand."), False, call.display)  # fmt: skip
    r = entry.readings[key]
    notes: list[str] = []
    confident = True
    if call.site.chrom == "chrM" and key == "het":
        confident = False
        if call.fraction is not None:
            notes.append(T(f"线粒体异质性（heteroplasmy）：约 {call.fraction:.0%} 的读段带有这个变异，需由临床实验室复核。",
                           f"A mix of mitochondrial DNA (heteroplasmy): about {call.fraction:.0%} of the reads carry "
                           "this variant; it needs to be confirmed by a clinical laboratory."))  # fmt: skip
        else:
            notes.append(T("chrM 杂合调用提示异质性（heteroplasmy）；VCF 无法可靠给出比例。",
                           "A heterozygous call on chrM suggests a mix of mitochondrial DNA (heteroplasmy); the VCF "
                           "cannot give the share reliably."))  # fmt: skip
    if call.status == "hemi_ref":
        notes.append(T("男性 X 染色体：只有一个拷贝，未携带该变异。",
                       "Male X chromosome: only one copy, and it does not carry the variant."))
    return Result("read", r.label, r.text, confident, call.display, None, notes)


def enumerate_haplotype_pairs(
    genotypes: Sequence[tuple[str, str]],
) -> set[tuple[tuple[str, ...], tuple[str, ...]]]:
    """Every unordered pair of haplotypes consistent with unphased diploid genotypes.

    k heterozygous sites give 2**(k-1) pairs (one pair when k <= 1). Pairs are returned with
    the two haplotypes in sorted order so mirror images collapse.
    """
    pairs = set()
    for flips in product((False, True), repeat=len(genotypes)):
        h1 = tuple(b if f else a for (a, b), f in zip(genotypes, flips))
        h2 = tuple(a if f else b for (a, b), f in zip(genotypes, flips))
        pairs.add(tuple(sorted((h1, h2))))  # type: ignore[arg-type]
    return pairs  # type: ignore[return-value]


def match_diplotypes(entry: Entry, genotypes: Sequence[tuple[str, str]]) -> tuple[list[str], int]:
    """(named diplotypes that fit, number of fitting pairs that need an unlisted haplotype)."""
    assert entry.haplotypes is not None
    by_alleles = {v: k for k, v in entry.haplotypes.items()}
    named, unnamed = set(), 0
    for h1, h2 in enumerate_haplotype_pairs(genotypes):
        if h1 in by_alleles and h2 in by_alleles:
            named.add(entry.diplotype_key(by_alleles[h1], by_alleles[h2]))
        else:
            unnamed += 1
    order = list(entry.haplotypes)
    named_sorted = sorted(named, key=lambda d: tuple(order.index(x) for x in d.split("/")))
    return named_sorted, unnamed


PHASE_SOURCE = {"reads": ("原始测序读段", "the raw sequencing reads"),
                "vcf": ("变异列表自带的相位信息", "the phase information in the variant list (VCF) itself")}


def phased_haplotypes(calls: Sequence[SiteCall], phase: Sequence[dict[str, Any] | None] | None,
                      ) -> tuple[tuple[str, ...], tuple[str, ...], str, str] | None:  # fmt: skip
    """The two haplotypes when every heterozygous site of the rule is phased in one phase set:
    (copy 0, copy 1, source reads | vcf, strength strong | hint). None when there are fewer than two
    heterozygous sites (nothing to phase), the phase does not cover them all, or the VCF and the reads
    disagree. `phase` holds one row of `phasing.lookup` per site."""
    if not phase:
        return None
    het = [i for i, c in enumerate(calls) if c.alleles and len(c.alleles) == 2 and c.alleles[0] != c.alleles[1]]
    if len(het) < 2 or any(phase[i] is None for i in het):
        return None
    found = phasing.together([phase[i] for i in het])  # type: ignore[misc]
    if found is None:
        return None
    side = dict(zip(het, found["copies"]))  # which copy carries the ALT, the first heterozygous site on copy 0
    copies: list[list[str]] = [[], []]
    for i, c in enumerate(calls):
        if i in side:
            copies[side[i]].append(c.site.alt)
            copies[1 - side[i]].append(c.site.ref)
        else:
            copies[0].append(c.alleles[0])  # type: ignore[index]
            copies[1].append(c.alleles[0])  # type: ignore[index]
    return tuple(copies[0]), tuple(copies[1]), "reads" if found["source"] == "reads" else "vcf", found["strength"]


def evaluate_rule(entry: Entry, calls: Sequence[SiteCall],
                  phase: Sequence[dict[str, Any] | None] | None = None) -> Result:  # fmt: skip
    if any(c.problem for c in calls):
        return _cannot_read(calls, multi=True)
    genotypes = [c.alleles for c in calls]
    if any(g is None or len(g) != 2 for g in genotypes):
        return Result("low_confidence", CANNOT_READ["low_confidence"],
                      T("多位点组合只适用于二倍体位点。", "A multi-site combination applies only to diploid (two-copy) sites."),
                      False, _genotype(calls))  # fmt: skip
    named, unnamed = match_diplotypes(entry, genotypes)  # type: ignore[arg-type]
    n_het = sum(1 for a, b in genotypes if a != b)  # type: ignore[misc]
    geno = _genotype(calls)
    notes = [f"{c.site.rsid}: {n}" for c in calls for n in c.notes]
    known = phased_haplotypes(calls, phase)
    if known is not None and known[3] != "strong":
        notes.append(T(("原始测序读段给出了这几个杂合位点的相位，但其中有插入或缺失，或者位点相距较远，"
                        "这种情况下读段定相出错的比例较高，所以没有采用。"),
                       ("The raw sequencing reads gave the phase of these heterozygous sites, but there is an insertion "
                        "or deletion among them, or the sites are far apart; read-based phasing goes wrong more often in "
                        "such cases, so it was not used.")))  # fmt: skip
        known = None
    if known is not None:
        # The phase says which alleles travel together: no arrangement has to be assumed or left open.
        assert entry.haplotypes is not None
        by_alleles = {v: k for k, v in entry.haplotypes.items()}
        h0, h1, source, _ = known
        src = T(*PHASE_SOURCE[source]) if source in PHASE_SOURCE else source
        how = T(f"{n_het} 个杂合位点的相位由{src}确定。",
                f"The phase of the {plural(n_het, 'heterozygous site', 'heterozygous sites')} was determined from {src}.")
        if h0 in by_alleles and h1 in by_alleles:
            key = entry.diplotype_key(by_alleles[h0], by_alleles[h1])
            r = entry.readings[key]
            return Result("read", r.label, r.text, True, geno, key, [*notes, how])
        text = T(("按相位排出的两条单倍型里，有一条不在面板列出的已知单倍型之中：可能是少见的单倍型，"
                  "也可能是检测问题，需要人工核对。"),
                 ("Of the two haplotypes the phase lays out, one is not among the known haplotypes the panel lists: it "
                  "may be a rare haplotype or a testing problem; it needs to be checked by hand."))  # fmt: skip
        return Result("other_haplotype", CANNOT_READ["other_haplotype"], text, False, geno, None, [*notes, how])
    if len(named) == 1:
        r: Reading = entry.readings[named[0]]
        if unnamed:
            notes.append(T(
                (f"{n_het} 个杂合位点，相位未知：只有 {named[0]} 由面板中的已知单倍型组成；"
                 f"其余 {unnamed} 种排列需要面板未列出的罕见单倍型，不能完全排除。"),
                (f"{plural(n_het, 'heterozygous site', 'heterozygous sites')}, phase unknown: only {named[0]} is made "
                 f"of known haplotypes from the panel; the other {plural(unnamed, 'arrangement', 'arrangements')} would "
                 f"need rare haplotypes the panel does not list, and {'it' if unnamed == 1 else 'they'} cannot be ruled "
                 "out completely."),
            ))
            return Result("phase_assumed", r.label, r.text, True, geno, named[0], notes)
        return Result("read", r.label, r.text, True, geno, named[0], notes)
    if len(named) > 1:
        key = frozenset(named)
        diplotype = " | ".join(named)
        notes.append(T(f"{n_het} 个杂合位点，相位未知：{' 或 '.join(named)} 都与基因型相符。",
                       f"{plural(n_het, 'heterozygous site', 'heterozygous sites')}, phase unknown: {' and '.join(named)} "
                       f"{'both' if len(named) == 2 else 'all'} fit the genotypes."))  # fmt: skip
        if key in entry.ambiguous:
            r = entry.ambiguous[key]
            return Result("ambiguous", r.label, r.text, False, geno, diplotype, notes)
        label = T(" 或 ".join(f"{d}（{entry.readings[d].label}）" for d in named),
                  " or ".join(f"{d} ({entry.readings[d].label})" for d in named))
        text = T(
            ("仅凭未定相的基因型无法区分以下组合："
             + "；".join(f"{d}：{entry.readings[d].label}" for d in named)
             + "。需要读段相位（CRAM）或父母的基因型才能确定。"),
            ("Unphased genotypes alone cannot tell these combinations apart: "
             + "; ".join(f"{d}: {entry.readings[d].label}" for d in named)
             + ". It takes phase from the reads (CRAM) or the parents' genotypes to decide."),
        )
        return Result("ambiguous", label, text, False, geno, diplotype, notes)
    text = T(
        ("这些位点的基因型组合不符合面板中任何已知单倍型的配对，可能是少见的单倍型，"
         "也可能是检测问题，需要人工核对。"),
        ("The combination of genotypes at these sites does not fit any pair of known haplotypes in the panel: it may be "
         "a rare haplotype or a testing problem; it needs to be checked by hand."),
    )
    return Result("other_haplotype", CANNOT_READ["other_haplotype"], text, False, geno, None, notes)


def evaluate_entry(entry: Entry, genotypes: Sequence[dict[str, Any]], *, sex: str | None = None,
                   covered_chroms: set[str] | None = None,
                   phase: Sequence[dict[str, Any] | None] | None = None) -> Result:  # fmt: skip
    """Evaluate one entry from its sites' genotype_sites dicts (same order as entry.sites). `phase`, in the
    same order, is `phasing.lookup`'s row per site."""
    if len(genotypes) != len(entry.sites):
        raise ValueError(f"{entry.id}: {len(entry.sites)} sites but {len(genotypes)} genotypes")
    calls = [
        site_call(
            s,
            g,
            sex=sex,
            chrom_covered=None if covered_chroms is None else s.chrom in covered_chroms,
        )
        for s, g in zip(entry.sites, genotypes)
    ]
    if entry.is_rule:
        return evaluate_rule(entry, calls, phase)
    return evaluate_single(entry, calls[0])
