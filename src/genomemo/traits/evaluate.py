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

from collections.abc import Sequence
from dataclasses import dataclass, field
from itertools import product
from typing import Any

from .. import phasing
from .panel import Entry, PanelSite, Reading

CANNOT_READ = {
    "unknown": "无法判读：该位点没有可信数据",
    "other_allele": "无法判读：检测到其他等位基因",
    "low_confidence": "无法判读：检测质量不足",
    "other_haplotype": "无法判读：不符合已知单倍型组合",
}
# When several sites of one rule cannot be used, report the most basic problem first.
SEVERITY = ("unknown", "other_allele", "low_confidence")


@dataclass(frozen=True)
class SiteCall:
    """One site's genotype as alleles, or why it cannot be used."""

    site: PanelSite
    status: str  # genotype_sites status, or "hemi_ref" for a male X without the ALT
    alleles: tuple[str, ...] | None  # ("G", "A"); ("A",) when haploid; None when unusable
    problem: str | None = None  # None | unknown | other_allele | low_confidence
    reason: str | None = None  # Chinese, for the reader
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
            reason = f"本样本的数据不包含 {site.chrom}，无法判断这个位点。"
        else:
            reason = "这个位点不在本样本的可信检测区域内；没有变异记录不能当作“正常”。"
        return SiteCall(site, status, None, "unknown", reason, notes)
    if status in ("other_allele", "het_alt"):
        reason = "这个位置检测到的是另一种变异，而不是本条目解读的等位基因，需要人工核对。"
        return SiteCall(site, status, None, "other_allele", reason, notes)
    if status not in ("hom_ref", "het", "hom", "hemi"):
        return SiteCall(
            site, status, None, "low_confidence", f"未知的基因型状态 {status!r}。", notes
        )

    haploid = site.is_haploid_in_males and sex == "male"
    ploidy_problem = None
    if haploid:
        alleles: tuple[str, ...] | None = {"hom_ref": (ref,), "hom": (alt,), "hemi": (alt,)}.get(
            status
        )
        if status == "het":
            ploidy_problem = (
                "男性 X 染色体（非 PAR 区）只有一个拷贝，却出现杂合调用，可能是检测伪影。"
            )
        status = "hemi_ref" if status == "hom_ref" else status
    else:
        alleles = {"hom_ref": (ref, ref), "het": (ref, alt), "hom": (alt, alt), "hemi": (alt,)}[
            status
        ]
        if status == "hemi" and not (site.is_haploid_in_males and sex is None):
            ploidy_problem = "这个位点在本样本中应为两个拷贝，却出现单倍体调用，需要人工核对。"
    if ploidy_problem:
        return SiteCall(site, status, None, "low_confidence", ploidy_problem, notes)
    if not g.get("confident", False):
        detail = "；".join(notes) if notes else "未通过质量标准"
        reason = f"检测到基因型 {'/'.join(alleles or ())}，但质量不足（{detail}），不据此给出解读。"
        return SiteCall(site, status, alleles, "low_confidence", reason, notes)
    return SiteCall(site, status, alleles, None, None, notes, g.get("vaf") if site.chrom == "chrM" else None)


def _cannot_read(calls: Sequence[SiteCall], multi: bool) -> Result:
    bad = [c for c in calls if c.problem]
    status = min((c.problem for c in bad), key=SEVERITY.index)  # type: ignore[arg-type]
    if multi:
        text = " ".join(f"{c.site.rsid}：{c.reason}" for c in bad)
        text += " 多位点组合需要每个位点都可读，因此不给出结果。"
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
                      "这个位点出现了不应有的单倍体调用，需要人工核对。", False, call.display)  # fmt: skip
    r = entry.readings[key]
    notes: list[str] = []
    confident = True
    if call.site.chrom == "chrM" and key == "het":
        confident = False
        if call.fraction is not None:
            notes.append(f"线粒体异质性（heteroplasmy）：约 {call.fraction:.0%} 的读段带有这个变异，需由临床实验室复核。")
        else:
            notes.append("chrM 杂合调用提示异质性（heteroplasmy）；VCF 无法可靠给出比例。")
    if call.status == "hemi_ref":
        notes.append("男性 X 染色体：只有一个拷贝，未携带该变异。")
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


PHASE_SOURCE = {"reads": "原始测序读段", "vcf": "变异列表自带的相位信息"}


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
                      "多位点组合只适用于二倍体位点。", False, _genotype(calls))  # fmt: skip
    named, unnamed = match_diplotypes(entry, genotypes)  # type: ignore[arg-type]
    n_het = sum(1 for a, b in genotypes if a != b)  # type: ignore[misc]
    geno = _genotype(calls)
    notes = [f"{c.site.rsid}: {n}" for c in calls for n in c.notes]
    known = phased_haplotypes(calls, phase)
    if known is not None and known[3] != "strong":
        notes.append("原始测序读段给出了这几个杂合位点的相位，但其中有插入或缺失，或者位点相距较远，"
                     "这种情况下读段定相出错的比例较高，所以没有采用。")
        known = None
    if known is not None:
        # The phase says which alleles travel together: no arrangement has to be assumed or left open.
        assert entry.haplotypes is not None
        by_alleles = {v: k for k, v in entry.haplotypes.items()}
        h0, h1, source, _ = known
        how = f"{n_het} 个杂合位点的相位由{PHASE_SOURCE.get(source, source)}确定"
        if h0 in by_alleles and h1 in by_alleles:
            key = entry.diplotype_key(by_alleles[h0], by_alleles[h1])
            r = entry.readings[key]
            return Result("read", r.label, r.text, True, geno, key, [*notes, how + "。"])
        text = ("按相位排出的两条单倍型里，有一条不在面板列出的已知单倍型之中：可能是少见的单倍型，"
                "也可能是检测问题，需要人工核对。")
        return Result("other_haplotype", CANNOT_READ["other_haplotype"], text, False, geno, None, [*notes, how + "。"])
    if len(named) == 1:
        r: Reading = entry.readings[named[0]]
        if unnamed:
            notes.append(
                f"{n_het} 个杂合位点，相位未知：只有 {named[0]} 由面板中的已知单倍型组成；"
                f"其余 {unnamed} 种排列需要面板未列出的罕见单倍型，不能完全排除。"
            )
            return Result("phase_assumed", r.label, r.text, True, geno, named[0], notes)
        return Result("read", r.label, r.text, True, geno, named[0], notes)
    if len(named) > 1:
        key = frozenset(named)
        diplotype = " | ".join(named)
        notes.append(f"{n_het} 个杂合位点，相位未知：{' 或 '.join(named)} 都与基因型相符。")
        if key in entry.ambiguous:
            r = entry.ambiguous[key]
            return Result("ambiguous", r.label, r.text, False, geno, diplotype, notes)
        label = " 或 ".join(f"{d}（{entry.readings[d].label}）" for d in named)
        text = (
            "仅凭未定相的基因型无法区分以下组合："
            + "；".join(f"{d}：{entry.readings[d].label}" for d in named)
            + "。需要读段相位（CRAM）或父母的基因型才能确定。"
        )
        return Result("ambiguous", label, text, False, geno, diplotype, notes)
    text = (
        "这些位点的基因型组合不符合面板中任何已知单倍型的配对，可能是少见的单倍型，"
        "也可能是检测问题，需要人工核对。"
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
