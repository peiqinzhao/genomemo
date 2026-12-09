"""Checks for the panel itself and for test samples.

validate_panel  every REF equals the GRCh38 FASTA, every site is already normalised, every
                rsID resolves (genomemo.rsid.resolve) to the stored allele; palindromic
                SNVs (A/T, C/G) are listed for manual attention.
english_findings  the English file panels/en/traits.yaml against the Chinese one: every line of
                `i18n.panel_problems`, and every value that is not text but differs from the Chinese
                file, is a failure; without the file, one info line.
trio_check      on a parent-child trio, the child's genotype at every panel site must be
                made of one allele from each parent (X in a son: the mother's allele).
"""

from __future__ import annotations

import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import duckdb

from ..config import REF_FASTA, get_sample
from ..genotype import Site, genotype_sites
from ..i18n import english_path, panel_problems
from ..rsid import normalise, resolve
from .evaluate import SiteCall, evaluate_rule, site_call
from .panel import Panel, PanelSite

PALINDROMIC = ({"A", "T"}, {"C", "G"})


@dataclass
class Finding:
    level: str  # fail | warn | info
    entry_id: str
    rsid: str
    check: str
    message: str


def reference_bases(sites: list[PanelSite]) -> dict[tuple[str, int, int], str]:
    """GRCh38 bases for each site's REF span, keyed (chrom, start, end)."""
    spans = sorted({(s.chrom, s.pos, s.pos + len(s.ref) - 1) for s in sites})
    with tempfile.TemporaryDirectory() as tmp:
        regions = Path(tmp) / "regions.txt"
        regions.write_text("".join(f"{c}:{a}-{b}\n" for c, a, b in spans))
        proc = subprocess.run(
            ["samtools", "faidx", str(REF_FASTA), "-r", str(regions)],
            capture_output=True, text=True, check=True,
        )  # fmt: skip
    out: dict[tuple[str, int, int], str] = {}
    name, seq = None, []
    for line in proc.stdout.splitlines() + [">"]:
        if line.startswith(">"):
            if name:
                chrom, _, rng = name.rpartition(":")
                a, _, b = rng.partition("-")
                out[(chrom, int(a), int(b))] = "".join(seq).upper()
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    return out


def is_palindromic(site: PanelSite) -> bool:
    return len(site.ref) == 1 and len(site.alt) == 1 and {site.ref, site.alt} in PALINDROMIC


def english_findings(path: Path) -> list[Finding]:
    """The English panel file next to `path` (panels/en/<name>.yaml): one failure per problem, or one info line
    when there is no such file (then English readers see the Chinese text)."""
    import yaml

    path = Path(path)
    en = english_path(path)
    where = f"{en.parent.name}/{en.name}"
    if not en.exists():
        return [Finding("info", "", "", "english", f"{where} does not exist: English readers see the Chinese text")]
    try:
        problems = panel_problems(path)  # what is missing, and any value that is not text but differs
    except yaml.YAMLError as e:
        return [Finding("fail", "", "", "english", f"{where}: {e}")]
    return [Finding("fail", "", "", "english", f"{where}: {p}") for p in problems]


def validate_panel(
    con: duckdb.DuckDBPyConnection, panel: Panel, *, offline: bool = False
) -> list[Finding]:
    findings: list[Finding] = []
    all_sites = [(e, s) for e in panel.entries for s in e.sites]

    # 1. REF against the FASTA.
    bases = reference_bases([s for _, s in all_sites])
    ref_ok = []
    for e, s in all_sites:
        got = bases.get((s.chrom, s.pos, s.pos + len(s.ref) - 1))
        if got != s.ref:
            findings.append(Finding("fail", e.id, s.rsid, "ref",
                                    f"{s.label()}: REF {s.ref} but GRCh38 has {got}"))  # fmt: skip
        else:
            ref_ok.append((e, s))

    # 2. Already normalised (left-aligned, trimmed), so joins on (chrom, pos, ref, alt) work.
    norm = normalise([Site(s.chrom, s.pos, s.ref, s.alt, s.rsid) for _, s in ref_ok])
    for (e, s), n in zip(ref_ok, norm):
        if (n.chrom, n.pos, n.ref, n.alt) != (s.chrom, s.pos, s.ref, s.alt):
            findings.append(Finding("fail", e.id, s.rsid, "normalised",
                                    f"{s.label()} normalises to {n.chrom}:{n.pos} {n.ref}>{n.alt}"))  # fmt: skip

    # 3. rsID resolves to the stored allele.
    cache: dict[str, tuple[set[tuple[str, int, str, str]], str]] = {}
    for e, s in all_sites:
        if s.rsid not in cache:
            try:
                resolved, source = resolve(con, s.rsid, offline=offline)
            except (
                ValueError,
                OSError,
                RuntimeError,
            ) as exc:  # network or parse problems: report them
                resolved, source = [], f"error: {exc}"
            cache[s.rsid] = ({(r.chrom, r.pos, r.ref, r.alt) for r in resolved}, source)
        found, source = cache[s.rsid]
        if (s.chrom, s.pos, s.ref, s.alt) not in found:
            known = ", ".join(f"{c}:{p} {r}>{a}" for c, p, r, a in sorted(found)) or "nothing"
            findings.append(Finding("fail", e.id, s.rsid, "rsid",
                                    f"{s.label()} not among the alleles of {s.rsid} ({source}): {known}"))  # fmt: skip
        elif source != "ensembl":
            findings.append(Finding("warn", e.id, s.rsid, "rsid", f"verified only via {source}"))

    # 4. Palindromic SNVs: strand errors hide here.
    for e, s in all_sites:
        if is_palindromic(s):
            af = e.eas_af.get(s.rsid)
            findings.append(Finding("warn", e.id, s.rsid, "palindromic",
                                    f"{s.label()} is a {s.ref}/{s.alt} SNV; check strand against dbSNP's GRCh38 record"
                                    + (f" (EAS ALT freq {af:.2f})" if af is not None else "")))  # fmt: skip

    # 5. Informational: which haplotype the reference genome carries in each rule.
    for e in panel.entries:
        if e.haplotypes:
            ref_hap = tuple(s.ref for s in e.sites)
            name = next((k for k, v in e.haplotypes.items() if v == ref_hap), None)
            findings.append(Finding("info", e.id, ",".join(e.rsids), "reference_haplotype",
                                    f"GRCh38 carries {name or 'a haplotype not named in the panel'} "
                                    f"({','.join(ref_hap)})"))  # fmt: skip
    return findings


def _calls(con: duckdb.DuckDBPyConnection, sample: str, panel: Panel) -> dict[tuple, SiteCall]:
    sex = get_sample(sample).sex
    uniq = {(s.chrom, s.pos, s.ref, s.alt): s for e in panel.entries for s in e.sites}
    sites = list(uniq.values())
    genos = genotype_sites(con, sample, [Site(s.chrom, s.pos, s.ref, s.alt, s.rsid) for s in sites])
    return {k: site_call(s, g, sex=sex) for (k, s), g in zip(uniq.items(), genos)}


def trio_check(con: duckdb.DuckDBPyConnection, panel: Panel, child: str, father: str,
               mother: str) -> list[dict[str, Any]]:  # fmt: skip
    """Mendelian consistency at every panel site, and of diplotypes for haplotype rules."""
    child_sex = get_sample(child).sex
    calls = {
        who: _calls(con, sid, panel)
        for who, sid in (("child", child), ("father", father), ("mother", mother))
    }
    rows: list[dict[str, Any]] = []
    for e in panel.entries:
        for s in e.sites:
            k = (s.chrom, s.pos, s.ref, s.alt)
            c, f, m = calls["child"][k], calls["father"][k], calls["mother"][k]
            row = {"entry_id": e.id, "rsid": s.rsid, "level": "site",
                   "child": c.display, "father": f.display, "mother": m.display}  # fmt: skip
            unusable = [
                (who, x) for who, x in (("child", c), ("father", f), ("mother", m)) if x.problem
            ]
            if unusable:
                row.update(verdict="not_checked",
                           reason="; ".join(f"{who}: {x.problem}" for who, x in unusable))  # fmt: skip
            else:
                ok = _mendelian(
                    c.alleles, f.alleles, m.alleles, s.is_haploid_in_males and child_sex == "male"
                )  # type: ignore[arg-type]
                row.update(
                    verdict="ok" if ok else "violation",
                    reason="" if ok else "child alleles not explained by parents",
                )
            rows.append(row)
        if e.haplotypes:
            sets = {}
            for who in ("child", "father", "mother"):
                cs = [calls[who][(s.chrom, s.pos, s.ref, s.alt)] for s in e.sites]
                res = evaluate_rule(e, cs)
                sets[who] = res.diplotype.split(" | ") if res.diplotype else None
            row = {"entry_id": e.id, "rsid": ",".join(e.rsids), "level": "diplotype",
                   "child": " | ".join(sets["child"] or ["-"]), "father": " | ".join(sets["father"] or ["-"]),
                   "mother": " | ".join(sets["mother"] or ["-"])}  # fmt: skip
            if not all(sets.values()):
                row.update(verdict="not_checked", reason="a diplotype could not be determined")
            else:
                fits = [d for d in sets["child"]
                        if any(_diplo_ok(d, fd, md) for fd in sets["father"] for md in sets["mother"])]  # fmt: skip
                if not fits:
                    row.update(
                        verdict="violation",
                        reason="no child diplotype is one haplotype from each parent",
                    )
                elif len(sets["child"]) > 1 and len(fits) == 1:
                    row.update(verdict="ok", reason=f"trio resolves the child's phase to {fits[0]}")
                else:
                    row.update(verdict="ok", reason="")
            rows.append(row)
    return rows


def _mendelian(
    child: tuple[str, ...], father: tuple[str, ...], mother: tuple[str, ...], x_in_son: bool
) -> bool:
    if x_in_son:
        return len(child) == 1 and child[0] in mother
    if len(child) != 2:
        return False
    a, b = child
    return (a in father and b in mother) or (b in father and a in mother)


def _diplo_ok(child: str, father: str, mother: str) -> bool:
    a, b = child.split("/")
    f, m = set(father.split("/")), set(mother.split("/"))
    return (a in f and b in m) or (b in f and a in m)
