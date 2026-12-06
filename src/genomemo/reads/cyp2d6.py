"""CYP2D6 from the reads: star alleles with copy number, gene deletion and CYP2D6/CYP2D7 hybrids.

PharmCAT cannot call CYP2D6 from a small-variant VCF: the whole-gene deletion (*5), duplications
and the hybrids with the neighbouring pseudogene CYP2D7 (*13, *36, *68) change the phenotype and
are not in a VCF. This step reads the region from the sample's CRAM with Cyrius, stores the call in
the lake table `cyp2d6`, and `genomemo pgx run` hands a `called` result to PharmCAT as an outside
call, so `pgx_genes` and `pgx_drugs` get a CYP2D6 phenotype and recommendations.

Tools
  Cyrius (Illumina; Chen et al. 2021, PMID 33462347), the caller. It calls the total CYP2D6+CYP2D7 copy
  number from depth normalised over about 3,000 stable regions of the genome, finds hybrids from the
  CYP2D6/CYP2D7 base differences, then matches read counts at the defining variants to its star-allele
  table. Found as $GENOMEMO_CYRIUS, then data/tools/cyrius/venv/bin/cyrius, then `cyrius` on PATH.
  Licence PolyForm Strict 1.0.0: personal and noncommercial use allowed, no redistribution, no modified
  versions (the source files still carry an older GPL-3.0 header).
  PyPGx (MIT; the successor of Stargazer), an optional second opinion with a different method: copy
  number from depth against the control gene VDR with a trained classifier, alleles from its own
  variant calls phased with Beagle against 1000 Genomes. Found as $GENOMEMO_PYPGX, then
  data/tools/pypgx/venv/bin/pypgx, then PATH; its resource bundle of the same version as $PYPGX_BUNDLE,
  data/tools/pypgx/bundle/pypgx-bundle-<version>, or ~/pypgx-bundle. It reads a small BAM of the two
  regions copied from the CRAM with this project's FASTA, so htslib never looks a reference up online.
  genomemo bundles and changes neither tool; the user installs them.

Rules (change them here, with a test in tests/test_reads_cyp2d6.py)
  reference   the CRAM must be on this project's GRCh38 (`callable.check_reference`): Cyrius reads
              stable regions on every autosome, and a different reference would shift the depth.
  status      called          one diplotype; Cyrius filter PASS; its coverage MAD <= MAX_MAD (Cyrius's
                              own threshold, above which it warns that copy numbers may be unreliable);
                              median depth >= MIN_DEPTH (Halman et al. 2024, PMID 39123290, saw every
                              CYP2D6 caller degrade below 20x).
              low_confidence  one diplotype, but Cyrius flags it (LowQ_high_CN: six or more copies of
                              CYP2D6+CYP2D7, where depth is noisier) or the coverage is uneven or shallow.
              ambiguous       more than one diplotype fits (More_than_one_possible_genotype), or the
                              star alleles are known but not how they sit on the two chromosomes
                              (Not_assigned_to_haplotypes, written with "_").
              no_call         no diplotype: depth normalisation failed, the copy number could not be
                              called, a copy-number pattern Cyrius does not know, or no star-allele
                              combination matches the variants.
  PharmCAT    only `called` is passed on. The diplotype is written in PharmCAT's names (CPIC's
              function table in the PharmCAT release): units of one haplotype joined with " + ",
              repeated units as xN (`*36+*36+*10` -> `*36x2 + *10`), three or more copies as `x≥3`
              where CPIC bins them, a suballele by its main allele (`*4.013` -> `*4`, PharmCAT's own
              truncation rule), and the units reordered only when PharmCAT knows the other order. A
              haplotype CPIC has given no function is not passed: PharmCAT could not use it, and the
              reason is stored.
  second      when PyPGx ran, `agreement` says how its call relates to Cyrius's: same (the same
              diplotype once notation is set aside), same_activity_score (other names, the same CPIC
              activity score, which is PharmCAT's lookup key, so the same recommendations),
              same_phenotype (the same CPIC phenotype, another activity score), different (another
              phenotype, or one CPIC does not list), second_no_call, not_compared, not_run.
              Cyrius decides the status; the second tool never removes a call. `different` keeps
              the call, adds the flag `second_tool_differs`, and the note PharmCAT's rows carry says
              that the two methods read the same reads into different phenotypes and names both.
              Why not "ambiguous": on 60 GeT-RM samples the two tools disagreed on the phenotype three
              times and Cyrius matched the consensus each time, so dropping the call would have lost
              correct answers and prevented no error (that set helped develop Cyrius, so the figure
              is optimistic). same_phenotype keeps the call the same way: the tools differed mostly
              on *10x2 against *36+*10, where Cyrius matched the consensus. A missing or failed second
              tool changes nothing.
  certainty   a star-allele call from depth and read counts is an inferred genotype. `pgx_genes`
              marks it `call_from = 'reads'` with the tool and version (pgx/outside.py), and its status
              is never higher than `called`, the level of PharmCAT's own star-allele calls.

What it cannot see: star alleles defined after Cyrius's table (2021; a newer allele is reported as
its closest older relative or not matched); variants that are not in that table; which chromosome
carries which allele when two variants are far apart (short reads cannot phase across the gene);
the order of the units in a duplication (written in PharmVar's most likely order). Cyrius was built
for 30x PCR-free Illumina WGS; exomes, panels and low-coverage genomes are not supported.

Cost for a 30x genome, measured on an 8-core laptop: Cyrius 39 s, or 2.5 minutes when the machine is
busy with other work, at most 0.4 GB of RAM, one thread; PyPGx 25 to 45 s more, at most 0.5 GB for the
whole step. Disk: under 1 MB of results per sample; the tools take about 0.9 GB once (data/tools/).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import time
import zipfile
from functools import lru_cache
from itertools import permutations
from pathlib import Path
from typing import Any

from .. import db
from ..config import DATA, LAKE, REF_FASTA, Sample

TABLE = "cyp2d6"
RESULTS = DATA / "results" / "cyp2d6"
TOOL = "Cyrius"
MAX_MAD = 0.11  # Cyrius MAD_THRESHOLD: above it Cyrius warns that copy numbers may be unreliable
MIN_DEPTH = 20.0
DEFAULT_CYRIUS = DATA / "tools" / "cyrius" / "venv" / "bin" / "cyrius"
DEFAULT_PYPGX = DATA / "tools" / "pypgx" / "venv" / "bin" / "pypgx"
SECOND_TOOL = "PyPGx"
# What PyPGx reads: the CYP2D6 locus with CYP2D7 and CYP2D8, and VDR, the control gene it recommends.
PYPGX_REGIONS = ["chr22:42100000-42160000", "chr12:47830000-47910000"]
PYPGX_CONTROL = "VDR"
CYRIUS_HINT = (
    "Cyrius not found. Install Illumina's release into its own environment, e.g.\n"
    "  uv venv data/tools/cyrius/venv && uv pip install --python data/tools/cyrius/venv/bin/python cyrius==1.1.1\n"
    "or `uv tool install cyrius==1.1.1` (puts `cyrius` on PATH), or point GENOMEMO_CYRIUS at the `cyrius` "
    "executable. Licence: PolyForm Strict 1.0.0 (personal and noncommercial use; no redistribution)."
)

STATUSES = {
    "called": "one diplotype, and the tool reports no quality problem",
    "low_confidence": "one diplotype, but the tool flags it, or the coverage is uneven or shallow",
    "ambiguous": "more than one diplotype fits the reads",
    "no_call": "no diplotype",
}
# Cyrius's own Filter values (README, star_caller.py).
FILTER_MEANING = {
    "PASS": "passing confident call",
    "More_than_one_possible_genotype": "two or more diplotypes give the same variants and cannot be told apart",
    "Not_assigned_to_haplotypes": "the star alleles are known but can be placed on the two chromosomes in more than one way",
    "LowQ_high_CN": "six or more CYP2D6/CYP2D7 copies: copy number called with a looser approximation",
}
# Alleles that are a CYP2D6 deletion or a CYP2D6/CYP2D7 hybrid (PharmVar structural variation document).
STRUCTURAL = {"*5": "deletion", "*13": "hybrid", "*36": "hybrid", "*61": "hybrid", "*63": "hybrid",
              "*68": "hybrid", "*83": "hybrid", "*4.013": "hybrid"}  # fmt: skip


# --- finding and running the tool -------------------------------------------------------------


def cyrius_bin() -> Path:
    for cand in (os.environ.get("GENOMEMO_CYRIUS"), DEFAULT_CYRIUS):
        if cand and Path(cand).is_file():
            return Path(cand)
    found = shutil.which("cyrius")
    if not found:
        raise RuntimeError(CYRIUS_HINT)
    return Path(found)


def _package_version(binary: Path, package: str) -> str:
    """The installed package's version, asked of the Python its launcher script uses."""
    try:
        first = binary.read_text(errors="replace").split("\n", 1)[0]
    except OSError:
        return "unknown"
    python = first[2:].strip().split()[0] if first.startswith("#!") else None
    if not python or not Path(python).exists():
        return "unknown"
    proc = subprocess.run([python, "-I", "-c", f"import importlib.metadata as m; print(m.version({package!r}))"],
                          capture_output=True, text=True, check=False)  # fmt: skip
    return proc.stdout.strip() or "unknown"


def pypgx_bin() -> Path | None:
    """PyPGx, the optional second opinion: $GENOMEMO_PYPGX, data/tools/pypgx/venv/bin/pypgx, PATH."""
    for cand in (os.environ.get("GENOMEMO_PYPGX"), DEFAULT_PYPGX):
        if cand and Path(cand).is_file():
            return Path(cand)
    found = shutil.which("pypgx")
    return Path(found) if found else None


def pypgx_bundle(version: str) -> Path | None:
    """PyPGx's resource bundle of the matching version: $PYPGX_BUNDLE, data/tools/pypgx/bundle/, ~/pypgx-bundle."""
    for cand in (os.environ.get("PYPGX_BUNDLE"), DATA / "tools" / "pypgx" / "bundle" / f"pypgx-bundle-{version}",
                 Path.home() / "pypgx-bundle"):  # fmt: skip
        if cand and (Path(cand) / "1kgp").is_dir():
            vfile = Path(cand) / "VERSION"
            if not vfile.exists() or vfile.read_text().strip() == version:
                return Path(cand)
    return None


def _local_env() -> dict[str, str]:
    """Environment for htslib-based tools: a contig missing from this project's FASTA is looked up only in
    a local cache, never at an online registry. Both tools read main chromosomes only, which the FASTA has."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    env = {**os.environ, "REF_PATH": local, "REF_CACHE": local}
    env.pop("VIRTUAL_ENV", None)
    return env


def run_cyrius(cram: Path, out_dir: Path, prefix: str, threads: int = 1, binary: Path | None = None) -> Path:
    """Cyrius on one CRAM/BAM; returns its JSON. Its log stays beside it under data/."""
    binary = binary or cyrius_bin()
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = out_dir / "manifest.txt"
    manifest.write_text(f"{cram.resolve()}\n")
    cmd = [str(binary), "-m", str(manifest), "-g", "38", "-o", str(out_dir), "-p", prefix,
           "-t", str(threads), "-r", str(REF_FASTA)]  # fmt: skip
    log = out_dir / "cyrius.log"
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=out_dir, env=_local_env(), check=False)
    result = out_dir / f"{prefix}.json"
    if proc.returncode != 0 or not result.exists():
        raise RuntimeError(f"Cyrius failed (exit {proc.returncode}); see {log}:\n" + log.read_text()[-2000:])
    return result


def run_pypgx(cram: Path, out_dir: Path, binary: Path, bundle: Path) -> Path:
    """PyPGx's NGS pipeline for CYP2D6; returns its results table (TSV).

    PyPGx reads BAM only and takes no reference for depth, so htslib would look the CRAM's reference
    up on the network. The CYP2D6 locus and the control gene are first copied into a small local BAM
    (decoded with this project's FASTA); PyPGx never sees the CRAM.
    """
    from ..pgx.pharmcat import java_bin

    out_dir.mkdir(parents=True, exist_ok=True)
    bam = out_dir / "regions.bam"
    local = _local_env()
    subprocess.run(["samtools", "view", "-b", "-T", str(REF_FASTA), "-o", str(bam), str(cram), *PYPGX_REGIONS],
                   check=True, capture_output=True, env=local)  # fmt: skip
    subprocess.run(["samtools", "index", str(bam)], check=True, capture_output=True, env=local)
    env = {**local, "PYPGX_BUNDLE": str(bundle),
           "PATH": f"{Path(java_bin()).parent}{os.pathsep}{local.get('PATH', '')}"}  # fmt: skip
    pg, ref = str(binary), str(REF_FASTA)
    steps = [
        [pg, "create-input-vcf", "variants.vcf.gz", ref, bam.name, "--assembly", "GRCh38", "--genes", "CYP2D6"],
        [pg, "prepare-depth-of-coverage", "depth.zip", bam.name, "--assembly", "GRCh38", "--genes", "CYP2D6"],
        [pg, "compute-control-statistics", PYPGX_CONTROL, "control.zip", bam.name, "--assembly", "GRCh38"],
        [pg, "run-ngs-pipeline", "CYP2D6", "pipeline", "--assembly", "GRCh38", "--variants", "variants.vcf.gz",
         "--depth-of-coverage", "depth.zip", "--control-statistics", "control.zip", "--force"],
    ]  # fmt: skip
    log = out_dir / "pypgx.log"
    with open(log, "w") as fh:
        for cmd in steps:
            fh.write("$ " + " ".join(cmd) + "\n")
            fh.flush()
            proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=out_dir, env=env, check=False)
            if proc.returncode != 0:
                raise RuntimeError(f"PyPGx failed at `{cmd[1]}` (exit {proc.returncode}); see {log}:\n"
                                   + log.read_text()[-2000:])  # fmt: skip
    with zipfile.ZipFile(out_dir / "pipeline" / "results.zip") as z:
        name = next(n for n in z.namelist() if n.endswith("data.tsv"))
        tsv = out_dir / "results.tsv"
        tsv.write_bytes(z.read(name))
    bam.unlink(missing_ok=True)
    Path(str(bam) + ".bai").unlink(missing_ok=True)
    return tsv


def sklearn_mismatch(log: str) -> str | None:
    """PyPGx's copy-number classifier is a pickled scikit-learn model. When the installed scikit-learn is
    newer than the one it was saved with, scikit-learn warns that results may differ; say so."""
    found = sorted(set(re.findall(r"estimator \w+ from version (\d[\d.]*\d) when using version (\d[\d.]*\d)", log)))
    if not found:
        return None
    saved, used = found[0]
    return (f"PyPGx's copy-number classifier was saved with scikit-learn {saved} and ran under {used}; "
            "scikit-learn warns that results may differ")


def parse_pypgx(text: str) -> dict[str, Any]:
    """PyPGx results table (one sample) -> genotype (None when Indeterminate), phenotype, CNV class."""
    lines = [line for line in text.splitlines() if line.strip()]
    if len(lines) != 2:
        raise ValueError(f"expected one sample in the PyPGx results, found {len(lines) - 1}")
    header, values = lines[0].split("\t"), lines[1].split("\t")
    row = dict(zip(header[1:], values[1:], strict=False))
    genotype = row.get("Genotype") or None
    if genotype in ("Indeterminate", "NA", ".", ""):
        genotype = None
    return {"genotype": genotype, "phenotype": row.get("Phenotype") or None, "cnv": row.get("CNV") or None,
            "alternative_phase": row.get("AlternativePhase") or None}  # fmt: skip


# --- reading the tool's output ----------------------------------------------------------------


def parse_cyrius(data: dict[str, Any]) -> dict[str, Any]:
    """Cyrius JSON (one sample, keyed by the file's base name) -> its fields, renamed."""
    if len(data) != 1:
        raise ValueError(f"expected one sample in the Cyrius output, found {len(data)}")
    (call,) = data.values()

    def num(key: str) -> float | None:
        v = call.get(key)
        return float(v) if isinstance(v, int | float) else None

    def whole(key: str) -> int | None:
        v = call.get(key)
        return int(v) if isinstance(v, int | float) else None

    genotype = call.get("Genotype")
    return {
        "genotype": genotype if genotype not in (None, "None", "") else None,
        "filter": call.get("Filter") if call.get("Filter") not in (None, "None", "") else None,
        "coverage_mad": num("Coverage_MAD"),
        "median_depth": num("Median_depth"),
        "total_cn": whole("Total_CN"),
        "total_cn_raw": num("Total_CN_raw"),
        "spacer_cn": whole("Spacer_CN"),
        "spacer_cn_raw": num("Spacer_CN_raw"),
        "cnv_group": call.get("CNV_group"),
        "call_info": call.get("Call_info"),
        "raw_star_alleles": [str(x) for x in call.get("Raw_star_allele") or []],
        "variants_called": [str(x) for x in call.get("Variants_called") or []],
    }


def classify(c: dict[str, Any]) -> tuple[str, list[str], list[str], str | None]:
    """(status, candidate diplotypes, flags, reason) from parsed Cyrius fields. See the module rules."""
    flags: list[str] = []
    if c.get("coverage_mad") is not None and c["coverage_mad"] > MAX_MAD:
        flags.append("uneven_coverage")
    if c.get("median_depth") is not None and c["median_depth"] < MIN_DEPTH:
        flags.append("low_depth")
    filt, genotype = c.get("filter"), c.get("genotype")
    if filt == "LowQ_high_CN":
        flags.append("LowQ_high_CN")

    if not genotype:
        if c.get("total_cn") is None and c.get("total_cn_raw") is None:
            reason = "depth could not be normalised over the stable regions (coverage too uneven or too low)"
        elif c.get("total_cn") is None:
            reason = f"the CYP2D6+CYP2D7 copy number could not be called (depth gives {c.get('total_cn_raw')} copies)"
        elif c.get("cnv_group") is None or not c.get("call_info"):
            reason = f"a copy-number pattern Cyrius cannot resolve (group {c.get('cnv_group') or 'none'})"
        else:
            reason = "the variants seen match no star-allele combination in Cyrius's table"
        return "no_call", [], flags, reason

    if filt == "More_than_one_possible_genotype" or ";" in genotype:
        options = [g.strip() for g in genotype.split(";") if g.strip()]
        return "ambiguous", options, flags, "several diplotypes fit the reads: " + " or ".join(options)
    if filt == "Not_assigned_to_haplotypes" or "/" not in genotype:
        alleles = genotype.split("_")
        return "ambiguous", [genotype], flags, (
            f"star alleles {', '.join(alleles)} found, but how they sit on the two chromosomes cannot be told")
    if filt != "PASS" or flags:
        why = {"LowQ_high_CN": FILTER_MEANING["LowQ_high_CN"],
               "uneven_coverage": f"coverage is uneven (MAD {c.get('coverage_mad')} > {MAX_MAD})",
               "low_depth": f"median depth {c.get('median_depth')} is below {MIN_DEPTH:g}"}  # fmt: skip
        reasons = [why[f] for f in flags if f in why] or [f"Cyrius filter {filt}"]
        return "low_confidence", [genotype], flags, "; ".join(reasons)
    return "called", [genotype], flags, None


# --- diplotype notation -----------------------------------------------------------------------

_UNIT = re.compile(r"^(\*\d+(?:\.\d+)?)(?:x(≥?)(\d+|N))?$")


def haplotype_units(hap: str) -> list[str]:
    """`*36+*36+*10` -> ['*36', '*36', '*10']; `*2x2` -> ['*2', '*2']; `*5` -> ['*5']."""
    out: list[str] = []
    for part in hap.replace(" ", "").split("+"):
        m = _UNIT.match(part)
        if not m:
            raise ValueError(f"not a CYP2D6 haplotype unit: {part!r}")
        allele, _, n = m.groups()
        if n == "N":
            raise ValueError(f"unknown copy number in {part!r}")
        out += [allele] * (int(n) if n else 1)
    return out


def describe(diplotype: str) -> dict[str, Any]:
    """Copy number per chromosome and the structural alleles of a `hap/hap` diplotype."""
    haps = diplotype.split("/")
    if len(haps) != 2:
        raise ValueError(f"not a diplotype: {diplotype!r}")
    units = [haplotype_units(h) for h in haps]
    per = [sum(1 for u in us if u != "*5") for us in units]
    structural = sorted({u for us in units for u in us if u in STRUCTURAL}, key=lambda u: float(u[1:]))
    return {"copies": per, "copy_number": sum(per), "structural_alleles": structural}


def _collapse(units: list[str]) -> list[tuple[str, int]]:
    """Consecutive identical units as (allele, count), suballeles cut to their main allele."""
    out: list[tuple[str, int]] = []
    for u in units:
        main = u.split(".")[0]
        if out and out[-1][0] == main:
            out[-1] = (main, out[-1][1] + 1)
        else:
            out.append((main, 1))
    return out


def _unit_name(allele: str, n: int, known: set[str]) -> str:
    if n == 1:
        return allele
    exact = f"{allele}x{n}"
    if exact in known or n < 3:
        return exact
    binned = f"{allele}x≥3"
    return binned if binned in known else exact


def pharmcat_haplotype(hap: str, known: set[str]) -> str | None:
    """One haplotype in PharmCAT's notation, or None when PharmCAT has no function for it."""
    groups = _collapse(haplotype_units(hap))
    if len(groups) <= 6:
        for order in dict.fromkeys(permutations(groups)):
            # Units in the tool's order first; another order only if PharmCAT knows that one.
            merged: list[tuple[str, int]] = []
            for allele, n in order:
                if merged and merged[-1][0] == allele:
                    merged[-1] = (allele, merged[-1][1] + n)
                else:
                    merged.append((allele, n))
            name = " + ".join(_unit_name(a, n, known) for a, n in merged)
            if name in known:
                return name
    return None


def to_pharmcat(diplotype: str, known: set[str]) -> tuple[str | None, str | None]:
    """(diplotype in PharmCAT's names, None) or (None, why it cannot be passed on)."""
    try:
        haps = diplotype.split("/")
        if len(haps) != 2:
            return None, f"{diplotype!r} is not one diplotype"
        names = [pharmcat_haplotype(h, known) for h in haps]
    except ValueError as e:
        return None, str(e)
    unknown = [h for h, n in zip(haps, names, strict=True) if n is None]
    if unknown:
        return None, (f"PharmCAT has no CPIC function for {', '.join(unknown)}, so it could not turn "
                      "the call into a phenotype")  # fmt: skip
    return f"{names[0]}/{names[1]}", None


@lru_cache(maxsize=4)
def _pharmcat_cyp2d6(jar: str) -> dict[str, Any]:
    with zipfile.ZipFile(jar) as z:
        return json.loads(z.read("org/pharmgkb/pharmcat/phenotype/CYP2D6.json"))


def pharmcat_names(jar: Path) -> set[str]:
    """CYP2D6 haplotype names that carry a CPIC function in this PharmCAT release."""
    return set(_pharmcat_cyp2d6(str(jar))["haplotypes"])


def pharmcat_phenotypes(jar: Path) -> dict[frozenset, tuple[str, str | None]]:
    """CPIC's diplotype -> (phenotype, activity score) table as PharmCAT ships it, keyed by {haplotype: count}.
    PharmCAT looks CYP2D6 recommendations up by the activity score (its `lookupkey`)."""
    return {frozenset(d["diplotypekey"].items()): (d["phenotype"], d.get("lookupkey") or d.get("activityScore"))
            for d in _pharmcat_cyp2d6(str(jar))["diplotypes"] if d.get("phenotype")}  # fmt: skip


def _function(pharmcat_diplotype: str, table: dict) -> tuple[str | None, str | None]:
    a, b = pharmcat_diplotype.split("/")
    key = frozenset({a: 2}.items()) if a == b else frozenset({a: 1, b: 1}.items())
    return table.get(key, (None, None))


def phenotype_of(pharmcat_diplotype: str, table: dict) -> str | None:
    """CPIC phenotype of a diplotype written in PharmCAT's names; None when CPIC lists none."""
    return _function(pharmcat_diplotype, table)[0]


def activity_of(pharmcat_diplotype: str, table: dict) -> str | None:
    """CPIC activity score of a diplotype written in PharmCAT's names (PharmCAT's lookup key)."""
    return _function(pharmcat_diplotype, table)[1]


def canonical(diplotype: str) -> tuple[tuple[str, ...], ...] | None:
    """Notation-free form: each haplotype as its sorted units (suballeles cut), the two sorted.
    `*10+*36/*1` and `*1/*36+*10` are the same call; None when the text is not one diplotype."""
    haps = diplotype.split("/")
    if len(haps) != 2:
        return None
    try:
        return tuple(sorted(tuple(sorted(u.split(".")[0] for u in haplotype_units(h))) for h in haps))
    except ValueError:
        return None


def compare(primary: str, second: str | None, known: set[str], table: dict) -> str:
    """How a second tool's call relates to the first (see AGREEMENT): same | same_activity_score |
    same_phenotype | different | second_no_call | not_compared."""
    if not second:
        return "second_no_call"
    a, b = canonical(primary), canonical(second)
    if a is not None and a == b:
        return "same"
    if not known or not table:
        return "not_compared"  # phenotypes need PharmCAT's CPIC table
    pa, pb = to_pharmcat(primary, known)[0], to_pharmcat(second, known)[0]
    (pha, asa), (phb, asb) = (_function(p, table) if p else (None, None) for p in (pa, pb))
    if pha is None or pha != phb:
        return "different"
    return "same_activity_score" if asa == asb else "same_phenotype"


def stored_call(con, sample_id: str) -> dict[str, Any] | None:
    """The sample's row of `cyp2d6`, or None when the module has not run for it."""
    if TABLE not in db.lake_datasets():
        return None
    cur = con.execute(f"SELECT * FROM {TABLE} WHERE sample = ?", [sample_id])
    row = cur.fetchone()
    if row is None:
        return None
    return dict(zip([d[0] for d in cur.description], row, strict=True))


def outside_call_parts(row: dict[str, Any], known: set[str]) -> tuple[str | None, str | None, str | None]:
    """(PharmCAT diplotype, caveat, None) for a stored call PharmCAT can use, else (None, None, reason).
    Only `called` passes; the translation uses the names of the PharmCAT release that will run."""
    label = f"CYP2D6 from the reads ({row.get('tool')} {row.get('tool_version')})"
    if row["status"] != "called":
        why = f"{label}: {row['status'].replace('_', ' ')}" + (f": {row['reason']}" if row.get("reason") else "")
        return None, None, why
    name, why = to_pharmcat(row["diplotype"], known)
    if name is None:
        return None, None, f"{label} called {row['diplotype']}, but {why}"
    second = {
        "same": f"{row.get('second_tool')} {row.get('second_tool_version')} calls the same diplotype",
        "same_activity_score": f"{row.get('second_tool')} {row.get('second_tool_version')} names it "
                               f"{row.get('second_diplotype')}, which CPIC gives the same activity score",
        "same_phenotype": f"{row.get('second_tool')} {row.get('second_tool_version')} names it "
                          f"{row.get('second_diplotype')}, which CPIC gives the same phenotype but another "
                          "activity score (a recommendation keyed by activity score could differ)",
        "different": f"DISAGREEMENT: {row.get('second_tool')} {row.get('second_tool_version')} calls "
                     f"{row.get('second_diplotype')}, which gives another phenotype; the two methods do not "
                     "agree, so read everything that rests on this call as open until a clinical test",
        "second_no_call": f"{row.get('second_tool')} {row.get('second_tool_version')} gave no call",
    }.get(row.get("agreement") or "", "no second tool was run")  # fmt: skip
    note = (f"inferred from the reads by {row.get('tool')} {row.get('tool_version')} ({row['diplotype']}): copy "
            f"number from read depth, alleles from read counts; short reads cannot phase across the gene; {second}")
    return name, note, None


def pharmcat_outside_calls(con, sample_id: str) -> list:
    """Provider for pgx/outside.py: the stored CYP2D6 call as a PharmCAT outside call (none when this
    module has not run for the sample, so PharmCAT's own "not called" stands)."""
    from ..pgx.outside import OutsideCall
    from ..pgx.pharmcat import find_bundle

    row = stored_call(con, sample_id)
    if row is None:
        return []
    tool = f"{row.get('tool')} {row.get('tool_version')} (genomemo reads cyp2d6)"
    name, note, reason = outside_call_parts(row, pharmcat_names(find_bundle().jar))
    if name is None:
        return [OutsideCall(gene="CYP2D6", tool=tool, reason=reason)]
    return [OutsideCall(gene="CYP2D6", tool=tool, diplotype=name, note=note,
                        doubt=row.get("agreement") == "different")]  # fmt: skip


# --- the command ------------------------------------------------------------------------------

SCHEMA = [
    ("status", "VARCHAR"), ("diplotype", "VARCHAR"), ("candidates", "VARCHAR[]"), ("reason", "VARCHAR"),
    ("copy_number", "INTEGER"), ("copies", "INTEGER[]"), ("structural_alleles", "VARCHAR[]"),
    ("phenotype", "VARCHAR"), ("activity_score", "VARCHAR"), ("pharmcat_diplotype", "VARCHAR"), ("pharmcat_note", "VARCHAR"),
    ("tool", "VARCHAR"), ("tool_version", "VARCHAR"), ("tool_filter", "VARCHAR"), ("flags", "VARCHAR[]"),
    ("coverage_mad", "DOUBLE"), ("median_depth", "DOUBLE"),
    ("total_cn", "INTEGER"), ("total_cn_raw", "DOUBLE"), ("spacer_cn", "INTEGER"), ("spacer_cn_raw", "DOUBLE"),
    ("cnv_group", "VARCHAR"), ("call_info", "VARCHAR"), ("raw_star_alleles", "VARCHAR[]"),
    ("variants_called", "VARCHAR[]"),
    ("second_tool", "VARCHAR"), ("second_tool_version", "VARCHAR"), ("second_diplotype", "VARCHAR"),
    ("second_phenotype", "VARCHAR"), ("second_cnv", "VARCHAR"), ("second_note", "VARCHAR"), ("agreement", "VARCHAR"),
]  # fmt: skip

AGREEMENT = {
    "same": "the second tool calls the same diplotype",
    "same_activity_score": "the second tool names the alleles differently, but CPIC gives both the same "
                           "activity score, by which PharmCAT looks recommendations up",
    "same_phenotype": "the second tool's call has the same CPIC phenotype but another activity score: the call "
                      "is kept, and a recommendation keyed by activity score could differ",
    "different": "the second tool's call gives another phenotype (or one CPIC does not list): the call is "
                 "kept and flagged `second_tool_differs`, and every row that rests on it says so",
    "second_no_call": "the second tool gave no diplotype",
    "not_compared": "no comparison: the first tool gave no single diplotype, or PharmCAT (whose CPIC table "
                    "the phenotype comparison needs) is not installed",
    "not_run": "the second tool is not installed or failed",
}  # fmt: skip


def _shape(status: str, candidates: list[str]) -> dict[str, Any]:
    """copy_number, copies per chromosome and structural alleles of the call."""
    shape: dict[str, Any] = {"copies": None, "copy_number": None, "structural_alleles": []}
    if status in ("called", "low_confidence"):
        try:
            return describe(candidates[0])
        except ValueError:
            return shape
    totals: set[int | None] = set()
    structural: set[str] = set()
    for cand in candidates:
        try:
            units = [u for h in re.split(r"[/_]", cand) for u in haplotype_units(h)]
        except ValueError:
            totals.add(None)
            continue
        totals.add(sum(1 for u in units if u != "*5"))
        structural |= {u for u in units if u in STRUCTURAL}
    shape["copy_number"] = totals.pop() if len(totals) == 1 else None
    shape["structural_alleles"] = sorted(structural, key=lambda u: float(u[1:]))
    return shape


def build_row(parsed: dict[str, Any], version: str, known: set[str] | None, table: dict | None,
              second: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """One `cyp2d6` row from Cyrius's parsed output and, if it ran, the second tool's.

    `second`: {"tool_version", "genotype", "phenotype", "cnv", "note", "failed"}; None when not installed.
    A `called` result whose phenotype the second tool contradicts stays `called` and is flagged."""
    status, candidates, flags, reason = classify(parsed)
    if second is None or second.get("failed"):
        agreement = "not_run"
    elif status not in ("called", "low_confidence"):
        agreement = "not_compared"
    else:
        agreement = compare(candidates[0], second.get("genotype"), known or set(), table or {})
    if status == "called" and agreement == "different":
        flags = [*flags, "second_tool_differs"]
        reason = (f"{TOOL} and {SECOND_TOOL} disagree: {candidates[0]} ({TOOL}) and {second['genotype']} "
                  f"({SECOND_TOOL}) do not give the same phenotype; the call shown is {TOOL}'s")
    pc_name, pc_note, phenotype, activity = None, None, None, None
    if status == "called" and known is not None:
        pc_name, pc_note = to_pharmcat(candidates[0], known)
        phenotype, activity = _function(pc_name, table) if pc_name and table else (None, None)
    elif status != "called":
        pc_note = f"not passed to PharmCAT: {status.replace('_', ' ')}"
    s = second or {}
    return {
        "status": status, "diplotype": " OR ".join(candidates) if candidates else None,
        "candidates": candidates, "reason": reason, **_shape(status, candidates), "phenotype": phenotype,
        "activity_score": activity, "pharmcat_diplotype": pc_name, "pharmcat_note": pc_note,
        "tool": TOOL, "tool_version": version, "tool_filter": parsed.get("filter"), "flags": flags,
        **{k: parsed.get(k) for k in ("coverage_mad", "median_depth", "total_cn", "total_cn_raw", "spacer_cn",
                                     "spacer_cn_raw", "cnv_group", "call_info", "raw_star_alleles",
                                     "variants_called")},
        "second_tool": SECOND_TOOL if second is not None else None, "second_tool_version": s.get("tool_version"),
        "second_diplotype": s.get("genotype"), "second_phenotype": s.get("phenotype"), "second_cnv": s.get("cnv"),
        "second_note": s.get("note"), "agreement": agreement,
    }  # fmt: skip


def write_table(sample_id: str, row: dict[str, Any]) -> Path:
    import duckdb

    out_dir = LAKE / TABLE / f"sample={sample_id}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [row[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return out


def second_opinion(cram: Path, out_dir: Path) -> dict[str, Any] | None:
    """PyPGx's call, or None when it is not installed. A failure is kept as a note, never raised:
    the second opinion can only lower confidence, so its absence must not stop the step."""
    binary = pypgx_bin()
    if binary is None:
        return None
    version = _package_version(binary, "pypgx")
    bundle = pypgx_bundle(version)
    if bundle is None:
        return {"tool_version": version, "genotype": None, "phenotype": None, "cnv": None, "failed": True,
                "note": f"PyPGx {version} found, but not its resource bundle of the same version "
                        "(set PYPGX_BUNDLE)"}  # fmt: skip
    try:
        tsv = run_pypgx(cram, out_dir, binary, bundle)
        return {"tool_version": version, **parse_pypgx(tsv.read_text()),
                "note": sklearn_mismatch((out_dir / "pypgx.log").read_text(errors="replace"))}  # fmt: skip
    except (RuntimeError, ValueError, OSError, subprocess.CalledProcessError, StopIteration) as e:
        return {"tool_version": version, "genotype": None, "phenotype": None, "cnv": None, "failed": True,
                "note": f"PyPGx failed: {str(e)[:300]}"}  # fmt: skip


def build_cyp2d6(sample: Sample, *, threads: int = 1, second: bool = True) -> dict[str, Any]:
    from .callable import alignment_header, check_reference, reference_checksums

    if sample.cram is None:
        raise ValueError(f"{sample.id} has no `cram` in samples.toml: there are no reads to genotype CYP2D6 from.")
    if not sample.cram.exists():
        raise FileNotFoundError(sample.cram)
    binary = cyrius_bin()
    version = _package_version(binary, "cyrius")
    t0 = time.time()
    chroms = check_reference(alignment_header(sample.cram), reference_checksums())
    if "chr22" not in chroms:
        raise RuntimeError("The alignment file has no chr22, where CYP2D6 lies.")

    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    raw = run_cyrius(sample.cram, out_dir / "cyrius", sample.id, threads=threads, binary=binary)
    parsed = parse_cyrius(json.loads(raw.read_text()))
    t1 = time.time()
    other = second_opinion(sample.cram, out_dir / "pypgx") if second else None

    known, table = None, None
    try:
        from ..pgx.pharmcat import find_bundle

        jar = find_bundle().jar
        known, table = pharmcat_names(jar), pharmcat_phenotypes(jar)
    except FileNotFoundError:
        pass  # no PharmCAT yet: the translation happens at `genomemo pgx run`
    row = build_row(parsed, version, known, table, other)
    write_table(sample.id, row)
    summary = {"sample": sample.id, **{k: row[k] for k in (
        "status", "diplotype", "reason", "copy_number", "copies", "structural_alleles", "phenotype",
        "activity_score", "pharmcat_diplotype", "pharmcat_note", "tool", "tool_version", "tool_filter", "flags", "coverage_mad",
        "median_depth", "second_tool", "second_tool_version", "second_diplotype", "second_note", "agreement")},
        "seconds_cyrius": round(t1 - t0), "seconds": round(time.time() - t0)}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"cyp2d6_{sample.id}", TABLE, version=f"{TOOL} {version}", source=sample.cram,
        url="https://github.com/Illumina/Cyrius", n_rows=1,
        details={"tool": TOOL, "tool_version": version, "licence": "PolyForm Strict 1.0.0",
                 "second_tool": row["second_tool"], "second_tool_version": row["second_tool_version"],
                 "rules": {"max_mad": MAX_MAD, "min_depth": MIN_DEPTH}, "status": row["status"],
                 "agreement": row["agreement"], "results_dir": str(out_dir)},
    )  # fmt: skip
    return summary
