"""Maternal and paternal lines: the mitochondrial DNA (mtDNA) haplogroup and the Y-chromosome haplogroup.

What it answers
  Everyone inherits mitochondrial DNA from their mother only, and a man inherits his Y chromosome from his father
  only. Both pass down almost unchanged, so the variants they carry place a person on a family tree of all
  humans; the haplogroup is the branch. It describes ONE line of ancestors (mother's mother's mother..., or
  father's father's father...) out of the thousands a person has, so it says nothing about the rest of their
  ancestry, their ethnicity or their health. Lake table `haplogroups`: one row per sample and line
  (`maternal`, `paternal`); the inputs and the tools' raw output go to data/results/haplogroups/<sample>/.

Tools (the user installs both; genomemo bundles and changes nothing of them)
  maternal  Haplogrep 3 (Schönherr et al. 2023, Nucleic Acids Res, PMID 37070190), MIT licence, run with the Java
            PharmCAT uses (`pgx.pharmcat.java_bin`). Its FASTA import loads a native library built for x86_64 only;
            the module hands it profiles (HSD), which run anywhere.
            Tree MT_TREE: PhyloTree 17 Forensic Update 1.3 (Dür et al. 2021, PMID 34072215; 6,380 haplogroups;
            the tree package is MIT). GRCh38's chrM is the rCRS (NC_012920.1, 16,569 bp; this project's FASTA
            has that length and the rCRS's N at 3107), the coordinates Haplogrep and PhyloTree use, so nothing is
            lifted over. Found as $GENOMEMO_HAPLOGREP (haplogrep3.jar or its folder), then the newest
            data/tools/haplogrep3/*/haplogrep3.jar, then `haplogrep3` on PATH (the jar beside it). The tree must
            be installed beside the jar (`java -jar haplogrep3.jar trees` once; it downloads only the public tree
            packages); a missing tree stops the run instead of being fetched silently.
  paternal  Yleaf 4.1.7 (Ralf et al. 2018, Mol Biol Evol, PMID 29518227), GPL-3.0 in its LICENSE.txt (its setup.py
            metadata says MIT), Python with pandas and numpy. Tree: YFull YTree v14.01 as packaged in Yleaf (YFull
            publishes its tree under CC BY 4.0): 247,547 markers at 183,195 GRCh38 positions, 41,231 branches.
            Yleaf only classifies here: genomemo reads the markers itself and hands Yleaf the states it knows
            (Yleaf's VCF mode with --no-ref-inference), so Yleaf never guesses a state from the reference
            sequence. Found as $GENOMEMO_YLEAF (its checkout), then the newest data/tools/yleaf/*/; it runs
            under $GENOMEMO_YLEAF_PYTHON, else data/tools/yleaf/venv, else python3 on PATH. Its update check (a
            request to GitHub that carries no data) is switched off, and VCF input with --no-ref-inference skips
            its reference-genome download; nothing of it goes online in this mode.
  Not chosen: yhaplo (23andMe; its licence grants use only for non-commercial research meant to be published,
  which personal use is not), pathPhynder (built for low-coverage ancient DNA; needs a reference panel).

Absence is not a result (how each line tells "ancestral" from "not read")
  maternal  The profile handed to Haplogrep carries its range: the callable regions on chrM. A position outside
            them is unknown to Haplogrep, which then neither expects nor misses a variant there.
  paternal  Every marker position gets a state only from evidence:
              reads (default when the sample has a CRAM): the file must be on this project's GRCh38
                (`reads.callable.check_reference`; the markers are GRCh38 positions). A pileup at the marker
                positions (mapping quality >= MIN_MAPQ, base quality >= MIN_BASEQ, no duplicates) reads the base;
                known when at least
                Y_MIN_READS reads (the one-copy depth floor of `genotype.py`) and at least Y_MAJORITY of them agree
                (Yleaf's own base-majority default), and the depth is at most Y_CEILING x the median marker depth
                (the ceiling of `reads/callable.py`: far more reads means reads from similar sequences piled up).
              vcf (no CRAM): `genotype_sites_from`, the project's one genotype path. Known when the call is
                confident (hom/hemi, passing GQ, DP and FILTER) or the position is callable with no record. A
                heterozygous call on chrY (one copy in a man), a filtered call or an unknown site stays unknown.
            The states go to Yleaf; positions with no state are simply absent from what it sees.

Rules (change them here, with a test in tests/test_haplogroups.py)
  statuses  called          a haplogroup, and none of the doubts below.
            low_confidence  a haplogroup is given; `reasons` says what leaves it open.
            no_call         no haplogroup: the evidence does not support one (reasons say why).
            no_data         the data has nothing on this chromosome (no calls and no callable regions on chrM, or
                            on chrY with no reads to look at). GIAB samples, which cover chr1-22, get this.
            not_applicable  paternal line of a sample registered as female.
            sex_unknown     paternal line of a sample whose sex is not registered: chrY is not read.
            not_run         the line's tool is not installed: not assessed, never a negative.
  maternal  profile: PASS calls on chrM with a share of reads (`vaf`) of at least MITO_HOMOPLASMIC (0.95, the
              `genotype.py` rule for "all copies"). A call below MIXED_MIN (0.10) is a minor allele (low-level
              heteroplasmy, or reads from nuclear copies of mtDNA): the position reads as the major, reference
              base. A position with a call from MIXED_MIN up to MITO_HOMOPLASMIC, with two or more alternative
              alleles of at least MIXED_MIN (length variants of one repeat, which DRAGEN reports as several
              alleles), or with a filtered call of at least MIXED_MIN is mixed: it leaves the range and is listed
              in `mixed_positions`. A base change takes its own position with it; an indel its anchor and the
              whole repeat it sits in (`allele_span`), because the same indel can be written anywhere along a
              repeat (normalisation puts it at the left end, PhyloTree often at the right: 302.1C is 309.1C).
              A combined allele that cannot be written in Haplogrep's notation is treated the same way.
            notation: normalised alleles are written the way Haplogrep writes them (73G, 302.1C, 248d) and
              then rewritten with the tree's own alignment rules (its rules.csv: 248d -> 249d, 310.1C -> 315.1C,
              ...), which Haplogrep applies to FASTA input only. Without them a left-aligned deletion such as
              248d misses the tree's 249d.
            mixed positions are tested, not trusted: a second profile reads each of them by its majority base
              (the reference when no allele has half the reads) and goes through Haplogrep in the same run. Same
              haplogroup: no doubt (a note says so). A branch below the call: the call stands and the deeper
              branch goes to `deeper_branch` as a hint. Anything else: low_confidence.
            called needs: quality (Haplogrep's Kulczynski score) >= MT_MIN_QUALITY; every position that defines
              the haplogroup (where it differs from the rCRS, hotspots aside) readable; the mixed positions
              passing the test above; at most MAX_MIXED positions whose reads split between two bases (more
              suggests two mtDNA sequences in one sample: contamination, or many reads from nuclear copies;
              filtered calls and length variants in repeats, common in everyone, are not counted); at most
              MT_MAX_GAPS gaps in the callable chrM (from a CRAM a gap marks a base in the reads the VCF does not
              report: single people had 1 to 5, a 1:1 mixture of two people about 40, because a VCF caller often
              writes nothing where two sequences disagree; the gaps are counted only when the chrM regions come
              from the reads or their source is not recorded, `ingest.sample.callable_origin`: in regions read
              from a gVCF a gap is a place the caller was unsure of, and one single person's DRAGEN gVCF had 40,
              so there this check is not made); the best other hit not on another branch within
              MT_AMBIGUOUS of the quality; at least one variant (a profile identical to the rCRS fits only the
              rCRS's own branch, H2a2a1; more often the caller skipped chrM).
            shares: where several alleles share a position, each one's share is computed from the allele depths
              over all of them (`vaf` of a split multi-allelic record overstates it).
            no_call: quality below MT_NO_CALL_QUALITY; less than MT_MIN_RANGE of chrM readable; chrM calls but
              no callable region on chrM (absence could not be read); a callable chrM with no chrM call at all
              (the caller skipped chrM).
  paternal  Yleaf's prediction (its default minimum quality 0.95): the most specific branch whose own markers
            are at least 95% derived and whose backbone (QC-1) and path within the main group (QC-3) agree.
            depth: evidence is counted by position (two marker names at one position are one observation), and
              positions shared by markers of two or more branches (recurrent mutations) are left out. The
              reported branch is the deepest one on Yleaf's path with at least Y_MIN_BRANCH_MARKERS derived
              positions at or below it: one misread base, or one wrong entry in the marker list, cannot add a
              level. When Yleaf goes further, its branch is kept in `deeper_branch` and `notes` says on how many
              positions it rests; it is a hint, not the call. `depth` counts the steps from the root of the tree
              to the reported branch, `subclades_below` the branches the tree has right below it (0: the end of
              the tree), `excluded_subclades` those of them whose markers read ancestral.
            called needs: at least Y_MIN_KNOWN of the marker positions with a state; at most Y_MAX_MIXED_SHARE of
              the covered positions mixed (reads split between two bases: two men's DNA; single men showed 0.02%
              to 0.08%, a 9:1 mixture 0.16%); at most Y_MAX_PATH_CONFLICT of the positions on the path read as
              ancestral. From a VCF a mixture is invisible (it holds one allele per position): only the reads
              input can flag it.
            no_call: Yleaf finds no branch; fewer than Y_NO_CALL_KNOWN of the positions have a state; fewer
              than Y_MIN_BRANCH_MARKERS derived positions on the whole path; almost no reads on chrY at the
              markers (reads input); chrY calls but no callable chrY region, or a callable chrY with no chrY
              call at all (vcf input: the caller skipped chrY; every man differs from the reference chrY).
  names     maternal: `haplogroup` is PhyloTree's name (H2a2a1 style, the rCRS's own branch; a trailing *
            means "this branch, none of its named sub-branches"), `clade` its leading letters (H, HV, L3);
            PhyloTree has no marker-style names.
            paternal: YFull names most branches by one of their defining markers ("R-L21" style), so
            `haplogroup` and `marker_form` are the same string; a backbone branch ("E", "R1b") gets one of its
            derived markers in `marker_form` ("R1b-M343": an M marker first, then P, then L, then the shortest).
            Long ISOGG-style names (R1b1a1b...) are not given: ISOGG stopped updating its tree in 2020 and those
            names change between trees. `clade` is the deepest named backbone group on the path (E, C, R1b).
            `path` runs from the root to the call. Tool, tool version and tree version are in every row.

Not covered: contamination checks beyond the mixed-position counts, Y copy-number changes (AZF deletions),
Y-STR haplotypes. Heteroplasmy as a finding, mtDNA disease variants and MT-RNR1 for PharmCAT are not part of a
haplogroup: they are in mito.py (`genomemo mito run`). A haplogroup is not a
place of origin: the tree records lineages, not where a person's family lived.

Validation (2026-12; tables per person in data/results/haplogroups_validation/, counts only here)
  people    83 of 17 1000 Genomes populations, 47 of them East Asian (CHS 22, KHV 16, CHB, JPT, CDX 3 each), 12
            African, 12 American, 6 European, 6 South Asian; 53 men; 26 mother-child and 22 father-son pairs, the
            development sample's trio first. Slices of chrY, chrM and 5 Mb of chr20 from the public DRAGEN 4.2.7
            CRAMs and VCFs, callable regions from `genomemo reads callable`, ingested like a real sample. The
            paternal line was read from the reads (the default) and again from the VCF.
  published calls (other callers on other sequencing data, not laboratory truth)
            maternal: Haplogrep 3 with the same tree on the 1000 Genomes phase 3 mtDNA sequences (built from
              low-coverage and exome reads, heteroplasmy removed): of 58 people with such a sequence, 56 same
              haplogroup, 2 one or more branches deeper here, none on another branch.
            paternal: Poznik et al. 2016 (PMID 27111036), their most derived marker located by name in YFull: of
              31 men, 27 on the same path (1 same branch, 26 deeper here), none on another branch, 4 not comparable
              (their marker is not in Yleaf's list). Their tree is from 2016, so depth beyond it is not checked.
  families  mother-child mtDNA 26 of 26 same haplogroup and same status (BWA-MEM arm 3 of 3). Father-son: Yleaf's
            deepest branch 22 of 22 same; the reported branch (two-position rule) 21 same, 1 one level apart on the
            same path (BWA-MEM arm: 3 deepest same, reported 2 same, 1 apart).
  two inputs  18 people (15 men) also from the NYGC BWA-MEM CRAMs (their VCF is a bcftools stand-in, chrM and chrY
            called haploid): mtDNA 18 of 18 same haplogroup and status; Y deepest branch 15 of 15 same, reported 14
            same and 1 one level apart. Reads against VCF for the Y, same person and alignment (68 runs): reported
            61 same, 7 apart on the same path; deepest 67 same, 1 apart.
  statuses  DRAGEN: maternal 75 called, 8 low_confidence (4 fit the tree poorly: lineages with many variants
            PhyloTree lacks; 2 another branch fits as well; 2 a defining position not readable); paternal 53 of 53
            called. BWA-MEM: maternal 16 called, 2 low_confidence; paternal 15 of 15 called. 33 of 53 men have a
            deepest Yleaf branch resting on one position; they are reported one (31) or three (2) levels up.
            Reported Y depth 14 to 45 steps (median 28); 81% or more of the marker positions had a state.
  controls  a woman's slice registered as male: paternal no_call (0.1% of the marker positions readable), from
            the reads and from the VCF. Two men mixed 1:1 and about 9:1: paternal low_confidence from the reads
            (0.34% and 0.16% of covered positions split, single men 0.02% to 0.08%, n = 68), but called from the
            VCF, which hides split reads. Two mtDNAs mixed 1:1 and about 85:15, and the chrM of the two male
            mixtures: 4 of 4 low_confidence (chrM gaps 38 and 44 at 1:1, single people 1 to 5, n = 101; 30 and 35
            split positions at 85:15 and 9:1). Y_MAX_MIXED_SHARE and MT_MAX_GAPS were set from these few controls.
  not checked: laboratory (Sanger) truth; depth beyond the 2016 Y tree; a real GATK or DeepVariant VCF (the
            BWA-MEM arm's VCF is bcftools); chrM called diploid; low-coverage genomes; a mixture of two men of
            closely related lines (fewer positions differ, so fewer split).
  cost      maternal 0.8 s (median); paternal from the reads 15.3 s (median, at most 20.5 s), from the VCF 12.9 s;
            peak memory about 0.5 GB for genomemo (GRCh38 chrY and the marker list) plus at most 0.35 GB for Yleaf
            or Java. The slices hold every chrY and chrM read, so this is the cost on a whole genome: on the
            development sample's full 30x CRAM, 0.8 s and 15.9 s. Apple Silicon, three samples at a time.
"""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import time
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path
from typing import Any

from .. import db, staging
from ..config import DATA, LAKE, REF_FASTA, Sample, sample_sex
from ..genotype import MIN_DP_HAPLOID, MITO_HOMOPLASMIC

TABLE = "haplogroups"
RESULTS = DATA / "results" / "haplogroups"
LINES = ("maternal", "paternal")

STATUSES = {
    "called": "a haplogroup, and the data leaves no doubt the rules look for",
    "low_confidence": "a haplogroup is given, but something leaves it open (see reasons)",
    "no_call": "no haplogroup: the evidence does not support one",
    "no_data": "the data has nothing on this chromosome (chrM or chrY)",
    "not_applicable": "paternal line of a woman: there is no Y chromosome",
    "sex_unknown": "paternal line of a sample whose sex is not registered",
    "not_run": "the tool for this line is not installed: not assessed (never a negative)",
}

# --- maternal line: rules ------------------------------------------------------------------------
MT_TOOL = "Haplogrep 3"
MT_TOOL_URL = "https://github.com/genepi/haplogrep3"
HAPLOGREP_TOOLS = DATA / "tools" / "haplogrep3"
ENV_HAPLOGREP = "GENOMEMO_HAPLOGREP"
MT_TREE = "phylotree-fu-rcrs@1.3"
MT_LENGTH = 16_569
MIXED_MIN = 0.10
MAX_MIXED = 3
MT_MAX_GAPS = 10
MT_MIN_QUALITY = 0.90
MT_NO_CALL_QUALITY = 0.70
MT_AMBIGUOUS = 0.01
MAJORITY_SUFFIX = "__majority"
MT_MIN_RANGE = 0.50

HAPLOGREP_HINT = (
    "Haplogrep 3 not found. Install a release into data/tools/ (it runs on the Java PharmCAT uses):\n"
    "  mkdir -p data/tools/haplogrep3/3.3.2 && curl -L https://github.com/genepi/haplogrep3/releases/download/"
    "v3.3.2/haplogrep3-3.3.2-linux.tar.gz | tar xz -C data/tools/haplogrep3/3.3.2\n"
    "  (cd data/tools/haplogrep3/3.3.2 && java -jar haplogrep3.jar trees)   # installs the public trees once\n"
    f"or point {ENV_HAPLOGREP} at haplogrep3.jar. The jar runs on any system; the 'linux' archive only adds a "
    "shell launcher. Licence: MIT."
)

# --- paternal line: rules ------------------------------------------------------------------------
Y_TOOL = "Yleaf"
Y_TOOL_URL = "https://github.com/genid/Yleaf"
YLEAF_TOOLS = DATA / "tools" / "yleaf"
ENV_YLEAF = "GENOMEMO_YLEAF"
ENV_YLEAF_PYTHON = "GENOMEMO_YLEAF_PYTHON"
Y_TREE = "yfull"
MIN_MAPQ = 20  # as reads/callable.py
MIN_BASEQ = 20
Y_MIN_READS = MIN_DP_HAPLOID
Y_MAJORITY = 0.90
Y_CEILING = 2.0
Y_MIN_KNOWN = 0.50
Y_NO_CALL_KNOWN = 0.02
Y_MAX_MIXED_SHARE = 0.0012
Y_MAX_PATH_CONFLICT = 0.02
Y_MIN_BRANCH_MARKERS = 2
YLEAF_MIN_QC = 0.95
Y_LENGTH = 57_227_415
YLEAF_HINT = (
    "Yleaf not found. Install the v4.1.7 release into data/tools/ with its own environment:\n"
    "  git clone --depth 1 --branch v4.1.7 https://github.com/genid/Yleaf data/tools/yleaf/v4.1.7\n"
    "  uv venv --python 3.13 data/tools/yleaf/venv\n"
    "  uv pip install --python data/tools/yleaf/venv/bin/python numpy pandas networkx\n"
    f"or point {ENV_YLEAF} at a Yleaf checkout (and {ENV_YLEAF_PYTHON} at a Python that imports pandas and "
    "numpy). Licence: GPL-3.0."
)

NOT_COVERED = (
    "heteroplasmy and mitochondrial disease variants (a separate analysis: genomemo mito run)",
    "Y-chromosome deletions and other copy-number changes",
    "Y-STR haplotypes, which genealogy companies compare",
)


# --- small helpers -------------------------------------------------------------------------------


def _version_key(name: str) -> tuple:
    return tuple(int(x) if x.isdigit() else -1 for x in re.split(r"[.\-_]", name.lstrip("v")))


def _licence_of(folder: Path) -> str:
    for name in ("LICENSE", "LICENSE.txt", "LICENSE.md"):
        path = folder / name
        if path.is_file():
            head = path.read_text(errors="replace")[:3000]
            if "GNU GENERAL PUBLIC LICENSE" in head and "Version 3" in head:
                return "GPL-3.0"
            if "MIT License" in head or "Permission is hereby granted, free of charge" in head:
                return "MIT"
            return f"see {name}"
    return "unknown (no LICENSE file beside the tool)"


def _local_env(tmp: Path | None = None) -> dict[str, str]:
    """htslib finds a contig missing from this project's FASTA only in a local cache, never online. Temporary
    files of the tools stay under data/."""
    local = str(DATA / "tmp" / "htslib_ref_cache" / "%2s" / "%2s" / "%s")
    env = {**os.environ, "REF_PATH": local, "REF_CACHE": local}
    env.pop("VIRTUAL_ENV", None)
    if tmp is not None:
        tmp.mkdir(parents=True, exist_ok=True)
        env.update(TMPDIR=str(tmp), TMP=str(tmp), TEMP=str(tmp))
    return env


# --- finding the tools ---------------------------------------------------------------------------


def find_haplogrep() -> Path:
    """haplogrep3.jar: $GENOMEMO_HAPLOGREP (the jar or its folder), the newest data/tools/haplogrep3/*/, or the jar
    beside `haplogrep3` on PATH."""
    env = os.environ.get(ENV_HAPLOGREP)
    if env:
        p = Path(env)
        jar = p / "haplogrep3.jar" if p.is_dir() else p
        if not jar.is_file():
            raise RuntimeError(f"{ENV_HAPLOGREP} points at {env}, which holds no haplogrep3.jar.\n{HAPLOGREP_HINT}")
        return jar.resolve()
    jars = sorted(HAPLOGREP_TOOLS.glob("*/haplogrep3.jar"), key=lambda p: _version_key(p.parent.name), reverse=True)
    if jars:
        return jars[0].resolve()
    found = shutil.which("haplogrep3")
    if found and (Path(found).resolve().parent / "haplogrep3.jar").is_file():
        return Path(found).resolve().parent / "haplogrep3.jar"
    raise RuntimeError(HAPLOGREP_HINT)


def haplogrep_version(jar: Path) -> str:
    m = re.search(r"(\d+\.\d+(?:\.\d+)?)$", jar.parent.name)
    if m:
        return m.group(1)
    java = _java()
    proc = subprocess.run([java, "-jar", str(jar), "classify"], capture_output=True, text=True, check=False)
    m = re.search(r"Haplogrep 3 (\d+\.\d+(?:\.\d+)?)", proc.stdout + proc.stderr)
    return m.group(1) if m else "unknown"


def _java() -> str:
    from ..pgx.pharmcat import java_bin

    return java_bin()


@dataclass(frozen=True)
class MtTree:
    id: str
    version: str
    name: str
    folder: Path

    @property
    def label(self) -> str:
        return f"{self.name} {self.version} ({self.id}@{self.version})"


def mt_tree(jar: Path, tree: str = MT_TREE) -> MtTree:
    """The installed tree package beside the jar (trees/<id>/<version>/tree.yaml)."""
    tid, _, version = tree.partition("@")
    folder = jar.parent / "trees" / tid / version
    meta = folder / "tree.yaml"
    if not meta.is_file():
        raise RuntimeError(f"The Haplogrep tree {tree} is not installed beside {jar.name} (no {meta}). Install it "
                           f"once with `java -jar {jar} trees` (public tree packages only).\n{HAPLOGREP_HINT}")
    text = meta.read_text(errors="replace")
    name = re.search(r"^name:\s*(.+)$", text, re.MULTILINE)
    return MtTree(tid, version, name.group(1).strip() if name else tid, folder)


def find_yleaf() -> Path:
    """The Yleaf checkout (the folder holding yleaf/Yleaf.py): $GENOMEMO_YLEAF or the newest data/tools/yleaf/*/."""
    env = os.environ.get(ENV_YLEAF)
    if env:
        root = Path(env)
        if root.name == "Yleaf.py":
            root = root.parent.parent
        elif (root / "Yleaf.py").is_file():
            root = root.parent
        if not (root / "yleaf" / "Yleaf.py").is_file():
            raise RuntimeError(f"{ENV_YLEAF} points at {env}, which holds no yleaf/Yleaf.py.\n{YLEAF_HINT}")
        return root.resolve()
    roots = sorted((p.parent.parent for p in YLEAF_TOOLS.glob("*/yleaf/Yleaf.py")),
                   key=lambda p: _version_key(p.name), reverse=True)  # fmt: skip
    if roots:
        return roots[0].resolve()
    raise RuntimeError(YLEAF_HINT)


def find_yleaf_python(root: Path) -> Path:
    env = os.environ.get(ENV_YLEAF_PYTHON)
    candidates = [Path(env)] if env else []
    candidates += [root / "venv" / "bin" / "python", root.parent / "venv" / "bin" / "python"]
    for cand in candidates:
        if cand.is_file():
            return cand
    if env:
        raise RuntimeError(f"{ENV_YLEAF_PYTHON} points at {env}, which does not exist.\n{YLEAF_HINT}")
    found = shutil.which("python3")
    if not found:
        raise RuntimeError(YLEAF_HINT)
    return Path(found)


def check_yleaf_python(python: Path) -> None:
    proc = subprocess.run([str(python), "-I", "-c", "import pandas, numpy"], capture_output=True, text=True,
                          check=False)  # fmt: skip
    if proc.returncode != 0:
        last = proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else "unknown error"
        raise RuntimeError(f"{python} cannot import pandas and numpy ({last}).\n{YLEAF_HINT}")


def yleaf_version(root: Path) -> str:
    m = re.search(r"__version__\s*=\s*['\"]([^'\"]+)", (root / "yleaf" / "__init__.py").read_text())
    return m.group(1) if m else "unknown"


def yleaf_tree_version(root: Path) -> str:
    """The YFull release Yleaf packages, from its own help text ("yfull (YFull v14.01)")."""
    m = re.search(r"yfull \(YFull (v[\d.]+)\)", (root / "yleaf" / "Yleaf.py").read_text(errors="replace"))
    return f"YFull YTree {m.group(1)}" if m else "YFull YTree (version not stated by Yleaf)"


# --- maternal line: from calls to a Haplogrep profile ---------------------------------------------


@dataclass(frozen=True)
class MtCall:
    pos: int
    ref: str
    alt: str
    vaf: float | None
    filter: str | None
    zygosity: str | None = None
    ad_ref: int | None = None
    ad_alt: int | None = None

    @property
    def share(self) -> float | None:
        """Share of reads with the variant; without one, a homozygous or haploid call counts as all reads."""
        if self.vaf is not None:
            return float(self.vaf)
        if self.zygosity in ("hom", "hemi"):
            return 1.0
        return None

    @property
    def passed(self) -> bool:
        return (self.filter or "PASS") == "PASS"


def haplogrep_notation(pos: int, ref: str, alt: str) -> list[str] | None:
    """Normalised VCF alleles -> Haplogrep's notation (73G, 302.1C, 248d 249d); None for a combined allele."""
    ref, alt = ref.upper(), alt.upper()
    if len(ref) == len(alt):
        return [f"{pos + i}{b}" for i, (a, b) in enumerate(zip(ref, alt)) if a != b] or None
    if len(alt) > len(ref) and alt.startswith(ref):
        return [f"{pos + len(ref) - 1}.1{alt[len(ref):]}"]
    if len(ref) > len(alt) and ref.startswith(alt):
        return [f"{p}d" for p in range(pos + len(alt), pos + len(ref))]
    return None


def read_rules(path: Path) -> list[tuple[tuple[str, ...], tuple[str, ...]]]:
    """The tree's alignment rules (rules.csv: "error,expected", each a space-separated list of polys)."""
    out = []
    if not path.is_file():
        return out
    with open(path) as f:
        for i, line in enumerate(f):
            if i == 0 and line.lower().startswith("error"):
                continue
            if "," not in line:
                continue
            err, exp = line.rstrip("\n").split(",", 1)
            e, x = tuple(err.split()), tuple(exp.split())
            if e:
                out.append((e, x))
    return out


def apply_rules(polys: list[str], rules: list[tuple[tuple[str, ...], tuple[str, ...]]]) -> list[str]:
    """Rewrite polys into the tree's notation: each rule whose error polys are all present replaces them, once,
    in file order."""
    cur = list(dict.fromkeys(polys))
    for err, exp in rules:
        if all(e in cur for e in err):
            cur = [p for p in cur if p not in err] + [x for x in exp if x not in cur]
    return sorted(cur, key=lambda p: (poly_position(p), p))


def poly_position(poly: str) -> int:
    m = re.match(r"(\d+)", poly)
    return int(m.group(1)) if m else 0


def _merge(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def subtract(intervals: list[tuple[int, int]], cuts: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Closed 1-based intervals minus closed cuts."""
    out = []
    cuts = _merge(cuts)
    for a, b in _merge(intervals):
        pos = a
        for c, d in cuts:
            if d < pos or c > b:
                continue
            if c > pos:
                out.append((pos, c - 1))
            pos = max(pos, d + 1)
        if pos <= b:
            out.append((pos, b))
    return out


def range_string(intervals: list[tuple[int, int]]) -> str:
    return "".join(f"{a};" if a == b else f"{a}-{b};" for a, b in intervals)


def range_bp(intervals: list[tuple[int, int]]) -> int:
    return sum(b - a + 1 for a, b in intervals)


def in_range(pos: int, intervals: list[tuple[int, int]]) -> bool:
    return any(a <= pos <= b for a, b in intervals)


@dataclass
class MtProfile:
    polys: list[str]
    range: list[tuple[int, int]]
    mixed: list[str] = field(default_factory=list)  # "pos ref>alt share" of each mixed call
    mixed_positions: list[int] = field(default_factory=list)
    mixed_points: list[int] = field(default_factory=list)  # mixed positions with base changes only (no indel)
    spans: list[tuple[int, int]] = field(default_factory=list)  # the stretches the mixed calls took out
    minor: int = 0  # calls below MIXED_MIN, read as the reference base
    unwritable: list[str] = field(default_factory=list)
    majority: list[str] = field(default_factory=list)  # the profile with each mixed position read by its majority
    majority_range: list[tuple[int, int]] = field(default_factory=list)
    gaps: int = 0  # holes inside the callable regions of chrM
    gaps_tell: bool = True  # whether many gaps point to two sequences: only in regions made from the reads


def allele_span(pos: int, ref: str, alt: str, refseq: str) -> tuple[int, int]:
    """The reference positions an allele's notation can fall on: a base change its own bases; an indel its anchor and
    the whole repeat it sits in, because the same indel can be written anywhere along a repeat (normalisation puts it
    at the left end, PhyloTree often at the right: 302.1C is written 309.1C)."""
    ref, alt = ref.upper(), alt.upper()
    if len(ref) == len(alt):
        return (pos, pos + len(ref) - 1)
    if alt.startswith(ref) or ref.startswith(alt):
        unit = (alt if len(alt) > len(ref) else ref)[min(len(ref), len(alt)):]  # the inserted or deleted bases
        end = j = pos + len(ref) - 1
        while j < len(refseq) and refseq[j] == unit[(j - pos - len(ref) + 1) % len(unit)]:
            j += 1
            end = j
        return (pos, end)
    return (pos, pos + max(len(ref), len(alt)) - 1)


def shares_at_position(group: list[MtCall]) -> list[MtCall]:
    """Where several alternative alleles share a position, each one's share of all reads there. The lake's `vaf`
    of a split multi-allelic record is alt / (ref + that alt), which overstates it (three lengths of one repeat can
    each show 97%)."""
    if len(group) < 2 or any(c.ad_ref is None or c.ad_alt is None for c in group):
        return group
    total = group[0].ad_ref + sum(c.ad_alt for c in group)  # type: ignore[operator]
    if total <= 0:
        return group
    return [replace(c, vaf=c.ad_alt / total) for c in group]  # type: ignore[operator]


def mt_profile(calls: list[MtCall], callable_intervals: list[tuple[int, int]], refseq: str,
               rules: list[tuple[tuple[str, ...], tuple[str, ...]]] | None = None) -> MtProfile:  # fmt: skip
    """The Haplogrep profile of one sample: its homoplasmic variants and the range they were read in. refseq is the
    rCRS (chrM of the reference). See the module rules (maternal: profile)."""
    by_pos: dict[int, list[MtCall]] = {}
    for c in calls:
        by_pos.setdefault(c.pos, []).append(c)
    by_pos = {pos: shares_at_position(group) for pos, group in by_pos.items()}
    polys: list[str] = []
    major: list[str] = []
    cuts: list[tuple[int, int]] = []
    prof = MtProfile(polys=[], range=[])
    for pos in sorted(by_pos):
        group = by_pos[pos]
        big = [c for c in group if c.share is None or c.share >= MIXED_MIN]
        prof.minor += len(group) - len(big)
        if not big:
            continue
        clean = [c for c in big if c.passed and c.share is not None and c.share >= MITO_HOMOPLASMIC]
        if len(big) == 1 and clean:
            c = clean[0]
            note = haplogrep_notation(c.pos, c.ref, c.alt)
            if note is None:
                prof.unwritable.append(f"{c.pos} {c.ref}>{c.alt}")
                cuts.append(allele_span(c.pos, c.ref, c.alt, refseq))
            else:
                polys.extend(note)
            continue
        for c in big:
            share = "unknown share" if c.share is None else f"{c.share:.0%}"
            why = "" if c.passed else f", FILTER {c.filter}"
            prof.mixed.append(f"{c.pos} {c.ref}>{c.alt} {share}{why}")
            prof.spans.append(allele_span(c.pos, c.ref, c.alt, refseq))
        prof.mixed_positions.append(pos)
        split = len(big) > 1 or any(c.share is not None and c.share < MITO_HOMOPLASMIC for c in big)
        if split and all(len(c.ref) == len(c.alt) for c in big):
            prof.mixed_points.append(pos)
        top = max(big, key=lambda c: c.share or 0.0)
        if (top.share or 0.0) >= 0.5:  # the majority of reads carry this allele; otherwise the reference base
            note = haplogrep_notation(top.pos, top.ref, top.alt)
            if note is None:
                cuts.append(allele_span(top.pos, top.ref, top.alt, refseq))
            else:
                major.extend(note)
    callable_range = [(max(1, a), min(MT_LENGTH, b)) for a, b in callable_intervals if b >= 1 and a <= MT_LENGTH]
    prof.gaps = max(0, len(_merge(callable_range)) - 1)
    prof.range = subtract(callable_range, cuts + prof.spans)
    prof.polys = apply_rules([p for p in polys if in_range(poly_position(p), prof.range)], rules or [])
    if prof.mixed_positions:
        prof.majority_range = subtract(callable_range, cuts)
        prof.majority = apply_rules([p for p in polys + major if in_range(poly_position(p), prof.majority_range)],
                                    rules or [])  # fmt: skip
    return prof


@lru_cache(maxsize=1)
def chrm_sequence(fasta: Path = REF_FASTA) -> str:
    """chrM of this project's FASTA, upper case: the rCRS (16,569 bases, N at 3107)."""
    from ..vcftools import require

    require("samtools")
    proc = subprocess.run(["samtools", "faidx", str(fasta), "chrM"], capture_output=True, text=True, check=True)
    seq = "".join(proc.stdout.splitlines()[1:]).upper()
    if len(seq) != MT_LENGTH:
        raise RuntimeError(f"chrM of {fasta.name} has {len(seq):,} bases, not the rCRS's {MT_LENGTH:,}")
    return seq


def hsd_line(sample_id: str, prof: MtProfile) -> str:
    return "\t".join([sample_id, range_string(prof.range), "?", *prof.polys]) + "\n"


# --- maternal line: the tree and Haplogrep -------------------------------------------------------


@dataclass
class PhyloTree:
    """PhyloTree as Haplogrep ships it (rooted at the rCRS, H2a2a1) and re-rooted at mt-MRCA for paths."""

    xml_parent: dict[str, str | None]
    polys: dict[str, list[str]]  # the polys on the edge to the XML parent
    parent: dict[str, str | None]  # evolutionary parent (rooted at mt-MRCA)
    children: dict[str, list[str]]
    hotspots: frozenset[str] = frozenset()

    def path(self, node: str) -> list[str]:
        out = [node]
        while self.parent.get(out[-1]):
            out.append(self.parent[out[-1]])  # type: ignore[arg-type]
        return out[::-1]

    def expected(self, node: str) -> list[str]:
        """Polys on the XML path from the rCRS to the node: where the haplogroup differs from the rCRS (with
        back-mutations, which carry a "!", kept as written)."""
        out = []
        while node and self.xml_parent.get(node) is not None:
            out.extend(self.polys.get(node, []))
            node = self.xml_parent[node]  # type: ignore[assignment]
        return out

    def own(self, node: str) -> list[str]:
        """Polys on the edge between the node and its evolutionary parent."""
        par = self.parent.get(node)
        if par is None:
            return []
        if self.xml_parent.get(node) == par:
            return list(self.polys.get(node, []))
        return list(self.polys.get(par, []))

    def related(self, a: str, b: str) -> str:
        """'same', 'ancestor' (a is an ancestor of b), 'descendant' (a below b) or 'other'."""
        if a == b:
            return "same"
        if a in self.path(b):
            return "ancestor"
        if b in self.path(a):
            return "descendant"
        return "other"


def load_phylotree(folder: Path) -> PhyloTree:
    root = ET.parse(folder / "tree.xml").getroot()
    xml_parent: dict[str, str | None] = {}
    polys: dict[str, list[str]] = {}

    def walk(elem: ET.Element, par: str | None) -> None:
        for h in elem.findall("haplogroup"):
            name = h.get("name") or ""
            xml_parent[name] = par
            polys[name] = [p.text.strip() for p in h.findall("details/poly") if p.text and p.text.strip()]
            walk(h, name)

    walk(root, None)
    adj: dict[str, list[str]] = {n: [] for n in xml_parent}
    for n, p in xml_parent.items():
        if p is not None:
            adj[n].append(p)
            adj[p].append(n)
    start = "mt-MRCA" if "mt-MRCA" in adj else next(n for n, p in xml_parent.items() if p is None)
    parent: dict[str, str | None] = {start: None}
    children: dict[str, list[str]] = {n: [] for n in adj}
    queue = [start]
    while queue:
        n = queue.pop()
        for m in adj[n]:
            if m not in parent:
                parent[m] = n
                children[n].append(m)
                queue.append(m)
    hot: set[str] = set()
    meta = folder / "tree.yaml"
    if meta.is_file():
        text = meta.read_text(errors="replace")
        block = re.search(r"^hotspots:\s*\n((?:\s+-\s*.+\n)+)", text, re.MULTILINE)
        if block:
            hot = {x.strip().strip('"') for x in re.findall(r"-\s*(.+)", block.group(1))}
    return PhyloTree(xml_parent, polys, parent, children, frozenset(hot))


def run_haplogrep(jar: Path, hsd: Path, out: Path, tree: str = MT_TREE, hits: int = 5) -> Path:
    from ..pgx.pharmcat import JAVA_XMX

    cmd = [_java(), f"-Xmx{JAVA_XMX}", "-jar", str(jar), "classify", "--in", str(hsd), "--tree", tree,
           "--out", str(out), "--extend-report", "--hits", str(hits)]  # fmt: skip
    log = out.with_suffix(".log")
    with open(log, "w") as fh:
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=out.parent,
                              env=_local_env(out.parent / "tmp"), check=False)  # fmt: skip
    if proc.returncode != 0 or not out.exists():
        raise RuntimeError(f"Haplogrep failed (exit {proc.returncode}); see {log}:\n" + log.read_text()[-2000:])
    return out


def parse_haplogrep(path: Path) -> list[dict[str, Any]]:
    """Haplogrep's extended report -> hits, best first."""
    hits = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            def polys(key: str, row: dict = row) -> list[str]:
                return [p for p in (row.get(key) or "").split() if p]

            remaining = re.findall(r"(\S+) \((\w+)\)", row.get("Remaining_Polys") or "")
            hits.append({
                "sample": row.get("SampleID"), "haplogroup": row["Haplogroup"], "rank": int(row.get("Rank") or 0),
                "quality": float(row["Quality"]), "range": row.get("Range", ""),
                "not_found": polys("Not_Found_Polys"), "found": polys("Found_Polys"),
                "remaining": [p for p, _ in remaining],
                "remaining_kinds": [k for _, k in remaining],
                "input": polys("Input_Sample"),
            })  # fmt: skip
    hits.sort(key=lambda h: h["rank"])
    return hits


def _clade_mt(name: str) -> str | None:
    m = re.match(r"L\d|[A-Z]+", name or "")
    return m.group(0) if m else None


def assess_maternal(prof: MtProfile, hits: list[dict[str, Any]], tree: PhyloTree,
                    majority_hits: list[dict[str, Any]] | None = None) -> dict[str, Any]:  # fmt: skip
    """The maternal row's call fields from the profile and Haplogrep's hits (and its hits for the profile with the
    mixed positions read by their majority base). See the module rules."""
    row = empty_row("maternal")
    row.update(markers_total=MT_LENGTH, markers_known=range_bp(prof.range), markers_used=len(prof.polys),
               mixed_positions=list(prof.mixed))  # fmt: skip
    reasons: list[str] = row["reasons"]
    if range_bp(prof.range) < MT_MIN_RANGE * MT_LENGTH:
        reasons.append(f"only {range_bp(prof.range):,} of {MT_LENGTH:,} chrM positions could be read (callable "
                       f"and not mixed); at least {MT_MIN_RANGE:.0%} are needed")  # fmt: skip
        row["status"] = "no_call"
        return row
    if not hits:
        reasons.append("Haplogrep returned no haplogroup")
        row["status"] = "no_call"
        return row
    best = hits[0]
    hg, q = best["haplogroup"], best["quality"]
    row["quality"] = q
    if q < MT_NO_CALL_QUALITY:
        reasons.append(f"the best haplogroup ({hg}) fits poorly: quality {q:.2f}, below {MT_NO_CALL_QUALITY:.2f}")
        row["status"] = "no_call"
        return row
    known = hg in tree.parent
    path = tree.path(hg) if known else [hg]
    expected = [p for p in tree.expected(hg) if p not in tree.hotspots] if known else []
    in_mixed = [p for p in expected if in_range(poly_position(p), prof.spans)]
    unread = sorted({p.rstrip("!") for p in expected if not in_range(poly_position(p), prof.range)
                     and p not in in_mixed}, key=lambda p: (poly_position(p), p))  # fmt: skip
    remaining = [p for p, k in zip(best["remaining"], best["remaining_kinds"]) if k != "hotspot"]
    row.update(
        haplogroup=hg, clade=_clade_mt(hg), path=path, depth=len(path) - 1,
        defining_markers=[p for p in tree.own(hg) if p in best["found"]] if known else [],
        path_support=len(best["found"]), path_conflicts=len(best["not_found"]),
        conflict_markers=list(best["not_found"]), unread_defining=unread, extra_variants=len(remaining),
        subclades_below=len(tree.children.get(hg, [])),
    )  # fmt: skip
    if q < MT_MIN_QUALITY:
        reasons.append(f"the fit is not close: quality {q:.2f}, below {MT_MIN_QUALITY:.2f} ("
                       f"{len(best['not_found'])} expected variants missing, {len(remaining)} "
                       "unexplained)")  # fmt: skip
    if unread:
        reasons.append(f"{len(unread)} of the positions that define {hg} could not be read: "
                       + ", ".join(unread[:8]) + ("..." if len(unread) > 8 else ""))  # fmt: skip
    if prof.mixed_positions:
        alt = majority_hits[0]["haplogroup"] if majority_hits else None
        rel = tree.related(hg, alt) if alt and known and alt in tree.parent else None
        mixed_txt = ", ".join(str(p) for p in prof.mixed_positions[:8])
        if alt == hg:
            if in_mixed:
                row["notes"].append(f"mixed position(s) {mixed_txt} left out; read by their majority base they give "
                                    f"the same haplogroup")  # fmt: skip
        elif rel == "ancestor":  # the majority reading goes deeper: the call stands, the deeper branch is a hint
            row["deeper_branch"] = alt
            row["notes"].append(f"with the mixed position(s) {mixed_txt} read by their majority base the haplogroup "
                                f"would be {alt}, below {hg}; that rests on a position where the reads "
                                "disagree")  # fmt: skip
        else:
            reasons.append(f"mixed position(s) {mixed_txt} (heteroplasmy, or two sequences): read by their majority "
                           f"base they give {alt or 'no haplogroup'} instead of {hg}")  # fmt: skip
    if prof.gaps_tell and prof.gaps > MT_MAX_GAPS:
        reasons.append(f"{prof.gaps} gaps in the callable part of chrM (from a CRAM: places where the reads show a "
                       "base the VCF does not report): possibly DNA of two people, or chrM not fully "
                       "called")  # fmt: skip
    if len(prof.mixed_points) > MAX_MIXED:
        reasons.append(f"{len(prof.mixed_points)} positions with two bases (not counting length changes in "
                       "repeats): possibly DNA of two people, or many reads from nuclear copies of mitochondrial "
                       "DNA")  # fmt: skip
    if not prof.polys:
        reasons.append("no difference from the reference sequence (rCRS) at all: possible only on the rCRS's own "
                       "branch, but more often a sign that chrM was not called")  # fmt: skip
    for other in hits[1:]:
        if q - other["quality"] > MT_AMBIGUOUS:
            break
        if other["haplogroup"] in tree.parent and known and tree.related(hg, other["haplogroup"]) == "other":
            row["second_haplogroup"] = other["haplogroup"]
            row["second_quality"] = other["quality"]
            reasons.append(f"{other['haplogroup']} on another branch fits almost as well (quality "
                           f"{other['quality']:.3f} against {q:.3f})")  # fmt: skip
            break
    if row["second_haplogroup"] is None and len(hits) > 1:
        row["second_haplogroup"], row["second_quality"] = hits[1]["haplogroup"], hits[1]["quality"]
    row["status"] = "low_confidence" if reasons else "called"
    return row


# --- paternal line: markers and their states -----------------------------------------------------


@dataclass(frozen=True)
class Marker:
    name: str
    node: str
    pos: int
    anc: str
    der: str


def load_markers(root: Path) -> list[Marker]:
    """Yleaf's YFull marker list on GRCh38 (data/hg38/new_positions.txt: chr, name, branch, pos, mutation,
    ancestral, derived)."""
    out = []
    with open(root / "yleaf" / "data" / "hg38" / "new_positions.txt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 7 and p[3].isdigit():
                out.append(Marker(p[1], p[2], int(p[3]), p[5].upper(), p[6].upper()))
    return out


@lru_cache(maxsize=1)
def chry_sequence(fasta: Path = REF_FASTA) -> str:
    """GRCh38 chrY of this project's FASTA, upper case (57 Mb)."""
    from ..vcftools import require

    require("samtools")
    proc = subprocess.run(["samtools", "faidx", str(fasta), "chrY"], capture_output=True, text=True, check=True)
    seq = "".join(proc.stdout.splitlines()[1:]).upper()
    if len(seq) != Y_LENGTH:
        raise RuntimeError(f"chrY of {fasta.name} has {len(seq):,} bases, not GRCh38's {Y_LENGTH:,}")
    return seq


def marker_sites(markers: list[Marker], refseq: str) -> dict[int, tuple[str, list[str]]]:
    """Per marker position: (reference base, the marker alleles that differ from it). Positions where no marker
    allele is the reference base are left out (the marker list and the reference disagree)."""
    alleles: dict[int, set[str]] = {}
    for m in markers:
        alleles.setdefault(m.pos, set()).update((m.anc, m.der))
    out = {}
    for pos, al in alleles.items():
        ref = refseq[pos - 1]
        if ref in al:
            out[pos] = (ref, sorted(a for a in al if a != ref))
    return out


def base_from_counts(counts: dict[str, int], ceiling: float | None) -> tuple[str | None, str]:
    """(base, why): the base the reads show at one marker, or None with the reason ('low_depth', 'high_depth',
    'mixed')."""
    depth = sum(counts.values())
    if depth < Y_MIN_READS:
        return None, "low_depth"
    if ceiling is not None and depth > ceiling:
        return None, "high_depth"
    base, n = max(counts.items(), key=lambda kv: (kv[1], kv[0]))
    if n / depth < Y_MAJORITY:
        return None, "mixed"
    return base, "ok"


def pileup_counts(reads: str, positions: list[int], work: Path, fasta: Path = REF_FASTA) -> dict[int, dict[str, int]]:
    """Read counts per base at the marker positions on chrY (bcftools mpileup; see the module rules)."""
    from ..vcftools import require

    require("bcftools")
    work.mkdir(parents=True, exist_ok=True)
    targets = work / "y_targets.tsv"
    targets.write_text("".join(f"chrY\t{p}\n" for p in sorted(set(positions))))
    script = (
        "set -euo pipefail; "
        # --ignore-RG: the file is one person's, whatever sample names its read groups carry; without it a second
        # name becomes a second column whose reads would be lost here.
        f"bcftools mpileup --ignore-RG -f {_q(fasta)} -r chrY -T {_q(targets)} -q {MIN_MAPQ} -Q {MIN_BASEQ} -I -a AD "
        f"-d 10000 -Ou {_q(reads)} 2>{_q(work / 'mpileup.log')} "
        "| bcftools query -f '%POS\\t%REF\\t%ALT\\t[%AD]\\n' -"
    )
    proc = subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=_local_env(work / "tmp"),
                          check=False)  # fmt: skip
    if proc.returncode != 0:
        log = (work / "mpileup.log").read_text()[-1500:] if (work / "mpileup.log").exists() else ""
        raise RuntimeError(f"the chrY pileup failed: {proc.stderr.strip()[-500:]}\n{log}")
    out: dict[int, dict[str, int]] = {}
    for line in proc.stdout.splitlines():
        pos, ref, alts, ad = line.split("\t")
        alleles = [ref.upper(), *alts.upper().split(",")]
        nums = [int(x) if x.isdigit() else 0 for x in ad.split(",")]
        counts = out.setdefault(int(pos), {})
        for a, n in zip(alleles, nums):
            if len(a) == 1 and a in "ACGT" and n:
                counts[a] = counts.get(a, 0) + n
    return out


def _q(path: Any) -> str:
    import shlex

    return shlex.quote(str(path))


def states_from_reads(counts: dict[int, dict[str, int]], sites: dict[int, tuple[str, list[str]]]) -> dict[str, Any]:
    """Base per marker position from read counts, with the depth ceiling from the median marker depth."""
    import statistics

    depths = [sum(c.values()) for p, c in counts.items() if p in sites and sum(c.values()) > 0]
    median = statistics.median(depths) if depths else 0.0
    ceiling = Y_CEILING * median if median else None
    bases: dict[int, str] = {}
    why = {"low_depth": 0, "high_depth": 0, "mixed": 0, "other_base": 0}
    for pos, (ref, alts) in sites.items():
        base, reason = base_from_counts(counts.get(pos, {}), ceiling)
        if base is None:
            why[reason] += 1
            continue
        if base != ref and base not in alts:
            why["other_base"] += 1
            continue
        bases[pos] = base
    covered = sum(1 for p in sites if sum(counts.get(p, {}).values()) >= Y_MIN_READS)
    return {"bases": bases, "median_depth": median, "covered": covered, **why}


def states_from_vcf(con, sample_id: str, sites: dict[int, tuple[str, list[str]]], sex: str | None) -> dict[str, Any]:
    """Base per marker position through `genotype_sites_from`: a confident carried allele, or the reference base at
    a callable position with no record."""
    import pyarrow as pa

    from ..genotype import genotype_sites_from

    rows = [(pos, ref, alt) for pos, (ref, alts) in sorted(sites.items()) for alt in alts]
    tbl = pa.table({"idx": list(range(len(rows))), "pos": [r[0] for r in rows], "ref": [r[1] for r in rows],
                    "alt": [r[2] for r in rows]})  # fmt: skip
    con.register("_hg_y_sites", tbl)
    try:
        res = genotype_sites_from(
            con, sample_id, "SELECT idx, NULL, 'chrY', pos, ref, alt FROM _hg_y_sites ORDER BY idx", sex=sex)
    finally:
        con.unregister("_hg_y_sites")
    carried: dict[int, set[str]] = {}
    ref_ok: dict[int, bool] = {}
    why = {"unknown": 0, "not_confident": 0, "other_allele": 0}
    for r in res:
        pos = r["pos"]
        st = r["status"]
        if st in ("hom", "hemi") and r["confident"]:
            carried.setdefault(pos, set()).add(r["alt"])
        elif st == "hom_ref" and r["confident"]:
            ref_ok.setdefault(pos, True)
        else:
            ref_ok[pos] = False
            key = "unknown" if st == "unknown" else ("other_allele" if st == "other_allele" else "not_confident")
            why[key] += 1
    bases: dict[int, str] = {}
    for pos, (ref, _) in sites.items():
        if pos in carried:
            if len(carried[pos]) == 1:
                bases[pos] = next(iter(carried[pos]))
        elif ref_ok.get(pos):
            bases[pos] = ref
    return {"bases": bases, "median_depth": None, "covered": len(bases), **why, "mixed": 0}


def write_marker_vcf(bases: dict[int, str], sites: dict[int, tuple[str, list[str]]], path: Path,
                     sample_id: str) -> Path:  # fmt: skip
    """The known marker states as a single-sample, haploid VCF (GT only) for Yleaf, bgzipped and indexed."""
    from ..vcftools import require

    require("bgzip")
    require("tabix")
    lines = ["##fileformat=VCFv4.2", f"##contig=<ID=chrY,length={Y_LENGTH}>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}"]  # fmt: skip
    for pos in sorted(bases):
        ref, alts = sites[pos]
        base = bases[pos]
        alt = base if base != ref else alts[0]
        gt = "0" if base == ref else "1"
        lines.append(f"chrY\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}")
    plain = path.with_suffix("")  # x.vcf.gz -> x.vcf
    plain.write_text("\n".join(lines) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True, capture_output=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(path)], check=True, capture_output=True)
    return path


def run_yleaf(python: Path, root: Path, vcf: Path, out_dir: Path) -> Path:
    """Yleaf's VCF mode on the prepared marker states; returns its output folder."""
    if out_dir.exists():
        shutil.rmtree(out_dir)
    cmd = [str(python), "-E", "-s", "-m", "yleaf.Yleaf", "-vcf", str(vcf), "-o", str(out_dir), "-rg", "hg38",
           "--no-ref-inference", "--no-update-check", "-tree", Y_TREE, "-pq", str(YLEAF_MIN_QC), "-t", "1",
           "-force", "--report-json", str(out_dir.parent / "yleaf_report.json")]  # fmt: skip
    env = _local_env(out_dir.parent / "tmp")
    env["YLEAF_NO_UPDATE_CHECK"] = "1"
    log = out_dir.parent / "yleaf.log"
    with open(log, "w") as fh:
        # -E -s: no PYTHON* variables, no user site. Not -I: Yleaf is imported from its checkout (the cwd).
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=root, env=env, check=False)
    if proc.returncode != 0 or not (out_dir / "hg_prediction.hg").exists():
        raise RuntimeError(f"Yleaf failed (exit {proc.returncode}); see {log}:\n" + log.read_text()[-2000:])
    return out_dir


@dataclass
class YTree:
    parent: dict[str, str | None]
    children: dict[str, list[str]]

    def path(self, node: str) -> list[str]:
        out = [node]
        while self.parent.get(out[-1]):
            out.append(self.parent[out[-1]])  # type: ignore[arg-type]
        return out[::-1]

    def related(self, a: str, b: str) -> str:
        if a == b:
            return "same"
        if a in self.path(b):
            return "ancestor"
        if b in self.path(a):
            return "descendant"
        return "other"


Y_ROOT = 'ROOT (Y-Chromosome "Adam")'


def load_ytree(root: Path) -> YTree:
    data = json.loads((root / "yleaf" / "data" / "hg_prediction_tables" / "tree.json").read_text())
    parent: dict[str, str | None] = {Y_ROOT: None}
    children: dict[str, list[str]] = {}
    for node, kids in data.items():
        children[node] = list(kids)
        for k in kids:
            parent[k] = node
    return YTree(parent, children)


def read_yleaf_out(path: Path) -> list[dict[str, Any]]:
    """Yleaf's per-marker table (.out): markers with a state, A (ancestral) or D (derived)."""
    out = []
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            out.append({"pos": int(r["pos"]), "marker": r["marker_name"], "node": r["haplogroup"],
                        "state": r["state"]})  # fmt: skip
    return out


def parse_yleaf(out_dir: Path) -> dict[str, Any]:
    """The prediction (hg_prediction.hg and the JSON report) and the per-marker states."""
    report = json.loads((out_dir.parent / "yleaf_report.json").read_text())
    samples = report.get("samples") or []
    rec = samples[0] if samples else {}
    outs = [p for p in out_dir.rglob("*.out") if p.is_file()]
    return {"prediction": rec, "markers": read_yleaf_out(outs[0]) if outs else [],
            "yleaf_version": report.get("yleaf_version"), "tree": report.get("tree")}  # fmt: skip


def _clade_y(path: list[str]) -> str | None:
    named = [n for n in path if n != Y_ROOT and "-" not in n]
    return named[-1] if named else None


def _marker_rank(name: str) -> tuple:
    """Order of preference for naming a backbone branch by a marker: M (the oldest, best-known series), P, L, then
    any other, shortest first."""
    for i, prefix in enumerate(("M", "P", "L")):
        if re.fullmatch(prefix + r"\d+", name):
            return (i, len(name), name)
    return (3, len(name), name)


def marker_form(node: str, derived_names: list[str]) -> str:
    """YFull already names most branches by a marker ("R-L21"); a backbone branch ("E", "R1b") gets one of its
    derived markers ("R1b-M343")."""
    if "-" in node or not derived_names:
        return node
    return f"{node}-{min(derived_names, key=_marker_rank)}"


def assess_paternal(pred: dict[str, Any], markers: list[dict[str, Any]], tree: YTree,
                    states: dict[str, Any], n_sites: int) -> dict[str, Any]:  # fmt: skip
    """The paternal row's call fields from Yleaf's prediction and our marker states. See the module rules."""
    row = empty_row("paternal")
    known = len(states["bases"])
    row.update(markers_total=n_sites, markers_known=known)
    reasons: list[str] = row["reasons"]
    share = known / n_sites if n_sites else 0.0
    covered = states.get("covered") or 0
    mixed = states.get("mixed") or 0
    row["mixed_positions"] = [f"{mixed} of {covered} covered marker positions with reads split between two bases"] \
        if mixed else []
    if share < Y_NO_CALL_KNOWN:
        reasons.append(f"only {known:,} of {n_sites:,} marker positions ({share:.1%}) have a known state")
        row["status"] = "no_call"
        return row
    tip = pred.get("haplogroup_base")
    for k in ("qc_score", "qc1", "qc2", "qc3"):
        row[k if k != "qc_score" else "quality"] = pred.get(k)
    row["markers_used"] = pred.get("valid_markers")
    if not tip or tip == "NA" or tip not in tree.parent:
        reasons.append("Yleaf found no branch whose markers agree well enough (its quality threshold is "
                       f"{YLEAF_MIN_QC})")  # fmt: skip
        row["status"] = "no_call"
        return row
    # Evidence is counted by position; a position that carries markers of two or more branches (a recurrent
    # mutation) is left out, as Yleaf does for its scores.
    by_pos: dict[int, set[str]] = {}
    for m in markers:
        by_pos.setdefault(m["pos"], set()).add(m["node"])
    recurrent = {p for p, nodes in by_pos.items() if len(nodes) > 1}
    der: dict[str, set[int]] = {}
    anc: dict[str, set[int]] = {}
    names: dict[str, set[str]] = {}
    for m in markers:
        if m["pos"] in recurrent or m["state"] not in ("A", "D"):
            continue
        (der if m["state"] == "D" else anc).setdefault(m["node"], set()).add(m["pos"])
        if m["state"] == "D":
            names.setdefault(m["node"], set()).add(m["marker"])
    tip_path = tree.path(tip)
    # Depth: the deepest branch with at least Y_MIN_BRANCH_MARKERS derived positions at or below it on the path.
    hg, support = None, 0
    for i in range(len(tip_path) - 1, 0, -1):
        below = set().union(*(der.get(n, set()) for n in tip_path[i:]))
        if len(below) >= Y_MIN_BRANCH_MARKERS:
            hg, support = tip_path[i], len(below)
            break
    if hg is None:
        reasons.append(f"fewer than {Y_MIN_BRANCH_MARKERS} derived marker positions on the whole path")
        row["status"] = "no_call"
        return row
    path = tree.path(hg)
    on_path = set(path)
    der_path = sum(len(der.get(n, ())) for n in path)
    anc_path = sum(len(anc.get(n, ())) for n in path)
    conflicts = [f"{n}: {len(anc[n])} ancestral" for n in path if anc.get(n)]
    off_der = sum(len(v) for n, v in der.items() if n not in on_path and n not in tip_path)
    kids = tree.children.get(hg, [])
    excluded = [c for c in kids if anc.get(c) and not der.get(c)]
    row.update(
        haplogroup=hg, marker_form=marker_form(hg, sorted(names.get(hg, ()))), clade=_clade_y(path),
        path=[n for n in path if n != Y_ROOT], depth=len(path) - 1,
        defining_markers=sorted(names.get(hg, ()), key=_marker_rank), excluded_subclades=excluded,
        path_support=der_path, path_conflicts=anc_path, conflict_markers=conflicts[:50], extra_variants=off_der,
        subclades_below=len(kids),
    )  # fmt: skip
    if hg != tip:
        tip_support = len(set().union(*(der.get(n, set()) for n in tip_path[path.index(hg) + 1:])))
        row["deeper_branch"] = tip
        row["notes"].append(
            f"Yleaf goes {len(tip_path) - len(path)} step{'s' if len(tip_path) - len(path) != 1 else ''} further, "
            f"to {tip}, which rests on {tip_support} derived position{'s' if tip_support != 1 else ''}: reported up "
            f"to {hg} ({support} positions at or below it)")  # fmt: skip
    if share < Y_MIN_KNOWN:
        reasons.append(f"only {share:.0%} of the marker positions have a known state ({Y_MIN_KNOWN:.0%} expected "
                       "from a whole genome): the branch may be shallower or deeper than given")  # fmt: skip
    if covered and mixed / covered > Y_MAX_MIXED_SHARE:
        reasons.append(f"{mixed:,} of {covered:,} covered marker positions ({mixed / covered:.2%}) show two bases, "
                       f"more than {Y_MAX_MIXED_SHARE:.2%}: possibly DNA of two men")  # fmt: skip
    total_path = der_path + anc_path
    if total_path and anc_path / total_path > Y_MAX_PATH_CONFLICT:
        reasons.append(f"{anc_path} of {total_path} marker positions on the path to {hg} read as ancestral (more "
                       f"than {Y_MAX_PATH_CONFLICT:.0%})")  # fmt: skip
    row["status"] = "low_confidence" if reasons else "called"
    return row


# --- the rows ------------------------------------------------------------------------------------

SCHEMA = [
    ("line", "VARCHAR"), ("status", "VARCHAR"), ("reasons", "VARCHAR[]"),
    ("haplogroup", "VARCHAR"), ("marker_form", "VARCHAR"), ("clade", "VARCHAR"), ("path", "VARCHAR[]"),
    ("depth", "INTEGER"), ("subclades_below", "INTEGER"), ("defining_markers", "VARCHAR[]"),
    ("excluded_subclades", "VARCHAR[]"),
    ("quality", "DOUBLE"), ("qc1", "DOUBLE"), ("qc2", "DOUBLE"), ("qc3", "DOUBLE"),
    ("second_haplogroup", "VARCHAR"), ("second_quality", "DOUBLE"),
    ("markers_total", "INTEGER"), ("markers_known", "INTEGER"), ("markers_used", "INTEGER"),
    ("path_support", "INTEGER"), ("path_conflicts", "INTEGER"), ("conflict_markers", "VARCHAR[]"),
    ("unread_defining", "VARCHAR[]"), ("extra_variants", "INTEGER"), ("mixed_positions", "VARCHAR[]"),
    ("deeper_branch", "VARCHAR"), ("notes", "VARCHAR[]"),
    ("input", "VARCHAR"), ("tool", "VARCHAR"), ("tool_version", "VARCHAR"), ("tree", "VARCHAR"),
    ("not_covered", "VARCHAR[]"),
]  # fmt: skip
_LISTS = {c for c, t in SCHEMA if t.endswith("[]")}


def empty_row(line: str) -> dict[str, Any]:
    row: dict[str, Any] = {c: ([] if c in _LISTS else None) for c, _ in SCHEMA}
    row.update(line=line, not_covered=list(NOT_COVERED))
    return row


def write_table(sample_id: str, rows: list[dict[str, Any]]) -> Path:
    import duckdb

    out_dir = staging.stage(LAKE / TABLE / f"sample={sample_id}")
    out = out_dir / f"{TABLE}.parquet"
    con = duckdb.connect()
    con.execute(f"CREATE TEMP TABLE t ({', '.join(f'{c} {t}' for c, t in SCHEMA)})")
    for row in rows:
        con.execute(f"INSERT INTO t VALUES ({', '.join('?' for _ in SCHEMA)})", [row[c] for c, _ in SCHEMA])
    con.execute(f"COPY t TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
    return staging.publish(out_dir) / out.name


# --- one sample, each line -----------------------------------------------------------------------


def _mt_inputs(con, sample_id: str) -> tuple[list[MtCall], list[tuple[int, int]], bool]:
    from ..queries import has_table

    calls: list[MtCall] = []
    if has_table(con, "calls"):
        calls = [MtCall(*r) for r in con.execute(
            "SELECT pos, ref, alt, vaf, filter, zygosity, ad_ref, ad_alt FROM calls "
            "WHERE sample = ? AND chrom = 'chrM' "
            "ORDER BY pos",
            [sample_id]).fetchall()]  # fmt: skip
    intervals: list[tuple[int, int]] = []
    has_any_callable = False
    if has_table(con, "callable"):
        has_any_callable = con.execute("SELECT count(*) > 0 FROM callable WHERE sample = ?",
                                       [sample_id]).fetchall()[0][0]  # fmt: skip
        intervals = [(int(a), int(b)) for a, b in con.execute(
            "SELECT start_pos, end_pos FROM callable WHERE sample = ? AND chrom = 'chrM' ORDER BY start_pos",
            [sample_id]).fetchall()]  # fmt: skip
    return calls, intervals, bool(has_any_callable)


def _not_run(row: dict[str, Any], err: Exception) -> dict[str, Any]:
    row["status"] = "not_run"
    row["reasons"].append(f"{row['tool']} is not installed: this line was not assessed. "
                          + str(err).splitlines()[0])  # fmt: skip
    return row


def call_maternal(con, sample_id: str, out_dir: Path) -> dict[str, Any]:
    """The maternal row for one sample from the lake (`calls`, `callable`); Haplogrep's input and output go to
    out_dir."""
    row = empty_row("maternal")
    row.update(input="vcf", tool=MT_TOOL)
    calls, intervals, has_callable = _mt_inputs(con, sample_id)
    if not calls and not intervals:
        row["status"] = "no_data"
        row["reasons"].append("the data has no mitochondrial DNA: no chrM calls and no callable region on chrM"
                              + ("" if has_callable else " (no callable regions at all)"))  # fmt: skip
        return row
    if not intervals:
        row["status"] = "no_call"
        row["reasons"].append("there are chrM calls but no callable region on chrM, so a position without a call "
                              "cannot be read as the reference base")  # fmt: skip
        return row
    if not calls:
        row["status"] = "no_call"
        row["reasons"].append("chrM is callable but the VCF has no chrM call at all: the caller seems to have "
                              "skipped chrM (nearly every person differs from the reference sequence, the rCRS, "
                              "at several positions)")  # fmt: skip
        return row
    try:
        jar = find_haplogrep()
        tree_meta = mt_tree(jar)
        _java()
    except (RuntimeError, FileNotFoundError) as e:
        return _not_run(row, e)
    row.update(tool_version=haplogrep_version(jar), tree=tree_meta.label)
    tree = load_phylotree(tree_meta.folder)
    prof = mt_profile(calls, intervals, chrm_sequence(), read_rules(tree_meta.folder / "rules.csv"))
    from ..ingest.sample import callable_origin

    prof.gaps_tell = callable_origin(con, sample_id, "chrM") in (None, "reads")
    out_dir.mkdir(parents=True, exist_ok=True)
    hsd = out_dir / "mt_profile.hsd"
    text = hsd_line(sample_id, prof)
    if prof.mixed_positions:
        major = MtProfile(polys=prof.majority, range=prof.majority_range)
        text += hsd_line(f"{sample_id}{MAJORITY_SUFFIX}", major)
    hsd.write_text(text)
    hits = parse_haplogrep(run_haplogrep(jar, hsd, out_dir / "haplogrep.txt", f"{tree_meta.id}@{tree_meta.version}"))
    main = [x for x in hits if x["sample"] == sample_id]
    majority = [x for x in hits if x["sample"] == f"{sample_id}{MAJORITY_SUFFIX}"]
    fields = assess_maternal(prof, main, tree, majority or None)
    row.update({k: v for k, v in fields.items() if k not in ("input", "tool", "tool_version", "tree")})
    return row


def call_paternal(con, sample: Sample, out_dir: Path, input: str = "auto") -> dict[str, Any]:
    """The paternal row for one registered sample. input: auto (reads when there is a CRAM, else vcf), reads,
    vcf."""
    row = empty_row("paternal")
    row["tool"] = Y_TOOL
    sex = sample_sex(sample.id)
    if sex == "female":
        row["status"] = "not_applicable"
        row["reasons"].append("registered as female: there is no Y chromosome to read")
        return row
    if sex is None:
        row["status"] = "sex_unknown"
        row["reasons"].append("the sample's sex is not registered (`sex` in samples.toml): chrY was not read")
        return row
    use = input if input != "auto" else ("reads" if sample.cram is not None else "vcf")
    row["input"] = use
    from ..queries import has_table

    n_calls = con.execute("SELECT count(*) FROM calls WHERE sample = ? AND chrom = 'chrY'",
                          [sample.id]).fetchall()[0][0] if has_table(con, "calls") else 0  # fmt: skip
    n_callable = con.execute("SELECT count(*) FROM callable WHERE sample = ? AND chrom = 'chrY'",
                             [sample.id]).fetchall()[0][0] if has_table(con, "callable") else 0  # fmt: skip
    if use == "vcf":
        if not n_calls and not n_callable:
            row["status"] = "no_data"
            row["reasons"].append("the data has no Y chromosome: no chrY calls, no callable region on chrY and no "
                                  "reads (CRAM) to look at")  # fmt: skip
            return row
        if not n_callable:
            row["status"] = "no_call"
            row["reasons"].append("there are chrY calls but no callable region on chrY, so a marker without a call "
                                  "cannot be read as ancestral or derived")  # fmt: skip
            return row
        if not n_calls:
            row["status"] = "no_call"
            row["reasons"].append("chrY is callable but the VCF has no chrY call at all: the caller seems to have "
                                  "skipped chrY (every man differs from the reference chrY somewhere)")  # fmt: skip
            return row
    if use == "reads":
        if sample.cram is None:
            raise ValueError(f"{sample.id} has no `cram` in samples.toml: use input vcf.")
        from ..reads.callable import alignment_header, check_reference, reference_checksums

        # Marker positions are GRCh38 coordinates: a file on another reference stops here (ReferenceMismatch).
        if "chrY" not in check_reference(alignment_header(sample.cram), reference_checksums()):
            row["status"] = "no_data"
            row["reasons"].append("the data has no Y chromosome: the alignment file names no chrY")
            return row
    try:
        root = find_yleaf()
        python = find_yleaf_python(root)
        check_yleaf_python(python)
    except (RuntimeError, FileNotFoundError) as e:
        return _not_run(row, e)
    row.update(tool_version=yleaf_version(root), tree=f"{yleaf_tree_version(root)} (as packaged in Yleaf)")
    markers = load_markers(root)
    sites = marker_sites(markers, chry_sequence())
    out_dir.mkdir(parents=True, exist_ok=True)
    if use == "reads":
        counts = pileup_counts(str(sample.cram), list(sites), out_dir / "work")
        states = states_from_reads(counts, sites)
        if not states["median_depth"] or states["median_depth"] < Y_MIN_READS:
            row["status"] = "no_call"
            row["reasons"].append(f"almost no reads on chrY (median {states['median_depth'] or 0:g} at the marker "
                                  "positions) although the sample is registered as male: check the sex and the "
                                  "file")  # fmt: skip
            row.update(markers_total=len(sites), markers_known=len(states["bases"]))
            return row
    else:
        states = states_from_vcf(con, sample.id, sites, sex)
    vcf = write_marker_vcf(states["bases"], sites, out_dir / "y_markers.vcf.gz", sample.id)
    yout = run_yleaf(python, root, vcf, out_dir / "yleaf")
    parsed = parse_yleaf(yout)
    fields = assess_paternal(parsed["prediction"], parsed["markers"], load_ytree(root), states, len(sites))
    row.update({k: v for k, v in fields.items() if k not in ("input", "tool", "tool_version", "tree")})
    (out_dir / "y_states_summary.json").write_text(json.dumps(
        {k: v for k, v in states.items() if k != "bases"} | {"known": len(states["bases"]), "sites": len(sites)},
        indent=1))  # fmt: skip
    shutil.rmtree(out_dir / "work", ignore_errors=True)
    shutil.rmtree(out_dir / "tmp", ignore_errors=True)
    return row


def read_rows(con, sample_id: str) -> list[dict[str, Any]] | None:
    """The stored rows of one sample, maternal first; None when the sample was never run (no row is not a
    result)."""
    from ..queries import has_table

    if not has_table(con, TABLE):
        return None
    cur = con.execute(f"SELECT * EXCLUDE (sample) FROM {TABLE} WHERE sample = ? "
                      "ORDER BY list_position(['maternal', 'paternal'], line)", [sample_id])  # fmt: skip
    cols = [d[0] for d in cur.description]
    rows = [dict(zip(cols, r)) for r in cur.fetchall()]
    return rows or None


def build_haplogroups(sample: Sample, input: str = "auto") -> dict[str, Any]:
    """Both lines of one registered sample -> lake table `haplogroups`, data/results/haplogroups/<id>/ and a
    `sources` row."""
    t0 = time.time()
    out_dir = RESULTS / sample.id
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    con = db.connect()
    rows = []
    seconds = {}
    for line, fn in (("maternal", lambda: call_maternal(con, sample.id, out_dir / "maternal")),
                     ("paternal", lambda: call_paternal(con, sample, out_dir / "paternal", input))):  # fmt: skip
        t = time.time()
        rows.append(fn())
        seconds[line] = round(time.time() - t, 1)
    write_table(sample.id, rows)
    summary = {"sample": sample.id, "rows": [{k: r[k] for k in (
        "line", "status", "reasons", "haplogroup", "clade", "depth", "quality", "input", "tool", "tool_version",
        "tree")} for r in rows], "seconds": seconds, "seconds_total": round(time.time() - t0, 1)}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False))
    db.record_source(
        f"haplogroups_{sample.id}", TABLE,
        version="; ".join(f"{r['tool']} {r['tool_version']}" for r in rows if r.get("tool_version")) or None,
        source=sample.cram or sample.vcf, url=f"{MT_TOOL_URL} ; {Y_TOOL_URL}", n_rows=len(rows),
        details={"trees": {r["line"]: r["tree"] for r in rows}, "statuses": {r["line"]: r["status"] for r in rows},
                 "inputs": {r["line"]: r["input"] for r in rows},
                 "rules": {"mixed_min": MIXED_MIN, "homoplasmic": MITO_HOMOPLASMIC, "mt_min_quality": MT_MIN_QUALITY,
                           "mt_no_call_quality": MT_NO_CALL_QUALITY, "max_mixed": MAX_MIXED, "mt_max_gaps": MT_MAX_GAPS,
                           "y_min_reads": Y_MIN_READS, "y_majority": Y_MAJORITY, "y_ceiling": Y_CEILING,
                           "y_min_known": Y_MIN_KNOWN, "y_max_mixed_share": Y_MAX_MIXED_SHARE,
                           "y_max_path_conflict": Y_MAX_PATH_CONFLICT,
                           "y_min_branch_markers": Y_MIN_BRANCH_MARKERS, "yleaf_min_qc": YLEAF_MIN_QC},
                 "results_dir": str(out_dir), "seconds": seconds},
    )  # fmt: skip
    return summary
