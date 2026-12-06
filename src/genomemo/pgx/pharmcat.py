"""Locate, verify and run a downloaded PharmCAT release.

Layout under data/sources/pharmcat/<version>/ (as published on GitHub releases):

  pharmcat-<v>-all.jar                     the PharmCAT jar
  pharmcat_positions_<v>.vcf(.bgz, .csi)   allele-defining positions for this jar version
  pharmcat_positions_<v>.uniallelic.vcf.bgz
  pharmcat-pipeline-<v>.tar.gz             bundle: preprocessor + jar + positions + regions
  pipeline/                                that tarball, extracted; the preprocessor looks for
                                           its data files by fixed names next to itself
  release.json                             download provenance (URLs, sha256 from GitHub)

A positions file from another version would silently shift which positions count as
"missing", so `verify` refuses to run unless the jar, the preprocessor and the positions
files all belong to the same release.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from ..config import REF_FASTA, SOURCES

PHARMCAT_HOME = SOURCES / "pharmcat"
RELEASES_URL = "https://github.com/PharmGKB/PharmCAT/releases"
# Homebrew's openjdk@21 is keg-only (not on PATH), so its usual places are tried before PATH; GENOMEMO_JAVA overrides.
_JAVA_CANDIDATES = ["/opt/homebrew/opt/openjdk@21/bin/java", "/usr/local/opt/openjdk@21/bin/java"]
# PharmCAT on one sample needs well under 1 GB; raise with GENOMEMO_JAVA_XMX if a run ever needs more.
JAVA_XMX = os.environ.get("GENOMEMO_JAVA_XMX", "2g")


@dataclass(frozen=True)
class Bundle:
    version: str
    root: Path

    @property
    def jar(self) -> Path:
        return self.root / f"pharmcat-{self.version}-all.jar"

    @property
    def pipeline(self) -> Path:
        return self.root / "pipeline"

    @property
    def preprocessor(self) -> Path:
        return self.pipeline / "pharmcat_vcf_preprocessor"

    @property
    def requirements(self) -> Path:
        return self.pipeline / "requirements.txt"

    @property
    def positions_vcf(self) -> Path:
        """Multi-allelic positions, one record per position (the preprocessor's -refVcf)."""
        return self.pipeline / "pharmcat_positions.vcf.bgz"

    @property
    def uniallelic_vcf(self) -> Path:
        """Same positions split per ALT and normalised; what the preprocessor matches against."""
        return self.pipeline / "pharmcat_positions.uniallelic.vcf.bgz"

    @property
    def regions_bed(self) -> Path:
        return self.pipeline / "pharmcat_regions.bed"


def _version_key(v: str) -> tuple:
    return tuple(int(x) if x.isdigit() else x for x in re.split(r"[.\-]", v))


def find_bundle(version: str | None = None) -> Bundle:
    """The requested release, or the newest one present under data/sources/pharmcat/."""
    if version:
        b = Bundle(version, PHARMCAT_HOME / version)
        if not b.root.is_dir():
            raise FileNotFoundError(f"No PharmCAT {version} under {PHARMCAT_HOME}")
        return b
    found = [
        d.name for d in PHARMCAT_HOME.glob("*")
        if d.is_dir() and (d / "pipeline" / "pharmcat_vcf_preprocessor").exists()
    ]  # fmt: skip
    if not found:
        raise FileNotFoundError(
            f"No PharmCAT release under {PHARMCAT_HOME}. Run `genomemo fetch pharmcat` (or, by hand: download "
            f"pharmcat-<v>-all.jar, pharmcat-pipeline-<v>.tar.gz and pharmcat_positions_<v>.* from {RELEASES_URL} "
            f"into {PHARMCAT_HOME}/<v>/ and extract the pipeline tarball into <v>/pipeline/)."
        )
    newest = max(found, key=_version_key)
    return Bundle(newest, PHARMCAT_HOME / newest)


def java_bin() -> str:
    for cand in [os.environ.get("GENOMEMO_JAVA"), *_JAVA_CANDIDATES]:
        if cand and Path(cand).exists():
            return cand
    found = shutil.which("java")
    if not found:
        raise RuntimeError("Java 17 or newer not found. Install a JDK (macOS: `brew install openjdk@21`; "
                           "Debian/Ubuntu: `apt install openjdk-21-jre-headless`) or point GENOMEMO_JAVA at the java binary.")
    return found


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(bundle: Bundle) -> dict:
    """Check that jar, preprocessor and positions files are one release. Returns provenance."""
    for p in [bundle.jar, bundle.preprocessor, bundle.requirements, bundle.positions_vcf,
              bundle.uniallelic_vcf, bundle.regions_bed]:  # fmt: skip
        if not p.exists():
            raise FileNotFoundError(p)
    out = subprocess.run([java_bin(), "-jar", str(bundle.jar), "-version"],
                         capture_output=True, text=True, check=True).stdout  # fmt: skip
    m = re.search(r"PharmCAT\s+(\S+)", out)
    jar_version = m.group(1) if m else None
    common = (bundle.pipeline / "pcat" / "common.py").read_text()
    m = re.search(r"PHARMCAT_VERSION\s*=\s*'([^']+)'", common)
    pre_version = m.group(1) if m else None
    if jar_version != bundle.version or pre_version != bundle.version:
        raise RuntimeError(
            f"PharmCAT version mismatch in {bundle.root}: directory {bundle.version}, "
            f"jar {jar_version}, preprocessor {pre_version}"
        )
    # The bundle's positions files must be the release's own versioned assets, byte for byte.
    checks = {}
    for bundled, asset in [
        (bundle.positions_vcf, bundle.root / f"pharmcat_positions_{bundle.version}.vcf.bgz"),
        (bundle.uniallelic_vcf, bundle.root / f"pharmcat_positions_{bundle.version}.uniallelic.vcf.bgz"),
        (bundle.pipeline / "pharmcat.jar", bundle.jar),
    ]:
        if not asset.exists():
            raise FileNotFoundError(f"{asset} (release asset needed to verify {bundled.name})")
        a, b = _sha256(bundled), _sha256(asset)
        if a != b:
            raise RuntimeError(f"{bundled} differs from release asset {asset.name}")
        checks[asset.name] = a
    release = bundle.root / "release.json"
    if release.exists():
        published = json.loads(release.read_text()).get("sha256", {})
        for name, digest in checks.items():
            if name in published and published[name] != digest:
                raise RuntimeError(f"{name}: sha256 differs from the published digest")
    return {"version": bundle.version, "jar": str(bundle.jar), "sha256": checks}


def run_preprocessor(bundle: Bundle, vcf: Path, out_dir: Path, basename: str, log: Path) -> Path:
    """PharmCAT's own preprocessor: normalise, restrict to PGx positions, rebuild multi-allelic
    records the way PharmCAT expects. Never with --absent-to-ref / --missing-to-ref: absent
    positions stay absent unless prepare.py added a justified 0/0.

    Its Python deps (pandas, colorama) live in a throwaway uv environment built from the
    release's requirements.txt, so the project itself does not depend on them.
    """
    uv = shutil.which("uv")
    if not uv:
        raise RuntimeError("uv not found on PATH (needed to run the PharmCAT preprocessor)")
    cmd = [
        uv, "run", "--no-project", "--isolated", "--quiet", "--with-requirements", str(bundle.requirements),
        "python", str(bundle.preprocessor),
        "-vcf", str(vcf),
        "-refVcf", str(bundle.positions_vcf),
        "-refFna", str(REF_FASTA),
        "-o", str(out_dir),
        "-bf", basename,
    ]  # fmt: skip
    assert not {"-0", "--missing-to-ref", "--absent-to-ref"} & set(cmd)
    env = {k: v for k, v in os.environ.items() if k != "VIRTUAL_ENV"}
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=vcf.parent, env=env, check=False)
    result = out_dir / f"{basename}.preprocessed.vcf.bgz"
    if proc.returncode != 0 or not result.exists():
        raise RuntimeError(f"PharmCAT preprocessor failed (exit {proc.returncode}); see {log}:\n"
                           + log.read_text()[-2000:])  # fmt: skip
    return result


def run_pharmcat(bundle: Bundle, vcf: Path, out_dir: Path, basename: str, log: Path,
                 outside_calls: Path | None = None) -> dict[str, Path]:  # fmt: skip
    """Matcher + phenotyper + reporter. The extended report (-re) lists every gene PharmCAT
    knows, including the ones it could not call, so "not called" is explicit in the output.
    `outside_calls`: PharmCAT's outside-call TSV (-po), written by outside.py."""
    cmd = [
        java_bin(), f"-Xmx{JAVA_XMX}", "-jar", str(bundle.jar),
        "-vcf", str(vcf), "-o", str(out_dir), "-bf", basename,
        "-matcher", "-phenotyper", "-reporter",
        "-reporterJson", "-reporterHtml", "-reporterCallsOnlyTsv", "-re",
        *(["-po", str(outside_calls)] if outside_calls else []),
    ]  # fmt: skip
    with open(log, "w") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        # cwd: PharmCAT drops its own pharmcat.log (absolute paths inside) in the working directory;
        # keep that under data/, never in the repository root.
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=out_dir, check=False)
    files = {
        "match": out_dir / f"{basename}.match.json",
        "phenotype": out_dir / f"{basename}.phenotype.json",
        "report_json": out_dir / f"{basename}.report.json",
        "report_html": out_dir / f"{basename}.report.html",
        "report_tsv": out_dir / f"{basename}.report.tsv",
    }
    missing = [p.name for p in files.values() if not p.exists()]
    if proc.returncode != 0 or missing:
        raise RuntimeError(f"PharmCAT failed (exit {proc.returncode}, missing {missing}); see {log}:\n"
                           + log.read_text()[-2000:])  # fmt: skip
    return files
