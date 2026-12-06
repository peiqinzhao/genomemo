"""Resolve an rsID to normalised GRCh38 alleles.

Order: local ClinVar table, then the public Ensembl REST API (answers cached on disk).
Only the rsID itself is ever sent out; no genotype leaves the machine.
"""

from __future__ import annotations

import json
import re
import subprocess
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

import duckdb

from .config import CHROMS, DATA, REF_FASTA
from .genotype import Site

CACHE = DATA / "cache" / "rsid"
ENSEMBL = "https://rest.ensembl.org/variant_recoder/human/{rsid}?vcf_string=1&fields=vcf_string&content-type=application/json"


def normalise(sites: list[Site]) -> list[Site]:
    """Left-align and trim alleles against the reference, exactly as the lake does."""
    if not sites:
        return []
    order = {c: i for i, c in enumerate(CHROMS)}
    indexed = sorted(enumerate(sites), key=lambda x: (order[x[1].chrom], x[1].pos))
    with tempfile.TemporaryDirectory() as tmp:
        vcf = Path(tmp) / "in.vcf"
        lines = ["##fileformat=VCFv4.2"]
        lines += [f"##contig=<ID={c}>" for c in CHROMS]
        lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
        lines += [f"{s.chrom}\t{s.pos}\t{i}\t{s.ref}\t{s.alt}\t.\t.\t." for i, s in indexed]
        vcf.write_text("\n".join(lines) + "\n")
        proc = subprocess.run(
            ["bcftools", "norm", "-f", str(REF_FASTA), "-c", "e", str(vcf)],
            capture_output=True, text=True, check=False,
        )  # fmt: skip
        if proc.returncode != 0:
            raise ValueError(f"Alleles do not match the GRCh38 reference: {proc.stderr.strip()[-400:]}")
    out: dict[int, Site] = {}
    for line in proc.stdout.splitlines():
        if line.startswith("#"):
            continue
        chrom, pos, idx, ref, alt = line.split("\t")[:5]
        out[int(idx)] = Site(chrom, int(pos), ref, alt, sites[int(idx)].site_id)
    return [out[i] for i in range(len(sites))]


def _from_clinvar(con: duckdb.DuckDBPyConnection, rsid: str) -> list[Site]:
    try:
        rows = con.execute(
            "SELECT DISTINCT chrom, pos, ref, alt FROM clinvar WHERE rsid = ? ORDER BY pos, alt", [rsid]
        ).fetchall()
    except duckdb.CatalogException:
        return []
    return [Site(c, p, r, a, rsid) for c, p, r, a in rows]


def _from_ensembl(rsid: str) -> list[Site]:
    CACHE.mkdir(parents=True, exist_ok=True)
    cache = CACHE / f"{rsid}.json"
    if cache.exists():
        payload = json.loads(cache.read_text())
    else:
        req = urllib.request.Request(ENSEMBL.format(rsid=rsid), headers={"User-Agent": "genomemo"})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                payload = json.loads(resp.read())
        except urllib.error.HTTPError as e:
            if e.code == 400:
                payload = []
            else:
                raise
        cache.write_text(json.dumps(payload))
    sites: list[Site] = []
    for entry in payload:
        for allele_info in entry.values():
            if not isinstance(allele_info, dict):
                continue
            for vs in allele_info.get("vcf_string", []):
                parts = vs.split("-")
                if len(parts) != 4:
                    continue
                chrom = "chrM" if parts[0] == "MT" else f"chr{parts[0]}"
                if chrom in CHROMS and re.fullmatch(r"[ACGT]+", parts[2]) and re.fullmatch(r"[ACGT]+", parts[3]):
                    sites.append(Site(chrom, int(parts[1]), parts[2], parts[3], rsid))
    return normalise(sites)


def resolve(con: duckdb.DuckDBPyConnection, rsid: str, *, offline: bool = False) -> tuple[list[Site], str]:
    """All known ALT alleles of an rsID on GRCh38, plus where the answer came from.

    ClinVar only lists the alleles someone submitted, so the public lookup is preferred
    when allowed: it returns every allele dbSNP knows for the rsID.
    """
    rsid = rsid.strip().lower()
    if not re.fullmatch(r"rs\d+", rsid):
        raise ValueError(f"Not an rsID: {rsid!r}")
    local = _from_clinvar(con, rsid)
    if offline:
        return local, "clinvar"
    try:
        remote = _from_ensembl(rsid)
    except (urllib.error.URLError, TimeoutError, ValueError):
        return local, "clinvar (Ensembl lookup failed)"
    merged = {(s.chrom, s.pos, s.ref, s.alt): s for s in [*remote, *local]}
    return list(merged.values()), "ensembl" if remote else "clinvar"
