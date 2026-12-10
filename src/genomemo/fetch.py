"""Download the public knowledge bases into data/sources/<name>/<version>/.

Every external file the lake is built from is listed in CATALOG, so the whole reference
side of the project can be re-created with `genomemo fetch <name>`. Downloads resume, and a file
that is already complete is skipped. Only public reference data is fetched; nothing about
a sample is ever sent.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import shutil
import subprocess
import tarfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from .config import DATA, SOURCES

AUTOSOMES_XY = [str(i) for i in range(1, 23)] + ["X", "Y"]
TOGOVAR = "https://grch38.togovar.org/downloads/release/current/grch38/frequency/vcf"


@dataclass(frozen=True)
class Source:
    name: str
    version: str
    about: str
    licence: str
    files: dict[str, str] = field(default_factory=dict)  # relative path -> URL
    segments: int = 1  # >1: fetch each file in parallel byte ranges (for slow servers)
    workers: int = 3
    root: str = ""  # relative to data/: where the files go when it is not sources/<name>/<version>/
    dated: bool = False  # republished under one URL (ClinVar, weekly): the version is the download date
    sha256: dict[str, str] = field(default_factory=dict)  # published digests; a mismatch fails the fetch

    @property
    def dir(self) -> Path:
        """Where the files are, or would go."""
        if self.root:
            return DATA / self.root
        if self.dated:
            return self.newest() or SOURCES / self.name / dt.date.today().isoformat()
        return SOURCES / self.name / self.version

    def newest(self) -> Path | None:
        """The latest dated download that exists (dated sources only)."""
        have = sorted(d for d in (SOURCES / self.name).glob("*") if d.is_dir())
        return have[-1] if have else None


def _gnomad(kind: str, pop: str | None) -> dict[str, str]:
    sub = f"gnomad_{kind}/{pop}" if pop else f"gnomad_{kind}"
    label = f"{kind}_{pop}" if pop else kind
    return {
        f"{label}/gnomad_{kind}.v4.1.chr{c}.grch38.vcf.gz": f"{TOGOVAR}/{sub}/gnomad_{kind}.v4.1.chr{c}.grch38.vcf.gz"
        for c in AUTOSOMES_XY
    }


GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release"
# Illumina's public DRAGEN re-analysis of the 1000 Genomes samples (AWS open data).
DRAGEN_1KG = "https://1000genomes-dragen-v4-2-7.s3.amazonaws.com/data/individuals/hg38_alt_masked_graph_v3"
KG_SV = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
         "20210124.SV_Illumina_Integration")
PHARMCAT_VERSION = "3.4.0"
PHARMCAT_RELEASE = f"https://github.com/PharmGKB/PharmCAT/releases/download/v{PHARMCAT_VERSION}"
# Digests of the release assets as GitHub publishes them.
PHARMCAT_SHA256 = {
    "pharmcat-3.4.0-all.jar": "9317ef632bf6c9786ff0d9d455d4c9f6d2882ebd66ad7256b4ae958ddf454741",
    "pharmcat-pipeline-3.4.0.tar.gz": "8b3f3fc559a80c00b2dc38ba1c9f617f2271060338a7ca550e4213381556e212",
    "pharmcat_positions_3.4.0.vcf.bgz": "01a28fe31675c9e8a8b18bcab4afb82a62abdfea6606856aeca0e0378e7d6b58",
    "pharmcat_positions_3.4.0.vcf.bgz.csi": "eb536edd898613977e7429469e4a8fceb31afc85a839f98423272f90a9491ac4",
    "pharmcat_positions_3.4.0.uniallelic.vcf.bgz": "2a6a4408ad4ecbcdb6e21b41169764dc8b44f93a7d975718b8d310104a214f40",
    "pharmcat_positions_3.4.0.uniallelic.vcf.bgz.csi": "b3e474bf4ac1e5ce118e1df7f5ca91cc63c732005feab1f5928a51cb9a6eea8f",
}

# IPD-IMGT/HLA publishes every release as a branch of its GitHub repository, named without dots.
IPD_IMGT_HLA_VERSION = "3.66.0"
IPD_IMGT_HLA_RELEASE = f"https://raw.githubusercontent.com/ANHIG/IMGTHLA/{IPD_IMGT_HLA_VERSION.replace('.', '')}"


def _pgs_catalog_files() -> dict[str, str]:
    """The PGS Catalog files that panels/prs.yaml needs (prs/panel.py builds the list)."""
    try:
        from .prs.panel import catalog_files

        return catalog_files()
    except Exception:  # noqa: BLE001  (a broken or missing panel must not break every other download)
        return {}


CATALOG: dict[str, Source] = {
    s.name: s
    for s in [
        Source(
            # bgzip-compressed with .fai and .gzi, as GIAB publishes it: usable by bcftools and samtools as it is.
            "reference", "GRCh38-no-alt", "GRCh38 reference sequence (no-alt analysis set), needed by every step",
            "NCBI: no restrictions; acknowledge NLM",
            {f"GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz{ext}":
             f"{GIAB}/references/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz{ext}"
             for ext in ("", ".fai", ".gzi")},
            segments=8, root="ref/GRCh38",
        ),
        Source(
            "clinvar", "dated", "ClinVar: clinical significance of variants (weekly; `--update` for a new copy)",
            "NCBI: no restrictions; acknowledge NLM",
            {"clinvar.vcf.gz": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
             "clinvar.vcf.gz.tbi": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi"},
            dated=True,
        ),
        Source(
            # One release, never mixed: pgx/pharmcat.py refuses a jar and positions files of different versions.
            "pharmcat", PHARMCAT_VERSION, "PharmCAT: pharmacogene calling and guideline matching (needs Java 17+)",
            "MPL-2.0; embeds CPIC (CC0) and PharmGKB/ClinPGx (CC BY-SA 4.0) content",
            {name: f"{PHARMCAT_RELEASE}/{name}" for name in PHARMCAT_SHA256},
            sha256=PHARMCAT_SHA256,
        ),
        Source(
            # The allele sequences `genomemo reads hla` types against, one pinned release. reads/hla.py checks
            # hla.dat.zip against the release's own md5checksum.txt and builds T1K's index from it locally.
            # Terms (LICENCE.md, kept beside it): do not mirror it, and do not distribute modified data.
            "ipd_imgt_hla", IPD_IMGT_HLA_VERSION, "IPD-IMGT/HLA allele sequences, for HLA typing from the reads",
            "CC BY-ND: use and copy with citation; modified data may not be distributed without permission",
            {name: f"{IPD_IMGT_HLA_RELEASE}/{name}"
             for name in ("hla.dat.zip", "md5checksum.txt", "release_version.txt", "LICENCE.md")},
        ),
        Source(
            # A public genome to try everything on. Register it in data/samples.toml (the README shows how).
            "giab_hg005", "v4.2.1", "Test sample: GIAB HG005 (Han Chinese man), benchmark calls, chr1-22 only",
            "no restrictions (GIAB)",
            {f"HG005_GRCh38_1_22_v4.2.1_benchmark.{ext}":
             f"{GIAB}/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark.{ext}"
             for ext in ("vcf.gz", "vcf.gz.tbi", "bed")},
            root="raw/HG005",
        ),
        Source(
            # A public genome shaped like a sequencing company's delivery: 30x reads (CRAM), one VCF with
            # chrX, chrY and chrM, and the caller's own answers for genes a small-variant VCF cannot read
            # (kept as an answer key for the read-based modules). About 15.4 GB. Register it in
            # data/samples.toml with `vcf`, `cram` and `sex = "male"` (the README shows how).
            "dragen_hg00465", "DRAGEN 4.2.7",
            "Test sample with reads: 1000 Genomes HG00465 (Southern Han Chinese man), 30x CRAM and VCF",
            "1000 Genomes data: no embargo; the re-analysis itself states no licence (DATA_SOURCES.md)",
            {f"HG00465.final.{ext}": f"{DRAGEN_1KG}/HG00465/HG00465.final.{ext}"
             for ext in ("hard-filtered.vcf.gz", "hard-filtered.vcf.gz.tbi", "hard-filtered.vcf.gz.md5sum",
                         "cram", "cram.crai", "cram.md5sum",
                         "sv.vcf.gz", "sv.vcf.gz.tbi", "cnv.vcf.gz", "cnv.vcf.gz.tbi",
                         "star_allele.tsv", "cyp2d6.tsv", "hla.tsv", "smn.tsv")},
            root="raw/HG00465",
        ),
        Source(
            # The same kind of delivery for a woman (two copies of chrX, no chrY), with her gVCF: his mother in the
            # 1000 Genomes pedigree. The whole pipeline was run on these files once (ROADMAP.md). About 20.5 GB.
            # Register it in data/samples.toml with `vcf`, `gvcf`, `cram` and `sex = "female"`.
            "dragen_hg00464", "DRAGEN 4.2.7",
            "Test sample with reads: 1000 Genomes HG00464 (Southern Han Chinese woman), 30x CRAM, VCF and gVCF",
            "1000 Genomes data: no embargo; the re-analysis itself states no licence (DATA_SOURCES.md)",
            {f"HG00464.final.{ext}": f"{DRAGEN_1KG}/HG00464/HG00464.final.{ext}"
             for ext in ("hard-filtered.vcf.gz", "hard-filtered.vcf.gz.tbi", "hard-filtered.vcf.gz.md5sum",
                         "hard-filtered.gvcf.gz", "hard-filtered.gvcf.gz.tbi",
                         "cram", "cram.crai", "cram.md5sum",
                         "sv.vcf.gz", "sv.vcf.gz.tbi", "cnv.vcf.gz", "cnv.vcf.gz.tbi")},
            root="raw/HG00464",
        ),
        Source(
            "ensembl", "116", "Ensembl gene models (GFF3) for bcftools csq", "Apache 2.0 / EMBL-EBI terms",
            {"Homo_sapiens.GRCh38.116.chr.gff3.gz":
             "https://ftp.ebi.ac.uk/ensemblorg/pub/release-116/gff3/homo_sapiens/Homo_sapiens.GRCh38.116.chr.gff3.gz"},
            segments=8,
        ),
        Source(
            "gnomad", "v4.1-togovar", "gnomAD v4.1 allele frequencies, slimmed by TogoVar (all + East Asian)", "CC0",
            {**_gnomad("exomes", None), **_gnomad("exomes", "eas"), **_gnomad("genomes", None), **_gnomad("genomes", "eas")},
        ),
        Source(
            "wbbc", "GRCh38", "Westlake BioBank for Chinese: Han Chinese allele frequencies (4,480 genomes)",
            "see wbbc.westlake.edu.cn",
            {f"WBBC.chr{c}.GRCh38.vcf.gz": f"https://wbbc.westlake.edu.cn/data/WBBC.chr{c}.GRCh38.vcf.gz"
             for c in [str(i) for i in range(1, 23)] + ["X"]},
        ),
        Source(
            # The same callset as the EBI FTP release 20220422_3202_phased_SNV_INDEL_SV (29 GB of VCF there),
            # repackaged by the PLINK authors as one PLINK 2 fileset: 3.7 GB, and a host that is fast everywhere.
            "1000g", "30x-2022-08-04-plink2",
            "1000 Genomes high-coverage genomes (Byrska-Bishop 2022): 3,202 people, 26 populations, PLINK 2 files",
            "IGSR open data, no embargo; cite Byrska-Bishop et al. 2022 (Cell)",
            {
                "all_hg38.pgen.zst": "https://www.dropbox.com/s/j72j6uciq5zuzii/all_hg38.pgen.zst?dl=1",
                "all_hg38.pvar.zst": "https://www.dropbox.com/scl/fi/id642dpdd858uy41og8qi/all_hg38_rs_noannot.pvar.zst?rlkey=sskyiyam1bsqweujjmxqv1h55&dl=1",
                "all_hg38.psam": "https://www.dropbox.com/scl/fi/u5udzzaibgyvxzfnjcvjc/hg38_corrected.psam?rlkey=oecjnk4vmbhc8b1p202l0ih4x&dl=1",
            },
        ),
        Source(
            # The sample table and QC files of gnomAD's HGDP + 1000 Genomes callset (4,091 people of 78
            # populations, called together on GRCh38; Koenig et al. 2024, doi 10.1101/gr.278378.123). Only the
            # metadata is downloaded here, 6 MB: `genomemo ancestry build-groups` then reads the genotypes out of
            # the published phased BCFs with a region query over HTTPS, at the ancestry panel's sites only
            # (275 MB), because which sites are needed depends on the panel.
            "hgdp_1kgp", "phased_haplotypes_v2",
            "gnomAD HGDP + 1000 Genomes callset: sample metadata and QC, for the wider ancestry reference groups",
            "CC0 for the primary data (gnomAD terms of use); users agree not to attempt to reidentify participants",
            {name: f"https://storage.googleapis.com/gcp-public-data--gnomad/{path}" for name, path in (
                ("gnomad_meta_updated.tsv",
                 "release/3.1/secondary_analyses/hgdp_1kg_v2/metadata_and_qc/gnomad_meta_updated.tsv"),
                ("post_qc_summary.tsv",
                 "release/3.1/secondary_analyses/hgdp_1kg_v2/metadata_and_qc/post_qc_summary.tsv"),
                ("pca_outliers.txt", "release/3.1/secondary_analyses/hgdp_1kg_v2/pca/pca_outliers.txt"),
                ("README.md", "resources/hgdp_1kg/phased_haplotypes_v2/README.md"),
            )},
        ),
        Source(
            "alphamissense", "hg38", "AlphaMissense pathogenicity for every possible missense SNV", "CC BY 4.0",
            {"AlphaMissense_hg38.tsv.gz": "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz"},
        ),
        Source(
            "genelists", "2026-12", "ACMG SF v3.3 sheet, ClinGen gene-disease validity, GenCC, MANE summary",
            "ClinGen CC0, GenCC CC0, NCBI public",
            {
                "acmg_sf.csv": "https://docs.google.com/spreadsheets/d/1ecSUe0bJ-2gAMXBsrf5U1wMEDOmiIjtR_A5388uj7HY/export?format=csv&gid=1946972754",
                "clingen_gene_validity.csv": "https://search.clinicalgenome.org/kb/gene-validity/download",
                "gencc_submissions.tsv": "https://thegencc.org/download/action/submissions-export-tsv",
                "MANE.GRCh38.summary.txt.gz": "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz",
            },
        ),
        Source(
            # Haploinsufficiency / triplosensitivity scores per gene: is loss of one copy a known
            # disease mechanism? Used by `genomemo candidates` to read a predicted loss of function.
            "clingen_dosage", "2026-12", "ClinGen dosage sensitivity curations (genes, GRCh38)", "ClinGen CC0",
            {"ClinGen_gene_curation_list_GRCh38.tsv": "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"},
        ),
        Source(
            # Every variant classification of ClinGen's expert panels (Evidence Repository), one tab-separated file
            # of about 34 MB, republished under one URL (the version is the download date). Each row states the
            # disease and the mode of inheritance the panel classified the variant for: `genomemo ingest erepo`
            # keeps the P/LP ones (`panel_moi`), and the clinical screen reads an allele's mode from them before
            # it falls back to the conditions of its ClinVar record. ClinGen's terms of use: curated content is
            # CC0 1.0, with a request to cite ClinGen and the date accessed.
            "clingen_erepo", "dated", "ClinGen Evidence Repository: expert-panel variant classifications",
            "ClinGen CC0",
            {"erepo.tabbed.txt": "https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed"},
            dated=True,
        ),
        Source(
            # The three sources of `genomemo ingest sv-reference`: what the structural-variant import compares a
            # sample's events with. ClinGen's recurrent deletion / duplication regions with their dosage scores.
            "clingen_regions", "2026-12", "ClinGen dosage sensitivity curations (regions, GRCh38)", "ClinGen CC0",
            {"ClinGen_region_curation_list_GRCh38.tsv": "https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv"},
        ),
        Source(
            # Structural-variant sites of 63,046 genomes (2,027 East Asian). 1.74 GB.
            "gnomad_sv", "v4.1", "gnomAD v4.1 structural variant sites (genomes)", "CC0",
            {f: f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/{f}"
             for f in ("gnomad.v4.1.sv.sites.vcf.gz", "gnomad.v4.1.sv.sites.vcf.gz.tbi")},
        ),
        Source(
            # Structural variants of the 3,202 high-coverage genomes, with frequencies per superpopulation (this
            # callset names East Asians ASN). 1.81 GB from a slow host: about an hour even in parallel ranges. The
            # manifest holds md5 digests, not sha256, so they are not checked here.
            "1kg_sv", "freeze_V3", "1000 Genomes high-coverage structural variant callset (3,202 genomes)",
            "IGSR open data, no embargo; cite Byrska-Bishop et al. 2022 (Cell)",
            {f: f"{KG_SV}/{f}"
             for f in ("1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz",
                       "1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz.tbi",
                       "1KGP_3202.Illumina_ensemble_callset.freeze_V3.manifest.md5",
                       "1KGP_3202.Illumina_ensemble_callset.freeze_V3.README.md")},
            segments=24,
        ),
        Source(
            # Per-transcript observed/expected counts of loss-of-function and missense variants in
            # gnomAD v4.1 (LOEUF, pLI, missense Z). Field descriptions: README.txt next to the file.
            "gnomad_constraint", "v4.1", "gnomAD v4.1 gene constraint metrics (LOEUF, pLI, missense Z)", "CC0",
            {"gnomad.v4.1.constraint_metrics.tsv":
             "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
             "README.txt": "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/README.txt"},
        ),
        Source(
            # Where short reads cannot be placed with certainty: segmental duplications (UCSC genomicSuperDups,
            # merged) and stretches that match another place in GRCh38 (GEM mappability). Used by
            # `genomemo candidates` to demote a lead that sits in such a stretch (`genomemo ingest regions`). 5.7 MB.
            # And every tandem repeat and homopolymer (TRF, RepeatMasker simple / low complexity, satellites, perfect
            # repeats; 5 bases added each side): the in-frame leads read it (`tandem_repeats`). 30 MB.
            "giab_strat", "v3.6",
            "GIAB genome stratifications for GRCh38: segmental duplications, low mappability, tandem repeats",
            "NIST: not subject to US copyright, free reuse; cite Dwarshuis et al. (doi 10.1101/2023.10.27.563846)",
            {f"{name}.bed.gz": f"{GIAB}/genome-stratifications/v3.6/GRCh38@all/{group}/{name}.bed.gz"
             for group, name in (("SegmentalDuplications", "GRCh38_segdups"),
                                 ("Mappability", "GRCh38_nonunique_l100_m2_e1"),
                                 ("Mappability", "GRCh38_nonunique_l250_m0_e0"),
                                 ("LowComplexity", "GRCh38_AllTandemRepeatsandHomopolymers_slop5"))}
            | {"README.md": f"{GIAB}/genome-stratifications/v3.6/README.md",
               "genome-stratifications-md5s.txt": f"{GIAB}/genome-stratifications/v3.6/genome-stratifications-md5s.txt"},
        ),
        Source(
            # gnomAD's mitochondrial release (56,434 genomes): homoplasmic and heteroplasmic frequencies per
            # population and the common_low_heteroplasmy flag. Optional input of `genomemo mito run`.
            "gnomad_mt", "3.1", "gnomAD v3.1 mitochondrial DNA variants (chrM sites VCF)", "CC0",
            {f: f"https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/{f}"
             for f in ("gnomad.genomes.v3.1.sites.chrM.vcf.bgz", "gnomad.genomes.v3.1.sites.chrM.vcf.bgz.tbi")},
        ),
        Source(
            # Only the scores named in panels/prs.yaml: the GRCh38-harmonised scoring file, its md5 and
            # the catalog metadata of each. `genomemo prs fetch` also checks the md5. Terms vary per score:
            # prs/panel.py reads them from each file and leaves out scores limited to research use.
            "pgs_catalog", "GRCh38", "PGS Catalog polygenic scores of the panel (harmonised to GRCh38)",
            "per score; the catalog's default: cite the publication, EBI Terms of Use",
            _pgs_catalog_files(),
        ),
    ]
}  # fmt: skip


def _curl(args: list[str]) -> None:
    subprocess.run(["curl", "-sS", "-f", "-L", "--retry", "5", "--retry-delay", "5", *args], check=True)


def _remote_size(url: str) -> int | None:
    out = subprocess.run(
        ["curl", "-sS", "-L", "-I", "--max-time", "60", url], capture_output=True, text=True, check=False
    ).stdout
    sizes = [int(line.split(":")[1]) for line in out.splitlines() if line.lower().startswith("content-length:")]
    return sizes[-1] if sizes else None


def fetch_file(url: str, dest: Path, segments: int = 1) -> str:
    """Download one file. Returns 'cached' or 'downloaded'."""
    if dest.exists() and dest.stat().st_size > 0:
        return "cached"
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    size = _remote_size(url) if segments > 1 else None
    if segments > 1 and size:
        step = -(-size // segments)
        ranges = [(i, start, min(start + step, size) - 1) for i, start in enumerate(range(0, size, step))]

        def one(seg: tuple[int, int, int]) -> Path:
            i, start, end = seg
            piece = dest.with_name(f"{dest.name}.seg{i}")
            if not (piece.exists() and piece.stat().st_size == end - start + 1):
                _curl(["-r", f"{start}-{end}", "-o", str(piece), url])
            return piece

        with ThreadPoolExecutor(max_workers=segments) as pool:
            pieces = list(pool.map(one, ranges))
        with open(part, "wb") as out:
            for piece in pieces:
                with open(piece, "rb") as src:
                    shutil.copyfileobj(src, out)
        if part.stat().st_size != size:
            raise RuntimeError(f"{dest.name}: got {part.stat().st_size} bytes, expected {size}")
        for piece in pieces:
            piece.unlink()
    else:
        _curl(["-C", "-", "-o", str(part), url])
    part.replace(dest)
    return "downloaded"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _unpack_pharmcat(src: Source, root: Path) -> None:
    """Lay the release out the way pgx/pharmcat.py expects: the pipeline bundle extracted, digests recorded."""
    pipeline = root / "pipeline"
    if not (pipeline / "pharmcat_vcf_preprocessor").exists():
        pipeline.mkdir(exist_ok=True)
        with tarfile.open(root / f"pharmcat-pipeline-{src.version}.tar.gz") as tar:
            tar.extractall(pipeline, filter="data")  # "data": no absolute paths, links out of the folder or devices
    release = root / "release.json"
    if not release.exists():
        release.write_text(json.dumps({
            "name": "PharmCAT", "version": src.version, "downloaded_at": dt.date.today().isoformat(),
            "assets": src.files, "sha256": src.sha256,
        }, indent=2) + "\n")  # fmt: skip


def fetch(name: str, update: bool = False) -> dict[str, str]:
    """Download every file of one source. `update` makes a dated source (ClinVar) fetch a new copy."""
    if name not in CATALOG:
        raise KeyError(f"Unknown source {name!r}. Known: {', '.join(CATALOG)}")
    src = CATALOG[name]
    root = SOURCES / src.name / dt.date.today().isoformat() if src.dated and update else src.dir
    with ThreadPoolExecutor(max_workers=src.workers) as pool:
        futures = {rel: pool.submit(fetch_file, url, root / rel, src.segments) for rel, url in src.files.items()}
        results = {}
        for rel, fut in futures.items():
            try:
                results[rel] = fut.result()
            except Exception as e:  # noqa: BLE001  (keep going: one missing chromosome must not lose the rest)
                results[rel] = f"FAILED: {e}"
    for rel, digest in src.sha256.items():
        if not results.get(rel, "FAILED").startswith("FAILED") and _sha256(root / rel) != digest:
            results[rel] = "FAILED: sha256 differs from the published digest (delete the file and fetch again)"
    if name == "pharmcat" and not any(v.startswith("FAILED") for v in results.values()):
        _unpack_pharmcat(src, root)
    return results
