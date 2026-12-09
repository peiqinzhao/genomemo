"""Build the polygenic-score reference (`genomemo prs build`).

Needs `genomemo prs fetch` (scoring files), `genomemo fetch 1000g` and `genomemo ancestry build` (the reference people
and their principal components), and plink2.

1. Read every panel score whose terms of use pass the licence rule (panel.py). Keep autosomal SNVs
   with a GRCh38 position from the catalog's harmonisation.
2. Look each position up in 1000 Genomes. A position with more than one record there (a second
   allele, or an indel starting at the same base) is dropped: with a third allele around, "2 minus
   ALT dosage" is no longer the number of effect alleles of a reference person.
   A row whose other allele is open (the authors gave none and the catalog inferred several, "C/T": the
   rsID has a third allele somewhere) takes it from that one record: the effect allele must be its REF or
   its ALT, on the plus strand, and the record's other base must be one of the inferred ones. No strand
   flip is tried for such a row, and a pair that comes out palindromic goes through the frequency rule
   like any other (`classify`; the share of each score's weight matched this way is stored as
   `other_allele_from_reference`). A row that cannot be settled this way is `other_allele_unresolved`.
3. Match alleles (model.match_alleles) and extract the matched sites for the East Asian reference
   people of the ancestry reference (same people, same order, so their stored principal components
   apply): founders by the pedigree file, with one of each pair of close relatives taken out by
   `genomemo ancestry build` (ancestry/panel.py, `find_relatives`).
4. Decide the palindromic SNVs with the reference people's allele frequencies (model.palindromic_keep).
5. Score the reference people on every score; check the arithmetic against `plink2 --score`
   (exactness) and place each of them against the others (calibration). Write prs_sites, prs_weights, prs_scores and
   keep the validation in the `sources` details of `prs_ref`.

Every row of every score lands in exactly one category, and the counts with their share of the
score's total absolute weight are stored, so a score that matched badly is visible.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq

from .. import config, db
from ..ancestry.panel import EAS_POPS, _plink2, kgp_dir, read_bed
from ..ancestry.run import REFERENCE_PEOPLE, reference_is_current
from ..config import DUCKDB_THREADS, physical_memory_gb
from . import model
from .panel import (
    FTP,
    Score,
    english_scores,
    licence_of,
    licence_verdict,
    load_panel,
    md5_ok,
    read_header,
    scoring_file,
    source_dir,
)

TABLES = ["prs_sites", "prs_weights", "prs_scores"]
AUTOSOMES = [str(i) for i in range(1, 23)]
BASES = {"A", "C", "G", "T"}
UNSUPPORTED_COLUMNS = ("is_haplotype", "is_diplotype", "is_interaction", "is_dominant", "is_recessive")
CATEGORIES = (
    "matched_same", "matched_flip", "matched_palindromic", "unmapped", "not_autosomal", "not_snv",
    "not_in_reference", "multi_record", "other_allele_unresolved", "mismatch", "palindromic_no_frequency",
    "palindromic_disagree",
)  # fmt: skip
SEVERAL = r"^[ACGT](/[ACGT])+$"  # an other allele the catalog inferred as several bases: "C/T"
BLOCK = 50_000  # reference people x sites as float64: 500 x 50,000 x 8 bytes = 200 MB
MIN_MATCHED_SHARE = 0.5  # below this something is wrong with names or builds, not with the score


def work() -> Path:
    return config.TMP / "prs"


def ref_prefix() -> Path:
    """The reference people's genotypes at the score sites (PLINK 1 files, beside the lake tables)."""
    return config.LAKE / "_prs" / "ref"


def people_fingerprint(iids: list[str]) -> str:
    """Which reference people, in which order: stored at build time, checked when a sample is run."""
    return hashlib.sha1("\n".join(iids).encode()).hexdigest()


def bed_blocks(prefix: Path, bed_rows: np.ndarray, cols: np.ndarray, step: int = BLOCK):
    for a in range(0, len(bed_rows), step):
        yield a, min(a + step, len(bed_rows)), read_bed(prefix, bed_rows[a : a + step], cols)


# --- 1. scoring files ----------------------------------------------------------------------


def read_scoring_file(path: Path) -> pl.DataFrame:
    """Rows of a harmonised scoring file in a fixed shape: row, rsid, chrom, pos, ea, oa, weight, f_file.

    chrom / pos are the catalog's GRCh38 harmonisation (hm_chr, hm_pos); oa falls back to the
    catalog's inferred other allele when the authors gave none. That can be several bases ("C/T"):
    `classify` settles those against the 1000 Genomes record.
    """
    header = read_header(path)
    if header.get("weight_type", "").strip().lower() in ("or", "hr", "odds ratio", "hazard ratio"):
        raise ValueError(f"{path.name}: weights are {header['weight_type']}, not log-scale effects")
    d = pl.read_csv(path, separator="\t", comment_prefix="#", infer_schema_length=0, quote_char=None)
    for c in UNSUPPORTED_COLUMNS:
        if c in d.columns and d[c].str.to_lowercase().is_in(["true", "1"]).any():
            raise ValueError(f"{path.name}: rows marked {c}; only additive scores are supported")
    freq = next((c for c in d.columns if c.lower().removeprefix("allelefrequency_effect_").replace(" ", "_")
                 in ("asian", "east_asian", "eas")), None)  # fmt: skip
    oa = pl.col("other_allele") if "other_allele" in d.columns else pl.lit(None, pl.String)
    inferred = pl.col("hm_inferOtherAllele") if "hm_inferOtherAllele" in d.columns else pl.lit(None, pl.String)
    rsid = [pl.col(c) for c in ("hm_rsID", "rsID") if c in d.columns]
    return d.select(
        row=pl.int_range(pl.len(), dtype=pl.Int32),
        rsid=pl.coalesce(rsid) if rsid else pl.lit(None, pl.String),
        chrom=pl.col("hm_chr"),
        pos=pl.col("hm_pos").cast(pl.Int64, strict=False),
        ea=pl.col("effect_allele").str.to_uppercase(),
        oa=pl.when(oa.is_not_null() & (oa != "")).then(oa).otherwise(inferred).str.to_uppercase(),
        weight=pl.col("effect_weight").cast(pl.Float64),
        f_file=pl.col(freq).cast(pl.Float64, strict=False) if freq else pl.lit(None, pl.Float64),
    )


def usable_scores(scores: list[Score]) -> tuple[list[dict[str, Any]], list[dict[str, str]]]:
    """(scores to build, scores left out with the reason)."""
    keep, out = [], []
    for s in scores:
        f = scoring_file(s.pgs_id)
        if not f.exists():
            out.append({"pgs_id": s.pgs_id, "reason": "scoring file not downloaded (genomemo prs fetch)"})
            continue
        if md5_ok(s.pgs_id) is False:
            out.append({"pgs_id": s.pgs_id, "reason": "md5 differs from the published digest"})
            continue
        terms, where = licence_of(s.pgs_id)
        allowed, why = licence_verdict(terms)
        if not allowed:
            out.append({"pgs_id": s.pgs_id, "reason": f"licence: {why}", "terms": terms or ""})
            continue
        h = read_header(f)
        keep.append({"score": s, "licence": terms, "licence_source": where, "licence_verdict": why,
                     "citation": h.get("citation"), "hm_date": h.get("HmPOS_date"),
                     "genome_build_original": h.get("genome_build")})  # fmt: skip
    return keep, out


# --- 2-4. matching -------------------------------------------------------------------------


def lookup_reference(con, rows: pl.DataFrame) -> pl.DataFrame:
    """Every 1000 Genomes record at the positions of the candidate rows: chrom, pos, kgp_id, ref, alt, n_rec."""
    kdir = kgp_dir()
    pos = rows.select("chrom", "pos").unique()
    con.register("want", pos.to_arrow())
    db.keep_join_order(con)
    got = con.sql(
        f"""
        SELECT v.c AS chrom, v.pos, v.id AS kgp_id, v.ref, v.alt
        FROM read_csv('{kdir / "all_hg38.pvar.zst"}', delim='\t', header=false, comment='#', quote='', escape='',
                      auto_detect=false, compression='zstd',
                      columns={{'c':'VARCHAR','pos':'BIGINT','id':'VARCHAR','ref':'VARCHAR','alt':'VARCHAR'}}) v
        SEMI JOIN want w ON v.c = w.chrom AND v.pos = w.pos
        """
    ).pl()
    con.execute("RESET disabled_optimizers")
    con.unregister("want")
    n_rec = got.group_by("chrom", "pos").agg(n_rec=pl.len())
    return got.join(n_rec, on=["chrom", "pos"]).unique(["chrom", "pos"], keep="first")


def classify(rows: pl.DataFrame, kgp: pl.DataFrame) -> pl.DataFrame:
    """Add ref, alt, kgp_id, category (before the palindromic decision), sign and oa_from_reference to every row.

    An other allele left open between several bases is taken from the one 1000 Genomes record at the position,
    when the effect allele is that record's REF or ALT and its other base is among the inferred ones. For a pair
    that is not palindromic a file on the minus strand cannot pass this by accident: the complements of two such
    bases are never the same two bases.
    """
    d = rows.join(kgp, on=["chrom", "pos"], how="left")
    several = pl.col("oa").str.contains(SEVERAL).fill_null(False)
    partner = (pl.when(pl.col("ea") == pl.col("alt")).then(pl.col("ref"))
               .when(pl.col("ea") == pl.col("ref")).then(pl.col("alt")))  # fmt: skip
    settled = (several & (pl.col("n_rec") == 1) & partner.is_in(list(BASES))
               & pl.col("oa").str.split("/").list.contains(partner)).fill_null(False)  # fmt: skip
    d = d.with_columns(oa_open=several & ~settled, oa_from_reference=settled,
                       oa=pl.when(settled).then(partner).otherwise(pl.col("oa")))  # fmt: skip
    oa_open = d["oa_open"].to_numpy()
    d = d.drop("oa_open")
    ea, oa = d["ea"].fill_null("").to_numpy(), d["oa"].fill_null("").to_numpy()
    ref, alt = d["ref"].fill_null("").to_numpy(), d["alt"].fill_null("").to_numpy()
    cat = np.full(d.height, "", dtype="<U24")
    unmapped = d["chrom"].is_null().to_numpy() | d["pos"].is_null().to_numpy()
    cat[unmapped] = "unmapped"
    auto = d["chrom"].is_in(AUTOSOMES).fill_null(False).to_numpy()
    cat[(cat == "") & ~auto] = "not_autosomal"
    snv = np.isin(ea, list(BASES)) & (np.isin(oa, list(BASES)) | oa_open)
    cat[(cat == "") & ~snv] = "not_snv"
    n_rec = d["n_rec"].fill_null(0).to_numpy()
    cat[(cat == "") & (n_rec == 0)] = "not_in_reference"
    cat[(cat == "") & (n_rec > 1)] = "multi_record"
    cat[(cat == "") & oa_open] = "other_allele_unresolved"
    kgp_snv = np.isin(ref, list(BASES)) & np.isin(alt, list(BASES))
    cat[(cat == "") & ~kgp_snv] = "mismatch"
    todo = np.flatnonzero(cat == "")
    sign = np.zeros(d.height, dtype=np.int8)
    kind, sg = model.match_alleles(ea[todo], oa[todo], ref[todo], alt[todo])
    cat[todo] = np.where(kind == "mismatch", "mismatch", np.where(kind == "palindromic", "palindromic", "matched_" + kind))
    sign[todo] = sg
    return d.with_columns(category=pl.Series(cat), sign=pl.Series(sign))


def extract_reference(con, sites: pl.DataFrame, iids: list[str]) -> Path:
    """The candidate sites for the reference people -> data/lake/_prs/ref.{bed,bim,fam}."""
    kdir = kgp_dir()
    wk = work()
    wk.mkdir(parents=True, exist_ok=True)
    pgen = wk / "all_hg38.pgen"
    if not pgen.exists():
        subprocess.run([_plink2(), "--zst-decompress", str(kdir / "all_hg38.pgen.zst"), str(pgen)],
                       check=True, capture_output=True)  # fmt: skip
    ranges = wk / "sites.bed1"
    sites.select("chrom", "pos", pl.col("pos").alias("end")).write_csv(ranges, separator="\t", include_header=False)
    keep = wk / "keep.txt"
    keep.write_text("\n".join(iids) + "\n")
    out = ref_prefix()
    out.parent.mkdir(parents=True, exist_ok=True)
    # --memory: see ancestry/panel.py (plink2 reserves its workspace up front).
    workspace = max(6500, int((physical_memory_gb() or 8.0) * 0.8 * 1024))
    cmd = [
        _plink2(), "--pgen", str(pgen), "--pvar", str(kdir / "all_hg38.pvar.zst"), "--psam", str(kdir / "all_hg38.psam"),
        "--allow-extra-chr", "--chr", "1-22", "--extract", "bed1", str(ranges), "--snps-only", "just-acgt",
        "--keep", str(keep), "--set-all-var-ids", "@:#:$r:$a", "--make-bed", "--out", str(out),
        "--threads", str(DUCKDB_THREADS), "--memory", str(workspace),
    ]  # fmt: skip
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"plink2 failed:\n{proc.stdout[-1500:]}\n{proc.stderr[-1500:]}")
    return out


def read_bim(prefix: Path) -> pl.DataFrame:
    """chrom, pos, ref, alt, bed_row of the extracted file (plink2 writes ALT as allele 1)."""
    b = pl.read_csv(prefix.with_suffix(".bim"), separator="\t", has_header=False, infer_schema_length=0,
                    new_columns=["chrom", "id", "cm", "pos", "a1", "a2"])  # fmt: skip
    return b.select("chrom", pl.col("pos").cast(pl.Int64), ref=pl.col("a2"), alt=pl.col("a1"),
                    bed_row=pl.int_range(pl.len(), dtype=pl.Int64))  # fmt: skip


def reference_columns(prefix: Path, iids: list[str]) -> np.ndarray:
    fam = [line.split()[1] for line in prefix.with_suffix(".fam").read_text().splitlines()]
    where = {iid: i for i, iid in enumerate(fam)}
    missing = [i for i in iids if i not in where]
    if missing:
        raise RuntimeError(f"{len(missing)} reference people missing from the extracted files, e.g. {missing[:3]}")
    return np.array([where[i] for i in iids], dtype=np.int64)


# --- 5. validation -------------------------------------------------------------------------


def plink2_scores(prefix: Path, weights: pl.DataFrame, pgs_id: str) -> dict[str, float]:
    """`plink2 --score` on the extracted reference, from the effect alleles as published (plus strand)."""
    wk = work()
    f = wk / f"score_{pgs_id}.tsv"
    weights.select("id", "a1", "weight").write_csv(f, separator="\t")
    out = wk / f"plink2_{pgs_id}"
    cmd = [_plink2(), "--bfile", str(prefix), "--score", str(f), "1", "2", "3", "header", "cols=+scoresums",
           "--out", str(out), "--threads", str(DUCKDB_THREADS)]  # fmt: skip
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"plink2 --score failed:\n{proc.stdout[-1500:]}\n{proc.stderr[-1500:]}")
    s = pl.read_csv(out.with_suffix(".sscore"), separator="\t")
    iid = "#IID" if "#IID" in s.columns else "IID"
    return dict(zip(s[iid].to_list(), s["SCORE1_SUM"].to_list()))


def build(keep_work: bool = False) -> dict[str, Any]:
    """The whole reference build. Returns the validation summary that is also stored in `sources`."""
    header, panel_scores = load_panel(lang="zh")  # the stored names are the Chinese ones, whatever GENOMEMO_LANG says
    scores, excluded = usable_scores(panel_scores)
    english = english_scores()
    for s in scores:
        s["score_en"] = english[s["score"].key] if english else None
    if not scores:
        raise RuntimeError("no usable score: run `genomemo prs fetch` first" + (f" ({excluded})" if excluded else ""))
    con = db.connect()
    if "ancestry_ref" not in db.lake_datasets():
        raise RuntimeError("the reference people come from the ancestry reference: run `genomemo ancestry build` first")
    if not reference_is_current(con):
        raise RuntimeError("the ancestry reference was built by an earlier version: run `genomemo ancestry build` first")
    people = con.sql(f"SELECT iid, population, pc1, pc2 {REFERENCE_PEOPLE}").pl()
    iids = people["iid"].to_list()

    frames = []
    for k, s in enumerate(scores):
        d = read_scoring_file(scoring_file(s["score"].pgs_id))
        frames.append(d.with_columns(score=pl.lit(k, pl.Int16)))
    rows = pl.concat(frames)
    candidates = rows.filter(pl.col("chrom").is_in(AUTOSOMES) & pl.col("pos").is_not_null() & pl.col("ea").is_in(list(BASES))
                             & (pl.col("oa").is_in(list(BASES)) | pl.col("oa").str.contains(SEVERAL)))  # fmt: skip
    rows = classify(rows, lookup_reference(con, candidates))

    # the reference people at every site some row could use
    usable = rows.filter(pl.col("category").is_in(["matched_same", "matched_flip", "palindromic"]))
    sites = usable.select("chrom", "pos", "ref", "alt", "kgp_id").unique(["chrom", "pos"]).sort(
        pl.col("chrom").cast(pl.Int32), "pos")
    prefix = extract_reference(con, sites, iids)
    sites = sites.join(read_bim(prefix), on=["chrom", "pos", "ref", "alt"], how="left")
    lost = sites.filter(pl.col("bed_row").is_null()).height
    if lost:
        raise RuntimeError(f"{lost} matched sites are missing from the extracted reference")
    cols = reference_columns(prefix, iids)
    out = assemble(
        rows, sites, scores, iids, people["population"].to_numpy(), people.select("pc1", "pc2").to_numpy(),
        blocks=lambda br: bed_blocks(prefix, br, cols), person=lambda br, i: read_bed(prefix, br, cols[[i]])[0],
        plink2=lambda pgs_id, pw: plink2_scores(prefix, pw, pgs_id),
    )  # fmt: skip
    write_tables(out["sites"], out["weights"], scores, out["score_rows"])
    kdir = kgp_dir()
    meta = db.META_DIR / "ancestry_ref.json"
    validation = {
        "panel_version": header["version"], "catalog_release": header["catalog_release"],
        "reference": ("1000 Genomes 30x, the East Asian reference people (CHB, CHS, CDX, JPT, KHV) of the ancestry "
                      "reference: founders by the pedigree file, one of each pair of close relatives taken out"),
        "ancestry_reference_version": json.loads(meta.read_text()).get("version") if meta.exists() else None,
        "reference_people_sha1": people_fingerprint(iids),
        **out["validation"], "excluded": excluded,
    }  # fmt: skip
    db.record_source(
        "prs_ref", "reference", version=f"PGS Catalog {header['catalog_release']} GRCh38 + 1000G {kdir.name}",
        source=source_dir(), url=FTP, n_rows=out["sites"].height, details=validation,
    )
    con.close()
    if not keep_work:
        shutil.rmtree(work(), ignore_errors=True)
    return validation


def assemble(rows: pl.DataFrame, sites: pl.DataFrame, scores: list[dict[str, Any]], iids: list[str], pops: np.ndarray,
             pcs: np.ndarray, *, blocks, person, plink2) -> dict[str, Any]:  # fmt: skip
    """Everything after the extraction: palindromic decisions, weights, reference scores, validation.

    `rows` are the classified scoring-file rows (`classify`), `sites` the candidate sites with their
    `bed_row` in the reference genotypes. Genotypes are read through `blocks(bed_rows)` (yields
    (start, stop, people x sites)) and `person(bed_rows, i)`; `plink2(pgs_id, weights)` scores the
    reference people independently from the published alleles. Passed in, so the tests can run this
    on simulated people.
    """
    af, missing = np.empty(sites.height), np.zeros(sites.height, dtype=bool)
    for a, b, g in blocks(sites["bed_row"].to_numpy()):
        missing[a:b] = (g < 0).any(axis=0)
        af[a:b] = np.where(g < 0, 0, g).sum(axis=0) / (2 * g.shape[0])
    sites = sites.with_columns(af_ref=pl.Series(af), ref_missing=pl.Series(missing))

    # palindromic SNVs: keep only with frequency evidence for the strand
    rows = rows.join(sites.select("chrom", "pos", "af_ref", "ref_missing"), on=["chrom", "pos"], how="left")
    f_file = rows["f_file"].fill_null(np.nan).to_numpy()
    cat = rows["category"].to_numpy().astype("<U24")
    pal = cat == "palindromic"
    keep = model.palindromic_keep(f_file, rows["af_ref"].fill_null(np.nan).to_numpy(), rows["sign"].to_numpy())
    cat[pal & keep] = "matched_palindromic"
    cat[pal & ~keep & ~np.isfinite(f_file)] = "palindromic_no_frequency"
    cat[pal & ~keep & np.isfinite(f_file)] = "palindromic_disagree"
    cat[np.char.startswith(cat, "matched_") & rows["ref_missing"].fill_null(False).to_numpy()] = "not_in_reference"
    rows = rows.with_columns(category=pl.Series(cat))

    used = rows.filter(pl.col("category").str.starts_with("matched_"))
    final_sites = (used.select("chrom", "pos").unique().join(sites, on=["chrom", "pos"])
                   .sort(pl.col("chrom").cast(pl.Int32), "pos").with_row_index("idx")
                   .with_columns(pl.col("idx").cast(pl.Int32)))  # fmt: skip
    w_alt, const = model.site_terms(used["weight"].to_numpy(), used["sign"].to_numpy())
    used = used.with_columns(w_alt=pl.Series(w_alt), const=pl.Series(const)).join(
        final_sites.select("chrom", "pos", "idx"), on=["chrom", "pos"])
    weights = (used.group_by("score", "idx")
               .agg(pl.col("w_alt").sum(), pl.col("const").sum(), abs_weight=pl.col("weight").abs().sum(),
                    n_rows=pl.len(), match=pl.col("category").first().str.replace("matched_", ""),
                    effect_allele=pl.col("ea").first(), other_allele=pl.col("oa").first(),
                    weight=pl.col("weight").first(), rsid=pl.col("rsid").first())
               .sort("score", "idx"))  # fmt: skip

    k_scores, m = len(scores), final_sites.height
    w_mat, c_mat = np.zeros((m, k_scores)), np.zeros((m, k_scores))
    wi, ws = weights["idx"].to_numpy(), weights["score"].to_numpy()
    w_mat[wi, ws] = weights["w_alt"].to_numpy()
    c_mat[wi, ws] = weights["const"].to_numpy()
    bed_rows = final_sites["bed_row"].to_numpy()
    _, r_full = model.reference_scores(blocks(bed_rows), w_mat, c_mat, np.ones(m, dtype=bool))

    # exactness: plink2 --score from the published alleles vs this code's two paths (one person at a
    # time through the sample path, everyone at once through the reference path)
    probe = [int(np.flatnonzero(pops == p)[0]) for p in ("CHB", "JPT") if (pops == p).any()] or [0]
    vectors = {i: person(bed_rows, i) for i in probe}
    comp = str.maketrans("ACGT", "TGCA")
    totals = rows.group_by("score").agg(total=pl.col("weight").abs().sum())
    total_abs = dict(zip(totals["score"].to_list(), totals["total"].to_list()))
    per_score: dict[str, Any] = {}
    score_rows = []
    for k, s in enumerate(scores):
        sc: Score = s["score"]
        mine = weights.filter(pl.col("score") == k).join(final_sites.select("idx", "chrom", "pos", "ref", "alt"), on="idx")
        # before plink2, which stops at an empty file when nothing matched (a file without the other allele)
        r = rows.filter(pl.col("score") == k)
        tot = total_abs[k]
        cats = {c: {"n": int((r["category"] == c).sum()),
                    "weight_share": round(float(r.filter(pl.col("category") == c)["weight"].abs().sum() / tot), 4)}
                for c in CATEGORIES}  # fmt: skip
        matched = r.filter(pl.col("category").str.starts_with("matched_"))
        matched_share = float(matched["weight"].abs().sum() / tot)
        from_ref = matched.filter(pl.col("oa_from_reference"))
        cats_from_ref = {"n": from_ref.height, "weight_share": round(float(from_ref["weight"].abs().sum() / tot), 4)}
        if matched_share < MIN_MATCHED_SHARE:
            raise RuntimeError(f"{sc.pgs_id}: only {matched_share:.0%} of the weight matched 1000 Genomes; that points "
                               f"to a naming or build mismatch, not to a poor score: {cats}")  # fmt: skip
        ids = pl.format("{}:{}:{}:{}", "chrom", "pos", "ref", "alt")
        dup = bool((mine["n_rows"] > 1).any())
        if dup:  # several rows on one site: compare in the ALT form, plink2 refuses duplicate IDs
            pw = mine.select(id=ids, a1=pl.col("alt"), weight=pl.col("w_alt"))
            offset = float(c_mat[:, k].sum())
        else:
            a1 = [e if mt != "flip" else e.translate(comp) for e, mt in zip(mine["effect_allele"], mine["match"])]
            pw = mine.select(id=ids, weight=pl.col("weight")).with_columns(a1=pl.Series(a1, dtype=pl.String))
            offset = 0.0
        p2 = plink2(sc.pgs_id, pw)
        p2v = np.array([p2[i] for i in iids]) + offset
        vec = {i: float(model.score_vector(vectors[i], w_mat, c_mat)[0][k]) for i in probe}
        sd = float(r_full[:, k].std(ddof=1))
        exact = {
            "people_vector_path": [iids[i] for i in probe],
            "max_abs_diff_vector": float(max(abs(vec[i] - p2v[i]) for i in probe)),
            "max_abs_diff_matrix": float(np.max(np.abs(r_full[:, k] - p2v))),
            "score_sd": sd, "compared_in_alt_form": dup,
        }  # fmt: skip
        exact["max_diff_in_sd"] = max(exact["max_abs_diff_vector"], exact["max_abs_diff_matrix"]) / sd if sd > 0 else None
        cal = model.calibration(r_full[:, k], pcs, pops, EAS_POPS)
        per_score[sc.pgs_id] = {"key": sc.key, "n_variants_file": r.height, "n_sites_matched": mine.height,
                                "matched_weight_share": round(matched_share, 4), "categories": cats,
                                "other_allele_from_reference": cats_from_ref,
                                "exactness": exact, "calibration": cal}  # fmt: skip
        score_rows.append({
            "position": k, "key": sc.key, "pgs_id": sc.pgs_id, "pgs_name": sc.pgs_name, "trait_en": sc.trait_en,
            "trait_zh": sc.trait_zh, "kind": sc.kind, "sex": sc.sex, "evidence": sc.evidence,
            "n_variants": sc.n_variants, "n_rows_file": r.height, "total_abs_weight": float(tot),
            "n_sites_matched": mine.height, "matched_weight_share": matched_share,
            "licence": s["licence"], "licence_source": s["licence_source"], "licence_verdict": s["licence_verdict"],
            "citation": s["citation"], "hm_date": s["hm_date"], "genome_build_original": s["genome_build_original"],
            "panel_json": json.dumps(sc.as_dict(), ensure_ascii=False),
            # the same entry with the English text of panels/en/prs.yaml (None without that file): `summarise` reads it
            "panel_json_en": json.dumps(s["score_en"].as_dict(), ensure_ascii=False) if s.get("score_en") else None,
            "matching_json": json.dumps(cats), "calibration_json": json.dumps(cal), "exactness_json": json.dumps(exact),
        })  # fmt: skip
    validation = {
        "n_reference_people": len(iids), "reference_by_population": {p: int((pops == p).sum()) for p in EAS_POPS},
        "n_sites": m, "palindromic_rule": (f"kept only with an Asian effect-allele frequency in the file that agrees "
                                           f"with the reference on the minor allele, both MAF <= {model.PALINDROMIC_MAX_MAF}"),
        "exactness_people": [iids[i] for i in probe], "scores": per_score,
    }  # fmt: skip
    return {"sites": final_sites, "weights": weights, "score_rows": score_rows, "validation": validation}


def write_tables(sites: pl.DataFrame, weights: pl.DataFrame, scores: list[dict], score_rows: list[dict]) -> None:
    lake = config.LAKE
    for name in TABLES:
        d = lake / name
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
    sites.select("idx", pl.concat_str(pl.lit("chr"), "chrom").alias("chrom"), pl.col("pos").cast(pl.Int32), "ref", "alt",
                 rsid=pl.col("kgp_id"), bed_row=pl.col("bed_row"), af_ref="af_ref").write_parquet(
        lake / "prs_sites" / "prs_sites.parquet", compression="zstd")  # fmt: skip
    ids = [s["score"].pgs_id for s in scores]
    weights.select(pgs_id=pl.col("score").replace_strict(dict(enumerate(ids)), return_dtype=pl.String), idx="idx",
                   w_alt="w_alt", const="const", abs_weight="abs_weight", n_rows="n_rows", match="match",
                   effect_allele="effect_allele", other_allele="other_allele", weight="weight",
                   rsid="rsid").write_parquet(lake / "prs_weights" / "prs_weights.parquet", compression="zstd")  # fmt: skip
    table = pa.Table.from_pylist(score_rows)
    if "panel_json_en" in table.column_names and pa.types.is_null(table.schema.field("panel_json_en").type):
        i = table.column_names.index("panel_json_en")  # no English file: a string column of nulls, not a null column
        table = table.set_column(i, "panel_json_en", pa.nulls(table.num_rows, pa.string()))
    pq.write_table(table, lake / "prs_scores" / "prs_scores.parquet", compression="zstd")
