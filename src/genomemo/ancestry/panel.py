"""Build the ancestry reference: a fixed panel of sites, and reference people typed at them.

Sources (both public, kept as downloaded under data/sources/)
  wbbc    Westlake BioBank for Chinese: allele frequencies of Han Chinese in four regions.
          Frequencies only, no individuals. The regions are very uneven: North 224 people,
          Central 50, South 4,035 (87% of the sequenced cohort is from Hunan and Jiangxi),
          Lingnan 63. Good for the direction of the north-south cline, poor as four separate
          reference groups.
  1000g   1000 Genomes high-coverage: 3,202 people from 26 populations with individual
          genotypes, among them Han from Beijing (CHB) and southern Han (CHS), Dai (CDX),
          Japanese (JPT) and Kinh Vietnamese (KHV).

The panel is chosen without looking at any sample, so every sample is measured on the same
ruler: autosomal SNVs that are biallelic and PASS in both sources, common in Han Chinese
(WBBC frequency 5-95%), outside three regions of long-range linkage, one per 10 kb window
(the one with the highest minor-allele frequency in WBBC as a whole). Sites are never
selected for differing between regions: picking sites by an observed difference and then
scoring with that same difference overstates how far apart the groups are.

Reference people (`find_relatives`; measured 2026-12-08, scripts and per-pair tables in
data/results/relatives_validation/)
  Founders only: people with no parent in the pedigree file, so the recorded children do not count
  twice. The pedigree file does not record every relative, so the founders are checked against each
  other: KING-robust kinship (robust to population structure) between every two founders of one
  continental group, on the panel sites. Above 0.0442, third degree (first cousins) or closer, one of
  the pair leaves: the person with the most such relatives first, on a tie the id that sorts last.
  - Why third degree and not second (0.0884): with only first- and second-degree pairs out, the 11
    people still in third-degree pairs carry up to three times their share of the squared loadings of
    components 5 to 12 (3-7% against 2%); with third-degree pairs out too, the kept member of each
    pair carries its chance share (at most 3% against 2%). It costs five more people (500 left, not 505).
    Among East Asians the next kinship below the cut-off is 0.040, the lowest above it 0.047.
  - Why every continental group: the other four hold related pairs too (AFR 26, SAS 9, AMR 5, EUR 5 at
    third degree or closer; 37 people out), they feed the continental mixture, and one rule for every
    reference person is simpler to state and audit. Taking them out moved the mixture shares of four test
    genomes by at most 0.0001, and a reference person's own-group share by at most 0.006 (100 fixed
    people per group, tables/mixture_scope.json).
  - East Asians: 18 pairs among the 512 founders (7 first degree, all full siblings by their shared
    genotypes, 2 second, 9 third), each within one population: CHS 14, CDX 4. 12 people leave (CHS 9,
    CDX 3): 500 reference people, CHB 103, CHS 103, CDX 89, JPT 104, KHV 101.
  - Checks: plink2 --make-king-table gives the same kinships (largest difference 5e-7, its rounding);
    plink2 --king-cutoff takes out as many people (49 of 2,583) and differs only in which member of a
    few pairs goes (4 people). An independent check with another estimator (Gram matrix on each population's own
    frequencies above 0.088) agrees on 17 of the 18 East Asian pairs; among the 500 left it finds one pair,
    which KING puts below the cut-off. The highest kinship left is 0.040, in CDX (0.0439 by that check, on
    its own site set): close to the cut-off, so which side such a pair falls on depends on the sites used.
  `ancestry_ref` keeps a row for every East Asian founder: `in_reference`, and for the people taken out
  `exclusion`, their `relatives` and `kinship_max`; the counts are in the `sources` details (`relatives`).

Principal components: N_PC = 2 are stored, and that is a measured choice (held-out tests,
summarised in the prs/model.py docstring), not a storage limit. Before the relatives were taken
out, 82-89% of the variance of components 3, 4 and 5 sat on the 21 related East Asians. Without them
no component follows a family; component 3 is the long-range linkage block around the chr11
centromere (one 1-Mb window holds 9% of its squared loadings), 4 the one around chr6's (5%), 5 is the
one further ancestry axis, Dai against Kinh (52% of its variance between populations), and from 6 on
the eigenvalues form a continuum.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .. import config, db
from ..config import DUCKDB_THREADS, physical_memory_gb
from ..ingest.freq import _info_float, _info_int, _read_vcf
from . import model

WINDOW = 10_000
MAF_MIN = 0.05
# Long-range linkage: a single block here would otherwise act like thousands of independent sites.
EXCLUDE = [
    ("chr6", 25_000_000, 35_000_000, "MHC"),
    ("chr8", 7_000_000, 13_000_000, "8p23.1 inversion"),
    ("chr17", 45_000_000, 47_000_000, "17q21.31 inversion"),
]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
EAS_POPS = ["CHB", "CHS", "CDX", "JPT", "KHV"]
WBBC_REGIONS = ["north", "central", "south", "lingnan"]  # along the cline, north to far south
MIX_STEP = 8  # the continental mixture uses every 8th site: continents differ so much that this is plenty
PCA_MAF = 0.01
# KING-robust kinship above this is third degree or closer (model.KING_DEGREES): one of each such pair leaves.
RELATIVE_CUTOFF = 0.0442
N_PC = 2
VALIDATION_PER_GROUP = 60
SEED = 20261205
TABLES = ["ancestry_sites", "ancestry_ref", "ancestry_model"]


def work() -> Path:
    return config.TMP / "ancestry"


def matrix_path() -> Path:
    """ALT dosage of the reference people at the panel sites: int8, (people in ref_order, sites in idx order)."""
    return config.LAKE / "_ancestry" / "ref_gt.npz"


def kgp_dir() -> Path:
    dirs = sorted((config.SOURCES / "1000g").glob("*"))
    if not dirs or not (dirs[-1] / "all_hg38.pgen.zst").exists():
        raise FileNotFoundError("No 1000 Genomes files. Run: genomemo fetch 1000g")
    return dirs[-1]


def _plink2() -> str:
    exe = shutil.which("plink2")
    if not exe:
        raise RuntimeError("plink2 not found on PATH. macOS: `brew install plink-ng`; Linux: the binaries at "
                           "https://www.cog-genomics.org/plink/2.0/ or conda `bioconda::plink2`.")
    return exe


def select_sites(con) -> int:
    """Choose the panel -> wk/panel.parquet (idx in genome order). Returns the number of sites."""
    wdir = config.SOURCES / "wbbc" / "GRCh38"
    kdir = kgp_dir()
    wk = work()
    wk.mkdir(parents=True, exist_ok=True)
    excluded = " OR ".join(f"(chrom = '{c}' AND pos BETWEEN {a} AND {b})" for c, a, b, _ in EXCLUDE)
    parts = []
    for c in AUTOSOMES:
        f = wdir / f"WBBC.{c}.GRCh38.vcf.gz"
        if not f.exists():
            raise FileNotFoundError(f"{f} (run: genomemo fetch wbbc)")
        out = wk / f"wbbc_{c}.parquet"
        con.execute(
            f"""
            COPY (
              SELECT chrom, pos, ref, alt, {_info_float('AF')} AS af,
                     {_info_float('North_AF')} AS af_north, {_info_float('Central_AF')} AS af_central,
                     {_info_float('South_AF')} AS af_south, {_info_float('Lingnan_AF')} AS af_lingnan,
                     {_info_int('North_AN')} AS an_north, {_info_int('Central_AN')} AS an_central,
                     {_info_int('South_AN')} AS an_south, {_info_int('Lingnan_AN')} AS an_lingnan,
                     "filter"
              FROM {_read_vcf(str(f))}
              QUALIFY count(*) OVER (PARTITION BY pos) = 1
            ) TO '{out}' (FORMAT parquet, COMPRESSION zstd)
            """
        )
        parts.append(out)
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE wbbc_c AS
        SELECT * EXCLUDE ("filter") FROM read_parquet('{wk}/wbbc_chr*.parquet')
        WHERE "filter" = 'PASS' AND length(ref) = 1 AND length(alt) = 1
          AND af BETWEEN {MAF_MIN} AND {1 - MAF_MIN}
          AND af_north IS NOT NULL AND af_south IS NOT NULL AND af_central IS NOT NULL AND af_lingnan IS NOT NULL
          AND NOT ({excluded})
        """
    )
    # Every 1000 Genomes record at a candidate position (any allele), so that a position carrying
    # a second allele there can be dropped: the big file streams past the hashed candidates.
    db.keep_join_order(con)
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE kgp_at AS
        SELECT 'chr' || v.c AS chrom, v.pos, v.id AS rsid, v.ref, v.alt
        FROM read_csv('{kdir / "all_hg38.pvar.zst"}', delim='\t', header=false, comment='#', quote='', escape='',
                      auto_detect=false, compression='zstd',
                      columns={{'c':'VARCHAR','pos':'INTEGER','id':'VARCHAR','ref':'VARCHAR','alt':'VARCHAR'}}) v
        SEMI JOIN (SELECT replace(chrom, 'chr', '') AS c, pos FROM wbbc_c) t USING (c, pos)
        """
    )
    con.execute("RESET disabled_optimizers")
    con.execute(
        f"""
        COPY (
          WITH k AS (SELECT * FROM kgp_at QUALIFY count(*) OVER (PARTITION BY chrom, pos) = 1),
          shared AS (
            SELECT w.*, k.rsid, least(w.af, 1 - w.af) AS maf
            FROM wbbc_c w JOIN k USING (chrom, pos, ref, alt)
          ),
          thinned AS (
            SELECT * FROM shared
            QUALIFY row_number() OVER (PARTITION BY chrom, pos // {WINDOW} ORDER BY maf DESC, pos) = 1
          )
          SELECT (row_number() OVER (ORDER BY CAST(replace(chrom, 'chr', '') AS INTEGER), pos) - 1)::INTEGER AS idx,
                 chrom, pos, ref, alt, nullif(rsid, '.') AS rsid, af AS af_wbbc,
                 af_north, af_central, af_south, af_lingnan, an_north, an_central, an_south, an_lingnan
          FROM thinned ORDER BY idx
        ) TO '{wk / "panel.parquet"}' (FORMAT parquet, COMPRESSION zstd)
        """
    )
    for p in parts:
        p.unlink()
    return con.execute(f"SELECT count(*) FROM read_parquet('{wk / 'panel.parquet'}')").fetchone()[0]


def extract_reference(con) -> Path:
    """Pull the panel sites for all 3,202 people out of the PLINK 2 files -> wk/kgp.{bed,bim,fam}."""
    kdir = kgp_dir()
    wk = work()
    pgen = wk / "all_hg38.pgen"
    if not pgen.exists():
        subprocess.run([_plink2(), "--zst-decompress", str(kdir / "all_hg38.pgen.zst"), str(pgen)],
                       check=True, capture_output=True)  # fmt: skip
    ranges = wk / "panel.bed1"
    con.execute(
        f"""COPY (SELECT replace(chrom, 'chr', ''), pos, pos FROM read_parquet('{wk / "panel.parquet"}') ORDER BY idx)
            TO '{ranges}' (FORMAT csv, DELIMITER '\t', HEADER false)"""
    )
    out = wk / "kgp"
    # --memory: plink2 reserves its workspace up front and its default (half of RAM) is too small to
    # index 75 million variant records on an 8 GB machine, although it then uses only about 2 GB.
    workspace = max(6500, int((physical_memory_gb() or 8.0) * 0.8 * 1024))
    cmd = [
        _plink2(), "--pgen", str(pgen), "--pvar", str(kdir / "all_hg38.pvar.zst"), "--psam", str(kdir / "all_hg38.psam"),
        "--allow-extra-chr", "--chr", "1-22", "--extract", "bed1", str(ranges), "--snps-only", "just-acgt",
        "--make-bed", "--out", str(out), "--threads", str(DUCKDB_THREADS), "--memory", str(workspace),
    ]  # fmt: skip
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"plink2 failed:\n{proc.stdout[-1500:]}\n{proc.stderr[-1500:]}")
    pgen.unlink()
    return out


def read_bed(prefix: Path, variant_rows: np.ndarray, sample_cols: np.ndarray) -> np.ndarray:
    """ALT dosage (0, 1, 2; -1 = missing) as int8, shape (len(sample_cols), len(variant_rows)).

    PLINK 1 .bed, variant-major: two bits per person, first person in the low bits of each byte.
    plink2 writes ALT as allele 1, so 00 = two ALT copies, 10 = one, 11 = none, 01 = missing.
    """
    n = len(prefix.with_suffix(".fam").read_text().splitlines())
    per_variant = (n + 3) // 4
    with open(prefix.with_suffix(".bed"), "rb") as fh:
        if fh.read(3) != b"\x6c\x1b\x01":
            raise ValueError(f"{prefix}.bed is not a variant-major PLINK .bed file")
    raw = np.memmap(prefix.with_suffix(".bed"), dtype=np.uint8, mode="r", offset=3).reshape(-1, per_variant)
    code = np.array([2, -1, 1, 0], dtype=np.int8)
    lut = code[(np.arange(256)[:, None] >> (2 * np.arange(4))) & 3]  # byte -> four dosages
    out = np.empty((len(sample_cols), len(variant_rows)), dtype=np.int8)
    step = 20_000
    for a in range(0, len(variant_rows), step):
        rows = variant_rows[a : a + step]
        block = lut[raw[rows]].reshape(len(rows), per_variant * 4)
        out[:, a : a + len(rows)] = block[:, sample_cols].T
    return out


def _read_people(kdir: Path, fam: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(iid, population, superpopulation, is_founder) in the order of the .fam file."""
    psam = (kdir / "all_hg38.psam").read_text().splitlines()
    rows = [line.split("\t") for line in psam if not line.startswith("#")]
    order = [line.split()[1] for line in fam.read_text().splitlines()]
    if [r[0] for r in rows] != order:
        raise RuntimeError("sample order differs between the .psam and the extracted .fam")
    iid = np.array([r[0] for r in rows])
    founder = np.array([r[1] == "0" and r[2] == "0" for r in rows])
    return iid, np.array([r[5] for r in rows]), np.array([r[4] for r in rows]), founder


def assemble(con) -> dict:
    """Frequencies, reference people, validation -> lake tables ancestry_sites, ancestry_ref, ancestry_model."""
    wk = work()
    t = con.execute(f"SELECT * FROM read_parquet('{wk / 'panel.parquet'}') ORDER BY idx").fetchnumpy()
    m = len(t["idx"])
    key = {(c, int(pos), r, a): i for i, (c, pos, r, a) in enumerate(zip(t["chrom"], t["pos"], t["ref"], t["alt"]))}
    bed_row = np.full(m, -1, dtype=np.int64)
    with open(wk / "kgp.bim") as fh:
        for r, line in enumerate(fh):
            c, _id, _cm, pos, a1, a2 = line.split()
            i = key.get(("chr" + c, int(pos), a2, a1))  # plink2 writes ALT as allele 1, REF as allele 2
            if i is not None:
                bed_row[i] = r
    if (bed_row < 0).any():
        raise RuntimeError(f"{int((bed_row < 0).sum())} panel sites are missing from the extracted reference")
    kdir = kgp_dir()
    iid, pop, sp, founder = _read_people(kdir, wk / "kgp.fam")
    cols = np.flatnonzero(founder)
    iid, pop, sp = iid[cols], pop[cols], sp[cols]
    g = read_bed(wk / "kgp", bed_row, cols)
    site_cols, ref_cols, constants, validation = reference_tables(g, iid, pop, sp, t)
    n_rows = write_reference(site_cols, ref_cols, constants)
    db.record_source(
        "ancestry_ref", "reference", version=f"1000G {kdir.name} + WBBC GRCh38", source=kdir,
        url="https://www.cog-genomics.org/plink/2.0/resources ; https://wbbc.westlake.edu.cn/",
        n_rows=n_rows, details=validation,
    )
    return validation


def find_relatives(g: np.ndarray, iid: np.ndarray, pop: np.ndarray, sp: np.ndarray,
                   cutoff: float = RELATIVE_CUTOFF) -> dict:  # fmt: skip
    """Close relatives among the founders, and who leaves so that no close pair is left.

    KING-robust kinship (`model.king_robust`) between every two people of one continental group, on the panel
    sites; above `cutoff` the pair is close, and `model.prune_relatives` decides who leaves. Pairs across
    continental groups are not looked at. Returns `keep` and, per person, `kinship_max` (highest kinship with
    anyone of the same group), `closest_degree` and `relatives` (ids above the cut-off, whoever stayed), plus
    `summary` for the `sources` details: pairs by group, population and degree, people out and left.
    """
    n = len(iid)
    keep = np.ones(n, dtype=bool)
    kin_max = np.full(n, np.nan)
    relatives: list[list[str]] = [[] for _ in range(n)]
    pairs: list[tuple[str, str, str]] = []  # (group, population label, degree)
    for k in sorted(set(sp.tolist())):
        idx = np.flatnonzero(sp == k)
        if len(idx) < 2:
            continue
        kin = model.king_robust(g[idx])
        keep[idx] = model.prune_relatives(kin, iid[idx], cutoff)
        np.fill_diagonal(kin, -np.inf)
        kin_max[idx] = kin.max(axis=1)
        for a, b in zip(*np.nonzero(np.triu(kin > cutoff, 1))):
            i, j = idx[a], idx[b]
            relatives[i].append(str(iid[j]))
            relatives[j].append(str(iid[i]))
            label = pop[i] if pop[i] == pop[j] else "/".join(sorted((str(pop[i]), str(pop[j]))))
            pairs.append((str(k), str(label), str(model.king_degree(float(kin[a, b])))))
    degree = np.array([model.king_degree(float(x)) if np.isfinite(x) else None for x in kin_max], dtype=object)

    def count(rows: list[tuple[str, str]]) -> dict[str, dict[str, int]]:
        out: dict[str, dict[str, int]] = {}
        for key, deg in rows:
            out.setdefault(key, {})
            out[key][deg] = out[key].get(deg, 0) + 1
        return out

    pops = sorted(set(pop.tolist()))
    summary = {
        "estimator": "KING-robust kinship (Manichaikul et al. 2010, PMID 20926424; the between-family form plink2 "
                     "--make-king computes), between every two founders of one continental group, on the panel sites",
        "cutoff": cutoff,
        "cutoff_degree": f"{next((d for d, low in model.KING_DEGREES if cutoff >= low), 'any')} degree or closer",
        "rule": "one of each close pair leaves: the person with the most close relatives still in first; on a tie, "
                "the id that sorts last",
        "n_founders": n, "n_pairs": len(pairs), "n_removed": int((~keep).sum()),
        "pairs_by_group": count([(gk, d) for gk, _, d in pairs]),
        "pairs_by_population": count([(lb, d) for _, lb, d in pairs]),
        "founders_by_population": {p: int((pop == p).sum()) for p in pops},
        "removed_by_population": {p: int(((pop == p) & ~keep).sum()) for p in pops},
        "reference_by_population": {p: int(((pop == p) & keep).sum()) for p in pops},
    }  # fmt: skip
    return {"keep": keep, "kinship_max": kin_max, "closest_degree": degree, "relatives": relatives, "summary": summary}


def reference_tables(g: np.ndarray, iid: np.ndarray, pop: np.ndarray, sp: np.ndarray, t: dict) -> tuple[dict, dict, dict, dict]:
    """Everything derived from the reference genotypes: (site columns, reference people, constants, validation).

    `g` is (people, sites) ALT dosage of the founders (people with no parent in the pedigree file), `pop` / `sp`
    their population and continental group, `t` the panel columns (alleles and the WBBC regional frequencies).
    One of each pair of close relatives is taken out first (`find_relatives`); everything after uses the people
    left. `ref_cols` holds the East Asian reference people, and under "excluded" the East Asian founders taken
    out, so the table keeps a row for each with the reason. No I/O, so the same code runs on simulated
    populations in the tests.
    """
    if (g < 0).any():
        raise RuntimeError("the reference has missing genotypes; this build expects the phased panel")
    m = g.shape[1]
    rng = np.random.default_rng(SEED)
    rel = find_relatives(g, iid, pop, sp, RELATIVE_CUTOFF)
    inref = rel["keep"]
    out_eas = np.flatnonzero((sp == "EAS") & ~inref)
    founder_pop = pop
    # people taken out get no group and no population, so that no frequency, mixture or PCA below counts them
    sp = np.where(inref, sp, "")
    pop = np.where(inref, pop, "")

    def freq_of(mask: np.ndarray) -> np.ndarray:
        return model.smooth_freq(g[mask].sum(axis=0, dtype=np.int64), 2 * int(mask.sum()))

    f_sup = {k: freq_of(sp == k) for k in SUPERPOPS}
    f_pop = {k: freq_of(pop == k) for k in EAS_POPS}
    e = np.flatnonzero(sp == "EAS")
    pe = pop[e]
    n_ref = len(e)

    # 1. the Han north-south direction: defined by WBBC, measured on people WBBC never saw
    wbbc = {k: t[f"af_{k}"].astype(np.float64) for k in WBBC_REGIONS}
    an = {k: float(t[f"an_{k}"].mean()) for k in WBBC_REGIONS}
    w, c = model.cline_weights(wbbc["north"], wbbc["south"])
    cline = np.array([model.cline_score(g[i], w, c) for i in e])
    marks = model.cline_marks(wbbc, w, c, an["north"], an["south"])
    odd = np.arange(m) % 2 == 1
    han = np.isin(pe, ["CHB", "CHS"])
    half_a = np.array([model.cline_score(g[i][odd], w[odd], c[odd]) for i in e[han]])
    half_b = np.array([model.cline_score(g[i][~odd], w[~odd], c[~odd]) for i in e[han]])
    r_half = float(np.corrcoef(half_a, half_b)[0, 1])

    # 2. nearest East Asian reference population, each person scored without themselves
    cnt = {k: g[pop == k].sum(axis=0, dtype=np.int64) for k in EAS_POPS}
    n_pop = {k: int((pop == k).sum()) for k in EAS_POPS}
    nearest = []
    for i in e:
        fr = np.stack([model.smooth_freq(cnt[k] - (g[i] if k == pop[i] else 0), 2 * (n_pop[k] - (k == pop[i])))
                       for k in EAS_POPS])  # fmt: skip
        nearest.append(EAS_POPS[int(np.argmax(model.log_likelihoods(g[i], fr)))])
    nearest = np.array(nearest)

    # 3. principal components of the East Asian reference people, leave-one-out
    in_pca = (f_sup["EAS"] > PCA_MAF) & (f_sup["EAS"] < 1 - PCA_MAF)
    k_mat = np.zeros((n_ref, n_ref))
    pca_sites = np.flatnonzero(in_pca)
    for a in range(0, len(pca_sites), 40_000):
        sl = pca_sites[a : a + 40_000]
        z = model.standardise(g[e][:, sl], f_sup["EAS"][sl])
        k_mat += (z @ z.T).astype(np.float64)
    k_mat /= len(pca_sites)
    vecs, vals = model.pca_from_gram(k_mat, N_PC)
    in_sample = vecs * np.sqrt(vals)
    loo = model.leave_one_out_scores(k_mat, N_PC)
    shrink = [float(np.polyfit(in_sample[:, j], loo[:, j], 1)[0]) for j in range(N_PC)]

    # 4. continental mixture, each person scored against frequencies computed without them
    in_mix = np.arange(m) % MIX_STEP == 0
    cnt_sup = {k: g[sp == k][:, in_mix].sum(axis=0, dtype=np.int64) for k in SUPERPOPS}
    n_sup = {k: int((sp == k).sum()) for k in SUPERPOPS}

    def mix_without(i: int) -> np.ndarray:
        gi = g[i][in_mix]
        fr = np.stack([model.smooth_freq(cnt_sup[k] - (gi if k == sp[i] else 0), 2 * (n_sup[k] - (k == sp[i])))
                       for k in SUPERPOPS])  # fmt: skip
        return model.mixture(gi, fr)[0]

    eas_share = np.array([mix_without(i)[SUPERPOPS.index("EAS")] for i in e])
    own_share = {"EAS": eas_share}
    for k in SUPERPOPS:
        if k != "EAS":
            members = np.flatnonzero(sp == k)
            pick = rng.choice(members, min(VALIDATION_PER_GROUP, len(members)), replace=False)
            own_share[k] = np.array([mix_without(i)[SUPERPOPS.index(k)] for i in pick])

    site_cols = {k: t[k] for k in ["idx", "chrom", "pos", "ref", "alt", "rsid", "af_wbbc", "af_north", "af_central",
                                   "af_south", "af_lingnan", "an_north", "an_central", "an_south", "an_lingnan"]}  # fmt: skip
    site_cols |= {f"af_{k.lower()}": f_sup[k] for k in SUPERPOPS} | {f"af_{k.lower()}": f_pop[k] for k in EAS_POPS}
    site_cols |= {"in_mixture": in_mix, "in_pca": in_pca}
    ref_cols = {
        "ref_order": np.arange(n_ref, dtype=np.int32), "iid": iid[e], "population": pe,
        "superpop": np.array(["EAS"] * n_ref), "cline_score": cline, "pc1": loo[:, 0], "pc2": loo[:, 1],
        "nearest_pop": nearest, "eas_share": eas_share, "u1": vecs[:, 0], "u2": vecs[:, 1],
        "k_mean": k_mat.mean(axis=0),
        "in_reference": pa.array([True] * n_ref), "exclusion": pa.array([None] * n_ref, pa.string()),
        "kinship_max": rel["kinship_max"][e], "closest_degree": pa.array(rel["closest_degree"][e].tolist(), pa.string()),
        "relatives": pa.array([rel["relatives"][i] for i in e], pa.list_(pa.string())),
        "gt": [g[i] for i in e],
        "excluded": [{"iid": str(iid[i]), "population": str(founder_pop[i]), "superpop": "EAS", "in_reference": False,
                      "exclusion": "close_relative", "kinship_max": float(rel["kinship_max"][i]),
                      "closest_degree": rel["closest_degree"][i], "relatives": rel["relatives"][i]} for i in out_eas],
    }  # fmt: skip
    constants = {f"mark.{k}": v for k, v in marks.items()} | {f"wbbc_an.{k}": v for k, v in an.items()}
    constants |= {"pca.eigenvalue1": float(vals[0]), "pca.eigenvalue2": float(vals[1]), "pca.grand_mean": float(k_mat.mean())}

    def spread(x: np.ndarray) -> dict:
        return {"n": len(x), "median": round(float(np.median(x)), 4), "p05": round(float(np.quantile(x, 0.05)), 4),
                "min": round(float(x.min()), 4)}  # fmt: skip

    validation = {
        "n_sites": m, "n_sites_mixture": int(in_mix.sum()), "n_sites_pca": int(in_pca.sum()),
        "n_founders": g.shape[0], "n_reference_all_groups": int(inref.sum()), "n_reference_people": n_ref,
        "relatives": rel["summary"],
        "cline_split_half_r": round(r_half, 4), "cline_reliability": round(2 * r_half / (1 + r_half), 4),
        "cline_by_population": {k: {"n": int((pe == k).sum()), "median": round(float(np.median(cline[pe == k])), 5),
                                    "p10": round(float(np.quantile(cline[pe == k], 0.1)), 5),
                                    "p90": round(float(np.quantile(cline[pe == k], 0.9)), 5)} for k in EAS_POPS},
        "cline_marks": {k: round(v, 5) for k, v in marks.items()},
        "cline_vs_pc1_r_han": round(float(np.corrcoef(cline[han], loo[han, 0])[0, 1]), 4),
        "nearest_pop_correct": {k: round(float((nearest[pe == k] == k).mean()), 3) for k in EAS_POPS},
        "nearest_pop_confusion": {k: {j: int(((pe == k) & (nearest == j)).sum()) for j in EAS_POPS} for k in EAS_POPS},
        "own_continent_share": {k: spread(v) for k, v in own_share.items()},
        "pca_shrink_if_projected_naively": [round(x, 3) for x in shrink],
        "pca_eigenvalues": [round(float(v), 3) for v in vals],
    }  # fmt: skip
    return site_cols, ref_cols, constants, validation


def _arrow(values) -> pa.Array:
    if isinstance(values, pa.Array):
        return values
    if isinstance(values, np.ndarray) and values.dtype.kind in "OU":
        return pa.array([None if v is None else str(v) for v in values])
    return pa.array(values)


def write_reference(site_cols: dict, ref_cols: dict, constants: dict) -> int:
    """Write the three tables and the genotype matrix. Returns the number of rows of `ancestry_ref`.

    `ancestry_ref` has a row for every East Asian founder: the reference people (`in_reference`, numbered by
    `ref_order` in the order of the matrix) and the ones taken out, with the reason and no analysis columns.
    """
    lake = config.LAKE
    for name in TABLES:
        d = lake / name
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
    pq.write_table(pa.table({k: _arrow(v) for k, v in site_cols.items()}),
                   lake / "ancestry_sites" / "ancestry_sites.parquet", compression="zstd")  # fmt: skip
    ref = pa.table({k: _arrow(v) for k, v in ref_cols.items() if k not in ("gt", "excluded")})
    out = ref_cols.get("excluded") or []
    if out:
        cols = [pa.array([r[f.name] for r in out], f.type) if f.name in out[0] else pa.nulls(len(out), f.type)
                for f in ref.schema]  # fmt: skip
        ref = pa.concat_tables([ref, pa.Table.from_arrays(cols, schema=ref.schema)])
    pq.write_table(ref, lake / "ancestry_ref" / "ancestry_ref.parquet", compression="zstd")
    # The reference people's genotypes are a matrix, not a table: kept beside the lake tables (a folder
    # starting with "_" is not exposed as a view), so that SQL over the lake never drags it along.
    matrix_path().parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(matrix_path(), gt=np.stack(ref_cols["gt"]), iid=np.array([str(v) for v in ref_cols["iid"]]))
    pq.write_table(pa.table({"key": pa.array(list(constants)), "value": pa.array([float(v) for v in constants.values()])}),
                   lake / "ancestry_model" / "ancestry_model.parquet", compression="zstd")  # fmt: skip
    return ref.num_rows


def build(keep_work: bool = False) -> dict:
    """The whole reference build: choose sites, extract the reference people, validate, write the lake."""
    con = db.scratch()
    select_sites(con)
    extract_reference(con)
    out = assemble(con)
    con.close()
    if not keep_work:
        shutil.rmtree(work(), ignore_errors=True)
    return out
