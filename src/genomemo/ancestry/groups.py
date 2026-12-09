"""A wider set of reference groups: which of them a genome is genetically most similar to.

This is an extension, added beside the three answers of `run.py` (continental mixture, nearest of
five East Asian 1000 Genomes populations, Han north-south position). Nothing it does changes
`ancestry_sites`, `ancestry_ref`, `ancestry_model`, `data/lake/_ancestry/` or the stored `ancestry`
rows: the polygenic-score reference is built on those and checks their fingerprint.

Source (public; `genomemo fetch hgdp_1kgp` gets the metadata, `genomemo ancestry build-groups` the
genotypes at the panel sites)
  gnomAD's HGDP + 1000 Genomes callset, v2 of the phased release (Koenig et al. 2024, Genome
  Research 34:796, doi 10.1101/gr.278378.123): 4,091 people of 78 populations, called together from
  the raw reads in one pipeline on GRCh38. One callset is what keeps a population from separating by
  project: the Human Genome Diversity Project people and the 1000 Genomes people went through the
  same calling, filtering and phasing. The genotypes are read straight off the published BCFs with a
  region query over HTTPS, only at the panel's sites (about 10 minutes, 275 MB kept), never the whole
  callset (3.6 TB as VCF, 20 GB as the phased BCFs).
  Terms, read on 2026-12-08 in the text behind gnomad.broadinstitute.org/policies, whose rendered page
  is a JavaScript application: broadinstitute/gnomad-browser, browser/about/policies/terms.md. "All
  data here are released openly and publicly for the benefit of the wider biomedical community", the
  primary data "available free of restrictions under the Creative Commons Zero Public Domain
  Dedication", and "All users of gnomAD data agree to not attempt to reidentify participants". The paper calls it an "unrestricted individual-level
  public release". Nothing downloaded is redistributed by this project.

Sites: the existing panel (`ancestry_sites`, 262,777 sites chosen without looking at any sample and
never by regional difference), as far as it is present in this callset: 214,714 sites match on
(chrom, pos, ref, alt), and the ones used are those polymorphic among the reference people. The
sites that are missing are the more strongly differentiated half of the panel (mean |AFR - EAS|
frequency difference 0.48 among the missing against 0.24 among the matched), which makes this
extension's job harder, not easier; within East Asia there is no such difference (mean |CHB - CDX|
0.062 matched against 0.062 missing).

Reference people: one of each pair of close relatives is taken out exactly as in `panel.py`
(`find_relatives`: KING-robust kinship above 0.0442, third degree or closer, within one continental
region; the person with the most close relatives goes first). 1000 Genomes people are founders only
(no parent in the pedigree file), HGDP has no pedigree. Two people with a contamination estimate
(freemix) above 5% are left out. `ancestry_group_ref` keeps a row for every candidate with
`in_reference` and the reason.
  The callset's own `sample_filters.all_samples_related` flag is stored per person and counted in the
  validation, but it is not used to exclude anyone. It marks relatedness against the whole callset, and
  in small isolated groups that is nearly everybody: acting on it would delete all three Oceanian
  groups (27 people, every one flagged) and push Mbuti and San below `MIN_GROUP`, while the pairs it
  would catch beyond the KING pass are background relatedness, not families. Of 108 flagged candidates
  the KING pass removes 31; it removes 62 more that the flag does not name, including first-degree
  pairs inside HGDP groups.

The score: a genome is placed by how close it is to each group's centre in standardised genotype
space. For group k with people j and sites i, score = (2 * mean_j <z, z_j> - mean_{j != l} <z_j, z_l>)
/ M, which is minus the squared distance to the group's centre up to a term that is the same for every
group; the group's own mean is taken without the diagonal, so a group of ten people is not pushed away
by its own sampling noise. Only sites whose genotype is known count (`genotype_sites_from`), and the
group sums are restricted to exactly those sites, so a sample with fewer known sites is compared on
the same footing.

Clusters, and what may be said (measured 2026-12-08). The hold-out, the known-answer test and the Fst values
are computed by the build and stored in the `sources` row `ancestry_groups` (`details`); the per-person
hold-out table is under data/results/ancestry_groups_validation/. Two checks marked "measured once" were
run by hand on that date and are not stored. The hold-out was recomputed with separately written
arithmetic (group sums built without each person): the same group, cluster and margin for all 3,374 people.
  Groups that cannot be told apart are reported together as a cluster, and the clusters are defined by
  the data, not by names: each reference person is held out in turn, scored against groups built
  without them, and two groups are merged when more than 5% of the people of the two are mistaken for
  the other. That is done on 20 random halves of the sites, and two groups stay apart only if they
  stay apart in most of those runs (`CO_CLUSTER_MAX`), so a cluster boundary that depends on which
  sites a sample happens to have is not drawn.
  The build keeps 3,374 of the 4,091 people (613 are children in the 1000 Genomes pedigree file, 93
  are the closer-relative side of a pair, 2 are contaminated, 9 belong to groups left with fewer than
  `MIN_GROUP` people), in 78 groups that fall into 49 clusters; 24 East Asian groups give 14 clusters.
  - Held out, at cluster level: 95.8% of the reference people land in their own cluster (96.2% of the
    East Asian ones; by region 93.5% AMR, 94.9% EUR, 95.7% CSA, 96.2% EAS, 96.7% MID, 97.3% AFR, 100%
    OCE). At group level it is 73.8% (60.8% East Asian), which is why a single group is never reported.
  - A cluster is named only when the margin between the best and the second cluster is above
    `MARGIN_MIN`; below that the answer is `unclear` and no group is named. The rule sets 9.8% of
    held-out people aside, and of those it does name 98.7% are in their own cluster (98.5% in East
    Asia). Below `MARGIN_MIN` the rate falls to 69%, which is what the cut-off is for.
  - These hold-out shares are on the optimistic side: the clusters and `MARGIN_MIN` were chosen on the
    same held-out people, and the allele frequencies and the site filter are computed once on all
    reference people (a held-out person still contributes about 1/3,374 of each frequency). The group
    centres themselves are exact: a test checks that a held-out person's score equals the score the
    same genome gets from sums built without them. The test below shares nothing with the reference.
  - Fewer known sites (random subsets of the 214,624): 25,000 and 50,000 sites both give 95.0% at
    cluster level, 100,000 give 95.7%, against 95.8% with all of them; the module refuses below
    `MIN_SITES` (50,000) with status too_few_sites.
  - Known-answer test (`known_answer`, stored): a reference built from the HGDP people only (867 people,
    52 groups, 39 clusters, made by the same rules), and every 1000 Genomes founder (2,553 people) placed
    in it. Nobody tested helped to choose a site, a centre, a cluster or the margin. The six populations
    the HGDP sampled under the same name (`SAME_NAME`, 628 people): 596 were named, 590 of them in the
    cluster of their namesake, and 32 came out unclear. By population: CHS 112 of 112 in the Han cluster;
    CHB 75 of 103 in it, 26 unclear, 2 Tu; JPT 101 of 102 with the HGDP Japanese, 1 unclear; CDX 83 of 92
    with the HGDP Dai, 5 unclear, 3 Cambodian, 1 Han; YRI 116 of 116 with Yoruba; TSI 103 of 103 in
    BergamoItalian+French+Tuscan. No 1000 Genomes East Asian was given a cluster outside East Asia (431
    inside, 79 unclear). Populations without a namesake go to a neighbour: GIH, ITU, PJL and STU to
    Pathan+Sindhi (101 of 101, 103 of 103, 103 of 103, 102 of 102), ESN to Yoruba (105 of 105), LWK to
    BantuKenya (95 of 95), GWD to Mandenka (115 of 117), FIN to Russian (91 of 98), PEL to Maya (82 of 87).
  - KHV (Kinh in Vietnam), a population the HGDP side does not hold, shows what happens to a group
    that is missing: 47 of 101 came out unclear and the rest were split between Dai (24), the Han
    cluster (17) and Cambodian (13). Nothing in such a result says the group is missing.
  - Admixed populations land on whichever single group is nearest, which is true but easy to misread:
    PUR and CLM go mostly to the European cluster, MXL splits between Maya and Hazara+Uygur, ACB and
    ASW go mostly to Yoruba. `report.groups_plain` drops the line to a hint when the continental answer is not
    at least 90% one group.
  - One population in the two projects (`same_name_fst`, stored): Hudson's Fst is -0.00002 for JPT
    against HGDP Japanese, -0.00013 for CHS against HGDP Han and -0.00006 for YRI against HGDP Yoruba,
    the size of splitting one population in two at random (-0.00013 to 0.00022) and far below two
    neighbouring populations of one project (CHB against CHS 0.00113). CHB against HGDP Han (0.00077),
    TSI against HGDP Tuscan (0.0009) and CDX against HGDP Dai (0.0016) are the size of neighbouring
    populations: different people sampled under one name, not a difference between the projects'
    pipelines, which would show against CHS and JPT as well. The clusters put each of these pairs
    together anyway: CHB+CHS+Han+NorthernHan+Tujia, JPT+Japanese, CDX+Dai.
  - Measured once: pooling one population's reference people from both projects and asking each
    held-out person which project they look like gives a balanced accuracy of 48.5% for JPT/Japanese
    and 44.0% for CHS/Han (chance is 50%, and 95% of 300 shuffled labellings stay below 60%), 69.3% for
    CHB/Han (above every shuffled labelling) and 73.4% for CDX/Dai (reached by 2% of them, with 8 HGDP
    people). The between-project frequency differences of JPT/Japanese, CHS/Han and CDX/Dai do not
    point the same way (correlations -0.006 to 0.011), which a pipeline effect would make them do.
  - Measured once, a check of the pipeline and not of the placement (these people are in the
    reference): the 500 East Asian reference people of `ancestry_ref`, whose genotypes come from the
    1000 Genomes PLINK release and not from this callset. For all 498 who are in both files the cluster
    and the nearest group are the same from either source (genotype concordance at the sites used:
    median 0.9999, lowest 0.9991).

What this cannot do
  - It names a reference group, never a person's ethnicity, nationality, a share of ancestry or a place
    of origin. The wording is "genetically most similar to the reference people of <group> in this
    dataset", and the reader-facing text is in `report.groups_plain`.
  - A group that is not among the reference groups cannot be recognised. The page lists the groups it
    holds; a genome from a group that is missing lands on a neighbour with no sign that anything is
    wrong, as KHV does above.
  - Group names are the dataset's own (HGDP's population labels as Bergstrom et al. 2020 revised them,
    and the 1000 Genomes population codes). They are sampling labels, not peoples.
  - Nothing here is a health statement, and it is outside the report's counts and top list.
"""

from __future__ import annotations

import itertools
import json
import os
import shutil
import subprocess
import time
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .. import config, db
from ..config import DUCKDB_THREADS, get_sample, physical_memory_gb
from ..genotype import genotype_sites_from
from ..queries import has_table
from . import model, panel

SOURCE_NAME = "hgdp_1kgp"
SOURCE_VERSION = "phased_haplotypes_v2"
BCF_URL = ("https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/"
           "hgdp1kgp_chr{c}.filtered.SNV_INDEL.phased.shapeit5.bcf")
META_FILE = "gnomad_meta_updated.tsv"
GROUPS_TABLE = "ancestry_groups"
REF_TABLE = "ancestry_group_ref"
MATCH_TABLE = "ancestry_group_match"
TABLES = [GROUPS_TABLE, REF_TABLE, MATCH_TABLE]

MIN_GROUP = 6  # a group with fewer reference people is not used: its centre is too noisy to defend
MAF_MIN = 0.01  # sites used: polymorphic among the reference people
PAIR_MAX = 0.05  # merge two groups when more than this share of their held-out people take the other
CO_CLUSTER_MAX = 0.5  # two groups stay apart only if they stay apart in more than this share of the runs
N_RESAMPLE = 20
MIN_SITES = 50_000  # below this the answer is too_few_sites (same floor as the rest of the module)
MARGIN_MIN = 0.004  # best minus second cluster score; below it no group is named (measured, see docstring)
FREEMIX_MAX = 0.05  # the callset's own contamination estimate
# 1000 Genomes populations that the HGDP sampled under the same name: the known answers of `known_answer`,
# and the pairs whose Fst says whether a population separates by project.
SAME_NAME = {"CHB": "Han", "CHS": "Han", "JPT": "Japanese", "CDX": "Dai", "YRI": "Yoruba", "TSI": "Tuscan"}
ABSENT_EXAMPLE = "KHV"  # an East Asian 1000 Genomes population the HGDP did not sample
NEIGHBOURS = ("CHB", "CHS")  # two neighbouring populations of one project: the scale to read those Fst values on
EPS = model.EPS


def work() -> Path:
    return config.TMP / "ancestry_groups"


def source_dir() -> Path:
    return config.SOURCES / SOURCE_NAME / SOURCE_VERSION


def extract_dir() -> Path:
    return source_dir() / "panel_extract"


def stats_path() -> Path:
    """Per-group sums of the standardised genotypes at the sites used (what scoring a new genome needs)."""
    return config.LAKE / "_ancestry_groups" / "group_stats.npz"


def validation_dir() -> Path:
    """Per-person validation tables: reference people, who was taken out, where each was placed."""
    return config.DATA / "results" / "ancestry_groups_validation"


class SourceMissing(RuntimeError):
    """The HGDP + 1000 Genomes metadata has not been downloaded on this machine."""


class ReferenceMissing(RuntimeError):
    """The wider reference groups have not been built on this machine."""


def source_ready() -> bool:
    return (source_dir() / META_FILE).exists()


def reference_ready() -> bool:
    tables = db.lake_datasets()
    return all(name in tables for name in (GROUPS_TABLE, REF_TABLE)) and stats_path().exists()


# --- the arithmetic (numpy only, so every piece is testable on simulated populations) ------------


def site_weights(p: np.ndarray) -> np.ndarray:
    """1 / sqrt(2p(1-p)): the same standardisation the principal components use."""
    return 1.0 / np.sqrt(2 * np.clip(p, EPS, 1 - EPS) * (1 - np.clip(p, EPS, 1 - EPS)))


def gram(ga: np.ndarray, gb: np.ndarray, p: np.ndarray, block: int = 20_000) -> np.ndarray:
    """Mean over sites of the product of standardised genotypes, for every pair of rows of ga and gb.

    An unknown genotype (-1) contributes 0, i.e. the population mean; callers that must not have any
    pass complete matrices. Blocked in float32: the sums stay far inside its precision.
    """
    m = ga.shape[1]
    w = site_weights(p).astype(np.float32)
    centre = (2 * p).astype(np.float32)
    out = np.zeros((ga.shape[0], gb.shape[0]))
    same = gb is ga
    for a in range(0, m, block):
        sl = slice(a, a + block)
        za = (ga[:, sl].astype(np.float32) - centre[sl]) * w[sl]
        za[ga[:, sl] < 0] = 0.0
        if same:
            zb = za
        else:
            zb = (gb[:, sl].astype(np.float32) - centre[sl]) * w[sl]
            zb[gb[:, sl] < 0] = 0.0
        out += (za @ zb.T).astype(np.float64)
    return out / m


def _within(k: np.ndarray, onehot: np.ndarray) -> np.ndarray:
    """Per group: the sum of the similarities between two different members."""
    return np.einsum("jg,jl,lg->g", onehot, k, onehot) - onehot.T @ np.diag(k)


def loo_scores(k: np.ndarray, groups: np.ndarray, n_groups: int) -> np.ndarray:
    """Every reference person scored against every group, each left out of their own group.

    A person who helped define a group's centre sits closer to it than a new person with the same
    ancestry would, and the smaller the group the larger that pull: leaving them out is what makes the
    held-out numbers describe a new genome.
    """
    onehot = (groups[:, None] == np.arange(n_groups)[None, :]).astype(np.float64)
    size = onehot.sum(axis=0)
    diag = np.diag(k)
    cross = k @ onehot
    within = _within(k, onehot)
    s = 2 * cross / size - within / (size * (size - 1))
    i = np.arange(k.shape[0])
    own_cross = cross[i, groups] - diag
    n_own = size[groups] - 1
    s[i, groups] = 2 * own_cross / n_own - (within[groups] - 2 * own_cross) / (n_own * (n_own - 1))
    return s


def group_sums(g: np.ndarray, p: np.ndarray, groups: np.ndarray, n_groups: int) -> tuple[np.ndarray, np.ndarray]:
    """Per group and site: the sum of the standardised genotypes and of their squares."""
    w = site_weights(p)
    a = np.zeros((n_groups, g.shape[1]))
    b = np.zeros((n_groups, g.shape[1]))
    for k in range(n_groups):
        z = (g[groups == k].astype(np.float64) - 2 * p) * w
        a[k] = z.sum(axis=0)
        b[k] = (z * z).sum(axis=0)
    return a, b


def scores_from_sums(gt: np.ndarray, p: np.ndarray, a: np.ndarray, b: np.ndarray, size: np.ndarray,
                     block: int = 20_000) -> np.ndarray:  # fmt: skip
    """One genome (-1 = genotype not known) against every group, on the sites whose genotype is known.

    The same score as `loo_scores` gives a held-out reference person, computed from the stored sums, so
    the groups are re-measured on exactly this genome's sites. Blocked over sites: the stored sums are
    (groups x sites) and copying them whole would cost a few hundred megabytes.
    """
    ok = gt >= 0
    m = int(ok.sum())
    cross = np.zeros(a.shape[0])
    within = np.zeros(a.shape[0])
    for start in range(0, len(gt), block):
        sl = slice(start, start + block)
        keep = ok[sl]
        if not keep.any():
            continue
        ps = p[sl][keep]
        z = (gt[sl][keep].astype(np.float64) - 2 * ps) * site_weights(ps)
        av = a[:, sl][:, keep].astype(np.float64)
        cross += av @ z
        within += (av * av).sum(axis=1) - b[:, sl][:, keep].astype(np.float64).sum(axis=1)
    return (2 * cross / size - within / (size * (size - 1))) / m


def scores_of_people(g: np.ndarray, rows: np.ndarray, cols: np.ndarray, p: np.ndarray, a: np.ndarray,
                     b: np.ndarray, size: np.ndarray, block: int = 20_000) -> np.ndarray:  # fmt: skip
    """`scores_from_sums` for many people at once, for complete genotypes: rows `rows` of `g` at columns `cols`.

    Used where a few thousand people of the callset are placed in a reference they are not part of.
    """
    cross = np.zeros((len(rows), a.shape[0]))
    for start in range(0, len(cols), block):
        sl = slice(start, start + block)
        z = (g[np.ix_(rows, cols[sl])].astype(np.float64) - 2 * p[sl]) * site_weights(p[sl])
        cross += z @ a[:, sl].astype(np.float64).T
    within = (a.astype(np.float64) ** 2).sum(axis=1) - b.astype(np.float64).sum(axis=1)
    return (2 * cross / size - within / (size * (size - 1))) / len(cols)


def confusion(true: np.ndarray, pred: np.ndarray, n_groups: int) -> np.ndarray:
    c = np.zeros((n_groups, n_groups), dtype=int)
    np.add.at(c, (true, pred), 1)
    return c


def merge_confused(c: np.ndarray, pair_max: float = PAIR_MAX) -> list[list[int]]:
    """Groups whose held-out people are mistaken for each other, merged into clusters.

    Repeatedly merge the two clusters with the highest mutual confusion (people of A placed in B plus
    people of B placed in A, over the people of both) while it is above `pair_max`. A group whose few
    misplaced people go to several different groups is not merged with any of them: that is scatter,
    not two groups that cannot be told apart.
    """
    clusters = [[k] for k in range(c.shape[0]) if c[k].sum() > 0]

    def between(a: list[int], b: list[int]) -> int:
        return int(c[np.ix_(a, b)].sum())

    def size(a: list[int]) -> int:
        return int(c[a].sum())

    while True:
        best, pair = 0.0, None
        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                mutual = (between(clusters[i], clusters[j]) + between(clusters[j], clusters[i])) / (
                    size(clusters[i]) + size(clusters[j])
                )
                if mutual > best:
                    best, pair = mutual, (i, j)
        if pair is None or best <= pair_max:
            return [sorted(c_) for c_ in clusters]
        i, j = pair
        clusters[i] = sorted(clusters[i] + clusters[j])
        del clusters[j]


def consensus_clusters(co: np.ndarray, threshold: float = CO_CLUSTER_MAX) -> list[list[int]]:
    """Clusters from how often two groups ended up together: merge a pair above `threshold`, transitively.

    `co[i, j]` is the share of the runs in which groups i and j were in one cluster. Two groups stay
    apart only when they stayed apart in most runs, so a boundary that depends on which sites were
    used is not drawn.
    """
    n = co.shape[0]
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i in range(n):
        for j in range(i + 1, n):
            if co[i, j] > threshold:
                a, b = find(i), find(j)
                if a != b:
                    parent[max(a, b)] = min(a, b)
    out: dict[int, list[int]] = {}
    for i in range(n):
        out.setdefault(find(i), []).append(i)
    return [sorted(v) for _, v in sorted(out.items())]


def cluster_scores(s: np.ndarray, clusters: list[list[int]]) -> np.ndarray:
    """A cluster's score is its best group's score: the nearest centre inside the cluster."""
    return np.stack([s[:, c].max(axis=1) for c in clusters], axis=1)


def read_group(s: np.ndarray, clusters: list[list[int]],
               margin_min: float = MARGIN_MIN) -> tuple[int, np.ndarray, float]:  # fmt: skip
    """One row of scores read as (cluster, the clusters by score, margin to the second).

    The cluster is -1 when the two nearest are closer together than `margin_min`: with ten people
    per group a difference that small is noise, and naming one of them would be a guess.
    """
    cs = cluster_scores(s[None, :], clusters)[0]
    order = np.argsort(cs)[::-1]
    margin = float(cs[order[0]] - cs[order[1]]) if len(order) > 1 else float("inf")
    return (int(order[0]) if margin >= margin_min else -1), order, margin


def best_group(s: np.ndarray, members: list[int]) -> int:
    """The group of a cluster whose centre is nearest: a detail of the reading, never reported alone."""
    return int(members[int(np.argmax(s[members]))])


def hudson_fst(g1: np.ndarray, g2: np.ndarray) -> float:
    """Hudson's Fst between two sets of genotypes at the same sites (Bhatia et al. 2013, ratio of averages)."""
    n1, n2 = 2 * g1.shape[0], 2 * g2.shape[0]
    p1, p2 = g1.sum(axis=0) / n1, g2.sum(axis=0) / n2
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    ok = den > 0
    return float(num[ok].sum() / den[ok].sum())


# --- building the reference ----------------------------------------------------------------------


def read_metadata(path: Path) -> dict[str, dict[str, str]]:
    """The callset's own sample table, by sample id."""
    import csv

    with open(path, newline="") as fh:
        return {r["s"]: r for r in csv.DictReader(fh, delimiter="\t")}


def extract_panel_sites(con, chroms: list[str] | None = None) -> dict[str, int]:
    """Region-query the panel's sites out of the published BCFs over HTTPS -> one BCF per chromosome.

    Only the panel's positions are asked for, so the transfer is the index plus the blocks that hold
    them (about 275 MB in all, ten minutes). Resumable: a chromosome already done is skipped.
    """
    from ..vcftools import require, require_bcftools

    require("bcftools")
    require_bcftools((1, 11), "a region query against an indexed BCF over HTTPS")
    if not source_ready():
        raise SourceMissing(f"no HGDP + 1000 Genomes metadata; run: genomemo fetch {SOURCE_NAME}")
    out = extract_dir()
    out.mkdir(parents=True, exist_ok=True)
    done: dict[str, int] = {}
    for c in chroms or [str(i) for i in range(1, 23)]:
        target = out / f"chr{c}.bcf"
        stamp = target.with_suffix(".bcf.done")
        if target.exists() and stamp.exists():
            done[c] = _count_records(target)
            continue
        sites = out / f"sites_chr{c}.tsv"
        con.execute(
            f"""COPY (SELECT chrom, pos FROM ancestry_sites WHERE chrom = 'chr{c}' ORDER BY pos)
                TO '{sites}' (FORMAT csv, DELIMITER '\t', HEADER false)"""
        )
        proc = subprocess.run(
            ["bcftools", "view", "--no-version", "-R", str(sites), "-Ob", "-o", str(target), BCF_URL.format(c=c)],
            capture_output=True, text=True, check=False,
        )  # fmt: skip
        if proc.returncode != 0:
            raise RuntimeError(f"bcftools could not read the public BCF of chr{c}:\n{proc.stderr[-1500:]}")
        n = _count_records(target)
        stamp.write_text(f"{n} records\n")
        done[c] = n
    return done


def _count_records(bcf: Path) -> int:
    """How many records one extract holds (the index knows; counting them is the fallback)."""
    subprocess.run(["bcftools", "index", "-f", str(bcf)], capture_output=True, text=True, check=False)
    out = subprocess.run(["bcftools", "index", "-n", str(bcf)], capture_output=True, text=True, check=False).stdout
    if out.strip().isdigit():
        return int(out.strip())
    return len(subprocess.run(["bcftools", "view", "-H", str(bcf)], capture_output=True, text=True,
                              check=True).stdout.splitlines())  # fmt: skip


def to_plink(prefix: Path) -> Path:
    """Concatenate the per-chromosome extracts and write a PLINK 1 fileset (plink2 does the decoding)."""
    exe = shutil.which("plink2")
    if not exe:
        raise RuntimeError("plink2 not found on PATH (the ancestry reference needs it): macOS `brew install plink-ng`")
    wk = work()
    wk.mkdir(parents=True, exist_ok=True)
    files = [extract_dir() / f"chr{i}.bcf" for i in range(1, 23)]
    missing = [f.name for f in files if not f.exists()]
    if missing:
        raise RuntimeError(f"the panel-site extract is incomplete ({', '.join(missing)}); run the build again")
    lst = wk / "parts.txt"
    lst.write_text("".join(f"{f}\n" for f in files))
    merged = wk / "all.bcf"
    subprocess.run(["bcftools", "concat", "--no-version", "-f", str(lst), "-Ob", "-o", str(merged)],
                   capture_output=True, text=True, check=True)  # fmt: skip
    workspace = max(2000, int((physical_memory_gb() or 8.0) * 0.3 * 1024))
    proc = subprocess.run(
        [exe, "--bcf", str(merged), "--make-bed", "--out", str(prefix), "--snps-only", "just-acgt",
         "--set-missing-var-ids", "@:#:$r:$a", "--new-id-max-allele-len", "50", "truncate",
         "--threads", str(DUCKDB_THREADS), "--memory", str(workspace)],
        capture_output=True, text=True, check=False,
    )  # fmt: skip
    if proc.returncode != 0:
        raise RuntimeError(f"plink2 failed:\n{proc.stdout[-1500:]}\n{proc.stderr[-1500:]}")
    merged.unlink(missing_ok=True)
    return prefix


def match_panel(prefix: Path, sites: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(genotypes, panel idx per column, sample ids): the extract read onto the panel's sites."""
    key = {(c, int(p), r, a): int(i)
           for i, c, p, r, a in zip(sites["idx"], sites["chrom"], sites["pos"], sites["ref"], sites["alt"])}  # fmt: skip
    rows: list[int] = []
    idx: list[int] = []
    seen: set[int] = set()
    with open(prefix.with_suffix(".bim")) as fh:
        for r, line in enumerate(fh):
            c, _id, _cm, pos, a1, a2 = line.split()
            i = key.get((c if c.startswith("chr") else "chr" + c, int(pos), a2, a1))  # plink2: allele 1 is ALT
            if i is None or i in seen:
                continue
            seen.add(i)
            rows.append(r)
            idx.append(i)
    order = np.argsort(idx)
    iid = np.array([line.split()[1] for line in prefix.with_suffix(".fam").read_text().splitlines()])
    g = panel.read_bed(prefix, np.array(rows)[order], np.arange(len(iid)))
    return g, np.array(idx)[order], iid


def kgp_founders() -> set[str]:
    """1000 Genomes people with no parent in the pedigree file (the same rule as `panel.py`)."""
    psam = panel.kgp_dir() / "all_hg38.psam"
    out = set()
    for line in psam.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if f[1] == "0" and f[2] == "0":
            out.add(f[0])
    return out


def choose_people(iid: np.ndarray, meta: dict[str, dict[str, str]], founders: set[str]) -> dict[str, Any]:
    """Candidates for the reference, with the labels every later step needs."""
    project = np.array([meta[s]["hgdp_tgp_meta.Project"] for s in iid])
    region = np.array([meta[s]["hgdp_tgp_meta.Genetic.region"] for s in iid])
    # HGDP labels as Bergstrom et al. 2020 revised them (the `population` column); 1000 Genomes keep their codes.
    pop = np.array([meta[s]["population"] if meta[s]["hgdp_tgp_meta.Project"] == "HGDP"
                    else meta[s]["hgdp_tgp_meta.Population"] for s in iid])  # fmt: skip
    freemix = np.array([float(meta[s]["bam_metrics.freemix"]) if meta[s]["bam_metrics.freemix"] not in ("NA", "")
                        else np.nan for s in iid])  # fmt: skip
    flagged = np.array([meta[s]["sample_filters.all_samples_related"] == "true" for s in iid])
    exclusion = np.array([""] * len(iid), dtype=object)
    exclusion[(project == "1000 Genomes") & ~np.isin(iid, list(founders))] = "child_in_pedigree"
    exclusion[(freemix > FREEMIX_MAX) & (exclusion == "")] = "contamination"
    return {"project": project, "region": region, "pop": pop, "freemix": freemix, "dataset_related_flag": flagged,
            "exclusion": exclusion}  # fmt: skip


def reference_tables(g: np.ndarray, iid: np.ndarray, people: dict[str, Any], panel_idx: np.ndarray,
                     seed: int = 20261208) -> tuple[dict, dict, dict, dict]:  # fmt: skip
    """Everything derived from the reference genotypes: (groups, people, model arrays, validation).

    `g` is (people, sites) ALT dosage of every candidate, `people` the labels from `choose_people`.
    No I/O, so the same code runs on simulated populations in the tests.
    """
    if (g < 0).any():
        raise RuntimeError("this build expects complete genotypes (the published callset is phased and complete)")
    rng = np.random.default_rng(seed)
    pop, region = people["pop"], people["region"]
    exclusion = np.array(people["exclusion"], dtype=object)
    cand = np.flatnonzero(exclusion == "")
    rel = panel.find_relatives(g[cand], iid[cand], pop[cand], region[cand], panel.RELATIVE_CUTOFF)
    exclusion[cand[~rel["keep"]]] = "close_relative"
    # a group too small to defend a centre of its own leaves, and so does every one of its people
    kept = exclusion == ""
    counts = {p: int(((pop == p) & kept).sum()) for p in sorted(set(pop.tolist()))}
    small = {p for p, n in counts.items() if n < MIN_GROUP}
    exclusion[kept & np.isin(pop, list(small))] = "group_too_small"
    ref = np.flatnonzero(exclusion == "")

    groups = sorted(set(pop[ref].tolist()))
    gi = {p: k for k, p in enumerate(groups)}
    grp = np.array([gi[p] for p in pop[ref]])
    n_groups = len(groups)
    p_all = g[ref].sum(axis=0) / (2 * len(ref))
    use = (p_all > MAF_MIN) & (p_all < 1 - MAF_MIN)
    gr = g[ref][:, use]
    pu = p_all[use]
    k_mat = gram(gr, gr, pu)
    scores = loo_scores(k_mat, grp, n_groups)
    pred = scores.argmax(axis=1)
    conf = confusion(grp, pred, n_groups)

    # clusters: the merge rule on 20 random halves of the sites, then what stayed together
    co = np.zeros((n_groups, n_groups))
    for _ in range(N_RESAMPLE):
        cols = np.sort(rng.choice(gr.shape[1], gr.shape[1] // 2, replace=False))
        k_half = gram(gr[:, cols], gr[:, cols], pu[cols])
        for members in merge_confused(confusion(grp, loo_scores(k_half, grp, n_groups).argmax(axis=1), n_groups)):
            co[np.ix_(members, members)] += 1
    co /= N_RESAMPLE
    clusters = consensus_clusters(co)
    cluster_of = np.zeros(n_groups, dtype=int)
    for c, members in enumerate(clusters):
        cluster_of[members] = c
    names = ["+".join(groups[k] for k in m) for m in clusters]

    cs = cluster_scores(scores, clusters)
    srt = np.sort(cs, axis=1)
    margin = srt[:, -1] - srt[:, -2]
    best_cluster = cs.argmax(axis=1)
    right_cluster = best_cluster == cluster_of[grp]
    named = margin >= MARGIN_MIN
    eas = region[ref] == "EAS"

    def rate(mask: np.ndarray, right: np.ndarray) -> float:
        return round(float(right[mask].mean()), 4) if mask.any() else float("nan")

    bins = [0.0, 0.002, 0.004, 0.008, 0.016, np.inf]
    by_margin = {}
    for lo, hi in itertools.pairwise(bins):
        m = (margin >= lo) & (margin < hi)
        by_margin[f"{lo}-{hi}"] = {"n": int(m.sum()), "cluster_correct": rate(m, right_cluster)}
    fewer = {}
    for m_sub in (25_000, 50_000, 100_000):
        if m_sub >= gr.shape[1]:
            continue
        cols = np.sort(rng.choice(gr.shape[1], m_sub, replace=False))
        s_sub = loo_scores(gram(gr[:, cols], gr[:, cols], pu[cols]), grp, n_groups)
        pr = s_sub.argmax(axis=1)
        ok_cl = cluster_scores(s_sub, clusters).argmax(axis=1) == cluster_of[grp]
        fewer[str(m_sub)] = {"group": rate(np.ones(len(grp), bool), pr == grp), "cluster": rate(np.ones(len(grp), bool), ok_cl),
                             "cluster_east_asia": rate(eas, ok_cl)}  # fmt: skip

    validation = {
        "n_sites_panel": len(panel_idx), "n_sites_used": int(use.sum()),
        "n_people_in_callset": int(g.shape[0]), "n_reference_people": len(ref), "n_groups": n_groups,
        "n_clusters": len(clusters), "clusters": names,
        "excluded": {k: int((exclusion == k).sum()) for k in sorted(set(exclusion.tolist())) if k},
        "relatives": rel["summary"],
        "dataset_related_flag_among_candidates": int(np.asarray(people["dataset_related_flag"])[cand].sum()),
        "flag_and_king_out": int((np.asarray(people["dataset_related_flag"])[cand] & ~rel["keep"]).sum()),
        "king_out_not_flagged": int((~np.asarray(people["dataset_related_flag"])[cand] & ~rel["keep"]).sum()),
        "loo_group": rate(np.ones(len(grp), bool), pred == grp), "loo_cluster": rate(np.ones(len(grp), bool), right_cluster),
        "loo_group_east_asia": rate(eas, pred == grp), "loo_cluster_east_asia": rate(eas, right_cluster),
        "loo_cluster_named": rate(named, right_cluster), "loo_cluster_named_east_asia": rate(named & eas, right_cluster),
        "share_unclear": round(float((~named).mean()), 4), "margin_min": MARGIN_MIN,
        "loo_by_margin": by_margin, "loo_fewer_sites": fewer,
        "loo_by_region": {r: {"n": int((region[ref] == r).sum()), "cluster": rate(region[ref] == r, right_cluster),
                              "group": rate(region[ref] == r, pred == grp)}
                          for r in sorted(set(region[ref].tolist()))},
        "co_cluster_unstable_pairs": int(((co > 0.0) & (co <= CO_CLUSTER_MAX)).sum() // 2),
    }
    per_group = {}
    for k, name in enumerate(groups):
        mine = grp == k
        per_group[name] = {
            "n": int(mine.sum()), "region": str(region[ref][mine][0]), "project": str(people["project"][ref][mine][0]),
            "cluster": names[cluster_of[k]],
            "own_group": [int(conf[k, k]), int(mine.sum())],
            "own_cluster": [int(right_cluster[mine].sum()), int(mine.sum())],
            "placed_in": {groups[j]: int(conf[k, j]) for j in np.flatnonzero(conf[k]) if j != k},
        }
    validation["groups"] = per_group

    a_sums, b_sums = group_sums(gr, pu, grp, n_groups)
    size = np.array([int((grp == k).sum()) for k in range(n_groups)], dtype=np.int32)
    group_cols = {
        "group": groups, "cluster": [names[cluster_of[k]] for k in range(n_groups)],
        "cluster_id": [int(cluster_of[k]) for k in range(n_groups)],
        "region": [per_group[p]["region"] for p in groups], "project": [per_group[p]["project"] for p in groups],
        "n_people": size.tolist(),
        "loo_own_group": [per_group[p]["own_group"][0] for p in groups],
        "loo_own_cluster": [per_group[p]["own_cluster"][0] for p in groups],
    }
    ref_cols = {
        "iid": iid.tolist(), "project": people["project"].tolist(), "population": pop.tolist(),
        "region": region.tolist(), "in_reference": (exclusion == "").tolist(),
        "exclusion": [x or None for x in exclusion.tolist()],
        "dataset_related_flag": np.asarray(people["dataset_related_flag"]).tolist(),
        "freemix": [None if np.isnan(x) else float(x) for x in people["freemix"]],
    }
    full = {k: [None] * len(iid) for k in ("kinship_max", "closest_degree", "relatives", "placed_group",
                                           "placed_cluster", "margin")}  # fmt: skip
    for n, i in enumerate(cand):
        full["kinship_max"][i] = None if np.isnan(rel["kinship_max"][n]) else float(rel["kinship_max"][n])
        full["closest_degree"][i] = rel["closest_degree"][n]
        full["relatives"][i] = list(rel["relatives"][n])
    for n, i in enumerate(ref):
        full["placed_group"][i] = groups[int(pred[n])]
        full["placed_cluster"][i] = names[int(best_cluster[n])]
        full["margin"][i] = float(margin[n])
    ref_cols |= full
    arrays = {"panel_idx": panel_idx[use].astype(np.int32), "p": pu.astype(np.float32),
              "a": a_sums.astype(np.float32), "b": b_sums.astype(np.float32), "size": size,
              "groups": np.array(groups), "cluster_of": cluster_of.astype(np.int32),
              "cluster_names": np.array(names)}  # fmt: skip
    return group_cols, ref_cols, arrays, validation


def known_answer(g: np.ndarray, iid: np.ndarray, people: dict[str, Any], panel_idx: np.ndarray) -> dict[str, Any]:
    """The test with no leak: the 1000 Genomes people against a reference built from the HGDP people only.

    The reference, its clusters and the margin rule are made exactly as in `reference_tables`, from the HGDP
    people alone, and then every 1000 Genomes founder is placed in it: nobody tested helped to choose a site, a
    group centre, a cluster or the margin. A 1000 Genomes population that the HGDP sampled under the same name
    (`SAME_NAME`) has a known answer, the cluster that holds its namesake; `ABSENT_EXAMPLE` shows what happens
    to a population the reference does not hold. Counts only, no person.
    """
    project = np.asarray(people["project"])
    base = np.array(people["exclusion"], dtype=object)
    only = base.copy()
    only[(project != "HGDP") & (only == "")] = "other_project"
    _groups, _ref, arr, val = reference_tables(g, iid, people | {"exclusion": only}, panel_idx)
    cols = np.flatnonzero(np.isin(panel_idx, arr["panel_idx"]))
    names = [str(x) for x in arr["cluster_names"]]
    clusters = [list(np.flatnonzero(arr["cluster_of"] == c)) for c in range(len(names))]
    test = np.flatnonzero((project != "HGDP") & (base == ""))
    s = scores_of_people(g, test, cols, arr["p"].astype(np.float64), arr["a"], arr["b"],
                         arr["size"].astype(np.float64))  # fmt: skip
    cs = cluster_scores(s, clusters)
    order = np.argsort(cs, axis=1)
    row = np.arange(len(test))
    margin = cs[row, order[:, -1]] - cs[row, order[:, -2]]
    label = np.where(margin >= MARGIN_MIN, np.array(names, dtype=object)[order[:, -1]], "unclear")
    pop = np.asarray(people["pop"])[test]
    by_pop = {q: dict(Counter(label[pop == q].tolist()).most_common()) for q in sorted(set(pop.tolist()))}

    def tally(q: str, home: str | None) -> dict[str, Any]:
        mine = label[pop == q]
        unclear = int((mine == "unclear").sum())
        right = int((mine == home).sum()) if home else 0
        return {"n": len(mine), "cluster": home, "named_right": right, "named_wrong": len(mine) - unclear - right,
                "unclear": unclear}  # fmt: skip

    same = {q: tally(q, next((n for n in names if namesake in n.split("+")), None))
            for q, namesake in SAME_NAME.items() if q in by_pop}  # fmt: skip
    total = {k: int(sum(v[k] for v in same.values())) for k in ("n", "named_right", "named_wrong", "unclear")}
    absent = by_pop.get(ABSENT_EXAMPLE, {})
    return {
        "reference": {"people": val["n_reference_people"], "groups": val["n_groups"], "clusters": val["n_clusters"]},
        "n_tested": len(test), "same_name": same, "same_name_total": total,
        "absent": {"population": ABSENT_EXAMPLE, "n": int(sum(absent.values())), "unclear": int(absent.get("unclear", 0)),
                   "clusters_named": len([k for k in absent if k != "unclear"])},
        "by_population": by_pop,
    }  # fmt: skip


def same_name_fst(g: np.ndarray, pop: np.ndarray, in_reference: np.ndarray, cols: np.ndarray) -> dict[str, Any]:
    """Hudson's Fst between a population's reference people in the two projects, with what to read it against:
    two neighbouring populations of one project, and one population split in two at random."""

    def of(name: str) -> np.ndarray:
        return g[np.ix_(np.flatnonzero(in_reference & (pop == name)), cols)]

    out: dict[str, Any] = {"same_name": {f"{a}|{b}": round(hudson_fst(of(a), of(b)), 5) for a, b in SAME_NAME.items()
                                         if (in_reference & (pop == a)).any() and (in_reference & (pop == b)).any()}}  # fmt: skip
    a, b = NEIGHBOURS
    if (in_reference & (pop == a)).any() and (in_reference & (pop == b)).any():
        out["neighbours"] = {f"{a}|{b}": round(hudson_fst(of(a), of(b)), 5)}
        rng = np.random.default_rng(20261208)
        halves = []
        for name in NEIGHBOURS:
            x = of(name)
            for _ in range(5):
                perm = rng.permutation(x.shape[0])
                halves.append(hudson_fst(x[perm[: len(perm) // 2]], x[perm[len(perm) // 2:]]))
        out["random_halves"] = [round(min(halves), 5), round(max(halves), 5)]
    return out


REF_SCHEMA = pa.schema([
    ("iid", pa.string()), ("project", pa.string()), ("population", pa.string()), ("region", pa.string()),
    ("in_reference", pa.bool_()), ("exclusion", pa.string()), ("dataset_related_flag", pa.bool_()),
    ("freemix", pa.float64()), ("kinship_max", pa.float64()), ("closest_degree", pa.string()),
    ("relatives", pa.list_(pa.string())), ("placed_group", pa.string()), ("placed_cluster", pa.string()),
    ("margin", pa.float64()),
])  # fmt: skip
GROUPS_SCHEMA = pa.schema([
    ("group", pa.string()), ("cluster", pa.string()), ("cluster_id", pa.int32()), ("region", pa.string()),
    ("project", pa.string()), ("n_people", pa.int32()), ("loo_own_group", pa.int32()), ("loo_own_cluster", pa.int32()),
])  # fmt: skip


def write_reference(group_cols: dict, ref_cols: dict, arrays: dict) -> int:
    """Write the two tables and the per-group sums. Returns the number of rows of `ancestry_groups`."""
    for name in (GROUPS_TABLE, REF_TABLE):
        d = config.LAKE / name
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
    pq.write_table(pa.table({k: pa.array(v) for k, v in group_cols.items()}, schema=GROUPS_SCHEMA),
                   config.LAKE / GROUPS_TABLE / f"{GROUPS_TABLE}.parquet", compression="zstd")  # fmt: skip
    pq.write_table(pa.table({k: pa.array(v, REF_SCHEMA.field(k).type) for k, v in ref_cols.items()}, schema=REF_SCHEMA),
                   config.LAKE / REF_TABLE / f"{REF_TABLE}.parquet", compression="zstd")  # fmt: skip
    stats_path().parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(stats_path(), **arrays)
    return len(group_cols["group"])


def _save_validation(ref_cols: dict, validation: dict) -> Path:
    """Per-person rows and the summary, under data/results (never in the lake's reader-facing tables)."""
    out = validation_dir()
    out.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table({k: pa.array(v, REF_SCHEMA.field(k).type) for k, v in ref_cols.items()}, schema=REF_SCHEMA),
                   out / "reference_people.parquet", compression="zstd")  # fmt: skip
    (out / "summary.json").write_text(json.dumps(validation, indent=1, ensure_ascii=False))
    return out


def build(keep_work: bool = False) -> dict:
    """The whole extension build: region-query the panel sites, choose people, validate, write the lake."""
    t0 = time.time()
    con = db.connect()
    if "ancestry_sites" not in db.lake_datasets():
        raise ReferenceMissing("the ancestry panel is missing; run `genomemo ancestry build` first")
    records = extract_panel_sites(con)
    prefix = to_plink(work() / "hgdp1kgp_panel")
    sites = con.execute("SELECT idx, chrom, pos, ref, alt FROM ancestry_sites ORDER BY idx").fetchnumpy()
    g, panel_idx, iid = match_panel(prefix, sites)
    meta = read_metadata(source_dir() / META_FILE)
    unknown = [s for s in iid if s not in meta]
    if unknown:
        raise RuntimeError(f"{len(unknown)} people of the callset are not in {META_FILE}: re-download the metadata")
    people = choose_people(iid, meta, kgp_founders())
    group_cols, ref_cols, arrays, validation = reference_tables(g, iid, people, panel_idx)
    n_rows = write_reference(group_cols, ref_cols, arrays)
    validation["known_answer"] = known_answer(g, iid, people, panel_idx)
    validation["fst"] = same_name_fst(g, np.asarray(ref_cols["population"]), np.asarray(ref_cols["in_reference"]),
                                      np.flatnonzero(np.isin(panel_idx, arrays["panel_idx"])))  # fmt: skip
    validation["records_extracted"] = int(sum(records.values()))
    validation["seconds"] = round(time.time() - t0)
    _save_validation(ref_cols, validation)
    db.record_source(
        GROUPS_TABLE, "reference", version=f"gnomAD HGDP+1KGP {SOURCE_VERSION}", source=source_dir(),
        url="https://gnomad.broadinstitute.org/downloads#v3-hgdp-1kg",
        n_rows=n_rows, details={k: v for k, v in validation.items() if k != "groups"},
    )
    con.close()
    if not keep_work:
        shutil.rmtree(work(), ignore_errors=True)
    printed = {k: v for k, v in validation.items() if k not in ("groups", "relatives", "loo_by_margin", "known_answer")}
    return printed | {"known_answer_same_name": validation["known_answer"]["same_name_total"]}


# --- one sample -----------------------------------------------------------------------------------

MATCH_SCHEMA = pa.schema([
    ("status", pa.string()), ("n_sites", pa.int32()), ("n_assessed", pa.int32()),
    ("cluster", pa.string()), ("groups_in_cluster", pa.list_(pa.string())), ("group", pa.string()),
    ("second_cluster", pa.string()), ("margin", pa.float64()),
    ("top", pa.list_(pa.struct([("cluster", pa.string()), ("group", pa.string()), ("score", pa.float64())]))),
    ("notes", pa.list_(pa.string())), ("reference_version", pa.string()), ("computed_at", pa.string()),
])  # fmt: skip
NO_CALLABLE_NOTE = ("this sample has no callable-region information: without it only the carried alleles are seen, "
                    "which would bias the comparison, so none was made")  # fmt: skip


def load_reference() -> dict[str, Any]:
    if not reference_ready():
        raise ReferenceMissing(
            f"the wider reference groups are not built; run `genomemo fetch {SOURCE_NAME}` and "
            "`genomemo ancestry build-groups`"
        )
    z = np.load(stats_path(), allow_pickle=False)
    meta_path = db.META_DIR / f"{GROUPS_TABLE}.json"
    version = json.loads(meta_path.read_text()).get("version") if meta_path.exists() else None
    return {"panel_idx": z["panel_idx"], "p": z["p"].astype(np.float64), "a": z["a"], "b": z["b"],
            "size": z["size"].astype(np.float64), "groups": [str(x) for x in z["groups"]],
            "cluster_of": z["cluster_of"], "cluster_names": [str(x) for x in z["cluster_names"]],
            "version": version}  # fmt: skip


def analyse(gt: np.ndarray, reference: dict[str, Any]) -> dict[str, Any]:
    """Place one genotype vector (over the extension's sites) among the reference groups. No I/O."""
    ok = gt >= 0
    out: dict[str, Any] = {"n_sites": len(gt), "n_assessed": int(ok.sum()), "notes": []}
    if out["n_assessed"] < MIN_SITES:
        out["status"] = "too_few_sites"
        out["notes"].append(
            f"only {out['n_assessed']} of {len(gt)} sites could be assessed (at least {MIN_SITES} needed)"
        )
        return out
    s = scores_from_sums(gt, reference["p"], reference["a"], reference["b"], reference["size"])
    clusters = [list(np.flatnonzero(reference["cluster_of"] == c)) for c in range(len(reference["cluster_names"]))]
    cs = cluster_scores(s[None, :], clusters)[0]
    best, order, margin = read_group(s, clusters)
    out |= {
        "margin": margin, "second_cluster": reference["cluster_names"][int(order[1])],
        "top": [{"cluster": reference["cluster_names"][int(c)],
                 "group": reference["groups"][best_group(s, clusters[int(c)])],
                 "score": float(cs[int(c)])} for c in order[:5]],
    }  # fmt: skip
    if best < 0:
        out["status"] = "unclear"
        out["notes"].append(
            f"the two closest clusters are {margin:.4f} apart, below the {MARGIN_MIN} this method needs to name one"
        )
        return out
    out |= {"status": "ok", "cluster": reference["cluster_names"][best],
            "groups_in_cluster": [reference["groups"][k] for k in clusters[best]],
            "group": reference["groups"][best_group(s, clusters[best])]}  # fmt: skip
    return out


def sample_genotypes(con, sample: str, panel_idx: np.ndarray) -> np.ndarray:
    """ALT dosage at the extension's sites, -1 where the genotype is not known with confidence.

    The same rule as everywhere else (`genotype_sites_from`): a carried allele that passes the quality
    checks, or no record at a callable site. Whether a site is callable does not depend on the
    genotype, so the sites that drop out do not tilt the comparison towards either allele.
    """
    idx = con.execute("SELECT idx FROM ancestry_sites ORDER BY idx").fetchnumpy()["idx"]
    rows = genotype_sites_from(con, sample, "SELECT idx, NULL, chrom, pos, ref, alt FROM ancestry_sites")
    # the rows come back in idx order, and the extension uses the panel sites the callset also holds
    dosage = np.full(int(idx.max()) + 1, -1, dtype=np.int8)
    for i, r in zip(idx, rows):
        if r["confident"] and r["status"] in ("hom_ref", "het", "hom"):
            dosage[int(i)] = r["dosage"]
    return dosage[panel_idx]


def write_row(sample: str, row: dict[str, Any]) -> str:
    out_dir = config.LAKE / MATCH_TABLE / f"sample={sample}"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{MATCH_TABLE}.parquet"
    tmp = out.with_suffix(".tmp.parquet")
    pq.write_table(pa.Table.from_pylist([{f.name: row.get(f.name) for f in MATCH_SCHEMA}], schema=MATCH_SCHEMA), tmp,
                   compression="zstd")  # fmt: skip
    os.replace(tmp, out)
    return str(out)


def run_sample(sample: str) -> dict[str, Any]:
    get_sample(sample)
    reference = load_reference()
    con = db.connect()
    datasets = db.lake_datasets()
    if "calls" not in datasets or not con.execute("SELECT count(*) > 0 FROM calls WHERE sample = ?",
                                                  [sample]).fetchone()[0]:  # fmt: skip
        raise RuntimeError(f"{sample} has no calls in the lake; run `genomemo ingest sample {sample}` first")
    has_callable = "callable" in datasets and con.execute(
        "SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample]
    ).fetchone()[0]
    if has_callable:
        row = analyse(sample_genotypes(con, sample, reference["panel_idx"]), reference)
    else:
        row = {"status": "no_callable", "n_sites": len(reference["panel_idx"]), "n_assessed": 0,
               "notes": [NO_CALLABLE_NOTE]}  # fmt: skip
    row |= {"reference_version": reference["version"], "computed_at": datetime.now(UTC).isoformat(timespec="seconds")}
    path = write_row(sample, row)
    db.record_source(f"{MATCH_TABLE}_{sample}", MATCH_TABLE, version=reference["version"], source=path, n_rows=1,
                     details={k: row.get(k) for k in ("status", "n_sites", "n_assessed")})  # fmt: skip
    return {k: v for k, v in row.items() if k != "top"} | {"sample": sample, "path": path}


# --- reading a result back (API, tool layer, report) ---------------------------------------------


def stored_row(con, sample: str) -> dict[str, Any] | None:
    if not has_table(con, MATCH_TABLE):
        return None
    cur = con.execute(f"SELECT * FROM {MATCH_TABLE} WHERE sample = ?", [sample])
    names = [d[0] for d in cur.description]
    found = cur.fetchone()
    return dict(zip(names, found)) if found else None


def summarise(con, sample: str) -> dict[str, Any]:
    """A sample's stored result with the reference context needed to read it.

    `available: false` with `reason` reference_missing | not_run is not a result: the page and the
    report say so instead of showing anything.
    """
    if not all(has_table(con, name) for name in (GROUPS_TABLE, REF_TABLE)):
        return {"sample": sample, "available": False, "reason": "reference_missing"}
    row = stored_row(con, sample)
    if row is None:
        return {"sample": sample, "available": False, "reason": "not_run"}
    groups = con.execute(
        f"SELECT group_, cluster, region, project, n_people, loo_own_cluster FROM (SELECT \"group\" AS group_, * "
        f"FROM {GROUPS_TABLE}) ORDER BY region, cluster, group_"
    ).fetchall()
    validation: dict[str, Any] = {}
    if has_table(con, "sources"):
        meta = con.execute("SELECT details FROM sources WHERE name = ?", [GROUPS_TABLE]).fetchone()
        if meta and meta[0]:
            validation = json.loads(meta[0]) if isinstance(meta[0], str) else dict(meta[0])
    by_cluster: dict[str, dict[str, Any]] = {}
    for g_, cl, region, project, n, own in groups:
        c = by_cluster.setdefault(cl, {"cluster": cl, "region": region, "groups": [], "n_people": 0})
        c["groups"].append({"group": g_, "project": project, "n_people": n, "loo_own_cluster": own})
        c["n_people"] += n
    out: dict[str, Any] = {
        "sample": sample, "available": True, "status": row["status"], "n_sites": row["n_sites"],
        "n_assessed": row["n_assessed"], "notes": list(row["notes"] or []), "margin": row["margin"],
        "margin_min": MARGIN_MIN, "reference_version": row["reference_version"], "computed_at": row["computed_at"],
        "clusters": sorted(by_cluster.values(), key=lambda c: (c["region"], c["cluster"])),
        "validation": {k: validation.get(k) for k in (
            "n_sites_used", "n_reference_people", "n_groups", "n_clusters", "loo_cluster", "loo_cluster_east_asia",
            "loo_group", "loo_group_east_asia", "loo_cluster_named", "share_unclear", "loo_by_region",
            "loo_fewer_sites")},
    }
    # the test with no leak (see `known_answer`), without its long per-population table
    known = validation.get("known_answer") or {}
    out["validation"]["known_answer"] = {k: known.get(k) for k in ("reference", "n_tested", "same_name",
                                                                   "same_name_total", "absent")} if known else None  # fmt: skip
    out["validation"]["fst"] = validation.get("fst")
    # The single nearest group stays in the table (`group`, `top[].group`): it is right too seldom to be given
    # to a reader, so what the page, the report and the tool receive stops at the cluster.
    top = [{"cluster": x["cluster"], "score": x["score"]} for x in (row["top"] or [])]
    if row["status"] == "ok":
        out |= {"cluster": row["cluster"], "groups_in_cluster": list(row["groups_in_cluster"] or []),
                "second_cluster": row["second_cluster"], "top": top}  # fmt: skip
    elif row["status"] == "unclear":
        out |= {"second_cluster": row["second_cluster"], "top": top}
    return out
