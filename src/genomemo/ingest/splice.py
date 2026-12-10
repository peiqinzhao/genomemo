"""SpliceAI predictions for the rare alleles carried in disease genes -> lake table `splice_pred`.

`genomemo ingest splice`. Sample-independent, like `alphamissense`: one row per allele and canonical transcript, for
every allele some registered sample carries inside the canonical transcript of a disease gene (`gene_moi`) that is at
or below 1% in gnomAD, gnomAD East Asian (AN >= 2000) and WBBC (never observed = 0; above 1% an allele can never be a
lead). The rare-variant leads (`candidates.py`, kind `splice`) read it.

The tool
  SpliceAI 1.3.1 (Jaganathan et al., Cell 2019, PMID 30661751; https://github.com/Illumina/SpliceAI), run locally as
  the unmodified `spliceai` program from its own environment under data/tools/spliceai/ (GENOMEMO_SPLICEAI, then
  data/tools/spliceai/venv/bin/spliceai, then PATH). Nothing leaves the machine. Licence, read from the release: the
  1.3.1 tag and its PyPI package label the whole package GPLv3 and say nothing separate about the models; Illumina
  later stated (repository LICENSE from 2021, current README) that the trained models are CC BY-NC 4.0 "for academic
  and non-commercial use", and moved the code of the main branch to PolyForm Strict 1.0.0, which permits personal
  non-commercial use. The owner's personal use is allowed under each; the stricter model terms are the ones followed.
  It is run as a separate program, never imported or bundled. Not installed: the step is skipped with a message and
  splicing stays not assessed.
  Settings: raw scores (-M 0; the masked maximum is derived from the raw output with SpliceAI's own rule and kept
  beside it), window -D 50 (MAX_DISTANCE: SpliceAI's default; see "Measurements"), the GRCh38 FASTA of the lake, and
  a gene annotation written from the lake's own gene models: the canonical transcript of each disease gene (Ensembl
  116, MANE Select where one exists, exons from the canonical GFF3, coding sequence from the lake's `cds`), named by
  transcript id. SpliceAI's bundled GRCh38 annotation (GENCODE V24 canonical) is not used; the ClinGen calibration
  also used MANE transcripts.

Scope (what is scored and read)
  Scored, and read by the leads: donor_region, acceptor_region, intron_near and exon (an exonic base inside the coding
  sequence that is in neither junction region). Not scored, not assessed: intron_far (more than 50 intronic bases from
  an exon), exon_noncoding (an exonic base outside the coding sequence and the junction regions: UTRs, exons of a
  transcript without coding sequence), single_exon, outside_transcript. canonical (+-1, 2) is the leads' loss-of-
  function rule (csq_all splice_donor / splice_acceptor) and is not scored here. `targets` sends nothing else to
  SpliceAI; a run drops rows outside the scope (written under a wider rule); `scope_sql` is what the leads read; a
  table without in_cds predates the rule and is scored again. The run's `sources` details (`scope`) and the leads'
  `details.splice` count every rare allele by where it falls. Why each region is in or out: "Measurements".

Columns
  ds_ag / ds_al / ds_dg / ds_dl   delta scores 0-1 for acceptor gain, acceptor loss, donor gain, donor loss, as
                                  SpliceAI prints them (two decimals); pos_* the position each refers to
  ds_max, ds_max_kind, ds_max_pos the largest of the four, which one, where (ties: the first in that order)
  ds_max_masked                   the largest after SpliceAI's masking (a gain at an annotated junction, a loss
                                  away from one, counts 0)
  region                          where the allele sits on the transcript, by the ClinGen SVI splicing regions
                                  (Walker et al. 2023, PMID 37352859): canonical (intronic +-1, 2), donor_region
                                  (last 3 exonic bases, intronic +3 to +6), acceptor_region (first exonic base,
                                  intronic -3 to -20), exon (coding), exon_noncoding, intron_near (intronic up to
                                  50 bases), intron_far, single_exon, outside_transcript; an indel takes the base
                                  nearest a junction. Only the scope's regions are written (see "Scope")
  junction_distance, junction_side  bases to the nearest exon-intron junction (1 = the boundary base) and whether it
                                  is a donor or an acceptor; in_exon; in_cds (a base it touches is coding)
  status                          scored | not_scored, with not_scored_reason: complex_indel (REF and ALT both
                                  longer than one base; SpliceAI scores neither), deletion_too_long (longer than
                                  twice the window), tool_skipped (SpliceAI wrote no score: near a chromosome end,
                                  REF mismatch), tool_error (it stopped on the allele; retried on the next run)
  af_max, tool, tool_version, max_distance, annotation, scored_at

Absence is not a result. No row = not assessed (the step never ran for that allele, the gene is not a disease gene,
the allele is too common, it lies outside the scope). A not_scored row = not assessed. A low score = no predicted
effect, never "splicing is normal": SpliceAI misses real splicing changes (sensitivity in "Measurements" and in the
docstring of candidates.py).

Incremental: an (allele, transcript) already scored with the same tool version, window and annotation is not sent
again; rows under other settings are removed and everything is scored again. The run is recorded in `sources`
(`splice_pred`).

Measurements (files under data/results/splice_validation/; the discrimination and burden behind the leads' rule are
in the docstring of candidates.py)
  * Install: the 12 scores of SpliceAI's own example file reproduced exactly on GRCh38 (install_check/).
  * Coordinates and annotation: 150 alleles drawn at random (seed 20261208) from the 1,948 of Walker et al. 2023
    Table S3 (PMID 37352859; seven genes; POU1F1 left out, its RefSeq transcript is not the lake's), scored here at
    the paper's window 4,999: 150 of 151 table rows equal the published score, all 151 within 0.01 (Pearson 0.9996).
    Mapping of the table's HGVS names onto the lake's transcripts: all 1,951 rows placed; the 1,697 that state a
    reference base all match the FASTA, strand-aware; 254 (insertions, delins, deletions without a stated sequence)
    are placed without that check. walker_metrics.json (`mapping`, `sub150`), work/walker_map_stats.json.
  * Window 50, SpliceAI's default, used for every measurement here. On the same 150 alleles against window 4,999:
    Pearson 0.998, 110 of 151 rows identical, 4 rows below 0.2 at window 50 and above at 4,999, none the other way.
    On all 1,951 rows against the published window-4,999 scores: 32 fall below 0.2 at window 50 (15 with an abnormal
    splicing event in the assay, 2 of them in the paper's canonical-site class; 17 without) and 3 rise above. A longer window would
    find a few more distant changes and about as many false ones; beyond these rows it was not measured.
    walker_metrics.json (`sub150.d50_vs_d4999`, `d50_vs_published`, `d50_vs_published_crossings`).
  * Why the scope. In: the four regions, measured in "Why these numbers" of candidates.py. Out: exonic bases outside
    the coding sequence carry no signal in ClinVar (AUC 0.50; 124 P/LP against 600 sampled of 3,685 rare B/LB);
    deep intronic alleles separate less well (AUC 0.86 for SNVs, 304 P/LP against 600 of 8,207; 0.59 for indels, 76
    against 182), are 9,181 to 15,698 rare alleles per person in the six genomes measured (against 351 to 467 in
    scope) and would take hours per person. clinvar_metrics.json, burden_final_scope.tsv. Their burden was measured
    afterwards (next point).
  * Deep intronic alleles (intron_far): measured on 2026-12-09 and left out. Files in
    data/results/deep_intron_validation/ (NOTES.md); every number below was recounted from the per-allele scores by
    a second script.
    - Burden. 1,992 alleles drawn by a hash from the 48,573 rare deep-intronic alleles of disease genes that six
      public genomes carry, each scored at windows 50, 500 and 4,999: 6 reach 0.2 at window 500 or 4,999 (0.30%, 95%
      interval 0.14 to 0.66%), 5 at window 50, and 1 reaches 0.5. Times the 9,181 to 15,698 such alleles of one
      genome that is 28 to 47 flagged alleles a person at 0.2 (interval 13 to 103), beside the 10 to 18 in scope,
      and about 5 to 8 at 0.5 (interval 1 to 45; it rests on a single hit).
    - What would be real. None of the six genomes carries a deep-intronic allele that ClinVar calls P/LP (81 of the
      carried ones are B/LB there). By gnomAD's frequencies of ClinVar's 1,282 such P/LP records a person carries
      0.04 of them on average (0.02 by the East Asian frequencies), and the 0.2 cut-off would flag 0.015 to 0.026
      of those: fewer than one flag in a thousand would be a known pathogenic allele. Pathogenic alleles that
      ClinVar does not hold cannot be counted here.
    - Discrimination in ClinVar (every P/LP; rare B/LB sampled per stratum, 600 SNVs of 32,696, and re-weighted; raw
      largest delta; windows 500 and 4,999 flag the same alleles). SNVs: 585 of 919 P/LP reach 0.2 (0.64) and 376
      reach 0.5 (0.41), against 10 of the 600 rare B/LB at 0.2 (2.2% re-weighted) and 2 at 0.5; two stars and up,
      201 of 269 against 2 of 300. More than 2,000 bases from an exon: 87 of 223 (0.39). Insertions and deletions:
      46 of 363 (0.13). Window 50 finds 571 of the 919. An allele counts here only when it is deep intronic on every
      disease-gene transcript it falls in; the earlier figure above (AUC 0.86) also held alleles that are in another
      region of an overlapping gene.
    - Those ClinVar numbers are upper bounds. Submitters use such predictors as evidence, and ClinVar's rare B/LB
      SNVs are flagged 6 to 7 times as often as a person's own deep-intronic SNVs (2.2% against 5 of 1,453, 0.34%):
      a share of real flags cannot be carried over from ClinVar to a person.
    - Laboratory assays (Walker et al. 2023, PMID 37352859: the 104 deep-intronic rows of Table S3, six genes): all
      6 abnormal splicing events and none of the 98 other rows reach 0.2, at every window. Six events only, and such
      variants are mostly assayed because a predictor flagged them.
    - Cost: about 0.7 s an allele with three processes at window 50, so 2 to 3 hours a genome (cost.json there).
    - Considered and not built: a search limited to recessive genes in which the person already carries one
      pathogenic allele or has a lead (14 to 21 genes and 12 to 28 SNVs within 2,000 bases of an exon in each of
      four genomes). SNVs up to 2,000 bases from an exon at 0.5: 326 of 696 P/LP, none of 510 sampled rare B/LB,
      1 of 487 sampled alleles of the six genomes. In a person without symptoms nearly every such remark would be
      wrong (a real second allele on the other copy would mostly mean the disease), the share that is real cannot
      be measured without RNA data, and the project takes no symptoms as input. For a question about one gene the
      same settings can be run by hand (`run_spliceai`, window 500).
    - Not measured: whether any flagged allele in these genomes changes splicing; callers other than DRAGEN and the
      GIAB benchmark calls; alternative transcripts.
  * Cost (Apple M2, 8 GB): one process peaks at 0.75 GB; 1.54 to 1.68 alleles per second with three processes at
    window 50, 0.72 with two at window 4,999 (cost.json). At 351 to 467 alleles in scope per person that is about 3.5
    to 5 minutes for a first genome with three processes; alleles shared with a genome already scored are not sent
    again. The default on this machine is two processes (`jobs`). Installed size 1.26 GiB (cost.json).
"""

from __future__ import annotations

import bisect
import gzip
import os
import shutil
import subprocess
import time
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from .. import db, staging
from ..config import CHROMS, DATA, LAKE, REF_FASTA, TMP
from ..queries import has_table
from .genes import CANONICAL_GFF

TABLE = "splice_pred"
TOOL = "SpliceAI"
TOOL_URL = "https://github.com/Illumina/SpliceAI"
TOOLS = DATA / "tools" / "spliceai"
ENV_TOOL = "GENOMEMO_SPLICEAI"
ENV_JOBS = "GENOMEMO_SPLICE_JOBS"
TESTED_VERSION = "1.3.1"
MAX_DISTANCE = 50  # SpliceAI's -D: how far from the allele a gained or lost site is looked for
BATCH = 250  # alleles per SpliceAI process (a few minutes); each batch is written as soon as it is done

TOOL_HINT = (
    "SpliceAI was not found. Install it into its own environment (Python 3.11; TensorFlow 2.15 still reads the\n"
    "models with Keras 2, and SpliceAI 1.3.1 needs pkg_resources from setuptools < 81):\n"
    f"  uv venv --python 3.11 {TOOLS / 'venv'}\n"
    f"  uv pip install --python {TOOLS / 'venv' / 'bin' / 'python'} spliceai=={TESTED_VERSION} tensorflow==2.15.1 \\\n"
    "      'numpy<2' setuptools==80.9.0 pandas==2.2.3 biopython==1.86\n"
    f"or point {ENV_TOOL} at the `spliceai` program. Licence: code GPLv3 in release 1.3.1 (PolyForm Strict on the\n"
    "current main branch), trained models CC BY-NC 4.0: personal, non-commercial use only. It is run as a separate\n"
    "program and never bundled."
)

# Regions around a splice junction (Walker et al. 2023, ClinGen SVI Splicing Subgroup, PMID 37352859): the donor
# region is the last 3 bases of the exon and intronic +3 to +6; the acceptor region is the first base of the exon and
# intronic -3 to -20. The two intronic bases at each end (+1, +2, -1, -2) are the canonical sites that `csq_all`
# already calls splice_donor / splice_acceptor.
DONOR_EXON, DONOR_INTRON = 3, 6
ACCEPTOR_EXON, ACCEPTOR_INTRON = 1, 20
REGION_ORDER = ["canonical", "donor_region", "acceptor_region", "exon", "exon_noncoding", "intron_near", "intron_far",
                "single_exon", "outside_transcript"]  # fmt: skip
# What is scored and read (see "Scope" in the docstring). `exon` is an exonic base inside the coding sequence that is
# not in a donor or acceptor region; `exon_noncoding` the same outside it (UTR, or a transcript without one).
SCORED_REGIONS = ("donor_region", "acceptor_region", "exon", "intron_near")
NOT_SCORED_REGIONS = ("intron_far", "exon_noncoding", "single_exon", "outside_transcript")  # not assessed
LOF_RULE_REGIONS = ("canonical",)  # the intronic +-1, 2: the leads' loss-of-function rule (csq_all), not SpliceAI


def in_scope(region: str | None) -> bool:
    return region in SCORED_REGIONS


def scope_sql(alias: str = "s") -> str:
    """SQL condition: a `splice_pred` row lies in the scope that is scored and read. `exon` must also carry in_cds,
    so a row written under an older rule (when `exon` still took UTR bases, before the column existed) is never read."""
    plain = ", ".join(f"'{r}'" for r in SCORED_REGIONS if r != "exon")
    return f"({alias}.region IN ({plain}) OR ({alias}.region = 'exon' AND coalesce({alias}.in_cds, false)))"


class ToolMissing(RuntimeError):
    pass


def find_tool() -> Path:
    """`spliceai`: GENOMEMO_SPLICEAI, then data/tools/spliceai/venv, then PATH."""
    given = os.environ.get(ENV_TOOL)
    if given:
        p = Path(given).expanduser()
        if not p.exists():
            raise ToolMissing(f"{ENV_TOOL} points to {p}, which does not exist.")
        return p
    local = TOOLS / "venv" / "bin" / "spliceai"
    if local.exists():
        return local
    found = shutil.which("spliceai")
    if found:
        return Path(found)
    raise ToolMissing(TOOL_HINT)


def jobs() -> int:
    """SpliceAI processes run at once: GENOMEMO_SPLICE_JOBS, else one per 2.5 GiB of RAM after 2 GiB are left to the
    rest of the machine, at most half the cores (one process peaks near 0.75 GB and keeps about two cores busy)."""
    given = os.environ.get(ENV_JOBS)
    if given:
        return max(1, int(given))
    try:
        ram_gib = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30
    except (ValueError, OSError):
        ram_gib = 8
    return max(1, min((os.cpu_count() or 2) // 2, int((ram_gib - 2) // 2.5)))


# --------------------------------------------------------------------------- gene models


@dataclass
class Transcript:
    transcript_id: str
    gene: str
    gene_id: str
    chrom: str
    strand: str
    start: int  # 1-based, closed
    end: int
    exons: list[tuple[int, int]] = field(default_factory=list)  # genomic order, 1-based closed
    cds: list[tuple[int, int]] = field(default_factory=list)  # coding intervals (lake `cds`), genomic order

    @property
    def starts(self) -> list[int]:
        return [s for s, _ in self.exons]

    def in_cds(self, p: int) -> bool:
        return any(s <= p <= e for s, e in self.cds)


def load_transcripts(con, genes: Iterable[str] | None = None) -> list[Transcript]:
    """The canonical transcript (MANE Select where there is one) of each gene in `genes` (default: every gene of
    `gene_moi` with an inheritance mode), with its exons from the canonical Ensembl GFF3 the lake was built from and
    its coding intervals from the lake's `cds` (none when that table is missing: every exonic base is then
    exon_noncoding, so the callers require the table)."""
    if genes is None:
        genes = [r[0] for r in con.execute("SELECT gene FROM gene_moi WHERE len(moi_set) > 0").fetchall()]
    con.execute("CREATE OR REPLACE TEMP TABLE _want (gene VARCHAR)")
    con.executemany("INSERT INTO _want VALUES (?)", [(g,) for g in sorted(set(genes))])
    tx = con.execute(
        """
        SELECT t.transcript_id, g.symbol, g.gene_id, t.chrom, t.strand, t.start_pos, t.end_pos
        FROM genes g JOIN transcripts t ON t.transcript_id = g.canonical_transcript
        WHERE g.symbol IN (SELECT gene FROM _want) AND t.chrom IN (SELECT unnest($chroms))
        ORDER BY chrom_rank(t.chrom), t.start_pos, t.transcript_id
        """,
        {"chroms": [c for c in CHROMS if c != "chrM"]},
    ).fetchall()
    out = {r[0]: Transcript(r[0], r[1], r[2], r[3], r[4], r[5], r[6]) for r in tx}
    if not out:
        return []
    exons = con.execute(
        f"""
        SELECT regexp_extract(attrs, 'Parent=transcript:([^;]+)', 1) AS transcript_id, start_pos, end_pos
        FROM read_csv('{CANONICAL_GFF}', delim='\t', header=false, quote='', escape='', auto_detect=false,
          columns={{'chrom':'VARCHAR','src':'VARCHAR','type':'VARCHAR','start_pos':'INTEGER','end_pos':'INTEGER',
                   'score':'VARCHAR','strand':'VARCHAR','phase':'VARCHAR','attrs':'VARCHAR'}})
        WHERE type = 'exon'
        ORDER BY transcript_id, start_pos
        """
    ).fetchall()
    for tid, s, e in exons:
        t = out.get(tid)
        if t is not None:
            t.exons.append((s, e))
    if has_table(con, "cds"):
        con.execute("CREATE OR REPLACE TEMP TABLE _want_tx (transcript_id VARCHAR)")
        con.executemany("INSERT INTO _want_tx VALUES (?)", [(t,) for t in out])
        for tid, s, e in con.execute(
            "SELECT transcript_id, start_pos, end_pos FROM cds WHERE transcript_id IN (SELECT transcript_id FROM _want_tx) "
            "ORDER BY transcript_id, start_pos"
        ).fetchall():
            out[tid].cds.append((s, e))
    return [t for t in out.values() if t.exons]


def write_annotation(path: Path, transcripts: list[Transcript]) -> None:
    """SpliceAI's gene annotation format (its grch38.txt): 0-based starts, 1-based ends. NAME is the transcript id,
    so every output entry maps back to one transcript whatever symbols overlap."""
    with open(path, "w") as f:
        f.write("#NAME\tCHROM\tSTRAND\tTX_START\tTX_END\tEXON_START\tEXON_END\n")
        for t in transcripts:
            starts = "".join(f"{s - 1}," for s, _ in t.exons)
            ends = "".join(f"{e}," for _, e in t.exons)
            f.write(f"{t.transcript_id}\t{t.chrom}\t{t.strand}\t{t.start - 1}\t{t.end}\t{starts}\t{ends}\n")


# --------------------------------------------------------------------------- where an allele sits


def _one_base(t: Transcript, p: int) -> tuple[str, int | None, str | None, bool]:
    """(region, distance to the nearest splice junction, 'donor' | 'acceptor', inside an exon) for one base.
    Distance counts from the junction: 1 is the first intronic base (+1 / -1) or the exon's own boundary base."""
    ex = t.exons
    if p < ex[0][0] or p > ex[-1][1]:
        return "outside_transcript", None, None, False
    if len(ex) == 1:
        return "single_exon", None, None, True
    plus = t.strand == "+"
    i = bisect.bisect_right(t.starts, p) - 1  # last exon starting at or before p
    s, e = ex[i]
    if p <= e:  # exonic
        cands = []
        if i > 0:  # left end of the exon is a junction
            cands.append((p - s + 1, "acceptor" if plus else "donor"))
        if i < len(ex) - 1:
            cands.append((e - p + 1, "donor" if plus else "acceptor"))
        d, side = min(cands)
        if (side == "donor" and d <= DONOR_EXON) or (side == "acceptor" and d <= ACCEPTOR_EXON):
            return f"{side}_region", d, side, True
        return ("exon" if t.in_cds(p) else "exon_noncoding"), d, side, True
    # intronic, between exon i and exon i + 1 (genomic order)
    d_left, d_right = p - e, ex[i + 1][0] - p
    side_left, side_right = ("donor", "acceptor") if plus else ("acceptor", "donor")
    d, side = min((d_left, side_left), (d_right, side_right))
    if d <= 2:
        return "canonical", d, side, False
    if (side == "donor" and d <= DONOR_INTRON) or (side == "acceptor" and d <= ACCEPTOR_INTRON):
        return f"{side}_region", d, side, False
    return ("intron_near" if d <= MAX_DISTANCE else "intron_far"), d, side, False


def locate(t: Transcript, pos: int, ref: str, alt: str) -> dict[str, Any]:
    """Region of an allele on a transcript. An indel is judged by every base it touches (the anchor base, the
    deleted bases, and for an insertion the base after it) and takes the region nearest the junction. `in_cds`: some
    base it touches is coding."""
    if len(ref) > 1:
        span = range(pos, pos + len(ref))
    elif len(alt) > 1:
        span = range(pos, pos + 2)
    else:
        span = range(pos, pos + 1)
    best = None
    for p in span:
        r = _one_base(t, p)
        key = (REGION_ORDER.index(r[0]), r[1] if r[1] is not None else 10**9)
        if best is None or key < best[0]:
            best = (key, r)
    region, dist, side, in_exon = best[1]
    return {"region": region, "junction_distance": dist, "junction_side": side, "in_exon": in_exon,
            "in_cds": any(t.in_cds(p) for p in span)}  # fmt: skip


def spliceai_nearest_boundary(t: Transcript, pos: int) -> int:
    """The signed distance SpliceAI's masking compares against (utils.get_pos_data): from the allele to the nearest
    exon start or end of the annotation, transcript ends included. Ties go to the upstream side, as numpy's sorted
    union with min(key=abs) does."""
    bounds = sorted({s for s, _ in t.exons} | {e for _, e in t.exons})
    return min((b - pos for b in bounds), key=abs)


# --------------------------------------------------------------------------- running SpliceAI

KINDS = ("acceptor_gain", "acceptor_loss", "donor_gain", "donor_loss")


def _vcf_header() -> str:
    lines = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={c}>" for c in CHROMS if c != "chrM"]
    return "\n".join(lines) + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def _sort_key(a: tuple[str, int, str, str]) -> tuple[int, int, str, str]:
    return CHROMS.index(a[0]), a[1], a[2], a[3]


def _batches(items: list, size: int) -> Iterator[list]:
    for i in range(0, len(items), size):
        yield items[i : i + size]


RETRIES = 2  # SpliceAI under TensorFlow 2.15 now and then stops with "Incompatible shapes: [0] vs. [32]" on a batch
# that passes when run again (seen with several processes at once): a failed batch is run again, then split in halves,
# and an allele that still fails on its own is recorded as not scored (tool_error), never as a low score.


def run_spliceai(
    alleles: list[tuple[str, int, str, str]],
    annotation: Path,
    work: Path,
    *,
    tool: Path,
    n_jobs: int,
    distance: int = MAX_DISTANCE,
    batch: int = BATCH,
    on_batch=None,
    log=print,
) -> dict[str, Any]:
    """Score `alleles` with the unmodified SpliceAI program, `n_jobs` processes at once, `batch` alleles each.
    `on_batch(alleles, entries, version, failed)` receives each finished batch: entries maps an allele to the SpliceAI
    INFO entries for it (empty when SpliceAI wrote none); failed is the set of alleles SpliceAI could not run on.
    Returns timing, retries and the tool version it reported."""
    from collections import deque

    work.mkdir(parents=True, exist_ok=True)
    todo = deque((chunk, 0) for chunk in _batches(sorted(set(alleles), key=_sort_key), batch))
    env = {**os.environ, "TF_CPP_MIN_LOG_LEVEL": "2", "PYTHONWARNINGS": "ignore"}
    running: list[tuple[subprocess.Popen, list, int, Path, Path, Path, Any]] = []
    version, done, t0, n_retry, n_failed, k = None, 0, time.time(), 0, 0, 0

    def start(chunk: list, tries: int) -> None:
        nonlocal k
        k += 1
        vin, vout, err = work / f"batch{k:05d}.vcf", work / f"batch{k:05d}.out.vcf", work / f"batch{k:05d}.log"
        with open(vin, "w") as f:
            f.write(_vcf_header())
            for c, p, r, a in chunk:
                f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n")
        fh = open(err, "w")  # noqa: SIM115  (closed when the process is collected)
        proc = subprocess.Popen(
            [str(tool), "-I", str(vin), "-O", str(vout), "-R", str(REF_FASTA), "-A", str(annotation), "-D",
             str(distance), "-M", "0"],
            stdout=subprocess.DEVNULL, stderr=fh, env=env,
        )  # fmt: skip
        running.append((proc, chunk, tries, vin, vout, err, fh))

    try:
        while todo or running:
            while todo and len(running) < n_jobs:
                start(*todo.popleft())
            time.sleep(0.5)
            for item in list(running):
                proc, chunk, tries, vin, vout, err, fh = item
                if proc.poll() is None:
                    continue
                running.remove(item)
                fh.close()
                text = err.read_text(errors="replace")
                ok = proc.returncode == 0 and vout.exists() and "Traceback" not in text
                if not ok:
                    n_retry += 1
                    log(f"  SpliceAI stopped on a batch of {len(chunk)} (exit {proc.returncode}): "
                        f"{text.strip().splitlines()[-1][:160] if text.strip() else 'no message'}")  # fmt: skip
                    if tries < RETRIES:
                        todo.append((chunk, tries + 1))
                    elif len(chunk) > 1:
                        half = len(chunk) // 2
                        todo.extend([(chunk[:half], 0), (chunk[half:], 0)])
                    else:
                        n_failed += 1
                        if on_batch:
                            on_batch(chunk, {}, version, set(chunk))
                        done += 1
                else:
                    v, entries = parse_output(vout)
                    version = version or v
                    if on_batch:
                        on_batch(chunk, entries, v, set())
                    done += len(chunk)
                    rate = done / max(time.time() - t0, 1e-9)
                    log(f"  SpliceAI: {done:,} / {len(set(alleles)):,} alleles ({rate:.2f}/s)")
                for p in (vin, vout, err):
                    p.unlink(missing_ok=True)
    finally:
        for item in running:
            item[0].kill()
    return {"version": version, "seconds": round(time.time() - t0, 1), "n_alleles": len(set(alleles)),
            "n_batches_rerun": n_retry, "n_alleles_failed": n_failed}  # fmt: skip


def parse_output(vout: Path) -> tuple[str | None, dict[tuple[str, int, str, str], list[dict[str, Any]]]]:
    """SpliceAI's output VCF -> (version from its header, allele -> list of per-transcript entries)."""
    version = None
    out: dict[tuple[str, int, str, str], list[dict[str, Any]]] = {}
    opener = gzip.open if vout.suffix == ".gz" else open
    with opener(vout, "rt") as f:
        for line in f:
            if line.startswith("##INFO=<ID=SpliceAI"):
                k = line.find("SpliceAIv")
                if k >= 0:
                    version = line[k + 9 :].split()[0]
                continue
            if line.startswith("#"):
                continue
            c, p, _, r, a, _, _, info = line.rstrip("\n").split("\t")[:8]
            key = (c, int(p), r, a)
            entries = out.setdefault(key, [])
            for item in info.split(";"):
                if not item.startswith("SpliceAI="):
                    continue
                for e in item[9:].split(","):
                    f_ = e.split("|")
                    if len(f_) != 10 or f_[0] != a:
                        continue
                    if f_[2] == ".":
                        entries.append({"transcript_id": f_[1], "scored": False})
                        continue
                    ds = [float(x) for x in f_[2:6]]
                    dp = [int(x) for x in f_[6:10]]
                    entries.append({"transcript_id": f_[1], "scored": True, "ds": ds, "dp": dp})
    return version, out


def tool_version(tool: Path) -> str | None:
    """The installed SpliceAI's version, read from its package metadata with the program's own Python (the console
    script's first line). None when that cannot be read; the run then takes the version SpliceAI writes in its
    output header."""
    try:
        first = tool.read_text(errors="replace").splitlines()[0]
    except (OSError, IndexError):
        return None
    if not first.startswith("#!"):
        return None
    python = first[2:].strip().split()[0]
    proc = subprocess.run([python, "-I", "-c", "import importlib.metadata as m; print(m.version('spliceai'))"],
                          capture_output=True, text=True, check=False)  # fmt: skip
    return proc.stdout.strip() or None if proc.returncode == 0 else None


def scores_row(t: Transcript, pos: int, entry: dict[str, Any]) -> dict[str, Any]:
    """Per-transcript scores: the four deltas, their positions, the largest, and the masked largest (SpliceAI's -M 1
    rule applied to the raw output: a gain at an annotated junction and a loss away from one count 0)."""
    ds, dp = entry["ds"], entry["dp"]
    k = max(range(4), key=lambda j: (ds[j], -j))
    nb = spliceai_nearest_boundary(t, pos)
    masked = [
        0.0 if dp[0] == nb else ds[0],  # acceptor gain at the annotated boundary
        ds[1] if dp[1] == nb else 0.0,  # acceptor loss away from it
        0.0 if dp[2] == nb else ds[2],
        ds[3] if dp[3] == nb else 0.0,
    ]
    return {
        "ds_ag": ds[0], "ds_al": ds[1], "ds_dg": ds[2], "ds_dl": ds[3],
        "pos_ag": pos + dp[0], "pos_al": pos + dp[1], "pos_dg": pos + dp[2], "pos_dl": pos + dp[3],
        "ds_max": ds[k], "ds_max_kind": KINDS[k], "ds_max_pos": pos + dp[k],
        "ds_max_masked": max(masked),
    }  # fmt: skip


# --------------------------------------------------------------------------- the lake table

RARE = 0.01  # = candidates.RARE_RECESSIVE: an allele more common than this can never be a lead
SCHEMA = pa.schema([
    ("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()),
    ("gene", pa.string()), ("gene_id", pa.string()), ("transcript_id", pa.string()), ("strand", pa.string()),
    ("status", pa.string()), ("not_scored_reason", pa.string()),
    ("ds_ag", pa.float64()), ("ds_al", pa.float64()), ("ds_dg", pa.float64()), ("ds_dl", pa.float64()),
    ("pos_ag", pa.int32()), ("pos_al", pa.int32()), ("pos_dg", pa.int32()), ("pos_dl", pa.int32()),
    ("ds_max", pa.float64()), ("ds_max_kind", pa.string()), ("ds_max_pos", pa.int32()), ("ds_max_masked", pa.float64()),
    ("region", pa.string()), ("junction_distance", pa.int32()), ("junction_side", pa.string()), ("in_exon", pa.bool_()),
    ("in_cds", pa.bool_()), ("af_max", pa.float64()),
    ("tool", pa.string()), ("tool_version", pa.string()), ("max_distance", pa.int32()), ("annotation", pa.string()),
    ("scored_at", pa.string()),
])  # fmt: skip


def annotation_label(con) -> str:
    version = None
    if has_table(con, "sources"):
        row = con.execute("SELECT version FROM sources WHERE name = 'ensembl_genes'").fetchone()
        version = row[0] if row else None
    return f"{version or 'Ensembl'} canonical transcripts (MANE Select where one exists)"


def rare_alleles(con, transcripts: list[Transcript], sample: str | None = None,
                 ) -> list[tuple[tuple[str, int, str, str], Transcript, float, str]]:
    """(allele, transcript, af_max, region) for every allele some registered sample (or `sample`) carries inside the
    canonical transcript of a disease gene, at or below 1% in all of gnomAD, gnomAD East Asian (AN >= 2000) and WBBC
    (never observed = 0), whatever its region."""
    from ..screen import MIN_AN_EAS

    con.execute("CREATE OR REPLACE TEMP TABLE _tx (transcript_id VARCHAR, chrom VARCHAR, s INTEGER, e INTEGER)")
    con.executemany("INSERT INTO _tx VALUES (?, ?, ?, ?)", [(t.transcript_id, t.chrom, t.start, t.end) for t in transcripts])
    rows = con.execute(
        f"""
        WITH a AS (SELECT DISTINCT chrom, pos, ref, alt FROM calls WHERE chrom <> 'chrM' AND ($sample IS NULL OR sample = $sample))
        SELECT a.chrom, a.pos, a.ref, a.alt, x.transcript_id,
               greatest(coalesce(f.af, 0), coalesce(CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END, 0),
                        coalesce(f.af_wbbc, 0))::DOUBLE AS af_max
        FROM a JOIN _tx x ON x.chrom = a.chrom AND a.pos BETWEEN x.s AND x.e
        LEFT JOIN freq f ON f.chrom = a.chrom AND f.pos = a.pos AND f.ref = a.ref AND f.alt = a.alt
        """,
        {"sample": sample},
    ).fetchall()
    by = {t.transcript_id: t for t in transcripts}
    return [((c, p, r, a), by[tid], af, locate(by[tid], p, r, a)["region"]) for c, p, r, a, tid, af in rows if af <= RARE]


def targets(con, transcripts: list[Transcript], sample: str | None = None,
            ) -> list[tuple[tuple[str, int, str, str], Transcript, float]]:
    """(allele, transcript, af_max) to score: the rare alleles of `rare_alleles` whose region on that transcript is in
    SCORED_REGIONS. Nothing else is sent to SpliceAI (see "Scope")."""
    return [(a, t, af) for a, t, af, region in rare_alleles(con, transcripts, sample) if in_scope(region)]


def scope_counts(found: list[tuple[tuple[str, int, str, str], Transcript, float, str]]) -> dict[str, Any]:
    """Alleles of `rare_alleles`, counted once each: in scope (on at least one transcript), left to the loss-of-function
    rule (canonical), or not assessed, by region (the region nearest a junction among its transcripts)."""
    best: dict[tuple, str] = {}
    for a, _t, _af, region in found:
        cur = best.get(a)
        if cur is None or (in_scope(region), -REGION_ORDER.index(region)) > (in_scope(cur), -REGION_ORDER.index(cur)):
            best[a] = region
    n_in = sum(1 for r in best.values() if in_scope(r))
    return {"n_rare_alleles": len(best), "n_in_scope": n_in,
            "n_canonical_left_to_lof_rule": sum(1 for v in best.values() if v in LOF_RULE_REGIONS),
            "not_assessed_by_region": {r: sum(1 for v in best.values() if v == r) for r in NOT_SCORED_REGIONS}}  # fmt: skip


def _existing(settings: dict[str, Any]) -> tuple[set[tuple], bool]:
    """(allele, transcript) pairs already in the table under these settings, and whether rows under other settings are
    there. Dropped here: rows of alleles SpliceAI failed on (tool_error), so those alleles are sent again, and rows
    outside the scope (written under a wider rule), so the table holds only what is read. A table without the in_cds
    column was written before the scope rule and counts as other settings."""
    d = LAKE / TABLE
    if not d.exists() or not next(d.glob("*.parquet"), None):
        return set(), False
    con = db.scratch()
    src = f"read_parquet('{d}/*.parquet', union_by_name=true)"
    if "in_cds" not in {r[0] for r in con.execute(f"DESCRIBE SELECT * FROM {src}").fetchall()}:
        con.close()
        return set(), True
    keep = f"coalesce(s.not_scored_reason, '') <> 'tool_error' AND {scope_sql('s')}"
    if con.execute(f"SELECT count(*) FROM {src} s WHERE NOT ({keep})").fetchone()[0]:
        with staging.replacing(d) as out:  # the kept rows in one file take the place of every part
            con.execute(f"COPY (SELECT * FROM {src} s WHERE {keep}) TO '{out / 'part-kept.parquet'}' "
                        "(FORMAT parquet, COMPRESSION zstd)")  # fmt: skip
    rows = con.execute(
        f"SELECT DISTINCT chrom, pos, ref, alt, transcript_id, tool_version, max_distance, annotation FROM {src}"
    ).fetchall()
    con.close()
    same = {(c, p, r, a, tid) for c, p, r, a, tid, v, dist, ann in rows
            if (v, dist, ann) == (settings["tool_version"], settings["max_distance"], settings["annotation"])}  # fmt: skip
    other = any((v, dist, ann) != (settings["tool_version"], settings["max_distance"], settings["annotation"])
                for *_, v, dist, ann in rows)  # fmt: skip
    return same, other


def _base_row(a: tuple, t: Transcript, af: float, settings: dict[str, Any], stamp: str) -> dict[str, Any]:
    return {"chrom": a[0], "pos": a[1], "ref": a[2], "alt": a[3], "gene": t.gene, "gene_id": t.gene_id,
            "transcript_id": t.transcript_id, "strand": t.strand, **locate(t, a[1], a[2], a[3]), "af_max": af,
            **settings, "scored_at": stamp}  # fmt: skip


def _write_part(rows: list[dict[str, Any]], name: str) -> None:
    if not rows:
        return
    cols = {f.name: [r.get(f.name) for r in rows] for f in SCHEMA}
    with staging.replacing_file(LAKE / TABLE / name) as tmp:
        pq.write_table(pa.table(cols, schema=SCHEMA), tmp, compression="zstd")


def ingest_splice(n_jobs: int | None = None, log=print) -> dict[str, Any]:
    """Score the alleles of `targets` that the table does not hold yet under the same tool version, window and gene
    annotation; append them to `splice_pred`. Rows under other settings are removed first (all re-scored)."""
    from datetime import UTC, datetime

    tool = find_tool()
    con = db.connect()
    missing = [t for t in ("calls", "freq", "genes", "transcripts", "cds", "gene_moi") if not has_table(con, t)]
    if missing:
        raise RuntimeError(f"Missing lake tables: {', '.join(missing)}. Needed first: genomemo ingest sample / freq / "
                           "genes / genelists.")  # fmt: skip
    version = tool_version(tool)
    if version is None:
        raise ToolMissing(f"Could not read the SpliceAI version of {tool}. {TOOL_HINT}")
    settings = {"tool": TOOL, "tool_version": version, "max_distance": MAX_DISTANCE, "annotation": annotation_label(con)}
    txs = load_transcripts(con)
    found = rare_alleles(con, txs)
    con.close()
    pairs = [(a, t, af) for a, t, af, region in found if in_scope(region)]
    scope = scope_counts(found)
    done, stale = _existing(settings)
    if stale:
        log("  splice_pred holds rows from other settings (tool version, window or gene annotation): re-scoring all.")
        staging.clear(LAKE / TABLE)
        done = set()
    todo = [(a, t, af) for a, t, af in pairs if (*a, t.transcript_id) not in done]
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%S")
    by_allele: dict[tuple, list[tuple[Transcript, float]]] = {}
    for a, t, af in todo:
        by_allele.setdefault(a, []).append((t, af))
    # What SpliceAI cannot score is recorded as such, never sent: an allele whose REF and ALT are both longer than one
    # base, and a deletion longer than twice the window (the program's own limits).
    pre: list[dict[str, Any]] = []
    send = []
    for a, lst in by_allele.items():
        why = ("complex_indel" if len(a[2]) > 1 and len(a[3]) > 1 else
               "deletion_too_long" if len(a[2]) > 2 * MAX_DISTANCE else None)  # fmt: skip
        if why:
            pre += [{**_base_row(a, t, af, settings, stamp), "status": "not_scored", "not_scored_reason": why}
                    for t, af in lst]  # fmt: skip
        else:
            send.append(a)
    _write_part(pre, f"part-{stamp}-pre.parquet")
    n = [0]
    counts = {"scored": 0, "not_scored": len(pre)}

    def on_batch(chunk, entries, v, failed):
        if v and v != version:
            raise RuntimeError(f"SpliceAI reported version {v}, its package metadata {version}.")
        out = []
        for a in chunk:
            got = {e["transcript_id"]: e for e in entries.get(a, [])}
            for t, af in by_allele[a]:
                base = _base_row(a, t, af, settings, stamp)
                e = got.get(t.transcript_id)
                if e and e["scored"]:
                    out.append({**base, "status": "scored", **scores_row(t, a[1], e)})
                else:
                    reason = "tool_error" if a in failed else "complex_indel" if e else "tool_skipped"
                    out.append({**base, "status": "not_scored", "not_scored_reason": reason})
        for r in out:
            counts[r["status"]] += 1
        n[0] += 1
        _write_part(out, f"part-{stamp}-{n[0]:05d}.parquet")

    k = n_jobs or jobs()
    log(f"  {scope['n_rare_alleles']:,} rare alleles in disease genes, {scope['n_in_scope']:,} within the scored regions "
        f"(the rest are not assessed: {', '.join(f'{r} {n:,}' for r, n in scope['not_assessed_by_region'].items())}; "
        f"canonical sites {scope['n_canonical_left_to_lof_rule']:,} stay with the loss-of-function rule); "
        f"{len({d[:4] for d in done}):,} already scored; {len(send):,} to score with {k} SpliceAI processes "
        f"(about {len(send) / 1.5 / 60:.0f} min at 1.5 alleles/s)")
    stats: dict[str, Any] = {"seconds": 0, "n_batches_rerun": 0, "n_alleles_failed": 0}
    if send:
        work = TMP / "splice"
        work.mkdir(parents=True, exist_ok=True)
        write_annotation(work / "annotation.txt", txs)
        stats = run_spliceai(send, work / "annotation.txt", work, tool=tool, n_jobs=k, on_batch=on_batch, log=log)
    con = db.scratch()
    d = LAKE / TABLE
    totals = dict(con.execute(f"SELECT status, count(*) FROM read_parquet('{d}/*.parquet') GROUP BY 1").fetchall()) \
        if d.exists() and next(d.glob("*.parquet"), None) else {}  # fmt: skip
    by_reason = dict(con.execute(
        f"SELECT not_scored_reason, count(*) FROM read_parquet('{d}/*.parquet') WHERE status = 'not_scored' GROUP BY 1"
    ).fetchall()) if totals else {}  # fmt: skip
    con.close()
    details = {
        "settings": settings, "rare_cut_off": RARE, "scored_regions": list(SCORED_REGIONS), "scope": scope,
        "n_target_alleles": len({a for a, _, _ in pairs}),
        "n_already_scored": len({d[:4] for d in done}), "n_sent": len(send), "this_run": counts, "rows_by_status": totals,
        "not_scored_by_reason": by_reason, "seconds": stats.get("seconds"), "jobs": k,
        "batches_rerun": stats.get("n_batches_rerun"), "alleles_failed": stats.get("n_alleles_failed"),
        "licence": "SpliceAI 1.3.1 code GPLv3 (current main branch: PolyForm Strict 1.0.0); trained models CC BY-NC 4.0",
    }
    db.record_source(TABLE, "annotation", version=f"SpliceAI {version} (raw scores, window {MAX_DISTANCE})",
                     source=None, url=TOOL_URL, n_rows=sum(totals.values()), details=details)  # fmt: skip
    return details

