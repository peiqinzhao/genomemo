"""The single place that answers: "what is this sample's genotype at this variant?"

A VCF only lists differences from the reference, so the answer has to combine the calls
with the callable regions. Every module (traits, PGx, ClinVar, ad-hoc questions) goes
through `genotype_sites` so that absence of a record is never silently read as "normal".

status values
  het / hom / hemi  the sample carries the queried ALT (one copy / two copies / haploid)
  het_alt           one copy of the queried ALT; the other allele is a different ALT
  hom_ref           no record at the site and the site is callable: reference on both copies
  other_allele      a different variant overlaps the site; the queried ALT is not present
  unknown           no record and the site is not known to be callable: cannot tell (also every missing
                    record inside PARALOG_REGIONS or MISREAD_REGIONS, see below)

Copies. A man has one copy of chrX outside the pseudo-autosomal regions and one of chrY, so
those sites are read at roughly half the depth and can never be heterozygous. With the
sample's sex known (`config.sample_sex`) each result carries `copies` (2, 1, 0, or None for
chrM and for chrX / chrY of unknown sex) and the rules follow it:
  * one copy: the depth floor is MIN_DP_HAPLOID, and reference is shown as one allele;
  * a heterozygous call where there is one copy, a haploid call where there are two, and any
    call on chrY of a woman are flagged in `notes` (so `confident` is false): usually reads
    from a similar sequence elsewhere, not a real genotype.
The alpha-globin cluster follows the same rules where the reads show a deletion: when the sample's `hba`
row is `called` and one chromosome lacks the stretch a site lies in (`reads/hba.py`: LOST), the site has one
copy. A variant on the other chromosome is then written as homozygous in the VCF and is read here as `hemi`
(one copy of it, not two), with a remark in `notes` that names the deletion and leaves `confident` alone;
a heterozygous call there is flagged; where both chromosomes lack the stretch a missing record is `unknown`.

Mitochondria. A cell holds many copies of chrM, so a call there is a share of reads, not one of
two alleles, and callers write that share (`vaf`) with a GT that means little (`0/1` at 99%).
When the share is known the status follows it: `hom` from MITO_HOMOPLASMIC up (all copies, in
practice), `het` below (a mix: heteroplasmy; the share is in `vaf`). Low shares arrive with
the caller's own filters, which show in `notes` as for any other call.

Genes with a near-identical copy. Where a gene and its pseudogene are nearly the same and exchange sequence
(gene conversion, unequal crossover), a read that carries the variant can be placed on the other copy with a
confident mapping quality: the position then looks well covered, the VCF has no record, and the person is a
carrier all the same. In PARALOG_REGIONS a missing record is therefore `unknown`, never `hom_ref`, and a call
found there carries a note (so `confident` is false). This was measured for GBA1 exons 9-11 (`reads/gba1.py`,
validation point 6: carriers of the 55-bp deletion c.1263del read as reference at that site); for PMS2 exons 9
and 11-15 and for CYP21A2 it follows from the same mechanism and their sequence identity to PMS2CL and
CYP21A1P, not from a test here. GBA1 has its own caller (`genomemo reads gba1`, table `gba1`).

Stretches that short reads misread. The middle of RPGR's last exon, ORF15 (MISREAD_REGIONS: c.2111 to c.3389 of
the MANE Select transcript, 1,279 purine-rich, repetitive coding bases), holds about half of the gene's ClinVar
P/LP records, and people without the disease differ there by in-frame changes of length. Short reads cover it at
about 0.6 of the depth beside it, with 30 to 43% of the reads soft-clipped (41 public 30x genomes). Held against
the long-read assemblies of 280 public people (HPRC release 2 and HGSVC3; the DRAGEN 4.2.7 VCF and gVCF of the
same people), the passing records gave the assembled sequence of the exon in 149; of the 159 who carry a change of
length, in 48. Every disagreement touched this stretch and none lay only in the rest of the exon; in 30 of the 280
the change the VCF lacks lies on bases its gVCF calls confident reference. So here, as in PARALOG_REGIONS, a missing
record is `unknown`, never `hom_ref`, a call carries a note (so `confident` is false), and no hint of reference is
given. What was measured is one caller and in-frame changes: no public genome with reads carries a pathogenic
frameshift in ORF15, so how well such a variant is called is not known. (Measured 2026-12-10; the assemblies were
checked against each other in the 4 people both projects assembled, against 6 families and against the person's
own reads; one assembled haplotype that is probably wrong stayed in the counts.)

Reference as a hint. Between "callable" and "nothing known" lies a third case, read from the table
`callable_weak` (`ingest.sample.ingest_callable_weak`): a base the regions leave out for the variant caller's low
genotype quality alone, where the reads all the same show enough well-mapped depth and no allele that the VCF
leaves unreported. A missing record there is still `unknown` and never `hom_ref`: on a trio such bases hide a
variant 57 times (SNVs) and 330 times (indels) as often as callable ones (`ingest/gvcf.py`). But it is far
likelier reference than not, and saying nothing would throw that away. So the result carries
`reference_hint` ("low_gq") and a note, and a reader may word it as "probably reference, a hint only", never as a
fact. It is set only when the whole REF span lies in callable and such bases together, never inside
PARALOG_REGIONS or MISREAD_REGIONS or on chrM, and only for the few sites of a page or a command: a panel (`BULK_SITES` and more)
counts known genotypes and has no use for a hint.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import duckdb

from .config import expected_copies, sample_sex

MIN_GQ = 20
MIN_DP = 10
# One copy: there is no second allele that a shallow sample of reads could miss, so fewer reads
# are enough. Callable regions built from reads use the same floor (`reads/callable.py`).
MIN_DP_HAPLOID = 5
MITO_HOMOPLASMIC = 0.95

# (chrom, start, end, gene, the copy it is confused with), GRCh38, 1-based, closed. The spans are the stretches
# where the two copies exchange sequence, with the introns between the exons and about 100 bp each side.
PARALOG_REGIONS = (
    ("chr1", 155_234_601, 155_236_200, "GBA1", "GBAP1"),  # exons 9-11 (the stretch `reads/gba1.py` checks)
    ("chr6", 32_038_297, 32_042_321, "CYP21A2", "CYP21A1P"),  # the whole gene (RCCX module)
    ("chr7", 5_973_299, 5_987_720, "PMS2", "PMS2CL"),  # exons 11-15
    ("chr7", 5_991_873, 5_992_157, "PMS2", "PMS2CL"),  # exon 9
)
_PARALOG_BY_CHROM: dict[str, list[tuple[int, int, str, str]]] = {}
for _c, _s, _e, _g, _o in PARALOG_REGIONS:
    _PARALOG_BY_CHROM.setdefault(_c, []).append((_s, _e, _g, _o))


def paralog_region(chrom: str, pos: int, ref_len: int = 1) -> tuple[str, str] | None:
    """(gene, its near-identical copy) when the REF span of a site touches one of PARALOG_REGIONS."""
    for start, end, gene, other in _PARALOG_BY_CHROM.get(chrom, ()):
        if pos <= end and pos + ref_len - 1 >= start:
            return gene, other
    return None


# (chrom, start, end, gene, what the stretch is), GRCh38, 1-based, closed: coding sequence where the variant caller's
# records, and its confident reference, are often not the sequence the person has (measured: module docstring).
MISREAD_REGIONS = (
    ("chrX", 38_285_610, 38_286_888, "RPGR", "the repetitive middle of exon ORF15"),  # c.2111-c.3389, NM_001034853.2
)


def misread_region(chrom: str, pos: int, ref_len: int = 1) -> tuple[str, str] | None:
    """(gene, what the stretch is) when the REF span of a site touches one of MISREAD_REGIONS."""
    for c, start, end, gene, what in MISREAD_REGIONS:
        if c == chrom and pos <= end and pos + ref_len - 1 >= start:
            return gene, what
    return None


def alpha_globin_arrangements(con: duckdb.DuckDBPyConnection, sample: str) -> list[str] | None:
    """The two arrangements of the alpha-globin cluster in a sample whose `hba` row is `called` (the deletions
    read from the CRAM by `genomemo reads hba`); None when there is no such row."""
    try:
        row = con.execute("SELECT haplotypes FROM hba WHERE sample = ? AND status = 'called'", [sample]).fetchone()
    except duckdb.Error:  # no such table: the reads were never analysed
        return None
    return list(row[0]) if row and row[0] and len(row[0]) == 2 else None


def alpha_globin_copies(arrangements: list[str] | None, chrom: str, pos: int, ref_len: int = 1) -> tuple[int, str] | None:
    """(copies, deletion) where an alpha-globin deletion leaves fewer than two copies of a site: one copy
    opposite a deletion, none when both chromosomes lack the stretch. None everywhere else. Where one
    chromosome lacks the stretch, a variant on the other one reads as homozygous in the VCF: it is one copy
    (rule, limits and the check on public genomes: docstring of `reads/hba.py`)."""
    if not arrangements or chrom != "chr16":
        return None
    from .reads import hba

    if not hba.CLUSTER[0] <= pos <= hba.CLUSTER[1]:
        return None
    end = pos + ref_len - 1
    copies = hba.copies_at(arrangements, pos, end)
    if copies is None or copies == 2:
        return None
    over = hba.deletion_over(arrangements, pos, end)
    return copies, over.name if over else "/".join(arrangements)


def depth_floor(copies: int | None, zygosity: str | None = None) -> int:
    """Reads needed to trust a call: fewer where the sample has one copy to read."""
    return MIN_DP_HAPLOID if copies == 1 or zygosity == "hemi" else MIN_DP


def copy_conflict(copies: int | None, zygosity: str | None) -> str | None:
    """A call that contradicts how many copies this sample has at the position: `one_copy_het`
    (two different alleles reported where there is one copy; callers flag many of these as
    possible mosaics, and most are artefacts) or `no_copy` (a call on chrY in a woman)."""
    if copies == 1 and zygosity in ("het", "het_alt"):
        return "one_copy_het"
    if copies == 0:
        return "no_copy"
    return None


@dataclass(frozen=True)
class Site:
    chrom: str
    pos: int
    ref: str
    alt: str
    site_id: str | None = None


def _display(status: str, ref: str, alt: str, copies: int | None = 2) -> str | None:
    if status == "hom_ref" and copies == 1:
        return ref
    return {
        "hom_ref": f"{ref}/{ref}",
        "het": f"{ref}/{alt}",
        "hom": f"{alt}/{alt}",
        "hemi": alt,
        "het_alt": f"{alt}/other",
    }.get(status)


_SITES_TABLE = (
    "CREATE OR REPLACE TEMP TABLE _sites "
    "(idx INTEGER, site_id VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR)"
)


_LOOK_UP = "look up"  # default for `sex`: read it from the sample registry

# From this many sites on, the callable regions are looked up by an as-of join (`_callable_sql`).
BULK_SITES = 2000


def _callable_sql(bulk: bool) -> str:
    """The query that says, per site with an interval over its position, whether one callable interval holds the
    whole REF span. Two forms that give the same rows (tests/test_genotype.py holds them against each other):

    - a plain join, for the few sites of a page or a command: it reads only the intervals near each site;
    - an as-of join, for a panel: each site meets the last interval that starts at or before it, which carries the
      furthest end of every interval starting at or before it. That end is past the site exactly when some interval
      holds the site, and past the REF span exactly when some interval holds the whole span, so intervals that
      overlap or repeat change nothing. The window's frame is RANGE so that intervals sharing a start all carry
      the same end, whichever of them the join meets (with ROWS the answer would hang on the order of ties; the
      test does not catch that difference with this DuckDB, so the frame stands on the argument).

    Why two: the plain join compares every site with every interval of its chromosome. Regions read from a gVCF
    have 9 to 12 million intervals where a BED or the reads give under a million; measured on such a table with
    the 262,777 sites of the ancestry panel, the plain join took 65 s and the as-of join 1.2 s, with identical
    rows (5.2 s against 0.1 s on a table of 0.75 million intervals). For 500 sites the plain join is instant and
    the as-of join pays about a second to sort the intervals."""
    if not bulk:
        return """
        SELECT s.idx, bool_or(s.pos + length(s.ref) - 1 <= r.end_pos) AS in_callable
        FROM _sites s JOIN callable r
          ON r.sample = $sample AND r.chrom = s.chrom AND r.start_pos <= s.pos AND r.end_pos >= s.pos
        GROUP BY s.idx
        """
    return """
        SELECT s.idx, s.pos + length(s.ref) - 1 <= r.end_max AS in_callable
        FROM _sites s ASOF JOIN (
          SELECT chrom, start_pos,
                 max(end_pos) OVER (PARTITION BY chrom ORDER BY start_pos
                                    RANGE BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW) AS end_max
          FROM callable
          WHERE sample = $sample AND chrom IN (SELECT DISTINCT chrom FROM _sites)
        ) r ON r.chrom = s.chrom AND s.pos >= r.start_pos
        WHERE r.end_max >= s.pos
        """


WEAK_NOTE = {
    "low_gq": "no record; outside the callable regions for the variant caller's low genotype quality alone, and "
              "the reads show no other allele: probably reference, as a hint only",
}  # fmt: skip


def _reference_hints(con: duckdb.DuckDBPyConnection, sample: str, idxs: list[int]) -> dict[int, str]:
    """For the sites of `_sites` named by idx (no record, not callable): the reason why a missing record is a hint
    of reference, where the whole REF span lies in the callable regions and the `callable_weak` bases together.
    At least one weak base must take part: two callable intervals that touch stay what they were."""
    # fetchall, not fetchone: a result left open blocks the caller's next statement on this connection
    if not idxs or not con.execute(
        "SELECT count(*) > 0 FROM information_schema.tables WHERE table_name = 'callable_weak'"
    ).fetchall()[0][0]:
        return {}
    rows = con.execute(
        """
        SELECT s.idx, s.pos, s.pos + length(s.ref) - 1 AS last, r.start_pos, r.end_pos, r.reason
        FROM _sites s JOIN (
          SELECT chrom, start_pos, end_pos, NULL AS reason FROM callable WHERE sample = $sample
          UNION ALL
          SELECT chrom, start_pos, end_pos, reason FROM callable_weak WHERE sample = $sample
        ) r ON r.chrom = s.chrom AND r.start_pos <= s.pos + length(s.ref) - 1 AND r.end_pos >= s.pos
        WHERE list_contains($idxs, s.idx)
        ORDER BY s.idx, r.start_pos, r.end_pos
        """,
        {"sample": sample, "idxs": idxs},
    ).fetchall()
    out: dict[int, str] = {}
    reach: dict[int, int] = {}
    reasons: dict[int, set[str]] = {}
    last: dict[int, int] = {}
    for idx, pos, end, start_pos, end_pos, reason in rows:
        last[idx] = end
        if start_pos > reach.setdefault(idx, pos - 1) + 1:
            continue  # a gap before this interval: the reach stays short of it for good
        reach[idx] = max(reach[idx], end_pos)
        if reason:
            reasons.setdefault(idx, set()).add(reason)
    for idx, end in last.items():
        if reach[idx] >= end and reasons.get(idx):
            out[idx] = min(reasons[idx])
    return out


def genotype_sites(
    con: duckdb.DuckDBPyConnection, sample: str, sites: list[Site], *, sex: str | None = _LOOK_UP,
    hints: bool | None = None,
) -> list[dict[str, Any]]:  # fmt: skip
    """Resolve the genotype of `sample` at each site. Returns one dict per site, in order.

    `sex` ('male' / 'female' / None) overrides the registry; it only matters on chrX and chrY.
    `hints`: look for a hint of reference where there is no record and the site is not callable (`reference_hint`,
    see "Reference as a hint" above). Left at None it is done for fewer than BULK_SITES sites.
    """
    if not sites:
        return []
    con.execute(_SITES_TABLE)
    con.executemany(
        "INSERT INTO _sites VALUES (?, ?, ?, ?, ?, ?)",
        [(i, s.site_id, s.chrom, s.pos, s.ref, s.alt) for i, s in enumerate(sites)],
    )
    return _resolve(con, sample, sex, hints)


def genotype_sites_from(
    con: duckdb.DuckDBPyConnection, sample: str, select_sql: str, *, sex: str | None = _LOOK_UP
) -> list[dict[str, Any]]:
    """The same resolution for a large set of sites given as a query.

    `select_sql` must yield (idx, site_id, chrom, pos, ref, alt) with idx unique; rows come back
    ordered by idx. Meant for panels of hundreds of thousands of sites (ancestry, polygenic scores),
    so that they too go through the one place that decides what a missing record means.
    """
    con.execute(_SITES_TABLE)
    con.execute(f"INSERT INTO _sites {select_sql}")
    return _resolve(con, sample, sex)


def _resolve(
    con: duckdb.DuckDBPyConnection, sample: str, sex: str | None = _LOOK_UP, want_hints: bool | None = None
) -> list[dict[str, Any]]:
    if sex == _LOOK_UP:
        sex = sample_sex(sample)
    has_callable = con.execute(
        "SELECT count(*) > 0 FROM information_schema.tables WHERE table_name = 'callable'"
    ).fetchone()[0] and con.execute("SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample]).fetchone()[0]
    n_sites = con.execute("SELECT count(*) FROM _sites").fetchone()[0]
    callable_cte = (
        _callable_sql(bulk=n_sites >= BULK_SITES)
        if has_callable
        else "SELECT NULL::INTEGER AS idx, NULL::BOOLEAN AS in_callable WHERE false"
    )
    rows = con.execute(
        f"""
        WITH mine AS (SELECT * FROM calls WHERE sample = $sample AND chrom IN (SELECT DISTINCT chrom FROM _sites)),
        exact AS (
          SELECT s.idx, c.gt, c.zygosity, c.dosage, c.phased, c.dp, c.gq, c.vaf, c.filter
          FROM _sites s JOIN mine c USING (chrom, pos, ref, alt)
        ),
        overlap AS (
          SELECT s.idx, string_agg(c.chrom || ':' || c.pos || ' ' || c.ref || '>' || c.alt || ' [' || c.gt || ']', '; '
                                   ORDER BY c.pos) AS overlapping
          FROM _sites s JOIN mine c
            ON c.chrom = s.chrom
           AND c.pos <= s.pos + length(s.ref) - 1 AND c.pos + length(c.ref) - 1 >= s.pos
           AND NOT (c.pos = s.pos AND c.ref = s.ref AND c.alt = s.alt)
          GROUP BY s.idx
        ),
        cal AS ({callable_cte})
        SELECT s.idx, s.site_id, s.chrom, s.pos, s.ref, s.alt,
               e.gt, e.zygosity, e.dosage, e.phased, e.dp, e.gq, e.vaf, e.filter,
               o.overlapping,
               CASE WHEN $has_callable THEN coalesce(cal.in_callable, false) END AS in_callable
        FROM _sites s
        LEFT JOIN exact e USING (idx)
        LEFT JOIN overlap o USING (idx)
        LEFT JOIN cal USING (idx)
        ORDER BY s.idx
        """,
        {"sample": sample, "has_callable": bool(has_callable)},
    ).fetchall()
    cols = ["idx", "site_id", "chrom", "pos", "ref", "alt", "gt", "zygosity", "dosage", "phased",
            "dp", "gq", "vaf", "filter", "overlapping", "in_callable"]  # fmt: skip
    arrangements = alpha_globin_arrangements(con, sample) if any(row[2] == "chr16" for row in rows) else None
    # no record, no overlapping record, not callable: the only rows a hint of reference can apply to
    bare = [row[0] for row in rows if row[7] is None and row[14] is None and row[15] is False and row[2] != "chrM"]
    if want_hints is None:
        want_hints = n_sites < BULK_SITES
    hints = _reference_hints(con, sample, bare) if want_hints and has_callable else {}
    out = []
    for row in rows:
        r = dict(zip(cols, row))
        hint: str | None = None
        notes: list[str] = []
        remarks: list[str] = []  # said with the result, but no doubt about the call itself
        copies = expected_copies(sex, r["chrom"], r["pos"])
        deleted = alpha_globin_copies(arrangements, r["chrom"], r["pos"], len(r["ref"]))
        if deleted is not None:
            copies, over = deleted
            remarks.append(f"alpha-globin deletion {over} on the other chromosome (table hba): one copy here, so a "
                           "variant read as homozygous is one copy of it, not two"
                           if copies == 1 else
                           "both chromosomes lack this stretch by the read-based check (table hba)")
        paralog = paralog_region(r["chrom"], r["pos"], len(r["ref"]))
        misread = misread_region(r["chrom"], r["pos"], len(r["ref"]))
        if r["zygosity"]:
            status = r["zygosity"]
            dosage = r["dosage"]
            if deleted is not None and copies == 1 and status == "hom":
                status, dosage = "hemi", 1
            if r["chrom"] == "chrM" and r["vaf"] is not None:
                status, dosage = ("hom", 2) if r["vaf"] >= MITO_HOMOPLASMIC else ("het", 1)
            min_dp = MIN_DP_HAPLOID if copies == 1 else MIN_DP
            if r["filter"] and r["filter"] != "PASS":
                notes.append(f"FILTER={r['filter']}")
            if r["gq"] is not None and r["gq"] < MIN_GQ:
                notes.append(f"GQ {r['gq']} < {MIN_GQ}")
            if r["dp"] is not None and r["dp"] < min_dp:
                notes.append(f"DP {r['dp']} < {min_dp}")
            if copies == 1 and status in ("het", "het_alt"):
                notes.append("heterozygous call where this sample has one copy (possible artefact)")
            elif copies == 2 and status == "hemi":
                notes.append("haploid call where this sample has two copies")
            elif copies == 0:
                notes.append("call where the read-based check finds no copy of this stretch (possible artefact)"
                             if deleted is not None else "call on chrY in a female sample (possible artefact)")
            if r["in_callable"] is False:
                notes.append("outside the callable regions")
            if status == "het_alt" and r["overlapping"]:
                notes.append(f"other allele: {r['overlapping']}")
            if paralog:
                notes.append(f"in {paralog[0]} sequence nearly identical to {paralog[1]}: the call may rest on "
                             "reads of the other copy")
            if misread:
                notes.append(f"in {misread[1]} of {misread[0]}: short-read calls there often give another "
                             "sequence than the person has")
        elif r["overlapping"]:
            status, dosage = "other_allele", 0
            notes.append(f"overlapping variant: {r['overlapping']}")
            if r["in_callable"] is False:
                notes.append("outside the callable regions")
        elif r["in_callable"] and paralog:
            status, dosage = "unknown", None
            notes.append(f"no record, but {paralog[0]} is nearly identical to {paralog[1]} here: reads that carry "
                         "a variant can sit on the other copy, so a missing record is not reference")
        elif r["in_callable"] and misread:
            status, dosage = "unknown", None
            notes.append(f"no record, but this is {misread[1]} of {misread[0]}, which short reads often misread: "
                         "a missing record is not reference")
        elif r["in_callable"] and deleted is not None and copies == 0:
            status, dosage = "unknown", None
            notes.append("no record, and there is nothing to genotype")
        elif copies == 0 and deleted is None:
            # chrY in a woman: there is no chromosome to read, whatever a regions file says about the position
            status, dosage = "unknown", None
            notes.append("no record, and this sample has no copy of this chromosome (registered as female)")
        elif r["in_callable"]:
            status, dosage = "hom_ref", 0
        else:
            status, dosage = "unknown", None
            if not paralog and not misread and not (deleted is not None and copies == 0):
                hint = hints.get(r["idx"])
            notes.append(
                WEAK_NOTE[hint]
                if hint
                else "no record and the site is outside the callable regions"
                if r["in_callable"] is False
                else "no record and this sample has no callable-region information"
            )
        r.update(
            status=status,
            dosage=dosage,
            genotype=_display(status, r["ref"], r["alt"], copies),
            copies=copies,
            confident=status != "unknown" and not notes,
            reference_hint=hint,
            notes=[*notes, *remarks],
        )
        del r["idx"], r["zygosity"]
        out.append(r)
    return out


def genotype_site(con: duckdb.DuckDBPyConnection, sample: str, site: Site) -> dict[str, Any]:
    return genotype_sites(con, sample, [site])[0]
