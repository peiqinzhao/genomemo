"""The single place that answers: "what is this sample's genotype at this variant?"

A VCF only lists differences from the reference, so the answer has to combine the calls
with the callable regions. Every module (traits, PGx, ClinVar, ad-hoc questions) goes
through `genotype_sites` so that absence of a record is never silently read as "normal".

status values
  het / hom / hemi  the sample carries the queried ALT (one copy / two copies / haploid)
  het_alt           one copy of the queried ALT; the other allele is a different ALT
  hom_ref           no record at the site and the site is callable: reference on both copies
  other_allele      a different variant overlaps the site; the queried ALT is not present
  unknown           no record and the site is not known to be callable: cannot tell
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import duckdb

MIN_GQ = 20
MIN_DP = 10


@dataclass(frozen=True)
class Site:
    chrom: str
    pos: int
    ref: str
    alt: str
    site_id: str | None = None


def _display(status: str, ref: str, alt: str) -> str | None:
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


def genotype_sites(con: duckdb.DuckDBPyConnection, sample: str, sites: list[Site]) -> list[dict[str, Any]]:
    """Resolve the genotype of `sample` at each site. Returns one dict per site, in order."""
    if not sites:
        return []
    con.execute(_SITES_TABLE)
    con.executemany(
        "INSERT INTO _sites VALUES (?, ?, ?, ?, ?, ?)",
        [(i, s.site_id, s.chrom, s.pos, s.ref, s.alt) for i, s in enumerate(sites)],
    )
    return _resolve(con, sample)


def genotype_sites_from(con: duckdb.DuckDBPyConnection, sample: str, select_sql: str) -> list[dict[str, Any]]:
    """The same resolution for a large set of sites given as a query.

    `select_sql` must yield (idx, site_id, chrom, pos, ref, alt) with idx unique; rows come back
    ordered by idx. Meant for panels of hundreds of thousands of sites (ancestry, polygenic scores),
    so that they too go through the one place that decides what a missing record means.
    """
    con.execute(_SITES_TABLE)
    con.execute(f"INSERT INTO _sites {select_sql}")
    return _resolve(con, sample)


def _resolve(con: duckdb.DuckDBPyConnection, sample: str) -> list[dict[str, Any]]:
    has_callable = con.execute(
        "SELECT count(*) > 0 FROM information_schema.tables WHERE table_name = 'callable'"
    ).fetchone()[0] and con.execute("SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample]).fetchone()[0]
    callable_cte = (
        """
        SELECT s.idx, bool_or(s.pos + length(s.ref) - 1 <= r.end_pos) AS in_callable
        FROM _sites s JOIN callable r
          ON r.sample = $sample AND r.chrom = s.chrom AND r.start_pos <= s.pos AND r.end_pos >= s.pos
        GROUP BY s.idx
        """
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
    out = []
    for row in rows:
        r = dict(zip(cols, row))
        notes: list[str] = []
        if r["zygosity"]:
            status = r["zygosity"]
            dosage = r["dosage"]
            if r["filter"] and r["filter"] != "PASS":
                notes.append(f"FILTER={r['filter']}")
            if r["gq"] is not None and r["gq"] < MIN_GQ:
                notes.append(f"GQ {r['gq']} < {MIN_GQ}")
            if r["dp"] is not None and r["dp"] < MIN_DP:
                notes.append(f"DP {r['dp']} < {MIN_DP}")
            if r["in_callable"] is False:
                notes.append("outside the callable regions")
            if status == "het_alt" and r["overlapping"]:
                notes.append(f"other allele: {r['overlapping']}")
        elif r["overlapping"]:
            status, dosage = "other_allele", 0
            notes.append(f"overlapping variant: {r['overlapping']}")
            if r["in_callable"] is False:
                notes.append("outside the callable regions")
        elif r["in_callable"]:
            status, dosage = "hom_ref", 0
        else:
            status, dosage = "unknown", None
            notes.append(
                "no record and the site is outside the callable regions"
                if r["in_callable"] is False
                else "no record and this sample has no callable-region information"
            )
        r.update(
            status=status,
            dosage=dosage,
            genotype=_display(status, r["ref"], r["alt"]),
            confident=status != "unknown" and not notes,
            notes=notes,
        )
        del r["idx"], r["zygosity"]
        out.append(r)
    return out


def genotype_site(con: duckdb.DuckDBPyConnection, sample: str, site: Site) -> dict[str, Any]:
    return genotype_sites(con, sample, [site])[0]
