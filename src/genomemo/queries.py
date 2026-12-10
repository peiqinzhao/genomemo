"""Reusable questions about the lake, shared by the CLI, the API and the notebook.

Each function returns plain dicts/lists so the caller decides how to show them.
"""

from __future__ import annotations

from typing import Any

import duckdb

from .genotype import MISREAD_REGIONS, PARALOG_REGIONS

# Frequency columns shown next to a variant; NULL means "not observed in that source".
FREQ_COLS = "f.af AS af_gnomad, f.af_eas AS af_gnomad_eas, f.an_eas AS an_gnomad_eas, f.nhomalt AS nhomalt_gnomad, f.af_wbbc"
FREQ_NULL_COLS = ("NULL::DOUBLE AS af_gnomad, NULL::DOUBLE AS af_gnomad_eas, NULL::BIGINT AS an_gnomad_eas, "
                  "NULL::BIGINT AS nhomalt_gnomad, NULL::DOUBLE AS af_wbbc")


def _rows(con: duckdb.DuckDBPyConnection, sql: str, params: Any = None) -> list[dict[str, Any]]:
    cur = con.execute(sql, params) if params is not None else con.execute(sql)
    cols = [d[0] for d in cur.description]
    return [dict(zip(cols, r)) for r in cur.fetchall()]


def has_table(con: duckdb.DuckDBPyConnection, name: str) -> bool:
    return con.execute(
        "SELECT count(*) > 0 FROM information_schema.tables WHERE table_name = ?", [name]
    ).fetchone()[0]


def find_gene(con: duckdb.DuckDBPyConnection, symbol: str) -> dict[str, Any] | None:
    rows = _rows(
        con,
        """SELECT * FROM genes WHERE upper(symbol) = upper($s) OR gene_id = $s
           ORDER BY (biotype = 'protein_coding') DESC, has_mane_select DESC LIMIT 1""",
        {"s": symbol},
    )
    return rows[0] if rows else None


def gene_coverage(con: duckdb.DuckDBPyConnection, gene: dict[str, Any], sample: str) -> dict[str, Any]:
    """How much of the gene can this sample's data speak for?

    cds_callable_pct  share of canonical coding bases inside the sample's callable regions
    plp_known         ClinVar P/LP alleles recorded in the gene
    plp_assessable    how many of them sit where the sample's genotype can be trusted

    Sequence nearly identical to a pseudogene (`genotype.PARALOG_REGIONS`) counts as not assessable in both
    numbers, as `genotype_sites` reads a missing record there as unknown. `paralog` names the gene's copy,
    `paralog_cds_bp` and `plp_in_paralog` say how much of the gene that concerns (whatever the callable regions).
    A stretch that short reads misread (`genotype.MISREAD_REGIONS`: the middle of RPGR's exon ORF15) counts the
    same way: `misread` says what the stretch is, `misread_cds_bp` and `plp_in_misread` how much it concerns.
    """
    has_callable = has_table(con, "callable") and con.execute(
        "SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample]
    ).fetchone()[0]
    out: dict[str, Any] = {"sample": sample, "has_callable_data": bool(has_callable)}
    cds_bp = con.execute(
        "SELECT coalesce(sum(end_pos - start_pos + 1), 0) FROM cds WHERE transcript_id = ?",
        [gene["canonical_transcript"]],
    ).fetchone()[0]
    out["cds_bp"] = cds_bp
    plp_known = con.execute(
        "SELECT count(*) FROM clinvar WHERE is_plp AND list_contains(genes, ?)", [gene["symbol"]]
    ).fetchone()[0]
    out["plp_known"] = plp_known
    def spans(regions: list[tuple[str, int, int, str]]) -> str:
        sql = " UNION ALL ".join(f"SELECT '{c}' AS chrom, {a} AS start_pos, {b} AS end_pos" for c, a, b, _ in regions)
        return sql or "SELECT NULL::VARCHAR AS chrom, 0 AS start_pos, 0 AS end_pos WHERE false"

    def concerns(regions: list[tuple[str, int, int, str]]) -> tuple[int, int]:
        """Coding bases and ClinVar P/LP alleles of the gene inside the regions (whatever the callable regions)."""
        cds_in = con.execute(
            f"""SELECT coalesce(sum(least(c.end_pos, m.end_pos) - greatest(c.start_pos, m.start_pos) + 1), 0)
                FROM cds c JOIN ({spans(regions)}) m
                  ON m.chrom = c.chrom AND m.start_pos <= c.end_pos AND m.end_pos >= c.start_pos
                WHERE c.transcript_id = ?""", [gene["canonical_transcript"]]).fetchone()[0]  # fmt: skip
        plp_in = con.execute(
            f"""SELECT count(*) FROM clinvar v WHERE v.is_plp AND list_contains(v.genes, ?) AND EXISTS (
                  SELECT 1 FROM ({spans(regions)}) m WHERE m.chrom = v.chrom
                    AND m.start_pos <= v.pos + length(v.ref) - 1 AND m.end_pos >= v.pos)""",
            [gene["symbol"]]).fetchone()[0]  # fmt: skip
        return cds_in, plp_in

    mask = [(c, a, b, other) for c, a, b, g, other in PARALOG_REGIONS if g == gene["symbol"]]
    misread = [(c, a, b, what) for c, a, b, g, what in MISREAD_REGIONS if g == gene["symbol"]]
    out["paralog"] = mask[0][3] if mask else None
    out["paralog_cds_bp"], out["plp_in_paralog"] = concerns(mask)
    out["misread"] = misread[0][3] if misread else None
    out["misread_cds_bp"], out["plp_in_misread"] = concerns(misread)
    masked = spans(mask + misread)  # no gene has both; they would have to be merged first if one ever did
    if not has_callable:
        out.update(cds_callable_pct=None, plp_assessable=None)
        return out
    covered = con.execute(
        """
        SELECT coalesce(sum(least(c.end_pos, r.end_pos) - greatest(c.start_pos, r.start_pos) + 1), 0)
        FROM cds c JOIN callable r
          ON r.sample = $sample AND r.chrom = c.chrom AND r.start_pos <= c.end_pos AND r.end_pos >= c.start_pos
        WHERE c.transcript_id = $tx
        """,
        {"sample": sample, "tx": gene["canonical_transcript"]},
    ).fetchone()[0]
    covered -= con.execute(  # callable coding bases that lie in a near-identical stretch are not assessable
        f"""
        SELECT coalesce(sum(least(c.end_pos, r.end_pos, m.end_pos)
                            - greatest(c.start_pos, r.start_pos, m.start_pos) + 1), 0)
        FROM cds c JOIN ({masked}) m ON m.chrom = c.chrom AND m.start_pos <= c.end_pos AND m.end_pos >= c.start_pos
        JOIN callable r ON r.sample = $sample AND r.chrom = c.chrom
         AND r.start_pos <= least(c.end_pos, m.end_pos) AND r.end_pos >= greatest(c.start_pos, m.start_pos)
        WHERE c.transcript_id = $tx
        """,
        {"sample": sample, "tx": gene["canonical_transcript"]},
    ).fetchone()[0]
    out["cds_callable_pct"] = round(100.0 * covered / cds_bp, 2) if cds_bp else None
    out["plp_assessable"] = con.execute(
        f"""
        SELECT count(*) FROM clinvar v
        WHERE v.is_plp AND list_contains(v.genes, $gene) AND EXISTS (
          SELECT 1 FROM callable r
          WHERE r.sample = $sample AND r.chrom = v.chrom
            AND r.start_pos <= v.pos AND r.end_pos >= v.pos + length(v.ref) - 1)
          AND NOT EXISTS (
          SELECT 1 FROM ({masked}) m
          WHERE m.chrom = v.chrom AND m.start_pos <= v.pos + length(v.ref) - 1 AND m.end_pos >= v.pos)
        """,
        {"sample": sample, "gene": gene["symbol"]},
    ).fetchone()[0]
    return out


def gene_variants(
    con: duckdb.DuckDBPyConnection, gene: dict[str, Any], sample: str, *, include_modifier: bool = False
) -> list[dict[str, Any]]:
    """Variants the sample carries inside the gene, with consequence and ClinVar status.

    By default only variants that change the protein or splicing, or that ClinVar says
    something non-benign about, are listed; intronic/UTR variants are counted elsewhere.

    In the alpha-globin cluster a variant written as homozygous opposite a deletion the reads show is one
    copy (`genotype.alpha_globin_copies`): its zygosity is given as hemi, with `opposite_deletion`.
    """
    keep = "" if include_modifier else (
        "WHERE q.impact IN ('HIGH', 'MODERATE', 'LOW') "
        "OR v.sig IN ('P', 'LP', 'P/LP', 'conflicting', 'drug_response', 'risk', 'protective', 'VUS')"
    )
    freq_cols, freq_join = FREQ_NULL_COLS, ""
    if has_table(con, "freq"):
        freq_cols, freq_join = FREQ_COLS, "LEFT JOIN freq f USING (chrom, pos, ref, alt)"
    rows = _rows(
        con,
        f"""
        WITH mine AS (
          SELECT * FROM calls
          WHERE sample = $sample AND chrom = $chrom AND pos BETWEEN $start - 100 AND $end
        )
        SELECT c.chrom, c.pos, c.ref, c.alt, c.vtype, c.zygosity, c.gt, c.dp, c.gq, c.vaf, c.filter, c.in_callable,
               q.consequence, q.impact, q.aa_change, q.dna_change, q.transcript_id,
               v.rsid, v.sig AS clinvar_sig, v.stars AS clinvar_stars, v.conditions AS clinvar_conditions,
               v.variation_id, {freq_cols}
        FROM mine c
        LEFT JOIN (SELECT * FROM csq WHERE gene = $symbol) q USING (chrom, pos, ref, alt)
        LEFT JOIN clinvar v USING (chrom, pos, ref, alt)
        {freq_join}
        {keep}
        ORDER BY c.pos, c.ref, c.alt
        """,
        {"sample": sample, "chrom": gene["chrom"], "start": gene["start_pos"], "end": gene["end_pos"],
         "symbol": gene["symbol"]},
    )  # fmt: skip
    if gene["chrom"] == "chr16" and rows:
        from .genotype import alpha_globin_arrangements, alpha_globin_copies

        arrangements = alpha_globin_arrangements(con, sample)
        for r in rows:
            found = alpha_globin_copies(arrangements, r["chrom"], r["pos"], len(r["ref"]))
            if found and found[0] == 1 and r["zygosity"] == "hom":
                r["zygosity"], r["opposite_deletion"] = "hemi", found[1]
    return rows


def gene_report(con: duckdb.DuckDBPyConnection, symbol: str, samples: list[str]) -> dict[str, Any] | None:
    gene = find_gene(con, symbol)
    if gene is None:
        return None
    per_sample = []
    for s in samples:
        n_all = con.execute(
            "SELECT count(*) FROM calls WHERE sample = ? AND chrom = ? AND pos BETWEEN ? AND ?",
            [s, gene["chrom"], gene["start_pos"], gene["end_pos"]],
        ).fetchone()[0]
        per_sample.append(
            {**gene_coverage(con, gene, s), "n_variants_in_gene": n_all, "variants": gene_variants(con, gene, s)}
        )
    return {"gene": gene, "samples": per_sample}
