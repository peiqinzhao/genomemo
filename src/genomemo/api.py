"""Local HTTP API over the lake, plus the built web UI. Binds to 127.0.0.1 only.

The endpoints in this file are read-only. A new lake table is immediately reachable through
`/api/table/{name}`, so a new analysis module shows up without backend changes. The chat
endpoints (`chat.py`, under /api/chat) are the exception: they call the Claude API and write
conversations to data/chats/ and notes to data/notebook/.

Requests must name this machine in their Host header: a web page on another site that points
its own domain name at 127.0.0.1 (DNS rebinding) is refused, so it cannot read the genome.
"""

from __future__ import annotations

import math
import os
import re
from typing import Any

import yaml
from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from starlette.middleware.trustedhost import TrustedHostMiddleware

from . import chat, db, i18n
from .config import NOTEBOOK, ROOT, load_samples
from .genotype import Site, genotype_sites
from .queries import FREQ_COLS, FREQ_NULL_COLS, _rows, gene_report, has_table
from .report import ancestry_plain, build_report, glossary, lineages_plain, mito_checks
from .report import groups_plain as report_groups_plain
from .screen import MIN_AN_EAS

WEB_DIST = ROOT / "web" / "dist"
ALLOWED_HOSTS = ["127.0.0.1", "localhost", *filter(None, os.environ.get("GENOMEMO_ALLOWED_HOSTS", "").split(","))]
app = FastAPI(title="genomemo", docs_url="/api/docs", openapi_url="/api/openapi.json")
app.add_middleware(TrustedHostMiddleware, allowed_hosts=ALLOWED_HOSTS)
app.add_middleware(i18n.LangMiddleware)
app.include_router(chat.router)


def _clean(value: Any) -> Any:
    """JSON cannot carry NaN/inf; lists and dicts are cleaned recursively."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {k: _clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    return value


def _sample(sample: str) -> str:
    if sample not in load_samples():
        raise HTTPException(404, f"Unknown sample {sample!r}")
    return sample


def _table_rows(con, name: str, sample: str | None, limit: int, offset: int = 0) -> dict[str, Any]:
    if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name) or not has_table(con, name):
        raise HTTPException(404, f"No table {name!r}")
    cols = [r[0] for r in con.execute(f'DESCRIBE "{name}"').fetchall()]
    where, params = "", []
    if sample and "sample" in cols:
        where, params = "WHERE sample = ?", [sample]
    total = con.execute(f'SELECT count(*) FROM "{name}" {where}', params).fetchone()[0]
    rows = _rows(con, f'SELECT * FROM "{name}" {where} LIMIT {int(limit)} OFFSET {int(offset)}', params)
    if name == "traits":  # stored in two languages: the reader's one, in the columns the page always read
        from .traits.run import EN_COLUMNS, localise_rows

        rows, cols = localise_rows(rows), [c for c in cols if c not in EN_COLUMNS]
    return {"table": name, "columns": cols, "total": total, "rows": _clean(rows)}


@app.get("/api/meta")
def meta() -> dict[str, Any]:
    con = db.connect()
    tables = [r[0] for r in con.execute(
        "SELECT table_name FROM information_schema.tables WHERE table_schema = 'main' ORDER BY 1").fetchall()]
    n_calls = dict(con.execute("SELECT sample, count(*) FROM calls GROUP BY 1").fetchall()) if "calls" in tables else {}
    with_callable = (
        {r[0] for r in con.execute("SELECT DISTINCT sample FROM callable").fetchall()} if "callable" in tables else set()
    )
    samples = [
        {"id": s.id, "label": s.label, "sex": s.sex, "role": s.role, "notes": s.notes,
         "n_calls": n_calls.get(s.id), "has_callable": s.id in with_callable}
        for s in load_samples().values()
    ]
    sources = _rows(con, "SELECT name, kind, version, url, ingested_at, n_rows FROM sources ORDER BY kind, name") \
        if "sources" in tables else []
    return _clean({"samples": samples, "tables": tables, "sources": sources})


@app.get("/api/samples/{sample}/summary")
def summary(sample: str) -> dict[str, Any]:
    _sample(sample)
    con = db.connect()
    totals = _rows(con, """
        SELECT count(*) AS n_calls,
               count(*) FILTER (WHERE vtype = 'snv') AS n_snv,
               count(*) FILTER (WHERE vtype = 'ins') AS n_ins,
               count(*) FILTER (WHERE vtype = 'del') AS n_del,
               count(*) FILTER (WHERE vtype IN ('mnv', 'complex')) AS n_other,
               count(*) FILTER (WHERE zygosity = 'het') AS n_het,
               count(*) FILTER (WHERE zygosity = 'hom') AS n_hom,
               count(*) FILTER (WHERE zygosity = 'het_alt') AS n_het_alt,
               count(*) FILTER (WHERE zygosity = 'hemi') AS n_hemi,
               count(*) FILTER (WHERE filter <> 'PASS') AS n_not_pass,
               count(*) FILTER (WHERE in_callable) AS n_in_callable,
               round(count(*) FILTER (WHERE vtype = 'snv' AND (ref || alt) IN ('AG', 'GA', 'CT', 'TC'))
                     / nullif(count(*) FILTER (WHERE vtype = 'snv' AND (ref || alt) NOT IN ('AG', 'GA', 'CT', 'TC')), 0), 3) AS titv,
               round(count(*) FILTER (WHERE zygosity = 'het') / nullif(count(*) FILTER (WHERE zygosity = 'hom'), 0), 3) AS het_hom_ratio
        FROM calls WHERE sample = ?""", [sample])[0]
    by_chrom = _rows(con, """
        SELECT chrom, count(*) AS n, count(*) FILTER (WHERE zygosity = 'het') AS n_het,
               count(*) FILTER (WHERE zygosity = 'hom') AS n_hom
        FROM calls WHERE sample = ? GROUP BY chrom ORDER BY chrom_rank(chrom)""", [sample])
    callable_bp = None
    if has_table(con, "callable"):
        callable_bp = con.execute(
            "SELECT sum(end_pos - start_pos + 1) FROM callable WHERE sample = ?", [sample]).fetchone()[0]
    impact = {}
    if has_table(con, "csq"):
        impact = dict(con.execute("""
            SELECT q.impact, count(DISTINCT (c.chrom, c.pos, c.ref, c.alt))
            FROM calls c JOIN csq q USING (chrom, pos, ref, alt)
            WHERE c.sample = ? AND q.impact <> 'MODIFIER' GROUP BY 1""", [sample]).fetchall())
    tiers = {}
    if has_table(con, "findings"):
        tiers = dict(con.execute("SELECT tier, count(*) FROM findings WHERE sample = ? GROUP BY 1", [sample]).fetchall())
    return _clean({"sample": sample, "totals": totals, "by_chrom": by_chrom, "callable_bp": callable_bp,
                   "genome_bp": 3_099_734_149, "impact": impact, "findings_by_tier": tiers})


@app.get("/api/samples/{sample}/findings")
def findings(sample: str, tier: str | None = None) -> dict[str, Any]:
    _sample(sample)
    con = db.connect()
    if not has_table(con, "findings"):
        return {"rows": [], "available": False}
    where = "AND tier = $tier" if tier else ""
    rows = _rows(con, f"""
        SELECT * FROM findings WHERE sample = $sample {where}
        ORDER BY list_position(['act','look','carrier','info','review','check','weak'], tier), stars DESC, gene""",
        {"sample": sample, **({"tier": tier} if tier else {})})
    if any(r.get("mild_allele") or r.get("mild_partner") for r in rows):
        from . import mild

        every = rows if not tier else _rows(con, "SELECT gene, mild_allele FROM findings WHERE sample = $sample "
                                                 "AND mild_allele IS NOT NULL", {"sample": sample})  # fmt: skip
        for r in rows:  # what the list says about a listed mild allele, in the request's language
            r["mild"] = mild.row_wording(r, every)
    return _clean({"rows": rows, "available": True})


@app.get("/api/samples/{sample}/candidates")
def candidates(sample: str, tier: str | None = None) -> dict[str, Any]:
    """Rare predicted-damaging variants ClinVar does not classify (`genomemo candidates run`): leads only.
    `run` carries the run's counts (by tier, excluded, gene-set coverage) from `sources`."""
    import json

    from .candidates import TIER_ORDER

    _sample(sample)
    con = db.connect()
    if not has_table(con, "candidates") or not has_table(con, "sources"):
        return {"rows": [], "available": False, "run": None}
    meta = con.execute("SELECT version, ingested_at, details FROM sources WHERE name = ?",
                       [f"candidates_{sample}"]).fetchone()  # fmt: skip
    if meta is None:
        return {"rows": [], "available": False, "run": None}
    where = "AND tier = $tier" if tier else ""
    rows = _rows(con, f"""
        SELECT * FROM candidates WHERE sample = $sample {where}
        ORDER BY list_position({TIER_ORDER}, tier), list_position(['lof', 'missense', 'splice', 'inframe', 'uorf'], kind), af_max, gene,
                 pos""",
        {"sample": sample, **({"tier": tier} if tier else {})})  # fmt: skip
    details = json.loads(meta[2]) if isinstance(meta[2], str) else (meta[2] or {})
    return _clean({"rows": rows, "available": True,
                   "run": {"version": meta[0], "ingested_at": str(meta[1]), **details}})  # fmt: skip


@app.get("/api/samples/{sample}/sv_leads")
def sv_leads(sample: str) -> dict[str, Any]:
    """Structural-variant leads (`genomemo candidates sv`): one row per event, every row a lead only.
    `files_registered`: the sample has the provider's SV or CNV file; `imported`: `genomemo ingest sv` ran;
    `available`: the leads ran, and `run` carries the counts at each filter from `sources` (so "none found" can be
    told from "not run")."""
    import json

    from .sv_leads import TABLE, TIER_ORDER, has_imported

    info = load_samples()[_sample(sample)]
    files = info.sv_vcf is not None or info.cnv_vcf is not None
    con = db.connect()
    out: dict[str, Any] = {"rows": [], "available": False, "run": None, "files_registered": files,
                           "imported": bool(has_imported(con, sample))}  # fmt: skip
    if not has_table(con, "sources"):
        return out
    meta = con.execute("SELECT version, ingested_at, details FROM sources WHERE name = ?",
                       [f"{TABLE}_{sample}"]).fetchone()  # fmt: skip
    if meta is None:
        return out
    rows = _rows(con, f"""SELECT * FROM {TABLE} WHERE sample = $sample
        ORDER BY list_position({TIER_ORDER}, tier), svlen DESC NULLS LAST, sv_id""",
                 {"sample": sample}) if has_table(con, TABLE) else []  # fmt: skip
    details = json.loads(meta[2]) if isinstance(meta[2], str) else (meta[2] or {})
    return _clean({**out, "rows": rows, "available": True,
                   "run": {"version": meta[0], "ingested_at": str(meta[1]), **details}})  # fmt: skip


@app.get("/api/samples/{sample}/ancestry")
def ancestry(sample: str) -> dict[str, Any]:
    """Ancestry (`genomemo ancestry run`): continental shares, nearest East Asian reference group, position on
    the Han north-south cline, with the reference people for plotting. `available: false` + `reason`
    (reference_missing | not_run) when there is nothing to show. `groups` is the wider set of reference
    groups (`genomemo ancestry groups`), an extension with its own `available` and its own wording."""
    from .ancestry.group_labels import cluster_name, group_name, project_name, region_name
    from .ancestry.groups import summarise as groups_summarise
    from .ancestry.haplogroups import read_rows
    from .ancestry.run import summarise

    _sample(sample)
    con = db.connect()
    out = summarise(con, sample, points=True)
    out["plain"] = ancestry_plain(out)
    shares = (out.get("continental") or {}).get("shares") or {}
    groups = groups_summarise(con, sample)
    # Names in the reader's language, so the page never has to know the dataset's labels.
    for cluster in groups.get("clusters") or []:
        cluster["label"] = cluster_name(cluster["cluster"])
        cluster["region_label"] = region_name(cluster["region"])
        for g in cluster["groups"]:
            g["label"] = group_name(g["group"])
            g["project_label"] = project_name(g["project"])
    for row in groups.get("top") or []:
        row["label"] = cluster_name(row["cluster"])
    known = (groups.get("validation") or {}).get("known_answer")
    if known:
        known["absent"]["label"] = group_name(known["absent"]["population"])
    groups["plain"] = report_groups_plain(groups, max(shares.values()) if shares else None)
    out["groups"] = groups
    # The maternal and paternal lines need no ancestry reference: they are present whatever `available` says.
    out["lineages"] = lineages_plain(read_rows(con, sample), sample)
    return _clean(out)


@app.get("/api/samples/{sample}/mito")
def mitochondrial_dna(sample: str) -> dict[str, Any]:
    """Mitochondrial DNA (`genomemo mito run`): the summary row, the chrM alleles worth showing (disease records,
    mixed positions, MT-RNR1 alleles) with their share of reads, and the same plain entries the report shows
    (`checks`). `available: false` when the module never ran for the sample: that is not a result."""
    from .mito import stored_row, stored_variants

    _sample(sample)
    con = db.connect()
    row = stored_row(con, sample)
    out: dict[str, Any] = {"sample": sample, "available": row is not None, "command": f"uv run genomemo mito run {sample}"}
    if row is not None:
        variants = stored_variants(con, sample)
        out.update(summary=row, variants=variants, checks=mito_checks(row, variants))
    return _clean(out)


@app.get("/api/samples/{sample}/carrier")
def carrier_screen(sample: str) -> dict[str, Any]:
    """Carrier screening gene by gene for the ACMG Tier 3 list (`genomemo carrier run`): a summary, cards for the
    carrier genes (worded by the report's own helpers) and every gene with its status, coverage and what the data
    cannot see. `available: false` when the step never ran for the sample: that is not a result. Rows marked
    `sensitive` (FMR1 when the repeats were sized) are for the page to hide until the reader chooses to see them."""
    from .carrier import view

    _sample(sample)
    return _clean(view(db.connect(), sample))


@app.get("/api/samples/{sample}/prs")
def polygenic_scores(sample: str) -> dict[str, Any]:
    """Polygenic scores (`genomemo prs run`): per score the status, percentile among the reference people,
    published effect size, coverage and validation, with the reference people's adjusted z for
    plotting. `available: false` + `reason` (reference_missing | not_run) when there is nothing to show."""
    from .prs.plain import prs_plain
    from .prs.run import summarise

    _sample(sample)
    out = summarise(db.connect(), sample, points=True)
    out["plain"] = prs_plain(out)
    return _clean(out)


@app.get("/api/samples/{sample}/table/{name}")
def sample_table(sample: str, name: str, limit: int = Query(2000, le=20000), offset: int = 0) -> dict[str, Any]:
    """Rows of any lake table for one sample (pgx_genes, pgx_drugs, traits, ...)."""
    _sample(sample)
    return _table_rows(db.connect(), name, sample, limit, offset)


@app.get("/api/table/{name}")
def table(name: str, limit: int = Query(500, le=20000), offset: int = 0) -> dict[str, Any]:
    return _table_rows(db.connect(), name, None, limit, offset)


@app.get("/api/genes/search")
def gene_search(q: str = Query(min_length=1), limit: int = Query(12, le=50)) -> list[dict[str, Any]]:
    con = db.connect()
    return _clean(_rows(con, """
        SELECT symbol, gene_id, biotype, chrom, start_pos, end_pos, description
        FROM genes WHERE upper(symbol) LIKE upper($q) || '%'
        ORDER BY (upper(symbol) = upper($q)) DESC, (biotype = 'protein_coding') DESC, length(symbol), symbol
        LIMIT $limit""", {"q": q, "limit": limit}))


@app.get("/api/samples/{sample}/gene/{symbol}")
def gene(sample: str, symbol: str) -> dict[str, Any]:
    _sample(sample)
    con = db.connect()
    report = gene_report(con, symbol, [sample])
    if report is None:
        raise HTTPException(404, f"Gene {symbol!r} not found")
    extra: dict[str, Any] = {}
    if has_table(con, "gene_moi"):
        moi = _rows(con, "SELECT * FROM gene_moi WHERE gene = ?", [report["gene"]["symbol"]])
        extra["inheritance"] = moi[0] if moi else None
        extra["diseases"] = _rows(con, """
            SELECT DISTINCT disease, classification, moi, submitter FROM gene_disease
            WHERE gene = ? AND classification IN ('Definitive', 'Strong', 'Moderate')
            ORDER BY disease LIMIT 40""", [report["gene"]["symbol"]])
    return _clean({"gene": report["gene"], **report["samples"][0], **extra})


@app.get("/api/samples/{sample}/variant")
def variant(
    sample: str,
    rsid: str | None = None,
    chrom: str | None = None,
    pos: int | None = None,
    ref: str | None = None,
    alt: str | None = None,
) -> dict[str, Any]:
    """Genotype at an rsID or at chrom/pos/ref/alt, with ClinVar and consequence context."""
    from .reads import cftr_tract
    from .rsid import normalise, resolve

    _sample(sample)
    con = db.connect()
    source = "coordinates"
    if rsid:
        try:
            sites, source = resolve(con, rsid)
        except ValueError as e:
            raise HTTPException(400, str(e)) from e
        if not sites:
            raise HTTPException(404, f"{rsid}: no GRCh38 mapping found")
    elif chrom and pos and ref and alt:
        try:
            sites = normalise([Site(chrom if chrom.startswith("chr") else f"chr{chrom}", pos, ref.upper(), alt.upper())])
        except ValueError as e:
            raise HTTPException(400, str(e)) from e
    else:
        raise HTTPException(400, "Give rsid, or chrom + pos + ref + alt")
    out = []
    for g in genotype_sites(con, sample, sites):
        key = [g["chrom"], g["pos"], g["ref"], g["alt"]]
        g["clinvar"] = _rows(con, """
            SELECT variation_id, rsid, gene, sig, stars, clnsig, clnsigconf, review_status, conditions, consequence
            FROM clinvar WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ?""", key)
        g["consequences"] = _rows(con, """
            SELECT gene, transcript_id, consequence, impact, aa_change, dna_change
            FROM csq WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ?""", key) if has_table(con, "csq") else []
        # `csq` only covers alleles some sample carries, so "no rows" for any other allele means
        # "never annotated", not "outside every gene". Say which it is.
        g["consequences_computed"] = has_table(con, "csq") and con.execute(
            "SELECT 1 FROM calls WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ? LIMIT 1", key).fetchone() is not None
        freq = _rows(con, "SELECT * EXCLUDE (chrom, pos, ref, alt) FROM freq WHERE chrom = ? AND pos = ? AND ref = ? AND alt = ?",
                     key) if has_table(con, "freq") else []
        g["frequency"] = freq[0] if freq else None
        # CFTR's 5T tract: the genotype above reads the VCF only, the clinical screen also the count in the reads
        g["tract"] = cftr_tract.site_note(con, sample, g["chrom"], g["pos"], g["ref"])
        out.append(g)
    return _clean({"resolved_via": source, "genotypes": out})


@app.get("/api/samples/{sample}/variants")
def variants(
    sample: str,
    impact: str | None = Query(None, description="Comma list of HIGH,MODERATE,LOW"),
    gene_symbol: str | None = Query(None, alias="gene"),
    clinvar: str | None = Query(None, description="Comma list of ClinVar sig values"),
    zygosity: str | None = None,
    max_af: float | None = Query(
        None,
        description="Keep variants whose highest frequency (gnomAD all, gnomAD East Asian, WBBC Han) is at or "
        "below this. Never observed counts as 0.",
    ),
    limit: int = Query(200, le=2000),
    offset: int = 0,
) -> dict[str, Any]:
    """Explorer: the sample's protein-altering / splice variants, filterable."""
    _sample(sample)
    con = db.connect()
    cond, params = ["c.sample = $sample"], {"sample": sample}
    if impact:
        cond.append("list_contains($impact, q.impact)")
        params["impact"] = [x.strip().upper() for x in impact.split(",")]
    else:
        cond.append("q.impact <> 'MODIFIER'")
    if gene_symbol:
        cond.append("upper(q.gene) = upper($gene)")
        params["gene"] = gene_symbol
    if clinvar:
        cond.append("list_contains($clinvar, v.sig)")
        params["clinvar"] = [x.strip() for x in clinvar.split(",")]
    if zygosity:
        cond.append("c.zygosity = $zyg")
        params["zyg"] = zygosity
    freq_cols, freq_join = FREQ_NULL_COLS, ""
    if has_table(con, "freq"):
        freq_cols, freq_join = FREQ_COLS, "LEFT JOIN freq f USING (chrom, pos, ref, alt)"
    if max_af is not None:
        # Rare means rare everywhere we can look: an allele that is uncommon worldwide but common in
        # East Asians is not rare for this genome. Alleles never observed count as 0.
        cond.append(
            f"""greatest(coalesce(f.af, 0),
                         coalesce(CASE WHEN f.an_eas >= {MIN_AN_EAS} THEN f.af_eas END, 0),
                         coalesce(f.af_wbbc, 0)) <= $max_af"""
            if freq_join else "true"
        )
        if freq_join:
            params["max_af"] = max_af
    base = f"""
        FROM calls c JOIN csq q USING (chrom, pos, ref, alt)
        LEFT JOIN clinvar v USING (chrom, pos, ref, alt)
        {freq_join}
        WHERE {' AND '.join(cond)}"""
    total = con.execute(f"SELECT count(*) {base}", params).fetchone()[0]
    rows = _rows(con, f"""
        SELECT c.chrom, c.pos, c.ref, c.alt, c.vtype, c.zygosity, c.gt, c.dp, c.gq, c.vaf, c.filter, c.in_callable,
               q.gene, q.consequence, q.impact, q.aa_change, q.transcript_id,
               v.variation_id, v.rsid, v.sig AS clinvar_sig, v.stars AS clinvar_stars,
               v.conditions AS clinvar_conditions,
               {freq_cols}
        {base}
        ORDER BY list_position(['HIGH','MODERATE','LOW'], q.impact), chrom_rank(c.chrom), c.pos
        LIMIT {int(limit)} OFFSET {int(offset)}""", params)
    return _clean({"total": total, "rows": rows})


@app.get("/api/samples/{sample}/report")
def report(sample: str) -> dict[str, Any]:
    """Plain-language report composed from findings, PGx, traits and coverage (genomemo.report)."""
    info = load_samples()[_sample(sample)]
    return _clean(build_report(db.connect(), sample, {"label": info.label, "sex": info.sex, "role": info.role,
                                                      "has_sv_files": info.sv_vcf is not None or info.cnv_vcf is not None,
                                                      "has_cram": info.cram is not None}))


@app.get("/api/glossary")
def glossary_terms() -> dict[str, Any]:
    """Plain-Chinese explanations of the jargon the UI uses (panels/plain_language.yaml)."""
    return glossary()


def _notebook_entries() -> list[dict[str, Any]]:
    entries = []
    if not NOTEBOOK.exists():
        return entries
    for path in sorted(NOTEBOOK.glob("*.md"), reverse=True):
        text = path.read_text(encoding="utf-8")
        front: dict[str, Any] = {}
        body = text
        if text.startswith("---"):
            parts = text.split("---", 2)
            if len(parts) == 3:
                front = yaml.safe_load(parts[1]) or {}
                body = parts[2].lstrip("\n")
        entries.append({"slug": path.stem, **{k: str(v) if not isinstance(v, (list, dict, str, int, float, bool)) else v
                                               for k, v in front.items()}, "body": body})
    return entries


@app.get("/api/notebook")
def notebook() -> list[dict[str, Any]]:
    """Questions answered so far (front matter only)."""
    return [{k: v for k, v in e.items() if k != "body"} for e in _notebook_entries()]


@app.get("/api/notebook/{slug}")
def notebook_entry(slug: str) -> dict[str, Any]:
    for e in _notebook_entries():
        if e["slug"] == slug:
            return e
    raise HTTPException(404, f"No notebook entry {slug!r}")


if WEB_DIST.exists():
    app.mount("/assets", StaticFiles(directory=WEB_DIST / "assets"), name="assets")

    @app.get("/{path:path}", include_in_schema=False)
    def spa(path: str) -> FileResponse:
        candidate = (WEB_DIST / path).resolve()
        if path and candidate.is_file() and WEB_DIST.resolve() in candidate.parents:
            return FileResponse(candidate)
        return FileResponse(WEB_DIST / "index.html")
