"""PharmCAT JSON -> lake tables (hive-partitioned like `calls`; `sample` comes from the path).

pgx_genes      one row per gene PharmCAT reports (including the ones it cannot call)
pgx_drugs      one row per drug x guideline source x recommendation; `matched` = PharmCAT found
               a recommendation for this genotype. Unmatched guideline rows are kept (with the
               reason) so a missing recommendation is never mistaken for "no implication".
               `uncalled_genes` lists genes of the guideline that were not called; on a
               matched row it means the recommendation covers only the other gene(s)
               (PharmCAT matches e.g. CPIC tricyclics on CYP2C19 with CYP2D6 "No Result").
               `actionable` is a heuristic (see _actionable), not a clinical judgement.
pgx_positions  one row per PharmCAT allele-defining position: what the sample VCF had, what we
               gave PharmCAT, and what PharmCAT read; every diplotype traces back to these.

Gene status follows PharmCAT's own reporter logic (GeneReport.isCalled, CallsOnlyFormat):
  not_called  no diplotype, or an "Unknown" one (no data, or a gene PharmCAT never calls from
              a VCF: CYP2D6 without research mode, HLA-A/B, MT-RNR1)
  ambiguous   several candidate diplotypes (joined with " OR ")
  incomplete  one diplotype, but some of the gene's defining positions were missing
  called      one diplotype, every defining position present
A call can rest on positions that were given to PharmCAT as reference on a hint only (prepare.py,
`ref_fill_weak`): `n_ref_weak` counts them and `weak_positions` names them. The status is PharmCAT's all the
same; the doubt is carried by those two columns, and the report words such a call as a hint.
DPYD and RYR1 report single variants joined with " AND " (lowest-function genes); that is
one call, not an ambiguity.

Outside calls (pgx/outside.py: HLA-A/B typed from the reads) keep PharmCAT's status, and the VCF's
missing positions do not apply to them. `call_from`, `call_tool`, `call_note`, `call_doubt` (pgx_genes) and
`outside_genes` (pgx_drugs) say where a call came from.
"""

from __future__ import annotations

import html
import json
import re
import subprocess
from pathlib import Path
from typing import Any

import duckdb

from .. import staging
from ..config import LAKE
from .outside import OutsideCall
from .outside import annotate as annotate_outside

LOWEST_FUNCTION_GENES = {"DPYD", "RYR1"}  # PharmCAT Constants.LOWEST_FUNCTION_GENES
SOURCES = {
    "CPIC Guideline Annotation": ("CPIC", "guideline"),
    "DPWG Guideline Annotation": ("DPWG", "guideline"),
    "FDA Label Annotation": ("FDA", "label"),
    "FDA PGx Association": ("FDA", "pgx_association"),
}
NOT_CALLABLE_FROM_VCF = {
    "CYP2D6": "PharmCAT does not call CYP2D6 from a VCF (structural variants, gene deletions/"
              "duplications and the CYP2D7 pseudogene need read-level calling, e.g. Cyrius or "
              "StellarPGx, supplied as an outside call)",
    "HLA-A": "HLA types cannot be called from a small-variant VCF; `genomemo reads hla <sample>` types them from the reads",
    "HLA-B": "HLA types cannot be called from a small-variant VCF; `genomemo reads hla <sample>` types them from the reads",
    "MT-RNR1": ("PharmCAT takes MT-RNR1 only as an outside call (mitochondrial variants are not matched from the "
                "VCF); `genomemo mito run <sample>` reads it from the chrM calls"),
}  # fmt: skip
_IGNORABLE = {None, "", "n/a", "No Result"}


def _clean(text: str | None) -> str | None:
    """Recommendation text arrives as HTML fragments; keep readable plain text."""
    if not text:
        return None
    t = re.sub(r"<li[^>]*>", "\n- ", text)
    t = re.sub(r"<br\s*/?>|</p>|</ul>", "\n", t)
    t = re.sub(r"<[^>]+>", "", t)
    t = html.unescape(t)
    t = re.sub(r"[ \t]+", " ", t)
    return re.sub(r"\n\s*\n+", "\n", t).strip()


def _value(v: Any) -> str | None:
    return None if v in _IGNORABLE else str(v)


def _locus(chrom: str, pos: int, rsid: str | None) -> str:
    return rsid or f"{chrom}:{pos}"


def _create(con: duckdb.DuckDBPyConnection, name: str, schema: list[tuple[str, str]], rows: list[tuple]) -> None:
    con.execute(f"CREATE OR REPLACE TEMP TABLE {name} ({', '.join(f'{c} {t}' for c, t in schema)})")
    if rows:
        con.executemany(f"INSERT INTO {name} VALUES ({', '.join('?' for _ in schema)})", rows)


def _write(con: duckdb.DuckDBPyConnection, table: str, sample_id: str, select: str) -> int:
    with staging.replacing(LAKE / table / f"sample={sample_id}") as out_dir:
        out = out_dir / f"{table}.parquet"
        con.execute(f"COPY ({select}) TO '{out}' (FORMAT parquet, COMPRESSION zstd)")
        return con.execute(f"SELECT count(*) FROM read_parquet('{out}')").fetchone()[0]


# --------------------------------------------------------------------------- positions


def _preprocessed_records(vcf: Path) -> list[tuple]:
    """What PharmCAT actually read: position, alleles and GT of each preprocessed record."""
    out = subprocess.run(
        ["bcftools", "query", "-f", "%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\n", str(vcf)],
        capture_output=True, text=True, check=True,
    ).stdout  # fmt: skip
    rows = []
    for line in out.splitlines():
        chrom, pos, ref, alt, gt = line.split("\t")
        alleles = [ref, *alt.split(",")] if alt != "." else [ref]
        sep = "|" if "|" in gt else "/"
        shown = sep.join(alleles[int(a)] if a.isdigit() and int(a) < len(alleles) else "." for a in re.split(r"[/|]", gt))
        rows.append((chrom, int(pos), shown))
    return rows


def _positions(con: duckdb.DuckDBPyConnection, report: dict, match: dict, pre_vcf: Path) -> None:
    """Temp table pgx_positions_out (no sample column) from pgx_input + PharmCAT's view."""
    seen: list[tuple] = []
    for gene, g in report["genes"].items():
        for v in [*g.get("variants", []), *g.get("variantsOfInterest", [])]:
            seen.append((v["chromosome"], v["position"], gene, v.get("call"), v.get("alleles") or [],
                         bool(v.get("hasUndocumentedVariations")), "; ".join(v.get("warnings") or []) or None))  # fmt: skip
    for g in report.get("unannotatedGeneCalls", []):
        for v in g.get("variants", []):
            seen.append((v["chromosome"], v["position"], g["geneSymbol"], v.get("call"), v.get("alleles") or [],
                         bool(v.get("hasUndocumentedVariations")), "; ".join(v.get("warnings") or []) or None))  # fmt: skip
    _create(con, "pc_seen", [("chrom", "VARCHAR"), ("pos", "INTEGER"), ("pc_gene", "VARCHAR"), ("call", "VARCHAR"),
                             ("alleles", "VARCHAR[]"), ("undocumented", "BOOLEAN"), ("warnings", "VARCHAR")], seen)  # fmt: skip
    missing = [(m["chromosome"], m["position"], r["gene"])
               for r in match["results"] for m in r["matchData"]["missingPositions"]]  # fmt: skip
    _create(con, "pc_missing", [("chrom", "VARCHAR"), ("pos", "INTEGER"), ("gene", "VARCHAR")], missing)
    _create(con, "pc_input", [("chrom", "VARCHAR"), ("pos", "INTEGER"), ("gt", "VARCHAR")],
            _preprocessed_records(pre_vcf))  # fmt: skip
    matcher_genes = [r["gene"] for r in match["results"]]
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE pgx_positions_out AS
        WITH seen AS (
          SELECT chrom, pos, any_value(call) AS call, flatten(list(alleles)) AS alleles,
                 bool_or(undocumented) AS undocumented, string_agg(warnings, '; ') AS warnings
          FROM pc_seen GROUP BY ALL
        )
        SELECT p.gene, p.chrom, p.pos, p.ref, p.alt, p.rsid, p.is_poi,
               CASE
                 WHEN p.input_state = 'carried' AND m.pos IS NOT NULL THEN 'missing_discarded'
                 WHEN p.input_state = 'carried' THEN 'carried'
                 WHEN p.input_state = 'ref_fill' THEN 'ref_callable'
                 WHEN p.input_state = 'ref_fill_weak' THEN 'ref_weak'
                 WHEN p.input_state = 'other_record' AND m.pos IS NOT NULL THEN 'missing_overlap'
                 WHEN p.input_state = 'other_record' AND s.undocumented THEN 'undocumented'
                 WHEN p.input_state = 'other_record' THEN 'ref_in_vcf'
                 ELSE p.input_state
               END AS status,
               p.input_state,
               p.span_callable AS callable,
               i.pos IS NOT NULL AS in_pharmcat_input,
               i.gt AS pharmcat_input_gt,
               -- NULL where PharmCAT's matcher does not look (e.g. CYP2D6 without research mode);
               -- positions of interest are never listed as missing, they just have no call
               CASE WHEN p.is_poi THEN s.call IS NULL
                    WHEN list_contains($matcher, p.gene) THEN m.pos IS NOT NULL END AS pharmcat_missing,
               s.call AS pharmcat_call,
               s.undocumented AS undocumented_allele,
               list_distinct(s.alleles) AS defines_alleles,
               p.sample_records,
               p.genotype_sites,
               s.warnings AS pharmcat_warnings
        FROM pgx_input p
        LEFT JOIN seen s USING (chrom, pos)
        LEFT JOIN (SELECT DISTINCT chrom, pos FROM pc_missing) m USING (chrom, pos)
        LEFT JOIN pc_input i USING (chrom, pos)
        ORDER BY chrom_rank(p.chrom), p.pos
        """,
        {"matcher": matcher_genes},
    )


# --------------------------------------------------------------------------- genes


def _dip_name(d: dict, homozygous_components: list[str]) -> str:
    """Diplotype name as PharmCAT's calls-only TSV builds it (CallsOnlyFormat.buildDiplotypeName);
    the JSON `label` is a display string (e.g. "c.85T>C (*9A) (heterozygous)")."""
    a1, a2 = d.get("allele1"), d.get("allele2")
    if not a1:
        return d.get("label") or ""
    if a2:
        return f"{a1['name']}/{a2['name']}"
    return f"{a1['name']}/{a1['name']}" if a1["name"] in homozygous_components else a1["name"]


def _is_unknown(d: dict) -> bool:
    """PharmCAT's Diplotype.isUnknown: both alleles absent/"Unknown" and no phenotype result."""
    alleles_unknown = all(not a or a.get("name") == "Unknown" for a in (d.get("allele1"), d.get("allele2")))
    phenos = d.get("phenotypes") or []
    return alleles_unknown and (not phenos or "No Result" in phenos)


def _dip_parts(d: dict) -> tuple:
    a1, a2 = d.get("allele1") or {}, d.get("allele2") or {}
    return (a1.get("name"), a1.get("function"), a2.get("name") if a2 else None, a2.get("function") if a2 else None)


def _gene_row(g: dict, match_by_gene: dict, pos_counts: dict, version: str) -> tuple:
    gene = g["geneSymbol"]
    src = g.get("sourceDiplotypes") or []
    rec = g.get("recommendationDiplotypes") or []
    called = bool(src) and not any(_is_unknown(d) for d in src)  # GeneReport.isCalled
    singles = gene in LOWEST_FUNCTION_GENES and not g.get("matcherComponentHaplotypes")
    homs = g.get("matcherHomozygousComponentHaplotypes") or []
    labels = [_dip_name(d, homs) for d in src]
    diplotype = (" AND " if singles else " OR ").join(labels) if called else None
    m = match_by_gene.get(gene)
    pc = pos_counts.get(gene, {})
    weak = pc.get("weak", [])
    if g.get("callSource") == "OUTSIDE":
        # An outside call (outside.py) does not rest on the VCF's positions.
        missing, undocumented, weak = [], [], []
    elif m is not None:
        missing = [_locus(x["chromosome"], x["position"], x.get("rsid")) for x in m["matchData"]["missingPositions"]]
        undocumented = [_locus(x["chromosome"], x["position"], x.get("rsid"))
                        for x in m["matchData"]["positionsWithUndocumentedVariations"]]  # fmt: skip
    else:
        # Not evaluated by the matcher (CYP2D6 etc.): report what was missing from its input.
        missing = pc.get("input_missing", [])
        undocumented = []
    if not called:
        status = "not_called"
    elif len(src) > 1 and not singles:
        status = "ambiguous"
    elif missing:
        status = "incomplete"
    else:
        status = "called"
    reason = None
    if status == "not_called":
        if gene in NOT_CALLABLE_FROM_VCF:
            reason = NOT_CALLABLE_FROM_VCF[gene]
        elif pc.get("n_positions") and len(missing) >= pc["n_positions"]:
            reason = f"all {pc['n_positions']} defining positions missing from PharmCAT's input"
        else:
            reason = "PharmCAT could not match a diplotype"
    one = src[0] if status in ("called", "incomplete") and len(src) == 1 else None
    h1, f1, h2, f2 = _dip_parts(one) if one else (None, None, None, None)
    phenos = sorted({p for d in src for p in (d.get("phenotypes") or []) if _value(p)})
    scores = sorted({str(d.get("activityScore")) for d in src if _value(d.get("activityScore"))})
    reportable = bool(rec) and not any(_is_unknown(d) for d in rec)  # GeneReport.isReportable
    rec_phenos = sorted({p for d in rec for p in (d.get("phenotypes") or []) if _value(p)}) if reportable else []
    rec_scores = sorted({str(d.get("activityScore")) for d in rec if _value(d.get("activityScore"))}) if reportable else []
    messages = " | ".join(
        f"[{x.get('exception_type')}] {_clean(x.get('message'))}" for x in g.get("messages") or [] if x.get("message")
    ) or None
    return (
        gene, g.get("chr"), g.get("callSource"), status, reason,
        diplotype, labels if called else [], h1, f1, h2, f2,
        " / ".join(phenos) or None, " / ".join(scores) or None,
        " OR ".join(_dip_name(d, homs) for d in rec) if reportable else None,
        " / ".join(rec_phenos) or None, " / ".join(rec_scores) or None,
        pc.get("n_positions", 0), len(missing), missing,
        pc.get("n_ref_callable", 0), pc.get("n_carried", 0), pc.get("n_not_callable", 0),
        len(weak), weak,
        undocumented, bool(g.get("treatUndocumentedVariationsAsReference")),
        sorted(g.get("uncalledHaplotypes") or []),
        g.get("phased"), g.get("effectivelyPhased"),
        src[0].get("matchScore") if one else None,
        sorted({d["name"] for d in g.get("relatedDrugs") or []}),
        messages, version, g.get("alleleDefinitionVersion"),
    )  # fmt: skip


GENE_SCHEMA = [
    ("gene", "VARCHAR"), ("chrom", "VARCHAR"), ("call_source", "VARCHAR"), ("status", "VARCHAR"),
    ("not_called_reason", "VARCHAR"), ("diplotype", "VARCHAR"), ("diplotypes", "VARCHAR[]"),
    ("haplotype1", "VARCHAR"), ("haplotype1_function", "VARCHAR"),
    ("haplotype2", "VARCHAR"), ("haplotype2_function", "VARCHAR"),
    ("phenotype", "VARCHAR"), ("activity_score", "VARCHAR"),
    ("lookup_diplotype", "VARCHAR"), ("lookup_phenotype", "VARCHAR"), ("lookup_activity_score", "VARCHAR"),
    ("n_positions", "INTEGER"), ("n_missing", "INTEGER"), ("missing_positions", "VARCHAR[]"),
    ("n_ref_callable", "INTEGER"), ("n_carried", "INTEGER"), ("n_not_callable", "INTEGER"),
    ("n_ref_weak", "INTEGER"), ("weak_positions", "VARCHAR[]"),
    ("undocumented_positions", "VARCHAR[]"), ("undocumented_as_reference", "BOOLEAN"),
    ("uncallable_haplotypes", "VARCHAR[]"), ("phased", "BOOLEAN"), ("effectively_phased", "BOOLEAN"),
    ("match_score", "INTEGER"), ("related_drugs", "VARCHAR[]"), ("messages", "VARCHAR"),
    ("pharmcat_version", "VARCHAR"), ("definitions_version", "VARCHAR"),
]  # fmt: skip


def _genes(con: duckdb.DuckDBPyConnection, report: dict, match: dict, version: str) -> None:
    match_by_gene = {r["gene"]: r for r in match["results"]}
    pos_counts: dict[str, dict] = {}
    for gene, n, ref, carried, nc, miss, weak in con.execute(
        """
        SELECT gene, count(*), count(*) FILTER (WHERE status = 'ref_callable'),
               count(*) FILTER (WHERE status = 'carried'),
               count(*) FILTER (WHERE status IN ('missing_not_callable', 'missing_no_callable_data')),
               list(coalesce(rsid, chrom || ':' || pos) ORDER BY pos) FILTER (WHERE NOT in_pharmcat_input),
               list(coalesce(rsid, chrom || ':' || pos) ORDER BY pos) FILTER (WHERE status = 'ref_weak' AND NOT is_poi)
        FROM pgx_positions_out WHERE gene IS NOT NULL GROUP BY gene
        """
    ).fetchall():
        pos_counts[gene] = {"n_positions": n, "n_ref_callable": ref, "n_carried": carried,
                            "n_not_callable": nc, "input_missing": miss or [], "weak": weak or []}  # fmt: skip
    genes = [*report["genes"].values(), *report.get("unannotatedGeneCalls", [])]
    _create(con, "pgx_genes_out", GENE_SCHEMA, [_gene_row(g, match_by_gene, pos_counts, version) for g in genes])


# --------------------------------------------------------------------------- drugs


# Phenotypes that mean "nothing unusual found" for the gene. A recommendation matched on these
# alone is the standard-of-care text, even when PharmCAT flags it as containing dosing or
# prescribing guidance (e.g. CPIC PPI advice for CYP2C19 normal metabolizers, or RYR1
# "Uncertain Susceptibility" when no MH variant is present). NAT2 has no normal class; rapid
# acetylators get a higher hydralazine dose, so Rapid is deliberately not listed. MT-RNR1 "uncertain risk"
# (an allele CPIC could not grade, such as m.663A>G) is listed: its CPIC text is word for word the
# normal-risk one (standard doses, shortest course, hearing checks), graded Optional instead of Strong.
DEFAULT_PHENOTYPES = {
    "Normal Metabolizer", "Normal Function", "Normal", "Uncertain Susceptibility",
    "ivacaftor non-responsive in CF patients", "normal risk of aminoglycoside-induced hearing loss",
    "uncertain risk of aminoglycoside-induced hearing loss",
}  # fmt: skip


def _lookup_value(v: Any) -> str:
    """lookupKey values are a phenotype, an activity score, or a diplotype key {allele: copies}."""
    if isinstance(v, dict):
        return "/".join(a for a, n in v.items() for _ in range(max(1, round(float(n)))))
    return str(v)


def _is_default(d: dict) -> bool:
    phenos = [p for p in d.get("phenotypes") or [] if _value(p)]
    if phenos:
        return all(p in DEFAULT_PHENOTYPES for p in phenos)
    # Genes matched on genotype alone (VKORC1, CYP4F2, IFNL3, F2, F5): default = reference alleles.
    alleles = [a for a in (d.get("allele1"), d.get("allele2")) if a]
    return bool(alleles) and all(a.get("reference") or a.get("name") in ("*1", "Reference") for a in alleles)


def _actionable(a: dict, dips: list[dict], flags: tuple[bool, bool, bool]) -> bool | None:
    """Heuristic (ours, not PharmCAT's): does this matched recommendation differ from standard care?
    NULL when the recommendation is not structured (CPIC warfarin points to a dosing flow chart)."""
    if not a.get("drugRecommendation"):
        return None
    if a.get("classification") == "No recommendation":
        return False
    return any(flags) and not all(_is_default(d) for d in dips)


def _drugs(con: duckdb.DuckDBPyConnection, report: dict, version: str) -> None:
    gene_status = dict(con.execute("SELECT gene, status FROM pgx_genes_out").fetchall())
    related: dict[str, set[str]] = {}
    homs = {gene: g.get("matcherHomozygousComponentHaplotypes") or [] for gene, g in report["genes"].items()}
    for gene, g in report["genes"].items():
        for d in g.get("relatedDrugs") or []:
            related.setdefault(d["name"], set()).add(gene)
    rows = []
    for section, drugs in report["drugs"].items():
        source, source_type = SOURCES.get(section, (section, None))
        for name, drug in drugs.items():
            drug_msgs = [f"[{m.get('exception_type')}] {_clean(m.get('message'))}"
                         for m in drug.get("messages") or [] if m.get("message")]  # fmt: skip
            for gl in drug.get("guidelines") or []:
                url = gl.get("url") or next(iter(drug.get("urls") or []), None)
                named = {g for g in gene_status if re.search(rf"(?<![\w-]){re.escape(g)}(?![\w-])", gl.get("name") or "")}
                base = (name, drug.get("id"), source, source_type, gl.get("id"), gl.get("name"), url)
                anns = gl.get("annotations") or []
                if not anns:
                    # The guideline exists but nothing matched: say why, so that "no row" is
                    # never read as "no implication".
                    genes = sorted(named or related.get(name, set()))
                    uncalled = [g for g in genes if gene_status.get(g) == "not_called"]
                    reason = (f"no recommendation: {', '.join(uncalled)} not called" if uncalled
                              else "no recommendation for this genotype in this source")  # fmt: skip
                    rows.append((*base, False, genes, uncalled, None, None, None, None, None, None, None,
                                 None, None, None, None, False, " | ".join([reason, *drug_msgs]), version))  # fmt: skip
                    continue
                for a in anns:
                    lookup = [kv for d in a.get("lookupKey") or [] for kv in d.items()]
                    dips = [d for gt in a.get("genotypes") or [] for d in gt.get("diplotypes") or []]
                    genes = sorted({k for k, _ in lookup} | {d.get("gene") for d in dips if d.get("gene")})
                    genotype = "; ".join(
                        f"{d.get('gene')} {_dip_name(d, homs.get(d.get('gene'), []))}" for d in dips
                    ) or None
                    phenotype = "; ".join(
                        f"{d.get('gene')}: {', '.join(p for p in d['phenotypes'] if _value(p))}"
                        for d in dips if any(_value(p) for p in d.get("phenotypes") or [])
                    ) or None
                    scores = "; ".join(f"{d.get('gene')}: {d.get('activityScore')}" for d in dips
                                       if _value(d.get("activityScore"))) or None  # fmt: skip
                    lookup_key = "; ".join(f"{k}: {_lookup_value(v)}" for k, v in lookup) or None
                    msgs = drug_msgs + [f"[{m.get('exception_type')}] {_clean(m.get('message'))}"
                                        for m in a.get("messages") or [] if m.get("message")]  # fmt: skip
                    if a.get("highlightedVariants"):
                        msgs.append(f"highlighted variants: {', '.join(a['highlightedVariants'])}")
                    # PharmCAT matches multi-gene guidelines even when one gene has no result
                    # (e.g. CPIC tricyclics with CYP2D6 "No Result"): the text then covers only
                    # the called gene(s). Say so.
                    uncalled = [g for g in genes if gene_status.get(g) == "not_called"]
                    if uncalled:
                        msgs.insert(0, f"partial: {', '.join(uncalled)} not called; this recommendation "
                                       "does not account for it")  # fmt: skip
                    flags = (bool(a.get("dosingInformation")), bool(a.get("alternateDrugAvailable")),
                             bool(a.get("otherPrescribingGuidance")))  # fmt: skip
                    rows.append((
                        *base, True, genes, uncalled, genotype, phenotype, scores, lookup_key, _value(a.get("population")),
                        _clean("\n".join(a.get("implications") or [])), _clean(a.get("drugRecommendation")),
                        a.get("classification"), *flags, _actionable(a, dips, flags),
                        " | ".join(msgs) or None, version,
                    ))  # fmt: skip
    schema = [
        ("drug", "VARCHAR"), ("drug_id", "VARCHAR"), ("source", "VARCHAR"), ("source_type", "VARCHAR"),
        ("guideline_id", "VARCHAR"), ("guideline", "VARCHAR"), ("url", "VARCHAR"), ("matched", "BOOLEAN"),
        ("genes", "VARCHAR[]"), ("uncalled_genes", "VARCHAR[]"), ("genotype", "VARCHAR"), ("phenotype", "VARCHAR"),
        ("activity_score", "VARCHAR"), ("lookup_key", "VARCHAR"), ("population", "VARCHAR"), ("implication", "VARCHAR"),
        ("recommendation", "VARCHAR"), ("classification", "VARCHAR"), ("dosing_information", "BOOLEAN"),
        ("alternate_drug", "BOOLEAN"), ("other_guidance", "BOOLEAN"), ("actionable", "BOOLEAN"),
        ("notes", "VARCHAR"), ("pharmcat_version", "VARCHAR"),
    ]  # fmt: skip
    _create(con, "pgx_drugs_out", schema, rows)


# --------------------------------------------------------------------------- entry point


def write_tables(con: duckdb.DuckDBPyConnection, sample_id: str, version: str, files: dict[str, Path],
                 pre_vcf: Path, outside: list[OutsideCall] | None = None) -> dict:  # fmt: skip
    """Parse one sample's PharmCAT output (needs temp table pgx_input from prepare.decide).
    `outside`: what outside.collect returned for this run (given to PharmCAT or not)."""
    report = json.loads(files["report_json"].read_text())
    match = json.loads(files["match"].read_text())
    if report.get("pharmcatVersion") != version:
        raise RuntimeError(f"report.json is from PharmCAT {report.get('pharmcatVersion')}, expected {version}")
    _positions(con, report, match, pre_vcf)
    _genes(con, report, match, version)
    _drugs(con, report, version)
    annotate_outside(con, outside or [])

    # Self-checks: a filled position must reach PharmCAT as reference, and a position we left
    # out must reach it as missing. Anything else means the input rule did not hold.
    problems = con.execute(
        """
        SELECT chrom || ':' || pos || ' ' || input_state || ' -> ' || coalesce(pharmcat_call, 'missing')
        FROM pgx_positions_out
        WHERE (input_state IN ('ref_fill', 'ref_fill_weak') AND (NOT in_pharmcat_input OR pharmcat_missing))
           OR (input_state LIKE 'missing%' AND (in_pharmcat_input OR pharmcat_missing = false))
        """
    ).fetchall()
    if problems:
        raise RuntimeError("PharmCAT input does not follow the fill rule: " + "; ".join(p[0] for p in problems[:10]))

    n_pos = _write(con, "pgx_positions", sample_id, "SELECT * FROM pgx_positions_out")
    n_genes = _write(con, "pgx_genes", sample_id, "SELECT * FROM pgx_genes_out ORDER BY gene")
    n_drugs = _write(
        con, "pgx_drugs", sample_id,
        "SELECT * FROM pgx_drugs_out ORDER BY NOT matched, drug, source, source_type, guideline_id",
    )  # fmt: skip
    status = dict(con.execute("SELECT status, count(*) FROM pgx_genes_out GROUP BY 1 ORDER BY 1").fetchall())
    pos_status = dict(con.execute("SELECT status, count(*) FROM pgx_positions_out GROUP BY 1 ORDER BY 1").fetchall())
    n_matched, n_actionable = con.execute(
        "SELECT count(*) FILTER (WHERE matched), count(*) FILTER (WHERE actionable) FROM pgx_drugs_out"
    ).fetchone()
    return {
        "n_genes": n_genes, "gene_status": status, "n_positions_rows": n_pos, "position_status": pos_status,
        "n_drug_rows": n_drugs, "n_drug_rows_matched": n_matched, "n_drug_rows_actionable": n_actionable,
    }  # fmt: skip
