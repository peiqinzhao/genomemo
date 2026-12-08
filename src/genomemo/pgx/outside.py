"""Calls from other tools that PharmCAT takes as outside calls (its `-po` file).

A small-variant VCF cannot give some pharmacogenes: HLA-A and HLA-B (typed from the reads by
`genomemo reads hla`), CYP2D6 (structural variants; called from the reads by `genomemo reads cyp2d6`) and
MT-RNR1 (mitochondrial: PharmCAT matches no chrM position; read from the chrM calls by `genomemo mito run`).
A module that calls one of them stores
its result in the lake and offers one *provider*: a function `(con, sample_id) -> list[OutsideCall]`
listed in `providers()`. `genomemo pgx run` asks every provider, writes the usable calls into
`<sample>.outside_calls.tsv` for PharmCAT, and records in `pgx_genes` and `pgx_drugs` where each
call came from. Adding a gene source is one provider function and one line in `providers()`.

Rules (change them here, with a test in tests/test_reads_hla.py)
  usable only    a provider returns an OutsideCall for every gene it looked at. Only a call with a
                 diplotype, phenotype or activity score goes to PharmCAT. A gene the tool could not
                 call with confidence comes back with `reason` instead: PharmCAT gets nothing for it, so
                 it stays not_called (never "negative", never "normal"), and `pgx_genes.not_called_reason`
                 says why in the provider's words.
  one source     two providers for one gene is an error, not a silent choice.
  origin         `pgx_genes.call_from` is 'vcf' (PharmCAT matched the VCF), 'reads' (an outside call from a
                 read-based tool), 'mito' (MT-RNR1, read by genomemo from the sample's chrM calls as shares
                 of reads; the provider sets `origin`) or NULL (not called); `call_tool` names the tool and
                 its database
                 version, `call_note` carries the provider's caveat. `call_doubt` is true when the provider
                 passed the call on with a doubt still open (a second tool gives another phenotype; the
                 exact allele is unsettled): the report then words it as a hint only. pgx_drugs rows
                 matched on an outside call list those genes in `outside_genes` and say so first in `notes`.
  certainty      an outside call is an inferred genotype. The status stays PharmCAT's own ('called'); it is
                 never raised above what PharmCAT gives its own calls. PharmCAT marks outside calls as
                 unphased and without position-level detail.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import duckdb


@dataclass(frozen=True)
class OutsideCall:
    gene: str
    tool: str  # e.g. "T1K 1.0.10 with IPD-IMGT/HLA 3.66.0 (genomemo reads hla)"
    diplotype: str | None = None  # PharmCAT column 2, e.g. "*15:02/*40:01"; no gene prefix
    phenotype: str | None = None  # column 3
    activity_score: str | None = None  # column 4
    note: str | None = None  # caveat shown with a usable call
    doubt: bool = False  # a usable call passed on with a doubt still open (see `call_doubt`)
    reason: str | None = None  # why there is no usable call
    origin: str = "reads"  # what `pgx_genes.call_from` says for a usable call: reads | mito

    @property
    def usable(self) -> bool:
        return bool(self.diplotype or self.phenotype or self.activity_score)

    def tsv_line(self) -> str:
        cols = [self.gene, self.diplotype or "", self.phenotype or "", self.activity_score or ""]
        while len(cols) > 2 and not cols[-1]:
            cols.pop()
        if any(c and ("\t" in c or "\n" in c) for c in cols):
            raise ValueError(f"outside call for {self.gene} contains a tab or newline: {cols!r}")
        return "\t".join(cols)


Provider = Callable[[duckdb.DuckDBPyConnection, str], list[OutsideCall]]


def providers() -> list[Provider]:
    """Every module that offers outside calls. Imported here, not at module level, so `pgx` does not
    depend on the read-based modules being importable."""
    from ..mito import pharmcat_outside_calls as mt_rnr1
    from ..reads.cyp2d6 import pharmcat_outside_calls as cyp2d6
    from ..reads.hla import pharmcat_outside_calls as hla

    return [hla, cyp2d6, mt_rnr1]


def collect(con: duckdb.DuckDBPyConnection, sample_id: str, sources: list[Provider] | None = None) -> list[OutsideCall]:
    calls: list[OutsideCall] = []
    for provider in providers() if sources is None else sources:
        calls.extend(provider(con, sample_id))
    seen: dict[str, str] = {}
    for c in calls:
        if c.gene in seen:
            raise RuntimeError(f"two outside sources for {c.gene}: {seen[c.gene]} and {c.tool}")
        seen[c.gene] = c.tool
    return calls


def write_file(calls: list[OutsideCall], path: Path) -> Path | None:
    """PharmCAT's outside-call TSV with the usable calls, or None (and no file) when there are none."""
    usable = [c for c in calls if c.usable]
    path.unlink(missing_ok=True)
    if not usable:
        return None
    lines = ["# outside calls written by genomemo; one line per gene: gene, diplotype, phenotype, activity score",
             *(c.tsv_line() for c in usable)]  # fmt: skip
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def annotate(con: duckdb.DuckDBPyConnection, calls: list[OutsideCall]) -> None:
    """Add the origin columns to the temp tables pgx_genes_out and pgx_drugs_out (built by parse.py).
    Always run, so the columns exist (NULL or empty) for every sample."""
    con.execute("CREATE OR REPLACE TEMP TABLE outside_in (gene VARCHAR, tool VARCHAR, usable BOOLEAN, "
                "note VARCHAR, reason VARCHAR, doubt BOOLEAN, origin VARCHAR)")  # fmt: skip
    if calls:
        con.executemany("INSERT INTO outside_in VALUES (?, ?, ?, ?, ?, ?, ?)",
                        [(c.gene, c.tool, c.usable, c.note, c.reason, c.doubt, c.origin) for c in calls])  # fmt: skip
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE pgx_genes_out AS
        SELECT g.* REPLACE (
                 CASE WHEN g.status = 'not_called' AND o.reason IS NOT NULL THEN o.reason
                      ELSE g.not_called_reason END AS not_called_reason),
               CASE WHEN g.status = 'not_called' THEN NULL
                    WHEN g.call_source = 'OUTSIDE' THEN coalesce(o.origin, 'reads')
                    ELSE 'vcf' END AS call_from,
               CASE WHEN g.status = 'not_called' THEN NULL
                    WHEN g.call_source = 'OUTSIDE' THEN o.tool
                    ELSE 'PharmCAT ' || g.pharmcat_version || ' from the VCF' END AS call_tool,
               CASE WHEN g.status <> 'not_called' AND g.call_source = 'OUTSIDE' THEN o.note END AS call_note,
               CASE WHEN g.status <> 'not_called' AND g.call_source = 'OUTSIDE'
                    THEN coalesce(o.doubt, false) END AS call_doubt
        FROM pgx_genes_out g LEFT JOIN outside_in o USING (gene)
        """
    )
    rows = con.execute("SELECT gene, call_tool, call_from FROM pgx_genes_out WHERE call_source = 'OUTSIDE' "
                       "AND status <> 'not_called' ORDER BY gene").fetchall()  # fmt: skip
    tools = {g: t for g, t, _ in rows}
    how = {"reads": "typed from the reads by", "mito": "read from the mitochondrial calls by"}
    genes = "[" + ", ".join(_lit(g) for g in tools) + "]::VARCHAR[]"
    tool_of = ("CASE g " + " ".join(f"WHEN {_lit(g)} THEN {_lit(how.get(f, how['reads']) + ' ' + (t or 'an outside tool'))}"
                                    for g, t, f in rows) + " END") if rows else "NULL"  # fmt: skip
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE pgx_drugs_out AS
        SELECT *, CASE WHEN matched THEN list_sort(list_intersect(genes, {genes})) ELSE []::VARCHAR[] END AS outside_genes
        FROM pgx_drugs_out
        """
    )
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE pgx_drugs_out AS
        SELECT * REPLACE (
                 CASE WHEN len(outside_genes) > 0
                      THEN concat_ws(' | ', 'inferred: ' || array_to_string(list_transform(outside_genes,
                                     lambda g: g || ' ' || {tool_of}), '; ')
                                     || '; not called by PharmCAT from the VCF', notes)
                      ELSE notes END AS notes)
        FROM pgx_drugs_out
        """
    )


def _lit(text: str) -> str:
    return "'" + str(text).replace("'", "''") + "'"
