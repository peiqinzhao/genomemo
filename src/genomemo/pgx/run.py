"""The PGx pipeline for one sample: input VCF -> preprocessor -> PharmCAT -> lake tables.

Outputs
  data/results/pharmcat/<id>/        PharmCAT's raw files (input VCFs, outside calls, JSON, HTML, TSV, logs)
  data/lake/pgx_genes/sample=<id>/   } parsed results, see parse.py
  data/lake/pgx_drugs/sample=<id>/   }
  data/lake/pgx_positions/sample=<id>/
"""

from __future__ import annotations

import shutil

from .. import db
from ..config import DATA, TMP, get_sample
from . import outside, parse
from .pharmcat import find_bundle, run_pharmcat, run_preprocessor, verify
from .prepare import decide, extract_sample_records, load_positions, write_input_vcf

RESULTS = DATA / "results" / "pharmcat"


def run_sample(sample_id: str, version: str | None = None) -> dict:
    sample = get_sample(sample_id)
    bundle = find_bundle(version)
    provenance = verify(bundle)

    con = db.connect()
    # genotype_sites reads the lake, so the sample must be ingested (calls + callable).
    n_calls = con.execute("SELECT count(*) FROM calls WHERE sample = ?", [sample.id]).fetchone()[0] \
        if "calls" in db.lake_datasets() else 0
    if not n_calls:
        raise RuntimeError(f"{sample.id} has no calls in the lake; run `genomemo ingest sample {sample.id}` first")

    out_dir = RESULTS / sample.id
    work = TMP / "pgx" / sample.id
    for d in (out_dir, work):
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)

    n_positions = load_positions(con, bundle, work)
    records_vcf = extract_sample_records(con, sample, work)
    decision = decide(con, sample.id)
    input_vcf = out_dir / f"{sample.id}.genomemo_input.vcf.bgz"
    n_filled = write_input_vcf(con, sample, records_vcf, input_vcf, work)

    pre_vcf = run_preprocessor(bundle, input_vcf, out_dir, sample.id, out_dir / "preprocessor.log")
    calls = outside.collect(con, sample.id)
    po = outside.write_file(calls, out_dir / f"{sample.id}.outside_calls.tsv")
    files = run_pharmcat(bundle, pre_vcf, out_dir, sample.id, out_dir / "pharmcat.log", outside_calls=po)

    stats = parse.write_tables(con, sample.id, bundle.version, files, pre_vcf, outside=calls)
    summary = {
        "sample": sample.id,
        "pharmcat_version": bundle.version,
        "n_positions": n_positions,
        "n_filled_ref": n_filled,
        **decision,
        **stats,
        "outside_calls": [
            {"gene": c.gene, "tool": c.tool, "passed": c.usable, "call": c.diplotype or c.phenotype, "reason": c.reason}
            for c in calls
        ],
        "results_dir": str(out_dir),
    }
    db.record_source(
        f"pgx_{sample.id}",
        "pgx",
        version=bundle.version,
        source=sample.vcf,
        url="https://github.com/PharmGKB/PharmCAT/releases/tag/v" + bundle.version,
        n_rows=stats.get("n_genes"),
        details={**summary, "pharmcat": provenance, "files": {k: str(v) for k, v in files.items()}},
    )
    return summary
