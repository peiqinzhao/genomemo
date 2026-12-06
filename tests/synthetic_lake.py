"""A small synthetic lake for the tool and MCP tests. Every value is made up: no real genotype.

Layout matches data/: <root>/lake/<table>/..., <root>/samples.toml, <root>/notebook/*.md.
Sample S1 has callable data on chr1:1-1000; sample S2 has none.
"""

from __future__ import annotations

import json
from pathlib import Path

import duckdb

SAMPLES_TOML = """\
[S1]
label = "synthetic sample one"
sex = "female"
role = "test"
vcf = "raw/S1/s1.vcf.gz"
callable_bed = "raw/S1/s1.bed"

[S2]
label = "synthetic sample two (no callable regions)"
sex = "male"
role = "test"
vcf = "raw/S2/s2.vcf.gz"
"""

NOTEBOOK_ENTRY = """\
---
title: Synthetic question
date: 2026-01-01
question: Does S1 carry the synthetic allele?
samples: [S1]
genes: [GENEA]
variants: [rs1001]
confidence: high
---

## Answer

""" + "Synthetic body text. " * 200


def use(root: Path, monkeypatch) -> Path:
    """Point genomemo at the synthetic data directory for one test (in-process)."""
    from genomemo import config, db

    for mod in (config, db):
        if hasattr(mod, "LAKE"):
            monkeypatch.setattr(mod, "LAKE", root / "lake")
        monkeypatch.setattr(mod, "TMP", root / "tmp")
    monkeypatch.setattr(config, "DATA", root)
    monkeypatch.setattr(config, "NOTEBOOK", root / "notebook")
    monkeypatch.setattr(config, "SAMPLES_TOML", root / "samples.toml")
    monkeypatch.setattr(db, "META_DIR", root / "lake" / "_meta")
    monkeypatch.delenv("GENOMEMO_DEFAULT_SAMPLE", raising=False)
    monkeypatch.setenv("GENOMEMO_OFFLINE", "1")  # tests never call Ensembl
    return root


def _copy(con: duckdb.DuckDBPyConnection, lake: Path, table: str, sql: str, *, per_sample: bool = False) -> None:
    target = lake / table
    if per_sample:
        con.execute(f"COPY ({sql}) TO '{target}' (FORMAT parquet, PARTITION_BY (sample))")
    else:
        target.mkdir(parents=True)
        con.execute(f"COPY ({sql}) TO '{target / 'part.parquet'}' (FORMAT parquet)")


def build(root: Path) -> Path:
    """Write the synthetic data directory under `root`; returns root."""
    lake = root / "lake"
    lake.mkdir(parents=True)
    con = duckdb.connect()
    _copy(con, lake, "calls", """
        SELECT * FROM (VALUES
          ('chr1', 100, 'A', 'G', 'snv', '0/1', 'het', 1::TINYINT, false, NULL::BIGINT, 50.0::FLOAT, 'PASS', 30, 99, 15, 15, 0.5::FLOAT, 'rs1001', 'S1', true),
          ('chr1', 200, 'C', 'T', 'snv', '1/1', 'hom', 2::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 0, 30, 1.0, NULL, 'S1', true),
          ('chr1', 300, 'G', 'A', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 5.0, 'LowQual', 4, 10, 2, 2, 0.5, NULL, 'S1', true),
          ('chr1', 5000, 'A', 'T', 'snv', '0/1', 'het', 1::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 15, 15, 0.5, NULL, 'S1', false),
          ('chr1', 100, 'A', 'G', 'snv', '1/1', 'hom', 2::TINYINT, false, NULL, 50.0, 'PASS', 30, 99, 0, 30, 1.0, 'rs1001', 'S2', NULL)
        ) t(chrom, pos, ref, alt, vtype, gt, zygosity, dosage, phased, ps, qual, filter, dp, gq, ad_ref, ad_alt, vaf, vcf_id, sample, in_callable)
        """, per_sample=True)  # fmt: skip
    _copy(con, lake, "callable", "SELECT 'chr1' AS chrom, 1 AS start_pos, 1000 AS end_pos, 'S1' AS sample",
          per_sample=True)  # fmt: skip
    _copy(con, lake, "clinvar", """
        SELECT * FROM (VALUES
          ('chr1', 100, 'A', 'G', 9001, 'rs1001', 'GENEA', ['GENEA'], 'P', true, 2, 'Pathogenic', NULL,
           'criteria_provided,_multiple_submitters,_no_conflicts', 'Synthetic disease A', 'missense_variant'),
          ('chr1', 150, 'G', 'A', 9002, 'rs1002', 'GENEA', ['GENEA'], 'LP', true, 1, 'Likely_pathogenic', NULL,
           'criteria_provided,_single_submitter', 'Synthetic disease A', 'missense_variant'),
          ('chr1', 2000, 'G', 'A', 9003, 'rs1003', 'GENEA', ['GENEA'], 'P', true, 2, 'Pathogenic', NULL,
           'criteria_provided,_multiple_submitters,_no_conflicts', 'Synthetic disease A', 'stop_gained')
        ) t(chrom, pos, ref, alt, variation_id, rsid, gene, genes, sig, is_plp, stars, clnsig, clnsigconf,
            review_status, conditions, consequence)
        """)  # fmt: skip
    _copy(con, lake, "csq", """
        SELECT * FROM (VALUES
          ('chr1', 100, 'A', 'G', 'GENEA', 'ENSTSYN1', 'missense', 'MODERATE', '1M>1V', 'c.1A>G'),
          ('chr1', 200, 'C', 'T', 'GENEA', 'ENSTSYN1', 'synonymous', 'LOW', '34L', 'c.100C>T')
        ) t(chrom, pos, ref, alt, gene, transcript_id, consequence, impact, aa_change, dna_change)
        """)  # fmt: skip
    _copy(con, lake, "freq", """
        SELECT 'chr1' AS chrom, 100 AS pos, 'A' AS ref, 'G' AS alt, 0.001 AS af, 100000.0 AS an, 0.0 AS nhomalt,
               0.02 AS af_eas, 5000.0 AS an_eas, 0.03 AS af_wbbc
        """)  # fmt: skip
    _copy(con, lake, "genes", """
        SELECT 'ENSGSYN1' AS gene_id, 'GENEA' AS symbol, 'protein_coding' AS biotype, 'chr1' AS chrom,
               50 AS start_pos, 400 AS end_pos, '+' AS strand, 'synthetic gene A' AS description,
               'ENSTSYN1' AS canonical_transcript, true AS has_mane_select
        """)  # fmt: skip
    _copy(con, lake, "cds", """
        SELECT * FROM (VALUES ('ENSTSYN1', 'chr1', 90, 120), ('ENSTSYN1', 'chr1', 190, 210))
        t(transcript_id, chrom, start_pos, end_pos)
        """)  # fmt: skip
    _copy(con, lake, "gene_moi", """
        SELECT 'GENEA' AS gene, ['AR'] AS moi_set, 1 AS n_diseases, false AS in_acmg_sf,
               []::VARCHAR[] AS acmg_inheritance, []::VARCHAR[] AS acmg_rules, NULL::VARCHAR AS acmg_conditions
        """)  # fmt: skip
    _copy(con, lake, "gene_disease", """
        SELECT 'GENEA' AS gene, 'synthetic disease A' AS disease, 'MONDO:0000000' AS disease_id,
               'Definitive' AS classification, 'AR' AS moi, 'Autosomal recessive' AS moi_title,
               'Synthetic' AS submitter, NULL::VARCHAR AS report_url
        """)  # fmt: skip
    _copy(con, lake, "findings", """
        SELECT * FROM (VALUES
          ('chr1', 100, 'A', 'G', 'GENEA', 'rs1001', 9001, 'het', '0/1', 30, 99, 'PASS', true, true, 'P', 2,
           'Synthetic disease A', 'missense', 'AR', 'GenCC', 'carrier', 'carrier', ['het P/LP in a recessive gene'], 'S1'),
          ('chr1', 200, 'C', 'T', 'GENEA', NULL, 9004, 'hom', '1/1', 30, 99, 'PASS', true, true, 'risk', 0,
           'Synthetic trait', 'synonymous', NULL, NULL, 'risk', 'weak', ['0 stars'], 'S1')
        ) t(chrom, pos, ref, alt, gene, rsid, variation_id, zygosity, gt, dp, gq, filter, in_callable, trusted_call,
            sig, stars, conditions, consequence, moi, moi_source, pattern, tier, reasons, sample)
        """, per_sample=True)  # fmt: skip
    _copy(con, lake, "pgx_genes", """
        SELECT * FROM (VALUES
          ('GENEP', 'called', NULL, '*1/*2', ['*1/*2'], 'Intermediate Metabolizer', 0, []::VARCHAR[], '3.4.0', 'S1'),
          ('GENEQ', 'not_called', 'needs the reads', NULL, []::VARCHAR[], NULL, 3, ['p1', 'p2', 'p3'], '3.4.0', 'S1')
        ) t(gene, status, not_called_reason, diplotype, diplotypes, phenotype, n_missing, missing_positions,
            pharmcat_version, sample)
        """, per_sample=True)  # fmt: skip
    _copy(con, lake, "pgx_drugs", """
        SELECT * FROM (VALUES
          ('drugalpha', 'CPIC', true, true, ['GENEP'], []::VARCHAR[], 'GENEP: Intermediate Metabolizer',
           'Synthetic implication.', 'Synthetic recommendation. ' || repeat('More text. ', 200), 'Strong', NULL, 'S1'),
          ('drugbeta', 'CPIC', false, false, ['GENEQ'], ['GENEQ'], NULL, NULL, NULL, NULL, 'GENEQ not called', 'S1')
        ) t(drug, source, matched, actionable, genes, uncalled_genes, phenotype, implication, recommendation,
            classification, notes, sample)
        """, per_sample=True)  # fmt: skip
    _copy(con, lake, "traits", """
        SELECT * FROM (VALUES
          ('t_plain', 'cat_a', 'Category A', 'Plain trait', 'GENEA', 'read', 'reading A', 'Explanation A.', 'strong',
           false, true, '2026.01.01', 'S1'),
          ('t_sensitive', 'cat_b', 'Category B', 'Sensitive trait', 'GENEB', 'unknown', NULL, 'Explanation B.',
           'moderate', true, false, '2026.01.01', 'S1')
        ) t(entry_id, category, category_title, title, gene, status, result_label, explanation, evidence, sensitive,
            confident, panel_version, sample)
        """, per_sample=True)  # fmt: skip
    con.close()
    meta = lake / "_meta"
    meta.mkdir()
    (meta / "clinvar.json").write_text(json.dumps({"name": "clinvar", "kind": "annotation", "version": "synthetic-1",
                                                   "n_rows": 3, "details": {}}))  # fmt: skip
    (meta / "findings_S1.json").write_text(json.dumps({"name": "findings_S1", "kind": "analysis",
                                                       "version": "screen synthetic", "n_rows": 2, "details": {}}))  # fmt: skip
    (root / "samples.toml").write_text(SAMPLES_TOML)
    (root / "notebook").mkdir()
    (root / "notebook" / "2026-01-01-synthetic.md").write_text(NOTEBOOK_ENTRY)
    (root / "secret.txt").write_text("outside the lake\n")  # for the sandbox tests: must stay unreadable
    return root
