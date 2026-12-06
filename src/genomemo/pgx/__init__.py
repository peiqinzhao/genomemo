"""Pharmacogenomics: PharmCAT on a sample's VCF, with absence handled honestly.

PharmCAT treats a position missing from its input VCF as "no call", which is right, but a
benchmark or WGS VCF lists only variants, so feeding it raw would mark almost every PGx
position missing. The usual fix, the preprocessor's --absent-to-ref, assumes every absent
position is reference, which is wrong wherever the sample was not assessed. This module
adds an explicit 0/0 only where a sample has no record, no overlapping variant, and the
position's whole REF span is callable; everything else stays missing and PharmCAT says so.

  pharmcat.py  locate and verify the downloaded PharmCAT release; run preprocessor and jar
  prepare.py   build PharmCAT's input VCF (sample records + justified 0/0 fills)
  parse.py     PharmCAT JSON -> lake tables pgx_genes, pgx_drugs, pgx_positions
  outside.py   calls from read-based tools (HLA-A/B from `genomemo reads hla`, CYP2D6 from `genomemo reads cyp2d6`) given to PharmCAT with -po
  run.py       the whole pipeline for one sample
  cli.py       `run <sample>` (Typer app, mounted into `genomemo` by the CLI owner)
"""
