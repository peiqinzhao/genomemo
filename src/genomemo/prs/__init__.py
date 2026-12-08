"""Polygenic scores: published PGS Catalog scores, placed against a matched reference.

panel.py   load panels/prs.yaml, the PGS Catalog files it needs, licence rule, `validate`
model.py   allele matching, scoring, ancestry adjustment and calibration (numpy only, no I/O)
build.py   the reference: match the scores to 1000 Genomes, extract and score the East Asian
           reference people of the ancestry reference, check exactness and calibration (`genomemo prs build`)
run.py     one sample -> lake table `prs`; `summarise` for the API, tools and report
cli.py     `genomemo prs fetch | build | validate | run`
"""
