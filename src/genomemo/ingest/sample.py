"""Ingest one sample: VCF -> normalised variant calls (Parquet) + callable regions (Parquet).

Output
  lake/calls/sample=<id>/calls.parquet        one row per ALT allele the sample carries
  lake/callable/sample=<id>/callable.parquet  regions where the genotype can be trusted

Only rows where the sample carries the ALT allele are kept. Whether a site that is absent
from `calls` is homozygous reference or simply unassessed is answered by `callable`.
"""

from __future__ import annotations

from pathlib import Path

from .. import db, staging
from ..config import CHROMS, LAKE, REF_FASTA, TMP, Sample
from ..vcftools import (
    chr_rename_map,
    first_contig,
    header_samples,
    header_tags,
    parse_norm_stats,
    require,
    run_pipeline,
    vcf_header,
)

FORMAT_FIELDS = ["GT", "PS", "DP", "GQ", "AD"]


def _query_format(format_tags: set[str]) -> str:
    """bcftools query format; FORMAT tags the file lacks are emitted as '.'."""
    per_sample = "".join(f"\\t%{t}" if t in format_tags else "\\t." for t in FORMAT_FIELDS)
    return f"%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER[{per_sample}]\\n"


def calls_query(chrom_list: str, dedupe: bool = True) -> str:
    """SELECT over the temp table `raw` (one row per split VCF record) giving the rows of `calls`.

    A caller can report the same allele twice at one position (DRAGEN does where a targeted
    caller and the main caller both speak, flagging one as TargetedConflict). `calls` keeps one
    row per allele: the record that passed its filters, then the higher genotype quality.
    """
    keep = (
        """
          QUALIFY row_number() OVER (
            PARTITION BY chrom, pos, ref, alt
            ORDER BY (coalesce(filter, 'PASS') = 'PASS') DESC, gq DESC NULLS LAST, qual DESC NULLS LAST, gt
          ) = 1"""
        if dedupe
        else ""
    )
    return f"""
          WITH parsed AS (
            SELECT *,
                   string_split(replace(gt, '|', '/'), '/') AS alleles,
                   string_split(ad, ',') AS ad_parts
            FROM raw
            WHERE alt IS NOT NULL AND alt <> '*' AND alt NOT LIKE '<%' AND gt IS NOT NULL
          ),
          typed AS (
            SELECT *,
                   -- after splitting, alleles are only 0, 1 or '.', so counting '1' is safe
                   (length(gt) - length(replace(gt, '1', '')))::TINYINT AS dosage,
                   len(alleles) AS ploidy
            FROM parsed
          )
          SELECT
            chrom, pos, ref, alt,
            CASE WHEN length(ref) = 1 AND length(alt) = 1 THEN 'snv'
                 WHEN length(ref) = length(alt) THEN 'mnv'
                 WHEN length(ref) < length(alt) AND starts_with(alt, ref) THEN 'ins'
                 WHEN length(ref) > length(alt) AND starts_with(ref, alt) THEN 'del'
                 ELSE 'complex' END AS vtype,
            gt,
            CASE WHEN ploidy = 1 THEN 'hemi'
                 WHEN dosage = 2 THEN 'hom'
                 WHEN list_contains(alleles, '0') THEN 'het'
                 ELSE 'het_alt' END AS zygosity,
            dosage,
            contains(gt, '|') AS phased,
            ps,
            qual,
            coalesce(filter, 'PASS') AS filter,
            dp, gq,
            TRY_CAST(ad_parts[1] AS INTEGER) AS ad_ref,
            TRY_CAST(ad_parts[2] AS INTEGER) AS ad_alt,
            round(TRY_CAST(ad_parts[2] AS INTEGER)
                  / nullif(TRY_CAST(ad_parts[1] AS INTEGER) + TRY_CAST(ad_parts[2] AS INTEGER), 0), 3)::FLOAT AS vaf,
            id AS vcf_id
          FROM typed
          WHERE dosage > 0{keep}
          ORDER BY list_position({chrom_list}, chrom), pos, ref, alt
    """


def ingest_calls(sample: Sample) -> dict:
    require("bcftools")
    if not sample.vcf.exists():
        raise FileNotFoundError(sample.vcf)
    header = vcf_header(sample.vcf)
    vcf_samples = header_samples(header)
    if len(vcf_samples) != 1:
        raise ValueError(f"Expected a single-sample VCF, found samples: {vcf_samples}")
    format_tags = header_tags(header, "FORMAT")
    if "GT" not in format_tags:
        raise ValueError("VCF has no FORMAT/GT")

    TMP.mkdir(parents=True, exist_ok=True)
    tsv = TMP / f"{sample.id}.calls.tsv"
    log = TMP / f"{sample.id}.ingest.log"

    stages: list[list[str]] = []
    contig = first_contig(sample.vcf)
    if contig is not None and not contig.startswith("chr"):
        stages.append(["bcftools", "annotate", "--rename-chrs", str(chr_rename_map()), "-Ou", str(sample.vcf)])
        stages.append(["bcftools", "view", "-t", ",".join(CHROMS), "-Ou", "-"])
    else:
        stages.append(["bcftools", "view", "-t", ",".join(CHROMS), "-Ou", str(sample.vcf)])
    # Split multiallelics (the other ALT becomes '.', not a false reference allele),
    # left-align and trim indels, and report any REF allele that disagrees with the FASTA.
    stages.append(
        ["bcftools", "norm", "-f", str(REF_FASTA), "-m", "-any", "--multi-overlaps", ".", "-c", "w", "-Ou", "-"]
    )
    stages.append(["bcftools", "query", "-f", _query_format(format_tags), "-"])
    stderr = run_pipeline(stages, tsv, log)
    norm_stats = parse_norm_stats(stderr)

    out_dir = staging.stage(LAKE / "calls" / f"sample={sample.id}")
    out = out_dir / "calls.parquet"

    con = db.scratch()
    chrom_list = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"
    con.execute(
        f"""
        CREATE TEMP TABLE raw AS
        SELECT * FROM read_csv('{tsv}', delim='\t', header=false, quote='', escape='',
          nullstr='.', auto_detect=false,
          columns={{'chrom':'VARCHAR','pos':'INTEGER','id':'VARCHAR','ref':'VARCHAR','alt':'VARCHAR',
                   'qual':'FLOAT','filter':'VARCHAR','gt':'VARCHAR','ps':'BIGINT','dp':'INTEGER',
                   'gq':'INTEGER','ad':'VARCHAR'}})
        """
    )
    n_records = con.execute("SELECT count(*) FROM raw").fetchone()[0]
    con.execute(f"COPY ({calls_query(chrom_list)}) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)")
    n_kept = con.execute(f"SELECT count(*) FROM read_parquet('{out}')").fetchone()[0]
    n_carried = con.execute(f"SELECT count(*) FROM ({calls_query(chrom_list, dedupe=False)})").fetchone()[0]
    summary = con.execute(
        f"""
        SELECT count(*) AS n_calls,
               count(*) FILTER (WHERE vtype = 'snv') AS n_snv,
               count(*) FILTER (WHERE vtype IN ('ins','del')) AS n_indel,
               count(*) FILTER (WHERE zygosity = 'het') AS n_het,
               count(*) FILTER (WHERE zygosity = 'hom') AS n_hom,
               count(*) FILTER (WHERE zygosity = 'het_alt') AS n_het_alt,
               count(*) FILTER (WHERE zygosity = 'hemi') AS n_hemi,
               count(*) FILTER (WHERE filter <> 'PASS') AS n_not_pass,
               count(DISTINCT chrom) AS n_chroms
        FROM read_parquet('{out}')
        """
    ).fetchone()
    cols = ["n_calls", "n_snv", "n_indel", "n_het", "n_hom", "n_het_alt", "n_hemi", "n_not_pass", "n_chroms"]
    stats = dict(zip(cols, summary))
    stats["n_vcf_records_after_split"] = n_records
    stats["n_duplicate_alleles_dropped"] = n_carried - n_kept
    stats["norm"] = norm_stats
    con.close()
    staging.publish(out_dir)
    tsv.unlink(missing_ok=True)
    return stats


def callable_source(sample: Sample) -> tuple[Path, str] | None:
    """The BED of callable regions to load, and where it comes from: the one named in
    samples.toml, else the one `genomemo reads callable` computed from the reads."""
    if sample.callable_bed is not None:
        return sample.callable_bed, "bed given in samples.toml"
    from ..reads.callable import built_bed

    built = built_bed(sample.id)
    if built.exists():
        return built, "depth from reads (genomemo reads callable)"
    return None


def ingest_callable(sample: Sample) -> dict | None:
    """BED (0-based, half-open) -> closed 1-based intervals [start_pos, end_pos]."""
    target = LAKE / "callable" / f"sample={sample.id}"
    found = callable_source(sample)
    if found is None:
        staging.clear(target)  # regions of an earlier run must not stand for a sample that has none now
        return None
    bed, origin = found
    if not bed.exists():
        raise FileNotFoundError(bed)
    out_dir = staging.stage(target)
    out = out_dir / "callable.parquet"
    con = db.scratch()
    chrom_list = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"
    con.execute(
        f"""
        COPY (
          SELECT CASE WHEN starts_with(c, 'chr') THEN c WHEN c IN ('MT', 'M') THEN 'chrM' ELSE 'chr' || c END AS chrom,
                 (s + 1)::INTEGER AS start_pos, e::INTEGER AS end_pos
          FROM read_csv('{bed}', delim='\t', header=false, auto_detect=false,
                        columns={{'c':'VARCHAR','s':'BIGINT','e':'BIGINT'}}, ignore_errors=true)
          WHERE list_contains({chrom_list}, chrom)
          ORDER BY list_position({chrom_list}, chrom), start_pos
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 50000)
        """
    )
    n, bp = con.execute(
        f"SELECT count(*), sum(end_pos - start_pos + 1) FROM read_parquet('{out}')"
    ).fetchone()
    con.close()
    staging.publish(out_dir)
    return {"n_intervals": n, "callable_bp": bp, "source": origin}


def tag_callable(sample: Sample) -> dict | None:
    """Add `in_callable` to the sample's calls: is the whole REF span inside a callable region?"""
    calls = LAKE / "calls" / f"sample={sample.id}" / "calls.parquet"
    regions = LAKE / "callable" / f"sample={sample.id}" / "callable.parquet"
    con = db.scratch()
    chrom_list = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"
    if regions.exists():
        # Callable intervals do not overlap, so the candidate is the last one starting at or
        # before the variant; the variant is callable when its REF span ends inside it.
        select = f"""
          SELECT c.*, coalesce(c.pos + length(c.ref) - 1 <= r.end_pos, false) AS in_callable
          FROM read_parquet('{calls}') c
          ASOF LEFT JOIN read_parquet('{regions}') r
            ON c.chrom = r.chrom AND c.pos >= r.start_pos
        """
    else:
        select = f"SELECT c.*, NULL::BOOLEAN AS in_callable FROM read_parquet('{calls}') c"
    with staging.replacing_file(calls) as tmp:
        con.execute(
            f"""
            COPY (SELECT * FROM ({select}) ORDER BY list_position({chrom_list}, chrom), pos, ref, alt)
            TO '{tmp}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)
            """
        )
        row = con.execute(
            f"SELECT count(*), count(*) FILTER (WHERE in_callable) FROM read_parquet('{tmp}')"
        ).fetchone()
        con.close()
    if not regions.exists():
        return None
    return {"n_calls": row[0], "n_in_callable": row[1]}


def ingest_sample(sample: Sample) -> dict:
    stats = ingest_calls(sample)
    callable_stats = ingest_callable(sample)
    tagged = tag_callable(sample)
    if callable_stats:
        stats["callable"] = callable_stats
    if tagged:
        stats["n_in_callable"] = tagged["n_in_callable"]
    db.record_source(
        f"sample_{sample.id}",
        "sample",
        version=None,
        source=sample.vcf,
        n_rows=stats["n_calls"],
        details={
            "label": sample.label,
            "sex": sample.sex,
            "role": sample.role,
            "callable_bed": str(sample.callable_bed) if sample.callable_bed else None,
            "reference": Path(REF_FASTA).name,
            **stats,
        },
    )
    return stats
