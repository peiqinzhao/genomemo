"""Ingest one sample: VCF -> normalised variant calls (Parquet) + callable regions (Parquet).

Output
  lake/calls/sample=<id>/calls.parquet        one row per ALT allele the sample carries
  lake/callable/sample=<id>/callable.parquet  regions where the genotype can be trusted
  lake/callable_weak/sample=<id>/callable_weak.parquet
                                              bases outside those regions where a missing record is a hint of
                                              reference and no more (`ingest_callable_weak`)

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


READS_ORIGIN = "depth from reads (genomemo reads callable)"


def callable_sources(sample: Sample) -> list[tuple[Path, str, list[str] | None]]:
    """The BEDs of callable regions to load: (file, where it comes from, the chromosomes taken from it or
    None for all it holds). In order of preference:

      1. the BED named in samples.toml (it came with the VCF);
      2. the one `genomemo ingest gvcf` read from the sample's gVCF, when a gVCF is registered;
      3. the one `genomemo reads callable` computed from the reads: alone, or beside a gVCF for chrM and for
         the chromosomes that gVCF has no record on (some pipelines leave chrM out of it).

    chrM comes from the reads whenever their regions hold any of it, whatever the gVCF holds. A chrM result is a
    share of reads, and the read-based step asks the question the `mito` module asks: is there a base at 10% of
    the reads or more that the VCF does not report? A gVCF answers another one. Measured on the one public
    genome that has both (DRAGEN 4.2.7): its mitochondrial caller wrote 40 short reference blocks (72 bases)
    with the filter weak_evidence. 33 had under a tenth of non-reference reads by the caller's own count, 4 lay
    beside an insertion or deletion that the VCF itself calls (the non-reference reads are that call), and the
    last 3 showed under 2% of other bases in a pileup at base quality 20. Read as "not callable" they took a
    position that defines the maternal haplogroup out and left 40 gaps on chrM, against 2 from the reads, and
    both chrM modules count many gaps as the sign of two people's DNA (see `callable_origin`).

    Beside a gVCF the reads have a second use, which `ingest_callable` adds: where the person has one copy
    they settle the blocks that fail on their lowest depth alone (`gvcf.refine_with_reads`).

    A registered gVCF whose regions were never built is an error, not a quiet fall back to the reads:
    the better source was named, and the reader should know it was not used.
    """
    if sample.callable_bed is not None:
        return [(sample.callable_bed, BED_ORIGIN, None)]
    from ..reads.callable import built_bed as reads_bed

    out: list[tuple[Path, str, list[str] | None]] = []
    missing: list[str] | None = None
    if sample.gvcf is not None:
        from . import gvcf

        have = gvcf.built_chroms(sample.id)
        if have is None:
            raise RuntimeError(
                f"samples.toml names a gVCF for {sample.id}, but its callable regions have not been read from it yet: "
                f"run `genomemo ingest gvcf {sample.id}` first (`genomemo pipeline {sample.id}` does)."
            )
        mito_from_reads = (
            "chrM" in have
            and reads_bed(sample.id).exists()
            and bool(gvcf._bed_rows(reads_bed(sample.id), {"chrM"}).get("chrM"))
        )
        take = [c for c in have if not (c == "chrM" and mito_from_reads)]
        out.append((gvcf.built_bed(sample.id), gvcf.ORIGIN, take))
        missing = [c for c in CHROMS if c not in take]
        if not missing:
            return out
    if reads_bed(sample.id).exists():
        origin = (READS_ORIGIN if missing is None
                  else f"{READS_ORIGIN}, for chrM and the chromosomes the gVCF has no record on")  # fmt: skip
        out.append((reads_bed(sample.id), origin, missing))
    return out


BED_ORIGIN = "bed given in samples.toml"


def _origin_code(origin: str) -> str:
    """The short name `callable_origin` returns for one of the origins above."""
    from . import gvcf

    if origin == BED_ORIGIN:
        return "bed"
    if origin == gvcf.REFINED_ORIGIN:
        return "gvcf+reads"
    if origin == gvcf.ORIGIN:
        return "gvcf"
    return "reads" if origin.startswith(READS_ORIGIN) else "other"


def callable_origin(con, sample_id: str, chrom: str) -> str | None:
    """Where the callable regions of one chromosome came from at the sample's last `ingest sample`:
    "bed" | "gvcf" | "gvcf+reads" (a gVCF, with the reads settling one-copy blocks) | "reads"; None when it is
    not recorded (no `sources` view, no row for the sample, or no region on that chromosome).

    Why a module asks: what a hole in the regions means depends on the source. From the reads it is a base in the
    reads that the VCF does not report; from a gVCF it is a place the caller was unsure of; in a BED someone
    supplied it is unknown. The two chrM modules count holes as a sign of mixed DNA, which holds for the first
    meaning only."""
    import json

    from ..queries import has_table

    if not has_table(con, "sources"):
        return None
    row = con.execute("SELECT details FROM sources WHERE name = ?", [f"sample_{sample_id}"]).fetchone()
    if row is None or row[0] is None:
        return None
    details = json.loads(row[0]) if isinstance(row[0], str) else row[0]
    recorded = (details or {}).get("callable") or {}
    by_chrom = recorded.get("origin_by_chrom")
    if by_chrom is not None:
        return by_chrom.get(chrom)
    # an ingest made before the origin was recorded per chromosome: one source for every chromosome is still clear
    source = recorded.get("source")
    if source == READS_ORIGIN:
        return "reads"
    return "bed" if source == BED_ORIGIN else None


def ingest_callable(sample: Sample) -> dict | None:
    """BED (0-based, half-open) -> closed 1-based intervals [start_pos, end_pos]."""
    target = LAKE / "callable" / f"sample={sample.id}"
    found = callable_sources(sample)
    if not found:
        staging.clear(target)  # regions of an earlier run must not stand for a sample that has none now
        return None
    for bed, _, _ in found:
        if not bed.exists():
            raise FileNotFoundError(bed)
    refined: Path | None = None
    added: dict[str, int] = {}
    if sample.gvcf is not None and sample.callable_bed is None:
        from ..reads.callable import built_bed as reads_bed
        from . import gvcf

        TMP.mkdir(parents=True, exist_ok=True)
        refined = TMP / f"{sample.id}.callable_one_copy.bed"
        added = gvcf.refine_with_reads(sample.id, reads_bed(sample.id), refined)
        if added:
            found = [(bed, origin, [c for c in (chroms or CHROMS) if c not in added] if origin == gvcf.ORIGIN else chroms)
                     for bed, origin, chroms in found] + [(refined, gvcf.REFINED_ORIGIN, list(added))]  # fmt: skip
            found = [f for f in found if f[2] != []]
    out_dir = staging.stage(target)
    out = out_dir / "callable.parquet"
    con = db.scratch()
    chrom_list = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"

    def one(bed: Path, chroms: list[str] | None) -> str:
        only = chrom_list if chroms is None else "[" + ", ".join(f"'{c}'" for c in chroms) + "]"
        return f"""
          SELECT CASE WHEN starts_with(c, 'chr') THEN c WHEN c IN ('MT', 'M') THEN 'chrM' ELSE 'chr' || c END AS chrom,
                 (s + 1)::INTEGER AS start_pos, e::INTEGER AS end_pos
          FROM read_csv('{bed}', delim='\t', header=false, auto_detect=false,
                        columns={{'c':'VARCHAR','s':'BIGINT','e':'BIGINT'}}, ignore_errors=true)
          WHERE list_contains({only}, chrom)"""

    con.execute(
        f"""
        COPY (
          SELECT * FROM ({" UNION ALL ".join(one(bed, chroms) for bed, _, chroms in found)})
          ORDER BY list_position({chrom_list}, chrom), start_pos
        ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 50000)
        """
    )
    n, bp = con.execute(
        f"SELECT count(*), sum(end_pos - start_pos + 1) FROM read_parquet('{out}')"
    ).fetchone()
    present = {r[0] for r in con.execute(f"SELECT DISTINCT chrom FROM read_parquet('{out}')").fetchall()}
    con.close()
    origin_by_chrom: dict[str, str] = {}
    for _, origin, chroms in found:
        for c in chroms or CHROMS:
            if c in present:
                origin_by_chrom.setdefault(c, _origin_code(origin))
    staging.publish(out_dir)
    if refined is not None:
        refined.unlink(missing_ok=True)
    origins = [origin for _, origin, _ in found]
    if added:  # the settled chromosomes say where the rest comes from as well
        origins = [o for o in origins if o != gvcf.ORIGIN]
    stats = {"n_intervals": n, "callable_bp": bp, "source": "; ".join(origins), "origin_by_chrom": origin_by_chrom}
    if added:
        stats["one_copy_bp_settled_by_reads"] = added
    return stats


WEAK_TABLE = "callable_weak"


def ingest_callable_weak(sample: Sample) -> dict | None:
    """Table `callable_weak`: `chrom, start_pos, end_pos, reason`, the bases outside the callable regions where a
    missing record is a hint of reference and no more.

    One reason so far, `low_gq`: the gVCF route leaves the base out for the caller's genotype quality alone (all else
    passes: FILTER, genotype, depth), and the read-based regions hold it (enough well-mapped reads, no allele in
    them that the VCF leaves unreported). Such a base is NOT callable and stays out of `callable`: on the trio a
    variant the child must carry and the VCF lacks sits there 57 times (SNVs) and 330 times (indels) as densely as
    inside the regions (`ingest/gvcf.py` has the numbers). It is still far likelier reference than not, so
    `genotype_sites` says so as a hint (`reference_hint`), with the status left at `unknown`.

    Written only where the regions come from the gVCF and the read-based regions exist too; the partition is
    removed otherwise, so that an earlier run's rows never stand for regions made another way. Never chrM."""
    from ..reads.callable import built_bed as reads_bed
    from . import gvcf

    target = LAKE / WEAK_TABLE / f"sample={sample.id}"
    from_gvcf = sample.callable_bed is None and sample.gvcf is not None and gvcf.built_bed(sample.id).exists()
    if not from_gvcf or not reads_bed(sample.id).exists() or not gvcf.low_gq_bed(sample.id).exists():
        staging.clear(target)
        return None
    TMP.mkdir(parents=True, exist_ok=True)
    rows = TMP / f"{sample.id}.callable_weak.tsv"
    with open(rows, "w") as f:
        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in gvcf.low_gq_held_by_reads(sample.id, reads_bed(sample.id)))
    if not rows.stat().st_size:
        rows.unlink()
        staging.clear(target)
        return None
    chrom_list = "[" + ", ".join(f"'{c}'" for c in CHROMS) + "]"
    con = db.scratch()
    with staging.replacing(target) as out_dir:
        out = out_dir / f"{WEAK_TABLE}.parquet"
        con.execute(
            f"""
            COPY (
              SELECT c AS chrom, (s + 1)::INTEGER AS start_pos, e::INTEGER AS end_pos, 'low_gq' AS reason
              FROM read_csv('{rows}', delim='\t', header=false, auto_detect=false,
                            columns={{'c':'VARCHAR','s':'BIGINT','e':'BIGINT'}})
              ORDER BY list_position({chrom_list}, c), s
            ) TO '{out}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 50000)
            """
        )
        n, bp = con.execute(f"SELECT count(*), sum(end_pos - start_pos + 1) FROM read_parquet('{out}')").fetchone()
    con.close()
    rows.unlink()
    return {"n_intervals": n, "bp": bp, "by_reason": {"low_gq": bp}}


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
    weak = ingest_callable_weak(sample) if callable_stats else None
    if not callable_stats:
        staging.clear(LAKE / WEAK_TABLE / f"sample={sample.id}")
    tagged = tag_callable(sample)
    if callable_stats:
        stats["callable"] = callable_stats
    if weak:
        stats["callable_weak"] = weak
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
            "gvcf": str(sample.gvcf) if sample.gvcf else None,
            "reference": Path(REF_FASTA).name,
            **stats,
        },
    )
    return stats
