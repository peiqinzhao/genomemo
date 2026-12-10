"""Build PharmCAT's input VCF for one sample: its own records plus justified 0/0 fills.

A VCF lists differences from the reference, so a PGx position without a record is either
reference or unassessed. PharmCAT (rightly) reads absence as "no call". We add an explicit
0/0 record at a PharmCAT position only when all of these hold:

  1. the sample VCF has no record there and no record whose REF span overlaps the
     position's REF span (checked on the raw records *and* their normalised form, so a
     non-left-aligned indel, a `./.` or a `0/0` record also blocks the fill);
  2. `genotype_sites` (the project's single genotype oracle) says `hom_ref` for every
     PharmCAT ALT allele at the position;
  3. the position's full REF span lies inside one callable interval of the sample.

Everything else stays absent, and PharmCAT reports it as missing. A sample with no
callable regions gets no fills at all (genotype_sites returns `unknown` everywhere).

One case between the two (`ref_fill_weak`): rule 1 holds, the REF span is not callable, but `genotype_sites`
gives a hint of reference for the whole span (`reference_hint`: the variant caller's genotype quality is low
there and nothing else is wrong, and the reads show no other allele). Then a 0/0 is given too, marked with
FILL_WEAK_FLAG, and the gene keeps the doubt: `pgx_positions.status` is `ref_weak`, `pgx_genes.n_ref_weak` counts
them, and the report words every call that rests on one as a hint. Left missing instead, such a position made a
gene `incomplete` or `ambiguous` on one whole genome where the reads were plain (three genes; `ingest/gvcf.py`
has the measurement of how much weaker such a base is: it is no callable reference).

Representation: a fill record copies the position exactly as PharmCAT publishes it in
pharmcat_positions.vcf (same POS, REF and all ALTs), so PharmCAT's own preprocessor, which
runs next, matches it like any other record. Indels in particular must be declared with
PharmCAT's alleles: a run of reference bases is not evidence against an indel
(docs/using/VCF-Requirements.md, "Consecutive homozygous reference genotypes").
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import duckdb

from ..config import CHROMS, PAR, REF_FASTA, Sample, expected_copies
from ..genotype import Site, genotype_sites
from ..vcftools import (
    chr_rename_map,
    first_contig,
    header_samples,
    require,
    run_pipeline,
    vcf_header,
)
from .pharmcat import Bundle

# Window around each gene's positions when pulling the sample's records: wide enough that a
# long deletion starting upstream of the first position is still seen as overlapping.
FLANK = 10_000
FILL_FLAG = "LGFILL"
FILL_HEADER = (
    f'##INFO=<ID={FILL_FLAG},Number=0,Type=Flag,Description="Explicit homozygous-reference '
    'record added by genomemo: no record or overlapping variant in the sample VCF, and the '
    'whole REF span lies inside the sample\'s callable regions">'
)

FILL_WEAK_FLAG = "LGFILLWEAK"
FILL_WEAK_HEADER = (
    f'##INFO=<ID={FILL_WEAK_FLAG},Number=0,Type=Flag,Description="Explicit homozygous-reference record added by '
    "genomemo as a hint: no record or overlapping variant in the sample VCF; the REF span is outside the callable "
    'regions for the genotype quality alone, and the reads show no other allele">'
)

_VCF_COLS = (
    "columns={'chrom':'VARCHAR','pos':'INTEGER','id':'VARCHAR','ref':'VARCHAR','alt':'VARCHAR',"
    "'qual':'VARCHAR','filter':'VARCHAR','info':'VARCHAR','format':'VARCHAR','gt':'VARCHAR'}"
)

# The ALT of the look-up that asks about a position's whole REF span: no call can carry it.
SPAN_PROBE = "<SPAN>"

# What the sample VCF says at a PharmCAT position, before PharmCAT runs.
INPUT_STATES = {
    "carried": "the sample VCF carries one of PharmCAT's ALT alleles here",
    "other_record": "a sample record sits on or overlaps the position but carries none of PharmCAT's ALTs",
    "ref_fill": "no record, REF span callable: explicit 0/0 given to PharmCAT",
    "ref_fill_weak": "no record, REF span left out of the callable regions for the caller's genotype quality alone "
                     "and the reads show no other allele: explicit 0/0 given to PharmCAT, kept as a doubt",
    "missing_not_callable": "no record and the REF span is not inside the callable regions: left missing",
    "missing_no_callable_data": "no record and the sample has no callable-region data: left missing",
    "missing_inconsistent": "callable and no raw record, but genotype_sites disagrees (lake out of date?): left missing",
}


def _bcftools(*args: str) -> str:
    return subprocess.run(["bcftools", *args], capture_output=True, text=True, check=True).stdout


def load_positions(con: duckdb.DuckDBPyConnection, bundle: Bundle, work: Path) -> int:
    """Temp tables `pgx_pos` (one row per PharmCAT position, as published) and `pgx_allele`
    (one row per normalised ALT, i.e. PharmCAT's uniallelic file, joinable to `calls`)."""
    multi = work / "positions.tsv"
    uni = work / "positions.uniallelic.tsv"
    multi.write_text(_bcftools("view", "-H", str(bundle.positions_vcf)))
    uni.write_text(_bcftools("view", "-H", str(bundle.uniallelic_vcf)))
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE pgx_pos AS
        SELECT chrom, pos, pos + length(ref) - 1 AS end_pos, ref, alt,
               nullif(id, '.') AS rsid,
               CASE WHEN starts_with(info, 'PX=') THEN split_part(substr(info, 4), ';', 1) END AS gene,
               info = 'POI' OR contains(info, ';POI') AS is_poi
        FROM read_csv('{multi}', delim='\t', header=false, auto_detect=false, quote='', {_VCF_COLS})
        """
    )
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE pgx_allele AS
        SELECT chrom, pos, ref, alt
        FROM read_csv('{uni}', delim='\t', header=false, auto_detect=false, quote='', {_VCF_COLS})
        """
    )
    orphans = con.execute("SELECT count(*) FROM pgx_allele ANTI JOIN pgx_pos USING (chrom, pos)").fetchone()[0]
    if orphans:
        # Every uniallelic record must map back to a published position, or the per-position
        # verdict below would silently ignore some alleles.
        raise RuntimeError(f"{orphans} uniallelic PharmCAT records do not sit on a published position")
    return con.execute("SELECT count(*) FROM pgx_pos").fetchone()[0]


def _regions_bed(con: duckdb.DuckDBPyConnection, path: Path, chr_prefixed: bool) -> None:
    """One merged window per gene around its positions, in the VCF's own contig naming."""
    rows = con.execute(
        f"""
        SELECT chrom, greatest(min(pos) - 1 - {FLANK}, 0) AS s, max(end_pos) + {FLANK} AS e
        FROM pgx_pos GROUP BY chrom, coalesce(gene, 'POI') ORDER BY chrom_rank(chrom), s
        """
    ).fetchall()
    merged: list[list] = []
    for chrom, s, e in rows:
        if merged and merged[-1][0] == chrom and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([chrom, s, e])
    lines = []
    for chrom, s, e in merged:
        name = chrom if chr_prefixed else ("MT" if chrom == "chrM" else chrom.removeprefix("chr"))
        lines.append(f"{name}\t{s}\t{e}")
    path.write_text("\n".join(lines) + "\n")


def extract_sample_records(con: duckdb.DuckDBPyConnection, sample: Sample, work: Path) -> Path:
    """The sample's records around PharmCAT genes, contigs renamed to chr*, as bgzipped VCF.
    Also loads temp table `sample_rec` with each record in raw and normalised form."""
    require("bcftools")
    contig = first_contig(sample.vcf)
    chr_prefixed = contig is None or contig.startswith("chr")
    bed = work / "regions.bed"
    _regions_bed(con, bed, chr_prefixed)
    indexed = any(Path(str(sample.vcf) + s).exists() for s in (".tbi", ".csi"))
    # -R (index jump, any overlap with the window) when indexed; -T streams the whole file.
    select = ["-R", str(bed)] if indexed else ["-T", str(bed)]
    stages = [["bcftools", "view", *select, "-Ou", str(sample.vcf)]]
    if not chr_prefixed:
        stages.append(["bcftools", "annotate", "--rename-chrs", str(chr_rename_map()), "-Ou", "-"])
    out = work / f"{sample.id}.pgx_regions.vcf.gz"
    stages.append(["bcftools", "view", "-Oz", "-"])
    run_pipeline(stages, out, work / "extract.log")
    subprocess.run(["bcftools", "index", "-f", "-t", str(out)], check=True)

    fmt = "%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t[%GT]\\n"
    raw_tsv, norm_tsv = work / "records.raw.tsv", work / "records.norm.tsv"
    run_pipeline([["bcftools", "query", "-f", fmt, str(out)]], raw_tsv, work / "query.log")
    run_pipeline(
        [
            ["bcftools", "norm", "-f", str(REF_FASTA), "-m", "-any", "--multi-overlaps", ".", "-Ou", str(out)],
            ["bcftools", "query", "-f", fmt, "-"],
        ],
        norm_tsv,
        work / "norm.log",
    )
    cols = "columns={'chrom':'VARCHAR','pos':'INTEGER','ref':'VARCHAR','alt':'VARCHAR','filter':'VARCHAR','gt':'VARCHAR'}"
    con.execute(
        f"""
        CREATE OR REPLACE TEMP TABLE sample_rec AS
        SELECT 'raw' AS form, * FROM read_csv('{raw_tsv}', delim='\t', header=false, auto_detect=false, quote='', {cols})
        UNION ALL
        SELECT 'norm' AS form, * FROM read_csv('{norm_tsv}', delim='\t', header=false, auto_detect=false, quote='', {cols})
        """
    )
    return out


def decide(con: duckdb.DuckDBPyConnection, sample_id: str) -> dict:
    """Temp table `pgx_input`: one row per PharmCAT position with the input_state verdict."""
    alleles = con.execute("SELECT chrom, pos, ref, alt FROM pgx_allele ORDER BY ALL").fetchall()
    sites = [Site(c, p, r, a, f"{c}:{p}") for c, p, r, a in alleles]
    # One more look-up per position, over the REF span as PharmCAT publishes it and with an ALT nobody carries:
    # whether the whole span is a hint of reference (the normalised ALTs above can each span less).
    spans = con.execute("SELECT chrom, pos, ref FROM pgx_pos ORDER BY ALL").fetchall()
    probes = [Site(c, p, r, SPAN_PROBE, f"{c}:{p}") for c, p, r in spans]
    gs = genotype_sites(con, sample_id, [*sites, *probes], hints=True)
    con.execute(
        "CREATE OR REPLACE TEMP TABLE pgx_gs (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, "
        "status VARCHAR, gt VARCHAR, in_callable BOOLEAN, notes VARCHAR, hint VARCHAR)"
    )
    con.executemany(
        "INSERT INTO pgx_gs VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [(r["chrom"], r["pos"], r["ref"], r["alt"], r["status"], r["gt"], r["in_callable"],
          "; ".join(r["notes"]) or None, r.get("reference_hint")) for r in gs],
    )  # fmt: skip
    has_callable = bool(
        con.execute("SELECT count(*) > 0 FROM callable WHERE sample = ?", [sample_id]).fetchone()[0]
    )
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE pgx_input AS
        WITH span AS (
          -- callable intervals do not overlap, so the one containing POS must also contain END
          SELECT p.chrom, p.pos, bool_or(c.end_pos >= p.end_pos) AS span_callable
          FROM pgx_pos p JOIN callable c
            ON c.sample = $s AND c.chrom = p.chrom AND c.start_pos <= p.pos AND c.end_pos >= p.pos
          GROUP BY ALL
        ),
        rec AS (
          SELECT p.chrom, p.pos,
                 string_agg(DISTINCT r.chrom || ':' || r.pos || ' ' || r.ref || '>' || r.alt
                            || ' [' || coalesce(r.gt, '.') || ']', '; ') AS sample_records
          FROM pgx_pos p JOIN sample_rec r
            ON r.chrom = p.chrom AND r.pos <= p.end_pos AND r.pos + length(r.ref) - 1 >= p.pos
          GROUP BY ALL
        ),
        g AS (
          SELECT chrom, pos,
                 bool_and(status = 'hom_ref') AS all_hom_ref,
                 bool_and(status = 'hom_ref' OR (status = 'unknown' AND hint IS NOT NULL)) AS all_ref_or_hint,
                 bool_or(status IN ('het', 'hom', 'hemi', 'het_alt')) AS carried,
                 string_agg(ref || '>' || alt || ' ' || status
                            || coalesce(' (' || notes || ')', ''), '; ' ORDER BY alt) AS genotype_sites
          FROM pgx_gs WHERE alt <> $probe GROUP BY ALL
        ),
        whole AS (SELECT chrom, pos, any_value(hint) AS hint FROM pgx_gs WHERE alt = $probe GROUP BY ALL)
        SELECT p.*,
               CASE WHEN $has_callable THEN coalesce(span.span_callable, false) END AS span_callable,
               rec.sample_records, g.genotype_sites,
               CASE
                 WHEN g.carried THEN 'carried'
                 WHEN rec.sample_records IS NOT NULL THEN 'other_record'
                 WHEN NOT $has_callable THEN 'missing_no_callable_data'
                 WHEN NOT coalesce(span.span_callable, false) AND whole.hint IS NOT NULL AND g.all_ref_or_hint
                   THEN 'ref_fill_weak'
                 WHEN NOT coalesce(span.span_callable, false) THEN 'missing_not_callable'
                 WHEN g.all_hom_ref THEN 'ref_fill'
                 ELSE 'missing_inconsistent'
               END AS input_state
        FROM pgx_pos p
        LEFT JOIN span USING (chrom, pos)
        LEFT JOIN rec USING (chrom, pos)
        LEFT JOIN g USING (chrom, pos)
        LEFT JOIN whole USING (chrom, pos)
        """,
        {"s": sample_id, "has_callable": has_callable, "probe": SPAN_PROBE},
    )
    counts = dict(con.execute("SELECT input_state, count(*) FROM pgx_input GROUP BY 1 ORDER BY 1").fetchall())
    return {"has_callable": has_callable, "input_states": counts}


def _one_copy_of_x(con: duckdb.DuckDBPyConnection, sample: Sample) -> bool:
    """Does this sample have one copy of chrX outside the pseudo-autosomal regions?

    The registered sex decides. Without it, the sample's own calls do: a caller that knows the
    sample is male writes haploid genotypes there. A real male VCF still holds diploid calls on
    chrX (the pseudo-autosomal regions, and artefacts elsewhere), so the test is "most calls
    outside the PARs are haploid", not "all calls on chrX".
    """
    sex = (sample.sex or "").lower()
    if sex in ("male", "female"):
        return sex == "male"
    outside_par = " AND ".join(f"NOT (pos BETWEEN {a} AND {b})" for a, b in PAR["chrX"])
    n, haploid = con.execute(
        "SELECT count(*), count(*) FILTER (WHERE NOT regexp_matches(gt, '[/|]')) "
        f"FROM sample_rec WHERE form = 'raw' AND chrom = 'chrX' AND gt IS NOT NULL AND {outside_par}"
    ).fetchone()
    return bool(n) and haploid > n / 2


def write_input_vcf(con: duckdb.DuckDBPyConnection, sample: Sample, records_vcf: Path, out: Path, work: Path) -> int:
    """Sample records + 0/0 fill records -> bgzipped, indexed VCF for the preprocessor."""
    header = vcf_header(records_vcf).rstrip("\n").split("\n")
    vcf_sample = header_samples("\n".join(header))[0]
    present = {line.split("ID=")[1].split(",")[0].rstrip(">") for line in header if line.startswith("##contig=<ID=")}
    fai = Path(str(REF_FASTA) + ".fai")
    lengths = dict(line.split("\t")[:2] for line in fai.read_text().splitlines()) if fai.exists() else {}
    extra = [f"##contig=<ID={c},length={lengths[c]}>" for c in CHROMS if c not in present and c in lengths]
    lines = [*header[:-1], *extra, FILL_HEADER, FILL_WEAK_HEADER, header[-1]]

    # A fill is written with as many alleles as the sample has copies of that position.
    fill_sex = "male" if _one_copy_of_x(con, sample) else "female"
    fills = con.execute(
        "SELECT chrom, pos, coalesce(rsid, '.'), ref, alt, input_state FROM pgx_input "
        "WHERE input_state IN ('ref_fill', 'ref_fill_weak') ORDER BY chrom_rank(chrom), pos"
    ).fetchall()
    for chrom, pos, rsid, ref, alt, state in fills:
        haploid = chrom in ("chrY", "chrM") or expected_copies(fill_sex, chrom, pos) == 1
        gt = "0" if haploid else "0/0"
        flag = FILL_FLAG if state == "ref_fill" else FILL_WEAK_FLAG
        lines.append(f"{chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\tPASS\t{flag}\tGT\t{gt}")
    fill_vcf = work / f"{sample.id}.fills.vcf"
    fill_vcf.write_text("\n".join(lines) + "\n")
    fill_gz = work / f"{sample.id}.fills.vcf.gz"
    run_pipeline([["bcftools", "view", "-Oz", str(fill_vcf)]], fill_gz, work / "fills.log")
    subprocess.run(["bcftools", "index", "-f", "-t", str(fill_gz)], check=True)
    # -a: both inputs are position-sorted and may interleave; fills never collide with a
    # sample record because a record on or over the position blocks the fill.
    run_pipeline(
        [["bcftools", "concat", "-a", "-Oz", str(records_vcf), str(fill_gz)]], out, work / "concat.log"
    )
    subprocess.run(["bcftools", "index", "-f", "-t", str(out)], check=True)
    assert vcf_sample == header_samples(vcf_header(out))[0]
    return len(fills)
