"""Are two heterozygous alleles of one person on the same copy of the chromosome?

Two sources of phase:
  vcf     the genotype as the VCF wrote it (`0|1`) with its phase set `PS`; phased genotypes without PS share
          one set per chromosome (the VCF rule). A caller phases what it assembled together: on the DRAGEN file
          this was checked on, almost only alleles less than 50 bases apart.
  reads   table `phase` (`genomemo reads phase <id>`, WhatsHap on the sample's own reads), which reaches as far
          as read pairs chain: about a kilobase.

How they are combined (`together`; measured against a trio, numbers in the docstring of `reads/phase.py`)
  * Where the VCF's own phase covers the alleles, it answers, unless the reads phase the same alleles the
    other way round: then there is no answer (in the trio the VCF was right in 458 of the 460 such pairs whose
    truth was known; saying nothing costs about 2% of the pairs both sources phase).
  * Where only the reads cover them, the answer is `strong` when every allele is an SNV and they lie within
    STRONG_REACH bases, and a `hint` otherwise: WhatsHap places an insertion or deletion on the wrong copy
    in a few percent of pairs, and SNV pairs further apart go wrong 5 to 13 times as often as close ones.
`relation` gives cis | trans only for a strong answer; `hint` gives the weak one, for a remark. Unknown is the
usual answer for alleles more than about a kilobase apart and is never turned into either. A relation is as
good as both calls are: a consumer still applies its own quality rules to each allele.
"""

from __future__ import annotations

from typing import Any

import duckdb

Key = tuple[str, int, str, str]
STRONG_REACH = 500  # bases between the outermost alleles within which read-backed phase of SNVs is relied on


def haplotype_of_gt(gt: str | None) -> int | None:
    """Which copy (0 or 1) carries the ALT in a phased genotype such as '0|1' or '1|.'; None if unphased."""
    if not gt or "|" not in gt:
        return None
    parts = gt.split("|")
    hits = [i for i, a in enumerate(parts) if a not in ("0", ".")]
    return hits[0] if len(hits) == 1 else None


def _has(con: duckdb.DuckDBPyConnection, table: str) -> bool:
    return con.execute("SELECT count(*) > 0 FROM information_schema.tables WHERE table_name = ?", [table]).fetchone()[0]


def read_phased_chromosomes(con: duckdb.DuckDBPyConnection, sample: str) -> set[str]:
    """The chromosomes of this sample that were phased from the reads (empty when the step never ran)."""
    if not _has(con, "phase_summary"):
        return set()
    row = con.execute(
        "SELECT chromosomes FROM phase_summary WHERE sample = ? AND status IN ('ok', 'partial')", [sample]
    ).fetchone()
    return set(row[0] or []) if row else set()


def _keys_table(con: duckdb.DuckDBPyConnection, keys: list[Key]) -> None:
    con.execute("CREATE OR REPLACE TEMP TABLE _phase_keys (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR)")
    con.executemany("INSERT INTO _phase_keys VALUES (?, ?, ?, ?)", [list(k) for k in dict.fromkeys(keys)])


def read_phase(con: duckdb.DuckDBPyConnection, sample: str, keys: list[Key]) -> dict[Key, tuple[int, int]]:
    """{(chrom, pos, ref, alt): (hap, ps)} for the alleles the reads phased."""
    if not keys or not _has(con, "phase") or not read_phased_chromosomes(con, sample):
        return {}
    _keys_table(con, keys)
    rows = con.execute(
        """SELECT p.chrom, p.pos, p.ref, p.alt, p.hap, p.ps FROM phase p JOIN _phase_keys k USING (chrom, pos, ref, alt)
           WHERE p.sample = ?""",
        [sample],
    ).fetchall()
    con.execute("DROP TABLE _phase_keys")
    return {(c, p, r, a): (int(h), int(ps)) for c, p, r, a, h, ps in rows}


def _vcf_phase(row: dict[str, Any]) -> tuple[int | None, Any]:
    hap = haplotype_of_gt(row.get("gt")) if row.get("phased") else None
    return (hap, row.get("ps")) if hap is not None else (None, None)


def attach(con: duckdb.DuckDBPyConnection, sample: str, rows: list[dict[str, Any]]) -> None:
    """Set `vcf_hap`, `vcf_set` (from the row's own gt / phased / ps) and `read_hap`, `read_set` (from table
    `phase`) on each row; a hap is 0 | 1, the copy that carries the ALT, or None when that source does not
    phase the allele. Rows need chrom, pos, ref, alt."""
    found = read_phase(con, sample, [(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in rows])
    for r in rows:
        r["vcf_hap"], r["vcf_set"] = _vcf_phase(r)
        r["read_hap"], r["read_set"] = found.get((r["chrom"], r["pos"], r["ref"], r["alt"]), (None, None))


def lookup(con: duckdb.DuckDBPyConnection, sample: str, keys: list[Key]) -> dict[Key, dict[str, Any]]:
    """The same four fields per allele, for a caller that holds only the alleles (the VCF's phase is read
    from `calls`). Every key gets a row; alleles the sample does not carry have no phase."""
    rows = {k: {"chrom": k[0], "pos": k[1], "ref": k[2], "alt": k[3], "gt": None, "phased": False, "ps": None} for k in keys}
    if rows and _has(con, "calls"):
        _keys_table(con, list(rows))
        for c, p, r, a, gt, ps in con.execute(
            """SELECT c.chrom, c.pos, c.ref, c.alt, c.gt, c.ps FROM calls c JOIN _phase_keys k USING (chrom, pos, ref, alt)
               WHERE c.sample = ? AND c.phased""",
            [sample],
        ).fetchall():
            rows[(c, p, r, a)].update(gt=gt, phased=True, ps=ps)
        con.execute("DROP TABLE _phase_keys")
    attach(con, sample, list(rows.values()))
    return rows


def _is_snv(row: dict[str, Any]) -> bool:
    return len(row["ref"]) == 1 and len(row["alt"]) == 1


def _arrangement(rows: list[dict[str, Any]], hap: str, group: str) -> list[int] | None:
    """The copy of each allele relative to the first one (0 = same copy), by one source; None when that
    source does not phase all of them in one set."""
    if any(r.get(hap) is None for r in rows) or len({r.get(group) for r in rows}) != 1:
        return None
    return [r[hap] ^ rows[0][hap] for r in rows]


def together(rows: list[dict[str, Any]]) -> dict[str, Any] | None:
    """How two or more heterozygous alleles of one chromosome are arranged on its two copies:
    {"copies": [0 | 1 per row, 0 = the copy of the first row], "source": vcf | reads | vcf+reads,
    "strength": strong | hint}. None when no source phases all of them in one set, or when the two sources
    disagree. Rows that did not go through `attach` are read by the VCF's own phase."""
    if len(rows) < 2 or len({r["chrom"] for r in rows}) != 1:
        return None
    rows = [r if "read_hap" in r else {**r, **dict(zip(("vcf_hap", "vcf_set"), _vcf_phase(r)))} for r in rows]
    by_vcf = _arrangement(rows, "vcf_hap", "vcf_set")
    by_reads = _arrangement(rows, "read_hap", "read_set")
    if by_vcf is not None and by_reads is not None and by_vcf != by_reads:
        return None
    if by_vcf is not None:
        return {"copies": by_vcf, "source": "vcf+reads" if by_reads is not None else "vcf", "strength": "strong"}
    if by_reads is None:
        return None
    span = max(r["pos"] for r in rows) - min(r["pos"] for r in rows)
    strong = span < STRONG_REACH and all(_is_snv(r) for r in rows)
    return {"copies": by_reads, "source": "reads", "strength": "strong" if strong else "hint"}


def _pair(a: dict[str, Any], b: dict[str, Any]) -> tuple[str, str, str] | None:
    """(cis | trans, source, strength) for two heterozygous alleles, or None."""
    if a["chrom"] == b["chrom"] and a["pos"] == b["pos"] and a.get("zygosity") == "het_alt" == b.get("zygosity"):
        return "trans", "genotype", "strong"  # two different ALT alleles at one site sit on the two copies
    t = together([a, b])
    if t is None:
        return None
    return ("cis" if t["copies"][1] == 0 else "trans"), t["source"], t["strength"]


def relation(a: dict[str, Any], b: dict[str, Any]) -> str:
    """'trans', 'cis' or 'unknown' for two heterozygous alleles of one sample: an answer only where it is
    strong (module docstring)."""
    p = _pair(a, b)
    return p[0] if p and p[2] == "strong" else "unknown"


def hint(a: dict[str, Any], b: dict[str, Any]) -> str | None:
    """'trans' or 'cis' when the reads suggest it but the pair is of a kind they often get wrong; else None."""
    p = _pair(a, b)
    return p[0] if p and p[2] == "hint" else None


def source_text(a: dict[str, Any], b: dict[str, Any]) -> str:
    """Where a cis / trans answer for these two rows comes from: 'reads' or 'vcf' (also when both agree)."""
    p = _pair(a, b)
    return "reads" if p and p[1] == "reads" else "vcf"
