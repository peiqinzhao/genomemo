"""genotype_sites must never turn "no record" into "normal" without callable evidence.

All data here is synthetic; no real genotype belongs in tests.
"""

import duckdb
import pytest

from genomemo.genotype import Site, genotype_sites


@pytest.fixture
def con():
    c = duckdb.connect()
    c.execute(
        """CREATE TABLE calls (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gt VARCHAR,
               zygosity VARCHAR, dosage TINYINT, phased BOOLEAN, dp INTEGER, gq INTEGER, vaf FLOAT, filter VARCHAR)"""
    )
    c.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    c.executemany(
        "INSERT INTO calls VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("S1", "chr1", 100, "A", "G", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 200, "C", "T", "1/1", "hom", 2, False, 30, 99, 1.0, "PASS"),
            ("S1", "chr1", 300, "G", "A", "0/1", "het", 1, False, 4, 10, 0.5, "LowQual"),
            ("S1", "chr1", 400, "T", "C", "1/.", "het_alt", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 400, "T", "G", "./1", "het_alt", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 500, "ACGT", "A", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr1", 5000, "A", "T", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),
            ("S2", "chr1", 100, "A", "G", "1/1", "hom", 2, False, 30, 99, 1.0, "PASS"),
        ],
    )
    c.execute("INSERT INTO callable VALUES ('S1', 'chr1', 1, 1000)")
    return c


def one(con, sample, chrom, pos, ref, alt):
    return genotype_sites(con, sample, [Site(chrom, pos, ref, alt)])[0]


def test_carried_het_and_hom(con):
    het = one(con, "S1", "chr1", 100, "A", "G")
    assert (het["status"], het["genotype"], het["dosage"], het["confident"]) == ("het", "A/G", 1, True)
    hom = one(con, "S1", "chr1", 200, "C", "T")
    assert (hom["status"], hom["genotype"], hom["dosage"]) == ("hom", "T/T", 2)


def test_absent_but_callable_is_hom_ref(con):
    r = one(con, "S1", "chr1", 150, "G", "A")
    assert (r["status"], r["genotype"], r["dosage"], r["confident"]) == ("hom_ref", "G/G", 0, True)


def test_absent_and_not_callable_is_unknown(con):
    r = one(con, "S1", "chr1", 2000, "G", "A")
    assert r["status"] == "unknown" and r["dosage"] is None and not r["confident"]
    assert "outside the callable regions" in r["notes"][0]


def test_sample_without_callable_data_is_unknown(con):
    r = one(con, "S2", "chr1", 150, "G", "A")
    assert r["status"] == "unknown" and r["in_callable"] is None
    assert "no callable-region information" in r["notes"][0]


def test_low_quality_call_is_not_confident(con):
    r = one(con, "S1", "chr1", 300, "G", "A")
    assert r["status"] == "het" and not r["confident"]
    assert any("FILTER" in n for n in r["notes"]) and any("GQ" in n for n in r["notes"])


def test_carried_call_outside_callable_is_flagged(con):
    r = one(con, "S1", "chr1", 5000, "A", "T")
    assert r["status"] == "het" and not r["confident"]


def test_other_allele_at_the_site(con):
    r = one(con, "S1", "chr1", 100, "A", "T")
    assert r["status"] == "other_allele" and r["dosage"] == 0
    assert "A>G" in r["notes"][0]


def test_two_different_alts_is_het_alt_not_het(con):
    r = one(con, "S1", "chr1", 400, "T", "C")
    assert r["status"] == "het_alt" and r["genotype"] == "C/other"
    assert any("T>G" in n for n in r["notes"])


def test_site_inside_a_deletion_is_not_reference(con):
    # chr1:502 lies within the ACGT>A deletion starting at 500
    r = one(con, "S1", "chr1", 502, "G", "A")
    assert r["status"] == "other_allele"


def test_order_is_preserved(con):
    sites = [Site("chr1", 200, "C", "T", "b"), Site("chr1", 100, "A", "G", "a"), Site("chr1", 150, "G", "A", "c")]
    assert [r["site_id"] for r in genotype_sites(con, "S1", sites)] == ["b", "a", "c"]


# --- one copy: chrX outside the PARs and chrY in men -------------------------------------------


@pytest.fixture
def sexcon(con):
    con.executemany(
        "INSERT INTO calls VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("S1", "chrX", 5_000_100, "A", "G", "1", "hemi", 1, False, 7, 40, 1.0, "PASS"),
            ("S1", "chrX", 5_000_200, "C", "T", "0/1", "het", 1, False, 30, 99, 0.3, "PASS"),
            ("S1", "chrX", 1_000_000, "G", "A", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),  # inside PAR1
            ("S1", "chrY", 3_000_000, "T", "C", "1", "hemi", 1, False, 3, 40, 1.0, "PASS"),
            ("S1", "chrM", 100, "A", "G", "1/1", "hom", 2, False, 5000, None, 1.0, "PASS"),
            ("S1", "chrM", 200, "A", "G", "0/1", "het", 1, False, 5000, None, 0.99, "PASS"),
            ("S1", "chrM", 300, "A", "G", "0/1", "het", 1, False, 5000, None, 0.30, "PASS"),
            ("S1", "chrM", 400, "A", "G", "0/1", "het", 1, False, 5000, None, 0.02, "low_af"),
        ],
    )
    con.execute("INSERT INTO callable VALUES ('S1', 'chrX', 5000000, 5001000)")
    return con


def at(con, chrom, pos, ref, alt, sex):
    return genotype_sites(con, "S1", [Site(chrom, pos, ref, alt)], sex=sex)[0]


def test_a_haploid_call_in_a_man_needs_fewer_reads(sexcon):
    male = at(sexcon, "chrX", 5_000_100, "A", "G", "male")
    assert (male["status"], male["copies"], male["confident"], male["notes"]) == ("hemi", 1, True, [])
    # With the sex unknown the usual depth floor applies: the same call is not confident.
    unknown = at(sexcon, "chrX", 5_000_100, "A", "G", None)
    assert unknown["copies"] is None and not unknown["confident"]
    assert unknown["notes"] == ["DP 7 < 10"]
    # Below the haploid floor it is flagged for a man too.
    low = at(sexcon, "chrY", 3_000_000, "T", "C", "male")
    assert low["copies"] == 1 and low["notes"] == ["DP 3 < 5", "outside the callable regions"]


def test_a_heterozygous_call_where_a_man_has_one_copy_is_flagged(sexcon):
    r = at(sexcon, "chrX", 5_000_200, "C", "T", "male")
    assert r["status"] == "het" and not r["confident"]
    assert r["notes"] == ["heterozygous call where this sample has one copy (possible artefact)"]
    # The same call in a woman, or inside a pseudo-autosomal region in a man, is an ordinary het.
    assert at(sexcon, "chrX", 5_000_200, "C", "T", "female")["confident"]
    par = at(sexcon, "chrX", 1_000_000, "G", "A", "male")
    assert par["copies"] == 2 and par["notes"] == ["outside the callable regions"]


def test_calls_that_contradict_the_sex_are_flagged(sexcon):
    r = at(sexcon, "chrX", 5_000_100, "A", "G", "female")
    assert r["copies"] == 2 and "haploid call where this sample has two copies" in r["notes"]
    y = at(sexcon, "chrY", 3_000_000, "T", "C", "female")
    assert y["copies"] == 0 and "call on chrY in a female sample (possible artefact)" in y["notes"]


def test_reference_on_one_copy_is_shown_as_one_allele(sexcon):
    male = at(sexcon, "chrX", 5_000_500, "A", "T", "male")
    assert (male["status"], male["genotype"], male["copies"], male["confident"]) == ("hom_ref", "A", 1, True)
    female = at(sexcon, "chrX", 5_000_500, "A", "T", "female")
    assert (female["status"], female["genotype"], female["copies"]) == ("hom_ref", "A/A", 2)


def test_mitochondrial_sites_have_no_copy_count(sexcon):
    r = at(sexcon, "chrM", 100, "A", "G", "male")
    assert r["status"] == "hom" and r["copies"] is None and r["notes"] == ["outside the callable regions"]


def test_copies_follow_sex_chromosome_and_par():
    from genomemo.config import expected_copies

    assert expected_copies("male", "chr7", 1000) == 2
    assert expected_copies("male", "chrX", 5_000_000) == 1
    assert expected_copies("male", "chrX", 2_781_479) == 2  # last base of PAR1
    assert expected_copies("male", "chrX", 2_781_480) == 1
    assert expected_copies("male", "chrX", 155_701_383) == 2  # first base of PAR2
    assert expected_copies("female", "chrX", 5_000_000) == 2
    assert expected_copies("male", "chrY", 3_000_000) == 1
    assert expected_copies("female", "chrY", 3_000_000) == 0
    assert expected_copies(None, "chrX", 5_000_000) is None
    assert expected_copies("male", "chrM", 100) is None


def test_a_mitochondrial_call_follows_the_share_of_reads(sexcon):
    """chrM has many copies per cell: the status comes from the read share, not from the GT."""
    sexcon.execute("INSERT INTO callable VALUES ('S1', 'chrM', 1, 16569)")
    nearly_all = at(sexcon, "chrM", 200, "A", "G", "male")  # written 0/1 by the caller, at 99%
    assert (nearly_all["status"], nearly_all["dosage"], nearly_all["gt"], nearly_all["confident"]) == ("hom", 2, "0/1", True)
    mixed = at(sexcon, "chrM", 300, "A", "G", "male")
    assert (mixed["status"], round(mixed["vaf"], 2), mixed["confident"]) == ("het", 0.3, True)
    trace = at(sexcon, "chrM", 400, "A", "G", "male")  # a low share comes with the caller's filter
    assert (trace["status"], trace["confident"], trace["notes"]) == ("het", False, ["FILTER=low_af"])
