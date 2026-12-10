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


def test_a_missing_record_on_chry_in_a_woman_is_never_reference(sexcon):
    """A regions file can list chrY for everyone (a provider's BED does not know the sex). Where a woman has no
    record there, there is no chromosome to read: unknown with the reason, never "same as the reference"."""
    sexcon.execute("INSERT INTO callable VALUES ('S1', 'chrY', 4000000, 4001000)")
    inside = at(sexcon, "chrY", 4_000_500, "A", "G", "female")
    assert (inside["status"], inside["copies"], inside["confident"]) == ("unknown", 0, False)
    assert inside["notes"] == ["no record, and this sample has no copy of this chromosome (registered as female)"]
    outside = at(sexcon, "chrY", 9_000_000, "A", "G", "female")
    assert (outside["status"], outside["notes"]) == ("unknown", inside["notes"])
    # A man reads the same callable position as his one copy of the reference.
    male = at(sexcon, "chrY", 4_000_500, "A", "G", "male")
    assert (male["status"], male["genotype"], male["copies"], male["confident"]) == ("hom_ref", "A", 1, True)


def test_reference_on_one_copy_is_shown_as_one_allele(sexcon):
    male = at(sexcon, "chrX", 5_000_500, "A", "T", "male")
    assert (male["status"], male["genotype"], male["copies"], male["confident"]) == ("hom_ref", "A", 1, True)
    female = at(sexcon, "chrX", 5_000_500, "A", "T", "female")
    assert (female["status"], female["genotype"], female["copies"]) == ("hom_ref", "A/A", 2)


def test_mitochondrial_sites_have_no_copy_count(sexcon):
    r = at(sexcon, "chrM", 100, "A", "G", "male")
    assert r["status"] == "hom" and r["copies"] is None and r["notes"] == ["outside the callable regions"]


@pytest.fixture
def hbacon(con):
    """A variant at the stop codon of HBA2 written as homozygous, a heterozygous call beside it, and a
    callable cluster. The `hba` table is added by each test."""
    con.executemany(
        "INSERT INTO calls VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("S1", "chr16", 173_598, "T", "C", "1/1", "hom", 2, False, 14, 40, 1.0, "PASS"),
            ("S1", "chr16", 173_700, "G", "A", "0/1", "het", 1, False, 30, 99, 0.5, "PASS"),
            ("S1", "chr16", 176_800, "C", "T", "1/1", "hom", 2, False, 30, 99, 1.0, "PASS"),
        ],
    )
    con.execute("INSERT INTO callable VALUES ('S1', 'chr16', 160000, 190000)")
    return con


def hba_row(con, haplotypes, status="called"):
    con.execute("CREATE TABLE hba (sample VARCHAR, status VARCHAR, genotype VARCHAR, haplotypes VARCHAR[])")
    con.execute("INSERT INTO hba VALUES ('S1', ?, ?, ?)", [status, "/".join(haplotypes), haplotypes])


def test_a_homozygous_call_opposite_an_alpha_globin_deletion_is_one_copy(hbacon):
    hba_row(hbacon, ["-α3.7", "αα"])
    g = one(hbacon, "S1", "chr16", 173_598, "T", "C")
    assert (g["status"], g["dosage"], g["copies"], g["genotype"]) == ("hemi", 1, 1, "C")
    assert g["confident"]  # the call is sound; what changes is how many copies it stands for
    assert any("-α3.7" in n and "one copy" in n for n in g["notes"])
    # HBA1 lies outside what -α3.7 takes on that chromosome: two copies, read as before
    g = one(hbacon, "S1", "chr16", 176_800, "C", "T")
    assert (g["status"], g["copies"], g["notes"]) == ("hom", 2, [])


def test_reference_and_heterozygous_calls_follow_the_one_copy(hbacon):
    hba_row(hbacon, ["--SEA", "αα"])
    g = one(hbacon, "S1", "chr16", 173_650, "A", "G")
    assert (g["status"], g["genotype"], g["copies"], g["confident"]) == ("hom_ref", "A", 1, True)
    g = one(hbacon, "S1", "chr16", 173_700, "G", "A")
    assert not g["confident"]
    assert "heterozygous call where this sample has one copy (possible artefact)" in g["notes"]
    assert one(hbacon, "S1", "chr16", 176_800, "C", "T")["status"] == "hemi"  # --SEA takes HBA1 too


def test_a_stretch_both_chromosomes_lack_is_never_reference(hbacon):
    hba_row(hbacon, ["-α3.7", "--SEA"])
    g = one(hbacon, "S1", "chr16", 173_650, "A", "G")
    assert (g["status"], g["copies"], g["confident"]) == ("unknown", 0, False)
    g = one(hbacon, "S1", "chr16", 173_598, "T", "C")
    assert not g["confident"] and any("no copy of this stretch" in n for n in g["notes"])


@pytest.mark.parametrize("change", ["no_table", "low_confidence", "no_deletion"])
def test_without_a_called_deletion_the_cluster_is_read_as_two_copies(hbacon, change):
    if change == "low_confidence":
        hba_row(hbacon, ["-α3.7", "αα"], status="low_confidence")
    elif change == "no_deletion":
        hba_row(hbacon, ["αα", "αα"])
    g = one(hbacon, "S1", "chr16", 173_598, "T", "C")
    assert (g["status"], g["copies"], g["notes"]) == ("hom", 2, [])


def test_a_gene_s_variant_list_reads_the_same_one_copy(hbacon):
    from genomemo.queries import gene_variants

    hbacon.execute("ALTER TABLE calls ADD COLUMN vtype VARCHAR")
    hbacon.execute("ALTER TABLE calls ADD COLUMN in_callable BOOLEAN")
    hbacon.execute("""CREATE TABLE csq (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gene VARCHAR, consequence VARCHAR,
                      impact VARCHAR, aa_change VARCHAR, dna_change VARCHAR, transcript_id VARCHAR)""")
    hbacon.execute("INSERT INTO csq VALUES ('chr16', 173598, 'T', 'C', 'HBA2', 'stop_lost', 'HIGH', NULL, NULL, 'T1')")
    hbacon.execute("""CREATE TABLE clinvar (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, rsid VARCHAR, sig VARCHAR,
                      stars INTEGER, conditions VARCHAR, variation_id INTEGER)""")
    hba2 = {"symbol": "HBA2", "chrom": "chr16", "start_pos": 172_021, "end_pos": 173_910}
    (v,) = gene_variants(hbacon, hba2, "S1")  # no table hba: the VCF's "homozygous" stands
    assert v["zygosity"] == "hom" and "opposite_deletion" not in v
    hba_row(hbacon, ["-α4.2", "αα"])
    (v,) = gene_variants(hbacon, hba2, "S1")
    assert (v["zygosity"], v["opposite_deletion"]) == ("hemi", "-α4.2")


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


# --- genes with a near-identical copy (genotype.PARALOG_REGIONS)


@pytest.fixture
def paracon(con):
    """S1 with callable sequence over GBA1 and its neighbourhood, and one call inside the masked stretch."""
    con.execute("INSERT INTO callable VALUES ('S1', 'chr1', 155230000, 155240000)")
    con.execute("INSERT INTO callable VALUES ('S1', 'chr6', 32030000, 32045000), ('S1', 'chr7', 5970000, 5995000)")
    con.execute("INSERT INTO calls VALUES ('S1', 'chr1', 155235217, 'C', 'G', '0/1', 'het', 1, false, 30, 99, 0.5, 'PASS')")
    return con


def test_no_record_where_a_pseudogene_can_hide_the_variant_is_unknown_not_reference(paracon):
    r = one(paracon, "S1", "chr1", 155235252, "A", "G")  # callable, no record, inside GBA1 exons 9-11
    assert r["status"] == "unknown" and r["dosage"] is None and r["genotype"] is None and not r["confident"]
    assert "GBA1" in r["notes"][0] and "GBAP1" in r["notes"][0] and "not reference" in r["notes"][0]
    assert r["in_callable"] is True  # the regions themselves are unchanged: only the reading of "no record" is


def test_the_same_gene_outside_the_shared_stretch_is_still_reference(paracon):
    r = one(paracon, "S1", "chr1", 155238000, "A", "G")  # GBA1, but not exons 9-11
    assert r["status"] == "hom_ref" and r["confident"]


def test_a_call_inside_the_shared_stretch_is_kept_with_a_note(paracon):
    r = one(paracon, "S1", "chr1", 155235217, "C", "G")
    assert r["status"] == "het" and not r["confident"]
    assert any("may rest on reads of the other copy" in n for n in r["notes"])


def test_a_deletion_that_reaches_into_the_shared_stretch_is_masked_too(paracon):
    r = one(paracon, "S1", "chr1", 155234595, "ACGTACGTAC", "A")  # REF span ends inside the stretch
    assert r["status"] == "unknown"
    assert one(paracon, "S1", "chr1", 155234590, "ACGTACGTAC", "A")["status"] == "hom_ref"  # ends just before it


@pytest.mark.parametrize(("chrom", "pos", "gene"), [("chr6", 32040000, "CYP21A2"), ("chr7", 5982900, "PMS2"),
                                                    ("chr7", 5992000, "PMS2")])  # fmt: skip
def test_pms2_and_cyp21a2_are_masked(paracon, chrom, pos, gene):
    r = one(paracon, "S1", chrom, pos, "A", "G")
    assert r["status"] == "unknown" and gene in r["notes"][0]


def test_pms2_exon_10_has_no_copy_and_is_read_normally(paracon):
    assert one(paracon, "S1", "chr7", 5989900, "A", "G")["status"] == "hom_ref"


def test_the_mask_covers_the_stretch_the_gba1_caller_checks():
    from genomemo.genotype import PARALOG_REGIONS, paralog_region
    from genomemo.reads import gba1

    chrom, start, end = gba1.HOMOLOGY_REGIONS[0]
    assert (chrom, start, end, "GBA1", "GBAP1") in PARALOG_REGIONS
    for site in gba1.RECOMBINANT_SITES["c.1263del+RecTL"]:  # every allele-naming site of the caller is inside
        c, pos, ref, _ = site.split(":")
        assert paralog_region(c, int(pos), len(ref)) == ("GBA1", "GBAP1")


def test_gene_coverage_counts_the_shared_stretch_as_not_assessable():
    """The gene page must not say "assessable" where `genotype_sites` says unknown."""
    from genomemo.queries import gene_coverage

    c = duckdb.connect()
    c.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    c.execute("INSERT INTO callable VALUES ('S1', 'chr1', 155230000, 155240000), ('S1', 'chr2', 1, 5000)")
    c.execute("CREATE TABLE cds (transcript_id VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    c.execute("""INSERT INTO cds VALUES ('T1', 'chr1', 155235001, 155235100),   -- inside the GBA1 exon 9-11 stretch
                                        ('T1', 'chr1', 155236151, 155236250),   -- half inside (its last base is 155236200)
                                        ('T1', 'chr1', 155238001, 155238200),   -- outside
                                        ('T2', 'chr2', 1001, 1400)""")
    c.execute("CREATE TABLE clinvar (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, is_plp BOOLEAN, genes VARCHAR[])")
    c.execute("""INSERT INTO clinvar VALUES ('chr1', 155235252, 'A', 'G', true, ['GBA1']),
                                            ('chr1', 155236195, 'ACGTACGTAC', 'A', true, ['GBA1']),  -- starts inside
                                            ('chr1', 155238100, 'C', 'T', true, ['GBA1']),
                                            ('chr1', 155238150, 'C', 'T', false, ['GBA1']),
                                            ('chr2', 1200, 'C', 'T', true, ['OTHER'])""")
    gba1 = gene_coverage(c, {"symbol": "GBA1", "canonical_transcript": "T1"}, "S1")
    assert gba1["paralog"] == "GBAP1" and gba1["paralog_cds_bp"] == 150 and gba1["plp_in_paralog"] == 2
    assert gba1["cds_bp"] == 400 and gba1["cds_callable_pct"] == 62.5  # 250 of 400 bases
    assert gba1["plp_known"] == 3 and gba1["plp_assessable"] == 1
    other = gene_coverage(c, {"symbol": "OTHER", "canonical_transcript": "T2"}, "S1")  # a gene without a copy is unchanged
    assert other["paralog"] is None and other["paralog_cds_bp"] == 0 and other["plp_in_paralog"] == 0
    assert other["cds_callable_pct"] == 100.0 and other["plp_assessable"] == 1
    nodata = gene_coverage(c, {"symbol": "GBA1", "canonical_transcript": "T1"}, "S2")  # no callable regions at all
    assert nodata["cds_callable_pct"] is None and nodata["plp_in_paralog"] == 2


# --- stretches that short reads misread (genotype.MISREAD_REGIONS)


@pytest.fixture
def orfcon(con):
    """S1 with callable sequence over the end of RPGR, and one call in the middle of its exon ORF15."""
    con.execute("INSERT INTO callable VALUES ('S1', 'chrX', 38280000, 38290000)")
    con.execute("INSERT INTO calls VALUES ('S1', 'chrX', 38286200, 'T', 'C', '0/1', 'het', 1, false, 30, 99, 0.5, 'PASS')")
    return con


def test_no_record_in_the_middle_of_orf15_is_unknown_not_reference(orfcon):
    r = one(orfcon, "S1", "chrX", 38286000, "A", "G")  # callable, no record
    assert r["status"] == "unknown" and r["dosage"] is None and r["genotype"] is None and not r["confident"]
    assert "RPGR" in r["notes"][0] and "ORF15" in r["notes"][0] and "not reference" in r["notes"][0]
    assert r["in_callable"] is True  # the regions themselves are unchanged: only the reading of "no record" is


def test_the_ends_of_orf15_and_the_rest_of_rpgr_are_still_reference(orfcon):
    for pos in (38285560, 38285609, 38286889, 38287200, 38288000):  # ORF15 outside its middle; the exon before it
        assert one(orfcon, "S1", "chrX", pos, "A", "G")["status"] == "hom_ref", pos
    for pos in (38285610, 38286888):  # the first and the last base of the stretch
        assert one(orfcon, "S1", "chrX", pos, "A", "G")["status"] == "unknown", pos


def test_a_call_in_the_middle_of_orf15_is_kept_with_a_note(orfcon):
    r = one(orfcon, "S1", "chrX", 38286200, "T", "C")
    assert r["status"] == "het" and not r["confident"]
    assert any("often give another sequence" in n for n in r["notes"])


def test_a_deletion_that_reaches_into_the_middle_of_orf15_is_masked_too(orfcon):
    assert one(orfcon, "S1", "chrX", 38285605, "ACGTACGTAC", "A")["status"] == "unknown"  # REF span ends inside it
    assert one(orfcon, "S1", "chrX", 38285600, "ACGTACGTAC", "A")["status"] == "hom_ref"  # ends on the base before it


def test_a_bulk_lookup_reads_the_middle_of_orf15_the_same_way(orfcon, monkeypatch):
    from genomemo import genotype

    monkeypatch.setattr(genotype, "BULK_SITES", 1)  # the as-of join a panel or the carrier screen goes through
    sites = [Site("chrX", 38286000, "A", "G"), Site("chrX", 38287200, "A", "G"), Site("chrX", 38286200, "T", "C")]
    assert [r["status"] for r in genotype_sites(orfcon, "S1", sites)] == ["unknown", "hom_ref", "het"]


def test_gene_coverage_counts_the_middle_of_orf15_as_not_assessable():
    from genomemo.genotype import MISREAD_REGIONS
    from genomemo.queries import gene_coverage

    ((chrom, start, end, gene, what),) = MISREAD_REGIONS
    assert (chrom, gene, end - start + 1) == ("chrX", "RPGR", 1279) and "ORF15" in what
    c = duckdb.connect()
    c.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    c.execute("INSERT INTO callable VALUES ('S1', 'chrX', 38285000, 38286500), ('S1', 'chrX', 38287000, 38289000)")
    c.execute("CREATE TABLE cds (transcript_id VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    c.execute("""INSERT INTO cds VALUES ('T1', 'chrX', 38285540, 38287245),   -- ORF15: 1,706 coding bases
                                        ('T1', 'chrX', 38287861, 38288041)   -- the exon before it: 181""")
    c.execute("CREATE TABLE clinvar (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, is_plp BOOLEAN, genes VARCHAR[])")
    c.execute("""INSERT INTO clinvar VALUES ('chrX', 38286000, 'A', 'G', true, ['RPGR']),          -- in the stretch
                                            ('chrX', 38285605, 'ACGTACGTAC', 'A', true, ['RPGR']),  -- reaches into it
                                            ('chrX', 38285560, 'C', 'T', true, ['RPGR']),          -- ORF15, outside it
                                            ('chrX', 38286950, 'C', 'T', true, ['RPGR']),          -- ORF15, not callable
                                            ('chrX', 38288000, 'C', 'T', true, ['RPGR'])""")
    r = gene_coverage(c, {"symbol": "RPGR", "canonical_transcript": "T1"}, "S1")
    assert r["paralog"] is None and r["paralog_cds_bp"] == 0
    assert "ORF15" in r["misread"] and r["misread_cds_bp"] == 1279 and r["plp_in_misread"] == 2
    # callable coding bases: 38285540-38286500 (961) + 38287000-38287245 (246) + 181, less 38285610-38286500 (891)
    assert r["cds_bp"] == 1887 and r["cds_callable_pct"] == round(100 * (961 + 246 + 181 - 891) / 1887, 2)
    assert r["plp_known"] == 5 and r["plp_assessable"] == 2


def test_the_two_callable_lookups_agree(monkeypatch):
    """The as-of form used for panels must give what the plain join gives, also where intervals overlap, repeat,
    share a start, nest, touch, or lie on another chromosome or in another sample."""
    import random

    from genomemo import genotype

    c = duckdb.connect()
    c.execute("CREATE TABLE calls (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gt VARCHAR, "
              "zygosity VARCHAR, dosage INTEGER, phased BOOLEAN, dp INTEGER, gq INTEGER, vaf DOUBLE, filter VARCHAR)")
    c.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    rng = random.Random(7)
    rows = []
    for chrom in ("chr1", "chr2"):
        for _ in range(400):
            start = rng.randrange(1, 20_000)
            rows.append(("S1", chrom, start, start + rng.choice([0, 0, 1, 2, 5, 40, 300])))
    for _ in range(300):  # many intervals that share a start and differ in their end, in no order
        start = rng.randrange(40_000, 60_000)
        rows += [("S1", "chr2", start, start + rng.randrange(0, 400)) for _ in range(rng.choice([2, 3, 5]))]
    # chr5 holds only these, so its answers can be worked out by hand
    rows += [("S1", "chr5", 100, 100), ("S1", "chr5", 100, 900), ("S1", "chr5", 100, 300),  # one start, three ends
             ("S1", "chr5", 950, 960), ("S1", "chr5", 961, 970),  # touching: no single interval holds 958-963
             ("S1", "chr5", 30_000, 31_000), ("S1", "chr5", 30_200, 30_300),  # nested: the inner one starts later
             ("S1", "chr5", 30_000, 31_000),  # a repeat
             ("S2", "chr1", 1, 50_000), ("S2", "chr5", 1, 50_000),  # another sample's intervals
             ("S1", "chr3", 1, 50_000)]  # a chromosome no site is on
    c.executemany("INSERT INTO callable VALUES (?, ?, ?, ?)", rows)
    sites = [("chr5", 958, "ACGTAC", "A"), ("chr5", 30_250, "A", "G"), ("chr5", 30_290, "A" * 30, "A"),
             ("chr5", 100, "A", "G"), ("chr5", 99, "A", "G"), ("chr5", 850, "A" * 51, "A"), ("chr5", 850, "A" * 52, "A"),
             ("chr4", 10, "A", "G")]
    for chrom in ("chr1", "chr2"):
        for _ in range(1500):
            sites.append((chrom, rng.randrange(1, 21_000), "A" * rng.choice([1, 1, 1, 2, 3, 8, 60]), "G"))
    for _ in range(3000):
        sites.append(("chr2", rng.randrange(40_000, 60_500), "A" * rng.choice([1, 1, 5, 40, 150]), "G"))
    select = "SELECT * FROM (VALUES " + ", ".join(
        f"({i}, NULL, '{ch}', {pos}, '{ref}', '{alt}')" for i, (ch, pos, ref, alt) in enumerate(sites)) + ")"

    def run(threshold):
        monkeypatch.setattr(genotype, "BULK_SITES", threshold)
        return [(r["status"], r["in_callable"]) for r in genotype.genotype_sites_from(c, "S1", select, sex=None)]

    plain, bulk = run(10**9), run(1)
    assert plain == bulk
    seen = {x for _, x in plain}
    assert seen == {True, False}  # both answers occur, so the comparison is not empty
    by_site = dict(zip(sites, bulk))
    assert by_site[("chr5", 958, "ACGTAC", "A")] == ("unknown", False)  # spans two touching intervals
    assert by_site[("chr5", 30_290, "A" * 30, "A")] == ("hom_ref", True)  # past the inner interval, inside the outer
    assert by_site[("chr5", 850, "A" * 51, "A")] == ("hom_ref", True) and by_site[("chr5", 850, "A" * 52, "A")][1] is False
    assert by_site[("chr5", 100, "A", "G")] == ("hom_ref", True) and by_site[("chr5", 30_250, "A", "G")] == ("hom_ref", True)
    assert by_site[("chr5", 99, "A", "G")][1] is False and by_site[("chr4", 10, "A", "G")][1] is False



# --- reference as a hint (table callable_weak)


@pytest.fixture
def weakcon(con):
    """S1: callable chr1 1-1000 (from `con`), 1002-2000, 2100-2200 and 2201-2300; weak bases 1001, 2001 and a
    stretch inside GBA1's shared exons. S2 has weak bases of its own that must not serve S1."""
    con.execute("CREATE TABLE callable_weak (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER, reason VARCHAR)")
    con.execute("INSERT INTO callable VALUES ('S1','chr1',1002,2000), ('S1','chr1',2100,2200), ('S1','chr1',2201,2300)")
    con.execute(
        "INSERT INTO callable_weak VALUES ('S1','chr1',1001,1001,'low_gq'), ('S1','chr1',2001,2001,'low_gq'), "
        "('S1','chr1',155235200,155235300,'low_gq'), ('S2','chr1',3000,3100,'low_gq'), ('S1','chr1',4999,5001,'low_gq')"
    )
    return con


def test_no_record_on_a_weak_base_is_unknown_with_a_hint_of_reference(weakcon):
    r = one(weakcon, "S1", "chr1", 1001, "A", "G")
    assert r["status"] == "unknown" and r["dosage"] is None and r["genotype"] is None and not r["confident"]
    assert r["reference_hint"] == "low_gq" and r["in_callable"] is False
    assert "probably reference" in r["notes"][0] and "hint" in r["notes"][0]


def test_a_span_over_callable_and_weak_bases_is_a_hint_only_when_wholly_held(weakcon):
    assert one(weakcon, "S1", "chr1", 1000, "ACG", "A")["reference_hint"] == "low_gq"  # 1000 | 1001 | 1002
    r = one(weakcon, "S1", "chr1", 2000, "ACGT", "A")  # 2000, weak 2001, then nothing at 2002-2003
    assert r["status"] == "unknown" and r["reference_hint"] is None
    assert r["notes"] == ["no record and the site is outside the callable regions"]


def test_no_hint_without_a_weak_base(weakcon):
    assert one(weakcon, "S1", "chr1", 3050, "A", "G")["reference_hint"] is None  # another sample's weak bases
    r = one(weakcon, "S1", "chr1", 2200, "AC", "A")  # two callable intervals that touch, no weak base between
    assert r["status"] == "unknown" and r["reference_hint"] is None
    assert one(weakcon, "S1", "chr1", 600, "A", "G")["reference_hint"] is None  # callable: plain reference
    assert one(weakcon, "S1", "chr1", 600, "A", "G")["status"] == "hom_ref"


def test_a_record_on_a_weak_base_is_read_as_before(weakcon):
    r = one(weakcon, "S1", "chr1", 5000, "A", "T")  # carried, outside the callable regions
    assert r["status"] == "het" and r["reference_hint"] is None and "outside the callable regions" in r["notes"]
    r = one(weakcon, "S1", "chr1", 5000, "A", "G")  # another ALT at the site of that record
    assert r["status"] == "other_allele" and r["reference_hint"] is None


def test_no_hint_where_a_pseudogene_can_hide_the_variant(weakcon):
    r = one(weakcon, "S1", "chr1", 155235252, "A", "G")  # weak base inside GBA1 exons 9-11
    assert r["status"] == "unknown" and r["reference_hint"] is None


def test_no_hint_in_a_stretch_that_short_reads_misread(weakcon):
    weakcon.execute("INSERT INTO callable_weak VALUES ('S1', 'chrX', 38286000, 38286100, 'low_gq')")
    r = one(weakcon, "S1", "chrX", 38286050, "A", "G")  # weak base in the middle of RPGR's exon ORF15
    assert r["status"] == "unknown" and r["reference_hint"] is None
    weakcon.execute("INSERT INTO callable_weak VALUES ('S1', 'chrX', 38287100, 38287100, 'low_gq')")
    assert one(weakcon, "S1", "chrX", 38287100, "A", "G")["reference_hint"] == "low_gq"  # the same exon, outside it


def test_a_panel_gets_no_hints_unless_it_asks(weakcon, monkeypatch):
    from genomemo import genotype

    monkeypatch.setattr(genotype, "BULK_SITES", 1)
    sites = [Site("chr1", 1001, "A", "G"), Site("chr1", 600, "A", "G")]
    assert [r["reference_hint"] for r in genotype_sites(weakcon, "S1", sites)] == [None, None]
    assert [r["reference_hint"] for r in genotype_sites(weakcon, "S1", sites, hints=True)] == ["low_gq", None]
    assert [r["status"] for r in genotype_sites(weakcon, "S1", sites, hints=True)] == ["unknown", "hom_ref"]


def test_without_the_table_nothing_changes(con):
    r = one(con, "S1", "chr1", 3000, "A", "G")
    assert r["status"] == "unknown" and r["reference_hint"] is None
    assert one(con, "S1", "chr1", 100, "A", "G")["reference_hint"] is None
    # and the look-up leaves no result open on the connection: the caller's next statement must run
    genotype_sites(con, "S1", [Site("chr1", 3000, "A", "G")])
    import pyarrow as pa

    con.register("_probe", pa.table({"x": [1]}))
    con.unregister("_probe")
