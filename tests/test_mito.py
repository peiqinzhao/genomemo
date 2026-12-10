"""genomemo.mito on synthetic data only: made-up positions, shares and read counts on a made-up chrM."""

from __future__ import annotations

import shutil
import subprocess

import duckdb
import pytest

from genomemo import mito
from genomemo.mito import Call

# A made-up chrM: A everywhere, a run of five C's then T then C's at 956-965 (as the allele names need), and the
# bases the synthetic allele names below expect.
_SEQ = ["A"] * mito.MT_LENGTH
for p in range(956, 961):
    _SEQ[p - 1] = "C"
_SEQ[961 - 1] = "T"
for p in range(962, 966):
    _SEQ[p - 1] = "C"
for p, b in ((1095, "T"), (1494, "C"), (827, "A"), (1555, "A"), (663, "A"), (302, "A")):
    _SEQ[p - 1] = b
for p in range(303, 310):
    _SEQ[p - 1] = "C"
REFSEQ = "".join(_SEQ)

PHENO = {"gene": "MT-RNR1", "namedAlleles": [
    {"name": "Reference", "functionValue": "Normal risk of aminoglycoside-induced hearing loss"},
    {"name": "m.663A>G", "functionValue": "Uncertain risk of aminoglycoside-induced hearing loss"},
    {"name": "m.827A>G", "functionValue": "Normal risk of aminoglycoside-induced hearing loss"},
    {"name": "m.960C>del", "functionValue": "Uncertain risk of aminoglycoside-induced hearing loss"},
    {"name": "m.961T>del", "functionValue": "Uncertain risk of aminoglycoside-induced hearing loss"},
    {"name": "m.961T>del+Cn", "functionValue": "Uncertain risk of aminoglycoside-induced hearing loss"},
    {"name": "m.1095T>C", "functionValue": "Increased risk of aminoglycoside-induced hearing loss"},
    {"name": "m.1494C>T", "functionValue": "Increased risk of aminoglycoside-induced hearing loss"},
    {"name": "m.1555A>G", "functionValue": "Increased risk of aminoglycoside-induced hearing loss"},
]}  # fmt: skip
ALLELES = mito.named_alleles(PHENO, REFSEQ)
BY_NAME = {a.name: a for a in ALLELES}


def _gs(status_of: dict[str, str] | None = None, default: str = "hom_ref") -> dict[str, dict]:
    status_of = status_of or {}
    return {a.name: {"status": status_of.get(a.name, default), "overlapping": None} for a in ALLELES if a.pos}


def _call(name: str, share: float, filt: str = "PASS", ad_alt: int = 3000, dp: int = 6000) -> Call:
    a = BY_NAME[name]
    return Call(a.pos, a.ref, a.alt, share, filt, dp, ad_alt, True)


# --- allele names ------------------------------------------------------------------------------------------


def test_names_become_left_aligned_vcf_alleles():
    a = BY_NAME["m.1555A>G"]
    assert (a.pos, a.ref, a.alt) == (1555, "A", "G")
    # a C deleted from the run 956-960 is written at its left end, anchored on the A at 955
    assert (BY_NAME["m.960C>del"].pos, BY_NAME["m.960C>del"].ref, BY_NAME["m.960C>del"].alt) == (955, "AC", "A")
    assert (BY_NAME["m.961T>del"].pos, BY_NAME["m.961T>del"].ref, BY_NAME["m.961T>del"].alt) == (960, "CT", "C")
    assert BY_NAME["m.961T>del+Cn"].pos is None  # a rule, not one allele
    assert BY_NAME["m.1555A>G"].risk == "increased" and BY_NAME["m.827A>G"].risk == "normal"
    assert BY_NAME["m.663A>G"].risk == "uncertain"
    assert "Reference" not in BY_NAME


def test_a_name_that_contradicts_the_reference_stops():
    with pytest.raises(ValueError):
        mito.normalise_name("m.1555G>A", REFSEQ)


# --- MT-RNR1 call --------------------------------------------------------------------------------------------


def test_no_mitochondrial_data_is_no_data_never_reference():
    r = mito.call_mt_rnr1("no_data", ALLELES, {}, [], {})
    assert r.status == "no_data" and r.allele is None


def test_all_positions_read_and_none_carried_is_reference():
    r = mito.call_mt_rnr1("ok", ALLELES, _gs(), [], {})
    assert (r.status, r.allele, r.doubt) == ("called", "Reference", False)
    assert "does not mean no risk" in r.note


def test_homoplasmic_increased_risk_allele_is_called():
    c = _call("m.1555A>G", 0.998)
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.1555A>G": "hom"}), [c], {c.key: []})
    assert (r.status, r.allele, r.risk) == ("called", "m.1555A>G", "increased")


def test_clean_heteroplasmy_is_called_like_a_homoplasmic_variant():
    c = _call("m.1494C>T", 0.31)
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.1494C>T": "het"}), [c], {c.key: []})
    assert (r.status, r.allele) == ("called", "m.1494C>T")
    assert "heteroplasmic: 31%" in r.note


def test_heteroplasmy_with_a_soft_flag_is_passed_with_a_doubt():
    c = _call("m.1555A>G", 0.2, ad_alt=8)
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.1555A>G": "het"}), [c], {c.key: ["few_reads"]})
    assert (r.status, r.allele, r.doubt) == ("low_confidence", "m.1555A>G", True)


def test_increased_risk_allele_below_the_floor_blocks_the_call():
    c = _call("m.1555A>G", 0.03)
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.1555A>G": "het"}), [c], {c.key: []})
    assert r.status == "no_call" and r.allele is None
    assert "below the 10%" in r.reason and "clinical test" in r.reason


def test_increased_risk_allele_that_looks_like_an_artefact_blocks_the_call():
    c = _call("m.1095T>C", 0.4)
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.1095T>C": "het"}), [c], {c.key: ["strand_bias"]})
    assert r.status == "no_call" and "strand_bias" in r.reason


def test_homoplasmic_call_ignores_length_and_read_flags_but_not_the_filter():
    assert mito.hard_flags(0.99, ["length_in_repeat", "strand_bias"]) == []
    assert mito.hard_flags(0.99, ["caller_filter"]) == ["caller_filter"]
    assert mito.hard_flags(0.5, ["length_in_repeat", "few_reads"]) == ["length_in_repeat"]


def test_unreadable_increased_risk_position_gives_no_call():
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.1555A>G": "unknown"}), [], {})
    assert r.status == "no_call" and "m.1555A>G" in r.reason and r.unread == ["m.1555A>G"]


def test_unreadable_uncertain_position_gives_reference_with_a_doubt():
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.663A>G": "unknown"}), [], {})
    assert (r.status, r.allele, r.doubt) == ("low_confidence", "Reference", True)
    assert "same dosing advice" in r.note


def test_chrm_calls_without_callable_regions_never_give_reference():
    r = mito.call_mt_rnr1("no_callable", ALLELES, _gs(default="unknown"), [], {})
    assert r.status == "no_call" and "no callable region" in r.reason
    # but a carried increased-risk allele is evidence on its own
    c = _call("m.1555A>G", 0.99)
    gs = _gs({"m.1555A>G": "hom"}, default="unknown")
    r = mito.call_mt_rnr1("no_callable", ALLELES, gs, [c], {c.key: []})
    assert r.allele == "m.1555A>G" and r.status == "low_confidence"


def test_a_skipped_chrm_is_no_call():
    r = mito.call_mt_rnr1("no_chrm_calls", ALLELES, _gs(), [], {})
    assert r.status == "no_call" and "skipped chrM" in r.reason


def test_two_named_alleles_send_the_riskier_one_and_name_the_other():
    a, b = _call("m.827A>G", 0.99), _call("m.1555A>G", 0.99)
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.827A>G": "hom", "m.1555A>G": "hom"}), [a, b], {a.key: [], b.key: []})
    assert r.allele == "m.1555A>G" and "m.827A>G" in r.note and "/" not in r.allele
    assert r.doubt  # the other allele has another risk class


def test_t_deletion_with_c_insertion_is_the_combined_allele():
    t = _call("m.961T>del", 0.99)
    ins = Call(955, "A", "ACC", 0.98, "PASS", 6000, 5900, True)
    r = mito.call_mt_rnr1("ok", ALLELES, _gs({"m.961T>del": "hom"}), [t, ins], {t.key: [], ins.key: []})
    assert r.allele == "m.961T>del+Cn" and r.risk == "uncertain"


def test_other_variant_on_a_named_position():
    gs = _gs({"m.663A>G": "other_allele"})
    gs["m.663A>G"]["overlapping"] = "chrM:663 A>C [1]"
    r = mito.call_mt_rnr1("ok", ALLELES, gs, [], {})
    assert (r.allele, r.status) == ("Reference", "called") and "663" in r.note  # uncertain-risk position: a note
    gs = _gs({"m.1555A>G": "other_allele"})
    gs["m.1555A>G"]["overlapping"] = "chrM:1555 A>C [1]"
    r = mito.call_mt_rnr1("ok", ALLELES, gs, [], {})
    assert (r.allele, r.status) == ("Reference", "low_confidence") and "1555" in r.note


# --- PharmCAT outside call ---------------------------------------------------------------------------------


def _stored(con, **values):
    cols = {c: t for c, t in mito.SUMMARY_SCHEMA}
    con.execute(f"CREATE OR REPLACE TABLE {mito.TABLE} (sample VARCHAR, "
                + ", ".join(f"{c} {t}" for c, t in cols.items()) + ")")  # fmt: skip
    row = {c: None for c in cols} | values
    con.execute(f"INSERT INTO {mito.TABLE} VALUES (?, {', '.join('?' for _ in cols)})", ["S1", *row.values()])


def test_outside_call_is_one_allele_with_the_m_prefix():
    con = duckdb.connect()
    _stored(con, mt_rnr1_status="called", mt_rnr1_allele="m.1555A>G", input="reads", pharmcat_version="3.4.0")
    [oc] = mito.pharmcat_outside_calls(con, "S1")
    assert oc.usable and oc.tsv_line() == "MT-RNR1\tm.1555A>G"
    assert oc.origin == "mito" and "read-checked" in oc.tool  # pgx_genes.call_from says where it came from


def test_no_call_gives_pharmcat_nothing_and_a_reason():
    con = duckdb.connect()
    _stored(con, mt_rnr1_status="no_call", mt_rnr1_reason="not readable")
    [oc] = mito.pharmcat_outside_calls(con, "S1")
    assert not oc.usable and oc.reason == mito.REASON_PREFIX + "not readable"
    assert mito.pharmcat_outside_calls(con, "S2") == []  # never run: PharmCAT's own "not called" stands


# --- artefact flags ----------------------------------------------------------------------------------------


def test_vcf_flags():
    ins = Call(302, "A", "ACC", 0.6, "PASS", 5000, 3000, True)
    assert "length_in_repeat" in mito.vcf_flags(ins, REFSEQ)
    snv = Call(2000, "A", "G", 0.3, "PASS", 5000, 1500, True)
    assert mito.vcf_flags(snv, REFSEQ) == []
    assert mito.vcf_flags(Call(2000, "A", "G", 0.3, "base_quality", 5000, 1500, True), REFSEQ) == ["caller_filter"]
    assert mito.vcf_flags(Call(2000, "A", "G", 0.3, "PASS", 50, 15, True), REFSEQ) == ["few_reads"]
    assert mito.vcf_flags(Call(2000, "A", "G", 0.3, "PASS", 5000, 6, True), REFSEQ) == ["few_reads"]
    assert mito.vcf_flags(Call(2000, "A", "G", 0.3, "PASS", 5000, 1500, False), REFSEQ) == ["outside_callable"]
    assert mito.vcf_flags(Call(3107, "A", "G", 0.3, "PASS", 5000, 1500, True), REFSEQ) == ["length_in_repeat"]
    g = {snv.key: {"common_low_heteroplasmy": True}}
    assert mito.vcf_flags(snv, REFSEQ, g) == ["common_low_level"]


def test_read_flags():
    clean = {"alt_reads": 300, "ref_reads": 700, "alt_fwd": 140, "ref_fwd": 360, "nm_excess": 0.05,
             "mate_elsewhere_alt": 0.01, "mate_elsewhere_ref": 0.01}  # fmt: skip
    assert mito.read_flags(clean) == []
    assert mito.read_flags(clean | {"alt_fwd": 295}) == ["strand_bias"]
    # both strands skewed alike (e.g. near the end of the reference) is not strand bias
    assert mito.read_flags(clean | {"alt_fwd": 295, "ref_fwd": 690}) == []
    assert mito.read_flags(clean | {"nm_excess": 2.4}) == ["nuclear_copy"]
    assert mito.read_flags(clean | {"mate_elsewhere_alt": 0.4, "mate_elsewhere_ref": 0.02}) == ["nuclear_copy"]
    assert mito.read_flags(None) == []


def test_status_of_heteroplasmic_calls():
    assert mito.status_of([]) == "heteroplasmy"
    assert mito.status_of(["few_reads"]) == "uncertain"
    assert mito.status_of(["few_reads", "strand_bias"]) == "likely_artefact"


def test_states_follow_the_floor_and_the_homoplasmic_cut():
    assert [mito.state_of(x) for x in (0.99, 0.95, 0.5, 0.10, 0.09, None)] == [
        "homoplasmic", "homoplasmic", "heteroplasmic", "heteroplasmic", "low_level", "unknown_share"]  # fmt: skip


def test_base_at_walks_the_cigar():
    # read starts at 100: 5 matched, 2 inserted, 3 matched, 2 deleted, 5 matched
    seq, qual = "AAAAAGGCCCTTTTT", "I" * 15
    assert mito._base_at(100, "5M2I3M2D5M", seq, qual, 104) == ("A", 40)
    assert mito._base_at(100, "5M2I3M2D5M", seq, qual, 105) == ("C", 40)
    assert mito._base_at(100, "5M2I3M2D5M", seq, qual, 108) is None  # deleted
    assert mito._base_at(100, "5M2I3M2D5M", seq, qual, 110) == ("T", 40)
    assert mito._base_at(100, "2S5M", "GGAAAAA", "IIIIIII", 100) == ("A", 40)


# --- disease tiers -----------------------------------------------------------------------------------------


def _cv(**kw):
    return {"sig": "P", "is_plp": True, "conflicting_with_plp": False, "stars": 3} | kw


def test_disease_tiers():
    assert mito.disease_tier(_cv(), "homoplasmic", [], None)[0] == "act"
    assert mito.disease_tier(_cv(), "heteroplasmic", [], None)[0] == "act"
    assert mito.disease_tier(_cv(stars=1), "heteroplasmic", [], None)[0] == "look"
    assert mito.disease_tier(_cv(stars=0), "homoplasmic", [], None)[0] == "review"
    assert mito.disease_tier(_cv(), "low_level", [], None)[0] == "check"
    assert mito.disease_tier(_cv(), "heteroplasmic", ["strand_bias"], None)[0] == "check"
    assert mito.disease_tier(_cv(), "homoplasmic", ["length_in_repeat"], None)[0] == "act"
    common = {"gnomad_af_hom": 0.002, "gnomad_af_hom_eas": 0.03, "gnomad_an_eas": 1500}
    assert mito.disease_tier(_cv(), "homoplasmic", [], common)[0] == "review"
    assert mito.disease_tier(_cv(), "homoplasmic", [], common | {"gnomad_an_eas": 200})[0] == "act"
    assert mito.disease_tier(_cv(sig="drug_response", is_plp=False), "homoplasmic", [], None)[0] == "info"


# --- one sample from a synthetic lake ------------------------------------------------------------------------


def _lake() -> duckdb.DuckDBPyConnection:
    con = duckdb.connect()
    con.execute("CREATE TABLE calls (sample VARCHAR, chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gt VARCHAR, "
                "zygosity VARCHAR, dosage INTEGER, phased BOOLEAN, dp INTEGER, gq INTEGER, vaf DOUBLE, filter VARCHAR, "
                "ad_ref INTEGER, ad_alt INTEGER, in_callable BOOLEAN)")  # fmt: skip
    rows = [
        # S1: a homoplasmic variant, a clean heteroplasmy, a low-level call, a length variant, and a ClinVar P allele
        ("S1", "chrM", 1000, "A", "G", "1/1", "hom", 2, False, 6000, None, 0.999, "PASS", 6, 5994, True),
        ("S1", "chrM", 2000, "A", "G", "0/1", "het", 1, False, 6000, None, 0.30, "PASS", 4200, 1800, True),
        ("S1", "chrM", 2500, "A", "C", "0/1", "het", 1, False, 6000, None, 0.04, "PASS", 5760, 240, True),
        ("S1", "chrM", 302, "A", "ACC", "0/1", "het", 1, False, 4000, None, 0.60, "PASS", 1600, 2400, True),
        ("S1", "chrM", 3000, "A", "T", "0/1", "het", 1, False, 6000, None, 0.45, "PASS", 3300, 2700, True),
        # S3: chrM calls but no callable chrM
        ("S3", "chrM", 1000, "A", "G", "1/1", "hom", 2, False, 6000, None, 0.999, "PASS", 6, 5994, None),
        # S4: chr1 only
        ("S4", "chr1", 1000, "A", "G", "0/1", "het", 1, False, 30, 50, 0.5, "PASS", 15, 15, True),
    ]  # fmt: skip
    con.executemany(f"INSERT INTO calls VALUES ({', '.join('?' * 16)})", rows)
    con.execute("CREATE TABLE callable (sample VARCHAR, chrom VARCHAR, start_pos INTEGER, end_pos INTEGER)")
    con.executemany("INSERT INTO callable VALUES (?, ?, ?, ?)",
                    [("S1", "chrM", 1, 3106), ("S1", "chrM", 3108, 16569), ("S3", "chr1", 1, 5000),
                     ("S4", "chr1", 1, 5000)])  # fmt: skip
    con.execute("CREATE TABLE clinvar (chrom VARCHAR, pos INTEGER, ref VARCHAR, alt VARCHAR, gene VARCHAR, "
                "rsid VARCHAR, variation_id BIGINT, sig VARCHAR, is_plp BOOLEAN, conflicting_with_plp BOOLEAN, "
                "stars INTEGER, clnsig VARCHAR, review_status VARCHAR, conditions VARCHAR)")  # fmt: skip
    con.execute("INSERT INTO clinvar VALUES ('chrM', 3000, 'A', 'T', 'MT-XX', NULL, 1, 'P', true, false, 3, "
                "'Pathogenic', 'reviewed by expert panel', 'synthetic condition')")  # fmt: skip
    return con


def test_analyse_one_sample(monkeypatch):
    monkeypatch.setattr(mito, "gnomad_path", lambda: None)
    con = _lake()
    summ, rows = mito.analyse(con, "S1", mt_rnr1_json=PHENO, refseq=REFSEQ)
    assert summ["status"] == "ok" and summ["mt_rnr1_allele"] == "Reference" and summ["mt_rnr1_status"] == "called"
    assert summ["callable_bp"] == mito.MT_LENGTH - 1
    by = {r["pos"]: r for r in rows}
    assert by[2000]["status"] == "heteroplasmy" and by[2000]["kinds"] == ["heteroplasmy"]
    assert by[302]["status"] == "likely_artefact"
    assert 2500 not in by and 1000 not in by  # a low-level call and a homoplasmic one are counted, not listed
    assert summ["n_low_level"] == 1 and summ["n_homoplasmic"] == 1 and summ["n_heteroplasmy"] == 2
    assert by[3000]["tier"] == "act" and "disease" in by[3000]["kinds"] and by[3000]["variation_id"] == "1"
    assert not by[2000]["read_checked"]


def test_analyse_without_chrm_data_and_without_callable_chrm(monkeypatch):
    monkeypatch.setattr(mito, "gnomad_path", lambda: None)
    con = _lake()
    summ, rows = mito.analyse(con, "S4", mt_rnr1_json=PHENO, refseq=REFSEQ)
    assert (summ["status"], summ["mt_rnr1_status"], rows) == ("no_data", "no_data", [])
    summ, _ = mito.analyse(con, "S3", mt_rnr1_json=PHENO, refseq=REFSEQ)
    assert summ["status"] == "no_callable" and summ["mt_rnr1_status"] == "no_call"


# --- reads --------------------------------------------------------------------------------------------------


@pytest.mark.skipif(not shutil.which("samtools"), reason="samtools not installed")
def test_read_evidence_counts_strands_and_extra_mismatches(tmp_path):
    ref = "".join("ACGT"[(i * 7 + i // 3) % 4] for i in range(400))
    fa = tmp_path / "ref.fa"
    fa.write_text(">chrM\n" + ref + "\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    pos = 200  # 1-based; reads of 50 bases starting at 181 cover it at offset 19
    alt = "A" if ref[pos - 1] != "A" else "C"
    lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chrM\tLN:400"]

    def read(i: int, base: str, nm: int, reverse: bool, extra: bool) -> str:
        s = list(ref[180:230])
        s[pos - 181] = base
        if extra:  # a second difference elsewhere in the read, as in a nuclear copy
            s[5] = "A" if s[5] != "A" else "C"
        flag = 16 if reverse else 0
        return f"r{i}\t{flag}\tchrM\t181\t60\t50M\t*\t0\t0\t{''.join(s)}\t{'I' * 50}\tNM:i:{nm}"

    i = 0
    for k in range(40):  # reference reads, both strands
        lines.append(read(i, ref[pos - 1], 0, k % 2 == 0, False))
        i += 1
    for k in range(10):  # alt reads, all forward, each with one more mismatch
        lines.append(read(i, alt, 2, False, True))
        i += 1
    sam = tmp_path / "r.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "r.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True, capture_output=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    ev = mito.read_evidence(bam, [(pos, ref[pos - 1], alt)], tmp_path / "work", fasta=fa)[(pos, ref[pos - 1], alt)]
    assert (ev["depth"], ev["alt_reads"], ev["ref_reads"]) == (50, 10, 40)
    assert (ev["alt_fwd"], ev["alt_rev"], ev["ref_fwd"], ev["ref_rev"]) == (10, 0, 20, 20)
    assert ev["nm_excess"] == pytest.approx(1.0)
    assert set(mito.read_flags(ev)) == {"strand_bias", "nuclear_copy"}


def test_snv_inside_a_length_tract_is_flagged_and_gnomad_low_level_flag_needs_a_low_share():
    assert "length_in_repeat" in mito.vcf_flags(Call(16189, "A", "G", 0.4, "PASS", 5000, 2000, True), REFSEQ)
    hot = Call(2000, "A", "G", 0.9, "PASS", 5000, 4500, True)
    assert mito.vcf_flags(hot, REFSEQ, {hot.key: {"common_low_heteroplasmy": True}}) == []


def test_many_gaps_mean_two_peoples_dna_only_in_regions_made_from_the_reads(monkeypatch):
    """From the reads a gap is a base the VCF does not report, and many of them are how a mixture looks. In
    regions read from a gVCF a gap is a place the caller was unsure of: a single person had 40."""
    import json

    monkeypatch.setattr(mito, "gnomad_path", lambda: None)
    con = _lake()
    con.execute("INSERT INTO calls VALUES ('S6', 'chrM', 9000, 'A', 'G', '0/1', 'het', 1, False, 6000, NULL, 0.5, "
                "'PASS', 3000, 3000, True)")  # fmt: skip
    holes = list(range(2000, 2000 + 20 * (mito.MT_MAX_GAPS + 1), 20))  # single bases left out of the regions
    con.executemany("INSERT INTO callable VALUES ('S6', 'chrM', ?, ?)",
                    [(a + 1, b - 1) for a, b in zip([0, *holes], [*holes, 16570])])  # fmt: skip

    def run():
        summ, out = mito.analyse(con, "S6", mt_rnr1_json=PHENO, refseq=REFSEQ)
        return summ["callable_gaps"], summ["mixture_suspected"], {r["status"] for r in out}, summ["mt_rnr1_status"]

    assert run() == (mito.MT_MAX_GAPS + 1, True, {"uncertain"}, "low_confidence")  # where they came from is not recorded
    con.execute("CREATE TABLE sources (name VARCHAR, details JSON)")
    con.execute("INSERT INTO sources VALUES ('sample_S6', ?)", [json.dumps({"callable": {"origin_by_chrom": {"chrM": "reads"}}})])
    assert run() == (mito.MT_MAX_GAPS + 1, True, {"uncertain"}, "low_confidence")
    con.execute("UPDATE sources SET details = ?", [json.dumps({"callable": {"origin_by_chrom": {"chrM": "gvcf"}}})])
    assert run() == (mito.MT_MAX_GAPS + 1, False, {"heteroplasmy"}, "called")  # the gaps are still counted, not acted on


def test_many_clean_mixed_positions_mean_two_peoples_dna(monkeypatch):
    monkeypatch.setattr(mito, "gnomad_path", lambda: None)
    con = _lake()
    rows = [("S5", "chrM", 4000 + 100 * i, "A", "G", "0/1", "het", 1, False, 6000, None, 0.5, "PASS", 3000, 3000, True)
            for i in range(mito.MAX_CLEAN_HETEROPLASMY + 1)]  # fmt: skip
    con.executemany(f"INSERT INTO calls VALUES ({', '.join('?' * 16)})", rows)
    con.execute("INSERT INTO callable VALUES ('S5', 'chrM', 1, 16569)")
    summ, out = mito.analyse(con, "S5", mt_rnr1_json=PHENO, refseq=REFSEQ)
    assert summ["mixture_suspected"] and summ["n_heteroplasmy"] == 0
    assert {r["status"] for r in out} == {"uncertain"}
    assert summ["mt_rnr1_status"] == "low_confidence" and summ["mt_rnr1_allele"] == "Reference"


def test_without_the_pharmcat_allele_list_mt_rnr1_is_not_run_never_reference(monkeypatch):
    con = _lake()
    monkeypatch.setattr(mito, "gnomad_path", lambda: None)
    summary, _ = mito.analyse(con, "S1", mt_rnr1_json={}, refseq=REFSEQ)  # no bundle: build_mito passes {}
    assert summary["mt_rnr1_status"] == "not_run" and summary["mt_rnr1_allele"] is None
    assert "not installed" in summary["mt_rnr1_reason"]
    _stored(con, mt_rnr1_status=summary["mt_rnr1_status"], mt_rnr1_reason=summary["mt_rnr1_reason"])
    [oc] = mito.pharmcat_outside_calls(con, "S1")
    assert not oc.usable


def test_the_reads_are_checked_against_the_reference_before_any_read_is_counted(monkeypatch, tmp_path):
    from genomemo.config import Sample
    from genomemo.reads import callable as rc

    seen = []
    monkeypatch.setattr(mito, "RESULTS", tmp_path / "results")
    monkeypatch.setattr(rc, "alignment_header", lambda cram: {"chrM": (16569, "x")})
    monkeypatch.setattr(rc, "reference_checksums", lambda: {"chrM": (16569, "y")})

    def refuse(reads, ref):
        seen.append((reads, ref))
        raise rc.ReferenceMismatch("chrM: another sequence")

    monkeypatch.setattr(rc, "check_reference", refuse)
    monkeypatch.setattr(mito, "analyse", lambda *a, **k: pytest.fail("analysed a file on another reference"))
    monkeypatch.setattr(mito.db, "connect", lambda: duckdb.connect())
    monkeypatch.setattr("genomemo.pgx.pharmcat.find_bundle", lambda: (_ for _ in ()).throw(FileNotFoundError("none")))
    sample = Sample(id="S1", label="S1", sex="female", role=None, vcf=tmp_path / "s.vcf.gz", callable_bed=None,
                    mother=None, father=None, notes=None, cram=tmp_path / "s.cram")
    with pytest.raises(rc.ReferenceMismatch):
        mito.build_mito(sample)
    assert seen


def test_gnomad_lookup_quotes_its_paths(monkeypatch):
    calls = []

    class Done:
        returncode, stdout, stderr = 0, "", ""

    monkeypatch.setattr(mito.subprocess, "run", lambda cmd, **k: calls.append(cmd) or Done())
    mito.gnomad_lookup([(1555, "A", "G")], path=mito.Path("/data dir/g.vcf.bgz"), fasta=mito.Path("/ref dir/r.fa.gz"))
    assert "'/data dir/g.vcf.bgz'" in calls[0][2] and "'/ref dir/r.fa.gz'" in calls[0][2]
