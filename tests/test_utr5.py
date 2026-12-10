"""5' UTR models and the upstream-start classifier (genomemo.utr5) on small made-up sequences. One test reads the real
reference for the published examples of Whiffin et al. 2020 and is skipped when the FASTA or the gene models are
missing."""

from __future__ import annotations

import pytest

from genomemo import utr5
from genomemo.ingest.splice import Transcript

PAD = 10  # reference bases before the transcript
CDS = "ATGGCCGCCGCCGCCTAA"


def _comp(seq: str) -> str:
    return utr5.revcomp(seq)


def model(utr: str, strand: str = "+", intron_after: int | None = None, intron: str = "GTAAGTCCCCCCCCAG") -> utr5.Utr5:
    """A one-transcript genome whose 5' UTR (transcript orientation) is `utr`, followed by CDS. With `intron_after`,
    the UTR is split into two exons after that many bases."""
    exons_t = [utr[:intron_after], utr[intron_after:] + CDS] if intron_after is not None else [utr + CDS]
    if strand == "+":
        body = intron.join(exons_t)
        genome = "C" * PAD + body + "C" * PAD
        exons, start = [], PAD + 1
        for i, ex in enumerate(exons_t):
            exons.append((start, start + len(ex) - 1))
            start += len(ex) + (len(intron) if i < len(exons_t) - 1 else 0)
        cds_start = exons[-1][1] - len(CDS) + 1
        cds = [(cds_start, exons[-1][1])]
    else:
        body = intron.join(exons_t)  # transcript orientation
        genome = "C" * PAD + _comp(body) + "C" * PAD
        exons, end = [], PAD + len(body)
        for i, ex in enumerate(exons_t):
            exons.append((end - len(ex) + 1, end))
            end -= len(ex) + (len(intron) if i < len(exons_t) - 1 else 0)
        cds = [(exons[-1][0], exons[-1][0] + len(CDS) - 1)]
    t = Transcript("ENST_TEST", "GENE1", "ENSG_TEST", "chr1", strand, min(s for s, _ in exons), max(e for _, e in exons),
                   sorted(exons), cds)  # fmt: skip

    def read(regions):
        return {(c, s, e): genome[s - 1:e] for c, s, e in regions}

    (m,) = utr5.build_models([t], read)
    assert m.seq == utr and m.cds_head == CDS[:3]
    model.genome = genome  # type: ignore[attr-defined]
    return m


def pos_of(m: utr5.Utr5, i: int) -> int:
    """Genomic position of UTR index i."""
    for s, e in m.segments:
        for p in range(s, e + 1):
            if m.locate(p) == i:
                return p
    raise AssertionError(i)


def snv(m: utr5.Utr5, i: int, base: str) -> utr5.Assessment:
    """The SNV that puts `base` (transcript orientation) at UTR index i."""
    ref = m.seq[i] if m.strand == "+" else _comp(m.seq[i])
    alt = base if m.strand == "+" else _comp(base)
    return utr5.classify(m, pos_of(m, i), ref, alt)


# "CCCCC" + "ACC" + "CTG" + "G" + tail: C>A at index 8 makes ATG at 8 with A at -3 and G at +4 (strong Kozak).
def strong_site(tail: str) -> str:
    return "CCCCC" + "ACC" + "CTG" + "G" + tail


def test_atg_out_of_frame_into_the_cds() -> None:
    m = model(strong_site("CCCC"))  # 16 bases: from index 8 the frame reaches the CDS 8 bases on, out of frame
    found = snv(m, 8, "A")
    assert found.assessed and len(found.events) == 1
    e = found.events[0]
    assert (e.event, e.effect, e.kozak, e.kozak_context, e.atg, e.distance, e.inside_open_orf) == (
        "uaug", "oorf", "strong", "ACCATGG", 8, 8, False)
    assert e.label == "uaug_oorf" and e.stage == 3 and e.set_aside is None and found.reading == e
    assert not m.existing_oorf


def test_atg_in_frame_is_an_extension() -> None:
    m = model(strong_site("CC"))  # 14 bases: 6 bases to the CDS, in frame
    e = snv(m, 8, "A").reading
    assert e is not None and (e.effect, e.distance, e.label) == ("extension", 6, "uaug_extension")


def test_atg_whose_frame_stops_in_the_utr_is_set_aside() -> None:
    m = model(strong_site("CCTAGC"))  # GCC then TAG in frame, inside the UTR
    found = snv(m, 8, "A")
    (e,) = found.events
    assert e.effect == "uorf" and e.stage == 0 and e.set_aside == "stops_in_utr"
    assert found.reading is None and found.best == e


@pytest.mark.parametrize(("utr", "kozak"), [
    ("CCCCC" + "ACC" + "CTG" + "G" + "CCCC", "strong"),    # -3 A, +4 G
    ("CCCCC" + "CCC" + "CTG" + "G" + "CCCC", "moderate"),  # +4 G only
    ("CCCCC" + "GCC" + "CTG" + "C" + "CCCC", "moderate"),  # -3 G only
    ("CCCCC" + "CCC" + "CTG" + "C" + "CCCC", "weak"),      # neither
])  # fmt: skip
def test_kozak_strength(utr: str, kozak: str) -> None:
    (e,) = snv(model(utr), 8, "A").events
    assert e.kozak == kozak and e.effect == "oorf"
    assert e.stage == (1 if kozak == "weak" else 3)
    assert e.set_aside == ("kozak_weak" if kozak == "weak" else None)


def test_kozak_unreadable_in_the_first_three_bases() -> None:
    m = model("CTGGCCCCCCCCCCC")  # C>A at index 0: ATG at 0, no -3 base in the annotated UTR
    (e,) = snv(m, 0, "A").events
    assert e.kozak == "unknown" and e.kozak_context is None and e.set_aside == "kozak_unknown"
    m = model("CCCCTGGCCCCCCCC")  # ATG at 3: -3 is the first UTR base, readable
    (e,) = snv(m, 3, "A").events
    assert e.kozak != "unknown"


def test_kozak_plus4_read_from_the_cds() -> None:
    m = model("CCCCCCCCCACCCTG")  # C>A at index 12: the ATG ends on the last UTR base, +4 is the CDS's A
    (e,) = snv(m, 12, "A").events
    assert e.kozak_context == "ACCATGA" and e.kozak == "moderate" and e.effect == "extension" and e.distance == 3


# A uORF with a strong Kozak: ATG at 8, GCC, stop TAA at 14, then two bases to the CDS (19 bases).
UORF = "CCCCC" + "ACC" + "ATG" + "GCC" + "TAA" + "CC"


def test_stop_lost_runs_into_the_cds() -> None:
    m = model(UORF)
    assert not m.existing_oorf  # the ATG at 8 stops inside the UTR
    found = snv(m, 15, "C")  # TAA -> TCA
    (e,) = found.events
    assert (e.event, e.effect, e.kozak, e.atg, e.distance, e.label) == ("ustop", "oorf", "strong", 8, 11, "ustop_oorf")
    assert found.reading == e


def test_stop_changed_to_another_stop_is_nothing() -> None:
    assert snv(model(UORF), 15, "G").events == ()  # TAA -> TGA


def test_stop_moved_earlier_is_nothing() -> None:
    m = model("CCCCC" + "ACC" + "ATG" + "TAC" + "GCC" + "TAA" + "CC")
    found = snv(m, 13, "A")  # TAC -> TAA: the uORF now stops earlier, nothing runs further
    assert found.assessed and found.events == ()
    assert snv(m, 14, "T").events == ()  # GCC -> TCC inside the uORF: start and stop unchanged


def test_stop_lost_into_another_stop_in_the_utr_is_an_elongated_uorf() -> None:
    m = model("CCCCC" + "ACC" + "ATG" + "TAA" + "GCC" + "TAG" + "CC")
    (e,) = snv(m, 12, "C").events  # TAA -> TCA: the next in-frame stop (TAG) is still in the UTR
    assert (e.event, e.effect, e.set_aside) == ("ustop", "uorf", "stops_in_utr")


def test_deletion_bypasses_the_stop() -> None:
    m = model(UORF)
    p = pos_of(m, 11)  # anchor G at 11, one C of GCC deleted: the frame shifts past TAA
    found = utr5.classify(m, p, "GC", "G")
    (e,) = found.events
    assert (e.event, e.effect, e.kozak, e.distance) == ("ustop", "oorf", "strong", 10)


def test_insertion_bypasses_the_stop() -> None:
    m = model(UORF)
    p = pos_of(m, 13)  # T inserted after GCC: GCC T TAA CC -> the frame reads TTA ACC, in frame with the CDS
    (e,) = utr5.classify(m, p, "C", "CT").events
    assert (e.event, e.effect, e.distance) == ("ustop", "extension", 12)


def test_mnv_creates_an_atg() -> None:
    m = model("CCCCC" + "ACC" + "CCG" + "G" + "CCCC")
    p = pos_of(m, 8)
    (e,) = utr5.classify(m, p, "CC", "AT").events
    assert (e.event, e.effect, e.kozak) == ("uaug", "oorf", "strong")


def test_atg_made_by_a_deletion_joining_bases() -> None:
    m = model("CCCCC" + "ACC" + "ATCG" + "G" + "CCCC")  # deleting the C of ATCG makes ATG
    p = pos_of(m, 9)
    (e,) = utr5.classify(m, p, "TC", "T").events
    assert (e.event, e.atg, e.kozak) == ("uaug", 8, "strong")


def test_existing_atg_is_not_gained_and_its_loss_is_not_assessed() -> None:
    m = model("CCCCCACCATGGCCCCCC")
    assert m.existing_oorf  # strong Kozak, no stop in the UTR
    found = snv(m, 14, "T")  # a change far from the ATG
    assert found.assessed and found.events == ()
    found = snv(m, 9, "C")  # ATG -> ACG: the loss of an upstream ATG is not a class read here
    assert found.assessed and found.events == ()


def vcf_indel(m: utr5.Utr5, i: int, n_del: int = 0, ins: str = "") -> utr5.Assessment:
    """A deletion of `n_del` bases from UTR index i, or an insertion of `ins` (transcript orientation) before index
    i, written as a VCF writes it: plus strand, anchored on the base before, and left-aligned in the genome (which is
    the right-most place on a minus-strand transcript)."""
    genome = model.genome  # type: ignore[attr-defined]
    if m.strand == "+":
        start, bases = pos_of(m, i), ins  # first deleted base, or the base the insertion goes before
    else:
        start, bases = pos_of(m, i + n_del - 1) if n_del else pos_of(m, i - 1), _comp(ins)
    unit = genome[start - 1:start - 1 + n_del] if n_del else bases
    while genome[start - 2] == unit[-1]:  # left-align: rotate the unit one base to the left
        unit, start = unit[-1] + unit[:-1], start - 1
    anchor_base = genome[start - 2]
    return utr5.classify(m, start - 1, anchor_base + (unit if n_del else ""), anchor_base + ("" if n_del else unit))


@pytest.mark.parametrize("strand", ["+", "-"])
def test_indel_in_a_repeat_beside_a_start_leaves_the_start_alone(strand: str) -> None:
    # A repeat can be changed at any of several places, and a VCF writes the left-most one in the genome. A start
    # beside the repeat is the reference's own whichever place the file chose.
    utr = "CCCCC" + "ACC" + "ATG" + "GCG" + "GCG" + "TAA" + "CCCCC"  # ATG at 8, its ORF stops at 17
    m = model(utr, strand)
    assert vcf_indel(m, 11, n_del=3).events == ()  # one GCG unit less: the ORF is one codon shorter, nothing else
    assert vcf_indel(m, 11, ins="GCG").events == ()  # one unit more
    utr = "CCCCC" + "CAAAA" + "ATG" + "GCC" + "TAA" + "CCCCC"  # an A run before the ATG at 10
    m = model(utr, strand)
    assert vcf_indel(m, 9, n_del=1).events == ()  # AAAAATG -> AAAATG: the ATG is not rebuilt
    assert vcf_indel(m, 9, ins="A").events == ()


@pytest.mark.parametrize("strand", ["+", "-"])
def test_frameshift_right_after_a_start_is_a_bypassed_stop_with_the_alt_kozak(strand: str) -> None:
    utr = "CCCCC" + "ACC" + "ATG" + "GCC" + "TAA" + "CCCCC"  # ATG at 8 (strong: A at -3, G at +4), stops at 14
    m = model(utr, strand)
    (e,) = vcf_indel(m, 11, n_del=1).events  # ATGGCC -> ATGCC: the same ATG, its frame now misses TAA
    # the +4 base is now C: the start is read as it stands in the alt sequence (moderate), not as in the reference
    assert (e.event, e.effect, e.atg, e.kozak) == ("ustop", "oorf", 8, "moderate")


def test_in_frame_copy_of_a_start_is_an_internal_atg() -> None:
    m = model("CCCCC" + "ACC" + "ATG" + "GCC" + "CCCCC")  # ATG at 8 runs into the CDS, out of frame
    (e,) = vcf_indel(m, 11, ins="ATG").events  # ATG ATG GCC: the 3' copy counts as the new one
    assert (e.event, e.atg, e.inside_open_orf, e.set_aside) == ("uaug", 11, True, "inside_open_orf")


def test_lost_stop_that_is_also_the_plus4_base() -> None:
    m = model("CCCCC" + "CCC" + "ATG" + "TAA" + "CCCCC")  # a one-codon ORF: ATG at 8 (weak), stop at 11
    (e,) = snv(m, 11, "G").events  # TAA -> GAA: the stop is lost and the start's +4 base becomes G
    assert (e.event, e.effect, e.kozak) == ("ustop", "oorf", "moderate")
    (e,) = snv(m, 11, "C").events  # TAA -> CAA: lost too, the +4 base is no G
    assert (e.event, e.kozak, e.set_aside) == ("ustop", "weak", "kozak_weak")


def test_atg_inside_an_open_orf_is_set_aside() -> None:
    m = model("CCCCC" + "ACC" + "ATG" + "GCC" + "CTG" + "GCC" + "C")  # ATG at 8 runs into the CDS
    assert m.existing_oorf
    found = snv(m, 14, "A")  # CTG -> ATG, in frame with the open ATG at 8
    (e,) = found.events
    assert e.inside_open_orf and e.stage == 2 and e.set_aside == "inside_open_orf" and found.reading is None


def test_atg_in_frame_after_a_closed_orf_is_a_new_start() -> None:
    m = model("CCCCC" + "ACC" + "ATG" + "TAA" + "CTG" + "GCC" + "C")  # the ATG at 8 stops at 11
    (e,) = snv(m, 14, "A").events
    assert not e.inside_open_orf and e.stage == 3


def test_minus_strand() -> None:
    m = model(strong_site("CCCC"), strand="-")
    assert m.strand == "-" and len(m.segments) == 1
    found = snv(m, 8, "A")  # genomic G>T
    (e,) = found.events
    assert (e.event, e.effect, e.kozak, e.distance) == ("uaug", "oorf", "strong", 8)
    p = pos_of(m, 8)
    assert model.genome[p - 1] == "G"  # type: ignore[attr-defined]
    # A deletion on the minus strand, written as a VCF does: plus strand, left-aligned. Transcript indices 13 and 14
    # (C, T) are genomic G and A at pos_of(13) and pos_of(13) - 1: deleting that G, anchored on the A, removes one C of
    # GCC, which bypasses the stop as in test_deletion_bypasses_the_stop.
    m = model(UORF, strand="-")
    p = pos_of(m, 13)
    assert pos_of(m, 14) == p - 1 and model.genome[p - 2:p] == "AG"  # type: ignore[attr-defined]
    found = utr5.classify(m, p - 1, "AG", "A")
    assert found.assessed
    (e,) = found.events
    assert (e.event, e.effect) == ("ustop", "oorf")


def test_utr_across_two_exons() -> None:
    utr = strong_site("CCCC")
    m = model(utr, intron_after=9)  # exon 1 holds CCCCCACCC, exon 2 TGGCCCC + CDS
    assert len(m.segments) == 2 and m.seq == utr
    found = snv(m, 8, "A")  # the new ATG spans the junction
    (e,) = found.events
    assert (e.effect, e.kozak, e.distance) == ("oorf", "strong", 8)
    # a deletion that takes the last exon-1 base and the first intron base is not assessed
    p = m.segments[0][1]
    assert utr5.classify(m, p - 1, model.genome[p - 2:p + 1], model.genome[p - 2]).reason == "crosses_exon_junction"  # type: ignore[attr-defined]
    # an insertion anchored on the last exon-1 base touches the intron
    assert utr5.classify(m, p, model.genome[p - 1], model.genome[p - 1] + "A").reason == "crosses_exon_junction"  # type: ignore[attr-defined]


def test_alleles_across_the_utr_boundary_are_not_assessed() -> None:
    m = model(strong_site("CCCC"))
    last = pos_of(m, m.length - 1)
    g = model.genome  # type: ignore[attr-defined]
    # into the CDS: a deletion of the last UTR base and the first coding base
    assert utr5.classify(m, last - 1, g[last - 2:last + 1], g[last - 2]).reason == "crosses_utr_boundary"
    # an insertion between the last UTR base and the first coding base
    assert utr5.classify(m, last, g[last - 1], g[last - 1] + "A").reason == "crosses_utr_boundary"
    # before the transcript's first base
    first = pos_of(m, 0)
    assert utr5.classify(m, first - 1, g[first - 2:first], g[first - 2]).reason == "crosses_utr_boundary"
    assert utr5.classify(m, first - 3, g[first - 4], "A").reason == "outside_utr"
    assert utr5.classify(m, last + 2, g[last + 1], "A").reason == "outside_utr"  # in the CDS
    assert utr5.classify(m, pos_of(m, 8), "A", "T").reason == "ref_mismatch"
    assert utr5.classify(m, pos_of(m, 8), "C", "N").reason == "non_acgt_allele"


def test_reading_prefers_out_of_frame_then_kozak() -> None:
    ext = utr5.Event("uaug", "extension", "strong", "ACCATGG", 2, 9, False)
    oorf = utr5.Event("uaug", "oorf", "moderate", "CCCATGG", 5, 7, False)
    stop = utr5.Event("ustop", "oorf", "strong", "ACCATGG", 1, 10, False)
    inside = utr5.Event("uaug", "oorf", "strong", "ACCATGG", 4, 8, True)
    a = utr5.Assessment(True, None, (ext, oorf, stop, inside))
    assert a.reading == stop  # out of frame, strong
    assert utr5.Assessment(True, None, (ext, oorf)).reading == oorf
    assert utr5.Assessment(True, None, (ext,)).reading == ext
    assert utr5.Assessment(True, None, (inside,)).reading is None
    assert utr5.Assessment(True, None, (inside,)).best == inside
    assert utr5.Assessment(True, None, ()).best is None


def test_no_utr_when_the_cds_starts_at_the_first_base() -> None:
    t = Transcript("ENST_X", "G", "ENSG_X", "chr1", "+", 11, 40, [(11, 40)], [(11, 30)])
    assert utr5.utr_regions(t)[0] == []
    assert utr5.build_models([t], lambda regions: {}) == []
    assert utr5.utr_regions(Transcript("ENST_Y", "G", "ENSG_Y", "chr1", "+", 11, 40, [(11, 40)], []))[0] == []


# --------------------------------------------------------------------------- the paper's examples on the real reference

# Whiffin et al. 2020 (PMID 32461616), Supplementary Tables 1 and 2 and the NF2 insertion of the main text, lifted to
# GRCh38 (public data). Each: gene, chrom, pos, ref, alt, expected (event, effect, Kozak) on the MANE Select 5' UTR.
PAPER_EXAMPLES = [
    ("SLC2A1", "chr1", 42958758, "C", "T", ("uaug", "oorf", "strong")),
    ("IRF6", "chr1", 209801987, "G", "T", ("uaug", "oorf", "moderate")),
    ("IRF6", "chr1", 209806022, "C", "T", ("uaug", "oorf", "strong")),
    ("ANKH", "chr5", 14871458, "G", "A", ("uaug", "extension", "moderate")),
    ("NIPBL", "chr5", 36877164, "C", "T", ("uaug", "uorf", "weak")),
    ("PEX7", "chr6", 136822621, "C", "T", ("uaug", "oorf", "strong")),
    ("HBB", "chr11", 5227050, "C", "T", ("uaug", "oorf", "moderate")),
    ("IFITM5", "chr11", 299504, "G", "A", ("uaug", "extension", "strong")),
    ("HAMP", "chr19", 35282553, "G", "A", ("uaug", "oorf", "strong")),
    ("TMEM127", "chr2", 96265399, "G", "A", ("uaug", "oorf", "strong")),
    ("SPINK1", "chr5", 147831630, "G", "A", ("uaug", "uorf", "moderate")),
    ("F8", "chrX", 155022557, "T", "C", ("uaug", "oorf", "moderate")),
    ("ETFDH", "chr4", 158672382, "A", "G", ("ustop", "oorf", "strong")),
    ("HR", "chr8", 22130605, "T", "C", ("ustop", "extension", "moderate")),
    ("NF1", "chr17", 31095037, "A", "C", ("ustop", "oorf", "strong")),
    ("NF2", "chr22", 29603933, "A", "AT", ("ustop", "oorf", "strong")),
]


@pytest.fixture(scope="module")
def real_models() -> dict[str, utr5.Utr5]:
    from genomemo import db

    con = db.connect()
    try:
        why = utr5.missing_inputs(con)
        if why:
            pytest.skip(f"real 5' UTR models unavailable: {why}")
        return {m.gene: m for m in utr5.load_models(con, sorted({g for g, *_ in PAPER_EXAMPLES}))}
    finally:
        con.close()


@pytest.mark.parametrize(("gene", "chrom", "pos", "ref", "alt", "expected"), PAPER_EXAMPLES,
                         ids=[f"{g}:{p}" for g, _c, p, *_ in PAPER_EXAMPLES])  # fmt: skip
def test_paper_examples_on_the_reference(real_models, gene, chrom, pos, ref, alt, expected) -> None:
    m = real_models.get(gene)
    if m is None:
        pytest.skip(f"{gene} not among the disease genes of this lake")
    assert m.chrom == chrom
    found = utr5.classify(m, pos, ref, alt)
    assert found.assessed, found.reason
    assert expected in {(e.event, e.effect, e.kozak) for e in found.events}
