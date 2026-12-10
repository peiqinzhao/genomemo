"""5' UTR alleles that create an upstream start codon or remove the stop of an upstream reading frame.

The rare-variant leads (`candidates.py`, kind `uorf`) read one narrow class of 5' untranslated-region (UTR) variants:
alleles that make ribosomes likely to start translating before the coding sequence (CDS) and to run into it, out of
frame or in frame. This module holds the UTR models of the canonical transcripts of the disease genes and the
classifier; the rules that turn a classified allele into a lead are in `candidates.py` ("uorf").

Source: Whiffin N, Karczewski KJ, Zhang X, et al. Characterising the loss-of-function impact of 5' untranslated region
variants in 15,708 individuals. Nat Commun 2020;11:2523 (PMID 32461616, PMC7253449). Definitions read from its Methods and its
public plugin source (UTRannotator), as recorded in the measurement that chose this rule
(data/results/utr5_validation/NOTES.md, git-ignored; aggregate numbers below).

Definitions
  5' UTR       the exonic bases of a gene's canonical transcript (Ensembl 116, MANE Select where one exists; exons from
               the canonical Ensembl GFF3 through `ingest.splice.load_transcripts`, coding intervals from the lake's
               `cds`) before the first coding base, spliced and read 5' to 3' on the transcript's strand. Only the
               disease genes of `gene_moi` (an inheritance mode) are modelled. The first coding bases (CDS_HEAD) are kept
               beside the UTR only to read the Kozak +4 base of an ATG that ends on the last UTR base.
  uAUG gained  an ATG lying wholly inside the UTR of the alt sequence that the reference does not have at the
               corresponding place (an ATG made of unchanged bases on either side of the change is the reference's own).
               An insertion or deletion in a repeat can be written at several places (ATGG -> ATG deletes either G), and
               a VCF writes the left-most one in the genome; an ATG beside the repeat is intact under one place and
               "rebuilt" under another. The place is taken under which the fewest ATGs count as new, then the most 3'
               (`_placement`): an ATG the reference also has is never gained, and an in-frame copy of an existing ATG
               is an internal ATG of its ORF.
  stop lost    an existing upstream ORF (an ATG wholly in the UTR whose first in-frame stop lies wholly in the UTR) whose
               ATG the allele leaves untouched, and whose first in-frame stop in the alt sequence is no longer that
               codon: a changed stop base (SNV, MNV), or an insertion or deletion inside the ORF that shifts or removes
               it. A stop that the allele moves earlier shortens the ORF and is not an event. Where several ATGs
               converge on one stop the strongest Kozak is taken (the paper's rule); its ATG gives the distance. The
               Kozak is read on the alt sequence: the change may begin at the start's +4 base (a frameshift right
               after the ATG, or the first base of a stop that directly follows it).
  effect       of the reading frame that starts at the gained ATG (or that ran to the lost stop), in the alt sequence:
                 uorf       its first in-frame stop lies wholly inside the UTR (an upstream ORF created or elongated)
                 oorf       no such stop, and out of frame with the CDS: ribosomes run into the CDS in another frame
                            (an overlapping ORF; the paper's "out-of-frame oORF")
                 extension  no such stop, in frame with the CDS: an N-terminal extension of the protein (the paper's
                            "CDS elongated")
  Kozak        the -3 and +4 bases around the ATG (A = +1; the paper's "-3 and +3 relative to the A" counts the A as 0):
               strong = -3 is A or G and +4 is G; moderate = one of the two; weak = neither; unknown when -3 lies
               before the first UTR base (the plugin writes "-"), i.e. an ATG in the first 3 bases of the annotated UTR.
  inside an open ORF   a gained ATG lying in frame inside an ORF that already starts upstream (in the alt sequence)
               with no stop in between: an internal methionine of that ORF, not a new start.
  existing oORF   the reference UTR already holds an ATG with a strong or moderate Kozak whose frame has no stop inside
               the UTR (it runs into the CDS, in or out of frame): the paper's genes where one more such start is argued
               to matter less. A property of the transcript (`Utr5.existing_oorf`), read on the reference sequence.
  An allele is assessed only when every base it touches lies in the UTR on one exon (an insertion touches its anchor
  base and the base after it). Otherwise it is not assessed, with a reason: outside_utr (no touched base in the UTR),
  crosses_exon_junction (a touched base lies in an intron between two UTR exons), crosses_utr_boundary (a touched base
  lies in the CDS, before the transcript's first base, or in the intron after the last UTR exon), ref_mismatch (the
  stated REF is not the FASTA's), non_acgt_allele (an N or a symbolic allele).

The reading the leads take (`Event.stage` = 3; NOTES.md section 5): a uAUG gained or a stop lost whose effect is oorf
or extension, with a strong or moderate Kozak, and for a uAUG not inside an open ORF. This is the paper's high-impact
class ("strong or moderate Kozak and an oORF or a CDS elongation") less the internal ATG and without the paper's
alternative for a stop (sorfs.org evidence of translation: not used). Set aside, in this order (`Event.set_aside`):
stops_in_utr (a uORF created or elongated), kozak_weak / kozak_unknown, inside_open_orf.

Why this class, and these limits (aggregate numbers from NOTES.md; ClinVar release of the lake, 2026-11-29)
  * ClinVar, 18,174 alleles assessed in the canonical 5' UTRs of the disease genes: the paper's high-impact class holds
    40 of 281 P/LP (14.2%) against 68 of 5,624 rare (gnomAD <= 1%) B/LB (1.21%), ratio 11.8 [95% 8.1-17.1]; two stars
    and up 17 of 83 against 14 of 1,258, ratio 18.4 [9.4-36.0]. The same effects with a weak or unreadable Kozak do not
    separate (ratio 1.5 [0.5-4.7]); a uORF created or elongated only weakly (3.2 [1.7-6.2] at all stars, 0 of 83 P/LP at
    two stars and up). Inside the high class: a gained ATG inside an open ORF 0 of 40 P/LP against 8 of 68 rare B/LB
    (p 0.025); an N-terminal extension 8 against 25 (ratio 0.54 [0.27-1.09], p 0.08); a UTR that already holds an oORF
    from a strong or moderate Kozak 2 against 8 (0.43 [0.09-1.9]); a gene with ClinGen haploinsufficiency 3, 19 against
    9 (3.6 [1.8-7.2]); a recessive-only gene 11 against 33 (0.57 [0.32-0.99]); indels 11 against 10 (1.9 [0.9-4.0]).
    Bias: partly circular (a submitter may call such a variant P/LP because it creates a uAUG), ascertained (clinical
    panels sequence a short stretch before the CDS: 57 of the 68 rare B/LB lie within 50 bases of it), and ClinVar's
    mix, not a person's: the rare B/LB share of the class equals that of all possible SNVs (about 1.2%).
  * The paper's MAPS puts oORF-forming uAUGs at the selection level of an average missense variant, not of a loss of
    function: hence the cap at tier look in `candidates.py`.
  * Burden: six genomes (four registered here, two public parents), 30 to 46 rare 5' UTR alleles in disease genes per
    genome, none of the high class (Wilson upper bound 1.6% of 236 rare alleles). From gnomAD v4.1, every possible
    class SNV: under the full rule 0.11 rows per genome expected for East Asians (0.16 for all of gnomAD), nearly all
    weak; about 1 genome in 300 would get a look row. Known pathogenic alleles of the class (ClinVar's 40 P/LP): about
    0.00005 copies per East Asian genome (0.0056 over all of gnomAD, almost all of it one recessive allele that is
    common in Europeans).
  * The rule read on ClinVar's own class alleles as if ClinVar did not know them (one trusted heterozygous call each):
    P/LP 11 look, 6 carrier, 23 weak of 40; rare B/LB 2 look, 22 carrier, 32 weak, 8 not gathered (inside an open ORF),
    4 too common of 68. Tier look separates; one copy in a recessive gene does not, hence `uorf_carrier_only`.

Validation of this classifier
  * Three implementations written apart agree on every possible class SNV of the 4,820 UTR models (135,975 allele x
    transcript events: event, effect, Kozak, high-impact, inside an open ORF): the measurement's implementation A (from
    which this module was written), its implementation B (UTR from the GFF3's own five_prime_UTR features, minus strand
    reverse-complemented by samtools, classes by set difference of all ORFs; 4,820 of 4,820 UTR sequences identical)
    and a third written separately for the review (SNVs only). Checked when this module was built, before the two
    changes of the review (below): its 4,820 UTR sequences and CDS heads equal A's, and so do the transcripts with an
    existing oORF (369); on all 2,915,040 possible SNVs its events equal A's (event, effect, Kozak, inside an open
    ORF) and B's (event, effect, Kozak), and the review's third implementation agreed on all 135,283 class allele x
    transcript pairs and on 241,252 other SNVs of 400 random UTRs (no event). The distance differs from A's for 1,668
    lost-stop events, all where several ATGs converge on one stop: A measures from the most upstream of them, this
    module from the one whose Kozak is shown.
  * Insertions, deletions, MNVs: a second reading by per-base origin tracking agreed with A on 1,471 of 1,471 ClinVar
    indel x transcript pairs and 381 of 381 indels carried by the six genomes (it shares A's allele trimming and in-UTR
    test, so it checks the ORF bookkeeping only). This module against A on every ClinVar and carried allele touching a
    UTR (17,487 SNV, 2,235 indel and 73 MNV x transcript pairs): the same events for all but 2 ClinVar insertions that
    hold N bases, which this module does not assess (non_acgt_allele).
  * Two changes made at review, each with tests (the place of an insertion or deletion in a repeat; the Kozak of a
    lost stop read on the alt sequence), measured against the module as first built. Every possible class SNV: 198
    of 135,283 allele x transcript pairs differ, all of them lost stops that directly follow their ATG, where the
    change makes the start's +4 base a G; 41 of them are now read (weak to moderate), none is lost. ClinVar's 18,174
    alleles: 8 change their events (12 counting where a new ATG is placed), all insertions or deletions in a repeat
    beside an ATG or long insertions: 5 no longer count the reference's own ATG as gained, 1 becomes a bypassed stop
    of that ATG's ORF, 2 in-frame copies of an existing ATG become internal ATGs. One reading is lost (a rare B/LB
    in-frame copy of an ATG), none gained. The 1,980 alleles the six genomes carry in these UTRs: 1 differs (an ATG
    of the reference no longer gained), with no reading before or after. Of ClinVar's class alleles above this
    module reads 39 of the 40 P/LP (one holds N bases) and 59 of the 68 rare B/LB (8 inside an open ORF, 1 the copy).
  * The paper's per-variant files (GRCh37 canonical transcripts, GRCh38_pos column): of 80,322 published uAUG SNVs in
    these UTRs, 79,708 (99.2%) are called a uAUG here, 77,700 with the same effect and Kozak; of 20,519 stop-removing
    SNVs 17,877 (87%; a uORF's start depends on the 5' extent of the transcript), 17,483 with the same label.
  * The paper's 44 disease examples (Supplementary Tables 1 and 2, and NF2 c.-66_-65insT): 35 lie in the MANE 5' UTR
    and 33 of those get the paper's label, every stop-removing one and the NF2 insertion included. The two that differ:
    ASS1 (Kozak weak here: on the MANE transcript the -3 base comes from another exon) and an LDLR 1-base deletion
    (paper: uORF; here an out-of-frame oORF, checked by hand: no in-frame stop between the new ATG and the CDS). 9 of
    the 44 lie outside the MANE 5' UTR (8 upstream of its first base), 7 of them in another transcript's 5' UTR: a
    canonical-only rule misses about one in five of the paper's examples.
  No genome here has a ribosome-profiling, reporter or expression test: whether any flagged allele changes how much
  protein is made in a person is not known.

Not assessed
  other transcripts' 5' UTRs; sequence changes inside a uORF that keep its start and stop; the loss of an upstream
  ATG; a change of the bases around an existing start (its Kozak context); iron-responsive elements (FTL) and other
  structural elements; promoters; 5' UTR repeats (FMR1: the repeats module); splicing of UTR exons; 3' UTRs; alleles
  across the UTR boundary or an exon junction; an ATG in the first 3 bases of the annotated UTR (Kozak unreadable, set
  aside); sorfs.org evidence of translation; chrM.

Cost: building the models of every disease gene takes a few seconds (one `samtools faidx` call); classifying one
genome's 5' UTR alleles about two seconds.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from pathlib import Path

from .config import REF_FASTA
from .ingest.splice import Transcript, load_transcripts

STOPS = frozenset({"TAA", "TAG", "TGA"})
CDS_HEAD = 3  # coding bases kept beside the UTR: the +4 base of an ATG ending on the last UTR base is the first of them
KOZAK_RANK = {"unknown": 0, "weak": 1, "moderate": 2, "strong": 3}
READ_KOZAK = ("strong", "moderate")  # the Kozak strengths the leads read
INTO_CDS = ("oorf", "extension")  # effects that run into the coding sequence
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

Region = tuple[str, int, int]  # chrom, start, end: 1-based, closed


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


# --------------------------------------------------------------------------- models


@dataclass(frozen=True)
class Utr5:
    """The 5' UTR of one canonical transcript, spliced, in transcript orientation."""

    transcript_id: str
    gene: str
    gene_id: str
    chrom: str
    strand: str
    segments: tuple[tuple[int, int], ...]  # genomic [start, end], 1-based closed, in transcript order (5' to 3')
    seq: str  # the UTR bases, transcript orientation, upper case
    cds_head: str  # the first CDS_HEAD coding bases, transcript orientation
    existing_oorf: bool  # see "existing oORF" in the module docstring

    @property
    def length(self) -> int:
        return len(self.seq)

    def locate(self, pos: int) -> int | None:
        """Index in `seq` of a genomic position, or None outside the UTR's exonic bases."""
        offset = 0
        for s, e in self.segments:
            if s <= pos <= e:
                return offset + (pos - s) if self.strand == "+" else offset + (e - pos)
            offset += e - s + 1
        return None

    def in_intron(self, pos: int) -> bool:
        """True for a position between two UTR exons."""
        return min(s for s, _ in self.segments) < pos < max(e for _, e in self.segments) and self.locate(pos) is None


def utr_regions(t: Transcript) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """(5' UTR segments, segments of the first CDS_HEAD coding bases), genomic, in transcript order. Empty UTR when the
    coding sequence starts on the transcript's first base, or when the transcript has no coding intervals."""
    if not t.cds:
        return [], []
    exons, cds = sorted(t.exons), sorted(t.cds)
    if t.strand == "+":
        first = cds[0][0]
        utr = [(s, min(e, first - 1)) for s, e in exons if s < first]
        ordered = cds
    else:
        first = cds[-1][1]
        utr = [(max(s, first + 1), e) for s, e in reversed(exons) if e > first]
        ordered = list(reversed(cds))
    head, need = [], CDS_HEAD
    for s, e in ordered:
        take = min(need, e - s + 1)
        head.append((s, s + take - 1) if t.strand == "+" else (e - take + 1, e))
        need -= take
        if need == 0:
            break
    return utr, head


def kozak(seq: str, a: int) -> tuple[str, str | None]:
    """(strength, the 7 bases from -3 to +4) of the ATG whose A is at index `a` of `seq` (UTR and CDS head)."""
    if a < 3 or a + 3 >= len(seq):
        return "unknown", None
    context = seq[a - 3:a + 4]
    minus3, plus4 = context[0] in "AG", context[6] == "G"
    return ("strong" if minus3 and plus4 else "moderate" if minus3 or plus4 else "weak"), context


def _atgs(seq: str, utr_length: int) -> list[int]:
    """Indices of every ATG lying wholly inside the first `utr_length` bases."""
    return [i for i in range(utr_length - 2) if seq[i:i + 3] == "ATG"]


def _first_stop(seq: str, a: int, utr_length: int) -> int | None:
    """Index of the first in-frame stop after the ATG at `a` that lies wholly inside the UTR, else None."""
    j = a + 3
    while j + 3 <= utr_length:
        if seq[j:j + 3] in STOPS:
            return j
        j += 3
    return None


def _frame(utr_length: int, a: int) -> str:
    """'extension' when the ATG at `a` is in frame with the CDS, else 'oorf'."""
    return "extension" if (utr_length - a) % 3 == 0 else "oorf"


def _inside_open_orf(seq: str, a: int) -> bool:
    """True when an ATG upstream of `a`, in the same frame, has no stop before `a`: `a` is an internal ATG."""
    for u in range(a - 3, -1, -3):
        codon = seq[u:u + 3]
        if codon in STOPS:
            return False
        if codon == "ATG":
            return True
    return False


def _existing_oorf(seq: str, cds_head: str) -> bool:
    full = seq + cds_head
    return any(_first_stop(full, a, len(seq)) is None and kozak(full, a)[0] in READ_KOZAK for a in _atgs(full, len(seq)))


def build_models(transcripts: Iterable[Transcript], read: Callable[[list[Region]], dict[Region, str]]) -> list[Utr5]:
    """The 5' UTR model of each transcript that has one. `read` returns the plus-strand bases of each region (upper
    case), e.g. `read_fasta`."""
    parts = [(t, *utr_regions(t)) for t in transcripts]
    parts = [(t, utr, head) for t, utr, head in parts if utr]
    seqs = read(sorted({(t.chrom, s, e) for t, utr, head in parts for s, e in utr + head}))
    out = []
    for t, utr, head in parts:
        pieces = [seqs[(t.chrom, s, e)] for s, e in utr]
        head_pieces = [seqs[(t.chrom, s, e)] for s, e in head]
        if t.strand == "-":
            pieces, head_pieces = [revcomp(p) for p in pieces], [revcomp(p) for p in head_pieces]
        seq, cds_head = "".join(pieces), "".join(head_pieces)
        if len(seq) != sum(e - s + 1 for s, e in utr):
            raise ValueError(f"{t.transcript_id}: the reference returned {len(seq)} bases for its 5' UTR segments")
        out.append(Utr5(t.transcript_id, t.gene, t.gene_id, t.chrom, t.strand, tuple(utr), seq, cds_head,
                        _existing_oorf(seq, cds_head)))  # fmt: skip
    return out


def read_fasta(regions: list[Region], fasta: Path | None = None) -> dict[Region, str]:
    """Plus-strand bases of each region, upper case: one `samtools faidx` call with a region file."""
    fasta = fasta or REF_FASTA
    out: dict[Region, str] = {}
    if not regions:
        return out
    with tempfile.TemporaryDirectory() as tmp:
        listing = Path(tmp) / "regions.txt"
        listing.write_text("".join(f"{c}:{s}-{e}\n" for c, s, e in regions))
        text = subprocess.run(["samtools", "faidx", str(fasta), "-r", str(listing)], capture_output=True, text=True,
                              check=True).stdout  # fmt: skip
    records = text.split(">")[1:]
    if len(records) != len(regions):
        raise RuntimeError(f"samtools faidx returned {len(records)} sequences for {len(regions)} regions")
    for region, record in zip(regions, records, strict=True):
        out[region] = "".join(record.split("\n")[1:]).upper()
    return out


def missing_inputs(con) -> str | None:
    """Why the 5' UTR models cannot be built here (None when they can): the lake's gene models, the canonical GFF3,
    the reference FASTA and samtools."""
    from .ingest import splice
    from .queries import has_table

    tables = [t for t in ("genes", "transcripts", "cds", "gene_moi") if not has_table(con, t)]
    if tables:
        return f"lake tables missing: {', '.join(tables)} (genomemo ingest genes / genelists)"
    if not Path(splice.CANONICAL_GFF).exists():
        return "canonical gene annotation missing (genomemo ingest genes)"
    if not Path(REF_FASTA).exists():
        return "reference FASTA missing (genomemo fetch reference)"
    if shutil.which("samtools") is None:
        return "samtools not on PATH"
    return None


def load_models(con, genes: Iterable[str] | None = None) -> list[Utr5]:
    """The 5' UTR models of the canonical transcripts of `genes` (default: every disease gene of `gene_moi`), from the
    lake's gene models and the reference FASTA. Check `missing_inputs` first."""
    return build_models(load_transcripts(con, genes), read_fasta)


# --------------------------------------------------------------------------- one allele


@dataclass(frozen=True)
class Event:
    """One upstream start gained, or one upstream stop lost, by an allele on one UTR model."""

    event: str  # 'uaug' (an ATG gained) | 'ustop' (the stop of an existing upstream ORF lost)
    effect: str  # 'uorf' | 'oorf' | 'extension' (see the module docstring)
    kozak: str  # strong | moderate | weak | unknown
    kozak_context: str | None  # the bases from -3 to +4, None when unknown
    atg: int  # index of the A in the alt UTR (for 'ustop', the reference index, the same: it lies before the change)
    distance: int  # bases from that A to the first coding base, in the alt sequence
    inside_open_orf: bool  # 'uaug' only: the ATG lies in frame inside an ORF already open upstream

    @property
    def label(self) -> str:
        """uaug_oorf | uaug_extension | ustop_oorf | ustop_extension (| uaug_uorf | ustop_uorf)."""
        return f"{self.event}_{self.effect}"

    @property
    def stage(self) -> int:
        """How far the event gets through the rule: 0 stops in the UTR, 1 weak or unknown Kozak, 2 inside an open ORF,
        3 read by the leads."""
        if self.effect not in INTO_CDS:
            return 0
        if self.kozak not in READ_KOZAK:
            return 1
        return 2 if self.inside_open_orf else 3

    @property
    def set_aside(self) -> str | None:
        """Why the leads do not read it (None when they do)."""
        return {0: "stops_in_utr", 1: f"kozak_{self.kozak}", 2: "inside_open_orf"}.get(self.stage)


@dataclass(frozen=True)
class Assessment:
    """What one allele does on one UTR model."""

    assessed: bool
    reason: str | None  # why not assessed
    events: tuple[Event, ...] = ()

    @property
    def reading(self) -> Event | None:
        """The event the leads read, when there is one: out of frame before in frame (no N-terminal-extension
        demotion), the stronger Kozak, a gained start before a lost stop, then the most upstream."""
        read = [e for e in self.events if e.stage == 3]
        return min(read, key=lambda e: (e.effect != "oorf", -KOZAK_RANK[e.kozak], e.event != "uaug", e.atg), default=None)

    @property
    def best(self) -> Event | None:
        """The event that gets furthest through the rule (the reading when there is one)."""
        return self.reading or max(self.events, key=lambda e: (e.stage, -e.atg), default=None)


def _place(m: Utr5, pos: int, ref: str, alt: str) -> tuple[int, str, str] | str:
    """(index of the allele's first base in the UTR, REF and ALT in transcript orientation), or why not assessed."""
    if not (set(ref) <= set("ACGT") and set(alt) <= set("ACGT")):
        return "non_acgt_allele"
    touched = (pos, pos + 1) if len(ref) == 1 and len(alt) > 1 else tuple(range(pos, pos + len(ref)))
    where = [m.locate(p) for p in touched]
    outside = [p for p, w in zip(touched, where, strict=True) if w is None]
    if len(outside) == len(touched):
        return "outside_utr"
    if outside:
        return "crosses_exon_junction" if any(m.in_intron(p) for p in outside) else "crosses_utr_boundary"
    index = [w for w in where[:len(ref)] if w is not None]
    if m.strand == "+":
        start, ref_t, alt_t = index[0], ref, alt
    else:
        start, ref_t, alt_t = min(index), revcomp(ref), revcomp(alt)
    if m.seq[start:start + len(ref_t)] != ref_t:
        return "ref_mismatch"
    return start, ref_t, alt_t


def _placement(ref_seq: str, alt_seq: str, left: int, right_ref: int, right_alt: int, length: int) -> tuple[int, int, int]:
    """Where a pure insertion or deletion is taken to sit: (left, right_ref, right_alt), the changed stretch being
    ref[left:right_ref] -> alt[left:right_alt]; `length` is the reference UTR's.

    In a repeat the same change can be written at several places (ATGG -> ATG deletes either G, AAATG -> AATG any
    of the A's), and a VCF writes the left-most one on the plus strand, which is the right-most one of a minus-strand
    transcript. An ATG that touches the repeat is intact under one place and "rebuilt" under another. Of the
    equivalent places that keep the change inside the UTR, the one under which the fewest ATGs of the alt sequence
    count as new is taken (an ATG the reference has at the corresponding place is the reference's own), then the most
    3' one (the HGVS rule), so that a start before the repeat counts as untouched. A substitution has one place."""
    d_ref, d_alt = right_ref - left, right_alt - left
    if (d_ref > 0) == (d_alt > 0):
        return left, right_ref, right_alt
    d = d_ref or d_alt
    seq, first, last = (ref_seq, 0, length - d) if d_ref else (alt_seq, 1, length - 1)  # the longer sequence
    lo = hi = left
    while lo > first and seq[lo - 1] == seq[lo - 1 + d]:
        lo -= 1
    while hi < last and seq[hi] == seq[hi + d]:
        hi += 1
    if lo == hi:
        return left, right_ref, right_alt
    alt_atgs = set(_atgs(alt_seq, length + d_alt - d_ref))
    # under place k the alt ATGs that overlap the junction (a deletion) or the inserted bases count as new
    k = max(range(lo, hi + 1), key=lambda k: (-sum(a in alt_atgs for a in range(k - 2, k + d_alt)), k))
    return k, k + d_ref, k + d_alt


def classify(m: Utr5, pos: int, ref: str, alt: str) -> Assessment:
    """Every upstream ATG gained and every upstream-ORF stop lost by one allele (plus strand, normalised) on one UTR."""
    placed = _place(m, pos, ref, alt)
    if isinstance(placed, str):
        return Assessment(False, placed)
    start, ref_t, alt_t = placed
    # Bases the two alleles share at their start and end are unchanged: [0, left) is the same at the same index in
    # both sequences; the alt bases from right_alt on are the reference's from right_alt - delta on.
    shared = min(len(ref_t), len(alt_t))
    p = next((i for i in range(shared) if ref_t[i] != alt_t[i]), shared)
    s = next((i for i in range(shared - p) if ref_t[-1 - i] != alt_t[-1 - i]), shared - p)
    delta = len(alt_t) - len(ref_t)
    length, alt_length = m.length, m.length + delta
    ref_seq = m.seq + m.cds_head
    alt_seq = m.seq[:start] + alt_t + m.seq[start + len(ref_t):] + m.cds_head
    left, right_ref, right_alt = _placement(ref_seq, alt_seq, start + p, start + len(ref_t) - s,
                                            start + len(alt_t) - s, length)  # fmt: skip
    events = []
    for a in _atgs(alt_seq, alt_length):
        if a + 3 <= left or a >= right_alt:
            continue  # the reference's own ATG
        stop = _first_stop(alt_seq, a, alt_length)
        strength, context = kozak(alt_seq, a)
        events.append(Event("uaug", "uorf" if stop is not None else _frame(alt_length, a), strength, context, a,
                            alt_length - a, _inside_open_orf(alt_seq, a)))  # fmt: skip
    # Existing upstream ORFs whose ATG lies wholly before the change: an ATG that is changed is a loss (not assessed),
    # and an ORF that starts after the change is not changed at all.
    by_stop: dict[int, list[int]] = {}
    for a in _atgs(ref_seq, length):
        if a + 3 > left:
            continue
        stop = _first_stop(ref_seq, a, length)
        if stop is None or stop + 3 <= left:
            continue  # already open into the CDS, or its stop is untouched and still the first
        same = stop + delta if stop >= right_ref else stop  # where that stop codon sits in the alt sequence
        if _first_stop(alt_seq, a, alt_length) != same:
            by_stop.setdefault(stop, []).append(a)
    for stop, starts in sorted(by_stop.items()):
        new_stop = _first_stop(alt_seq, starts[0], alt_length)  # the same for every start converging on this stop
        same = stop + delta if stop >= right_ref else stop
        if new_stop is not None and new_stop < same:
            continue  # an earlier stop: the ORF is shorter, nothing is lost
        # The start lies wholly before the change, at the same index in both sequences; its Kozak is read on the alt
        # sequence, because the change may begin at its +4 base. Strongest Kozak; ties: most upstream.
        a = max(starts, key=lambda x: (KOZAK_RANK[kozak(alt_seq, x)[0]], -x))
        strength, context = kozak(alt_seq, a)
        events.append(Event("ustop", "uorf" if new_stop is not None else _frame(alt_length, a), strength, context, a,
                            alt_length - a, False))  # fmt: skip
    return Assessment(True, None, tuple(events))
