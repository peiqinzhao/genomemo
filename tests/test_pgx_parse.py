"""Parsing helpers on synthetic PharmCAT-shaped records (no real genotypes)."""

from __future__ import annotations

from genomemo.pgx.parse import _actionable, _clean, _dip_name, _gene_row, _lookup_value


def _dip(a1: str, a2: str | None, pheno: str | None = None, ref: bool = False) -> dict:
    allele = lambda n: {"gene": "G", "name": n, "function": None, "reference": ref}
    return {
        "allele1": allele(a1), "allele2": allele(a2) if a2 else None, "label": "display label",
        "phenotypes": [pheno] if pheno else [], "activityScore": None, "matchScore": 5, "gene": "G",
    }  # fmt: skip


def _gene(symbol: str, dips: list[dict], source: str = "MATCHER", components: list | None = None) -> dict:
    return {
        "geneSymbol": symbol, "chr": "chr1", "callSource": source, "sourceDiplotypes": dips,
        "recommendationDiplotypes": dips, "matcherComponentHaplotypes": components or [],
        "matcherHomozygousComponentHaplotypes": [], "uncalledHaplotypes": [], "messages": [],
        "relatedDrugs": [], "phased": False, "effectivelyPhased": True,
    }  # fmt: skip


def _match(missing: list[int]) -> dict:
    return {"matchData": {
        "missingPositions": [{"chromosome": "chr1", "position": p, "rsid": None} for p in missing],
        "positionsWithUndocumentedVariations": [],
    }}  # fmt: skip


def _status(gene: dict, missing: list[int] | None = None) -> str:
    match = {gene["geneSymbol"]: _match(missing or [])} if gene["callSource"] == "MATCHER" else {}
    return _gene_row(gene, match, {}, "x")[3]


def test_dip_name_follows_pharmcat_tsv() -> None:
    assert _dip_name(_dip("*1", "*6"), []) == "*1/*6"
    assert _dip_name(_dip("Reference", None), []) == "Reference"
    assert _dip_name(_dip("Reference", None), ["Reference"]) == "Reference/Reference"


def test_gene_status() -> None:
    assert _status(_gene("CYP2C19", [_dip("*1", "*2", "Intermediate Metabolizer")])) == "called"
    assert _status(_gene("TPMT", [_dip("*1", "*1", "Normal Metabolizer")]), missing=[123]) == "incomplete"
    two = [_dip("*1", "*4"), _dip("*4", "*6")]
    assert _status(_gene("CYP2B6", two)) == "ambiguous"
    # DPYD/RYR1 list single variants joined with AND: one call, not an ambiguity.
    assert _status(_gene("DPYD", two)) == "called"
    assert _status(_gene("CYP2D6", [_dip("Unknown", "Unknown")], source="NONE")) == "not_called"


def test_lookup_value_and_clean() -> None:
    assert _lookup_value({"*1": 2.0}) == "*1/*1"
    assert _lookup_value({"*1": 1.0, "*6": 1.0}) == "*1/*6"
    assert _lookup_value("Poor Metabolizer") == "Poor Metabolizer"
    assert _clean("Use &quot;less&quot;<ul><li>a</li><li>b</li></ul>") == 'Use "less"\n- a\n- b'


def test_actionable_heuristic() -> None:
    ann = {"drugRecommendation": "text", "classification": "Strong"}
    normal, poor = _dip("*1", "*1", "Normal Metabolizer"), _dip("*3", "*3", "Poor Metabolizer")
    assert _actionable(ann, [poor], (True, False, False)) is True
    assert _actionable(ann, [normal], (True, False, False)) is False  # standard-of-care text
    assert _actionable(ann, [poor], (False, False, False)) is False
    assert _actionable({**ann, "classification": "No recommendation"}, [poor], (True, True, True)) is False
    assert _actionable({"drugRecommendation": None}, [poor], (True, False, False)) is None  # flow chart
    variant = _dip("rs1 variant (T)", "rs1 variant (T)")
    assert _actionable(ann, [variant], (True, False, False)) is True
    assert _actionable(ann, [_dip("rs1 reference (C)", "rs1 reference (C)", ref=True)], (True, False, False)) is False


def test_mt_rnr1_uncertain_risk_is_a_default_phenotype_and_increased_risk_is_not() -> None:
    """CPIC's text for "uncertain risk" is the normal-risk one (standard doses), so it is not flagged."""
    from genomemo.pgx.parse import _actionable, _is_default

    rec = {"drugRecommendation": "Use aminoglycoside antibiotics at standard doses", "classification": "Optional"}
    flags = (True, False, False)
    uncertain = {"phenotypes": ["uncertain risk of aminoglycoside-induced hearing loss"]}
    increased = {"phenotypes": ["increased risk of aminoglycoside-induced hearing loss"]}
    assert _is_default(uncertain) and not _is_default(increased)
    assert _actionable(rec, [uncertain], flags) is False and _actionable(rec, [increased], flags) is True


def test_a_call_that_rests_on_a_hint_of_reference_keeps_the_count_and_the_positions() -> None:
    from genomemo.pgx.parse import GENE_SCHEMA

    names = [n for n, _ in GENE_SCHEMA]
    gene = _gene("TPMT", [_dip("*1", "*1", "Normal Metabolizer")])
    counts = {"TPMT": {"n_positions": 5, "n_ref_callable": 3, "weak": ["rs1", "chr1:200"]}}
    row = dict(zip(names, _gene_row(gene, {"TPMT": _match([])}, counts, "x")))
    assert row["status"] == "called"  # PharmCAT saw every position; the doubt is in the two columns
    assert row["n_ref_weak"] == 2 and row["weak_positions"] == ["rs1", "chr1:200"]
    plain = dict(zip(names, _gene_row(gene, {"TPMT": _match([])}, {"TPMT": {"n_positions": 5}}, "x")))
    assert plain["n_ref_weak"] == 0 and plain["weak_positions"] == []
    # an outside call (from the reads) does not rest on the VCF's positions
    outside = dict(zip(names, _gene_row(_gene("TPMT", [_dip("*1", "*1")], source="OUTSIDE"), {}, counts, "x")))
    assert outside["n_ref_weak"] == 0 and outside["weak_positions"] == []
