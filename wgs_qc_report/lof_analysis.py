"""Loss of Function classification for additional genes of interest.

Called by core.py for genes beyond TP53, which uses a dedicated curated database.
Currently supports BCOR; other genes can be added following the same pattern.
"""
from __future__ import annotations


# VEP SO consequences treated as truncating for C-A
TRUNCATING_CONSEQUENCES = frozenset([
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "start_lost",
    "stop_lost",
])

# ClinVar significance values considered pathogenic for experimental criterion
CLINVAR_PATHOGENIC_SIGS = frozenset([
    "Pathogenic",
    "Likely_pathogenic",
    "Pathogenic/Likely_pathogenic",
])

# 4-star ClinVar review statuses (1-star through 4-star per ClinGen criteria)
CLINVAR_REVIEW_STATUSES = frozenset([
    "criteria_provided,_single_submitter",
    "criteria_provided,multiple_submitters,no_conflicts",
    "reviewed_by_expert_panel",
    "practice_guideline",
])

# Annotations needed for full BCOR classification that are NOT in current pipeline VCF output
BCOR_MISSING_ANNOTATION_NOTES = [
    "CLNREVSTAT — ClinVar review status (needed to confirm experimental LoF: pathogenic ClinVar entry with ≥1-star review). CLIN_SIG is available but review status is not.",
    "LOFTEE — High-confidence LoF filter for truncating variants (C-A is reported without LOFTEE HC restriction).",
    "REVEL — Missense pathogenicity score (C-B criterion; threshold ≥ 0.5).",
    "BayesDel — Missense pathogenicity score (C-B criterion; threshold ≥ 0.16).",
    "AlphaMissense — Missense pathogenicity score (C-B criterion; threshold ≥ 0.564).",
    "CADD_phred — Combined annotation score (C-B criterion; threshold ≥ 25).",
    "SpliceAI_DS — Splice site disruption score (C-C criterion; threshold ≥ 0.5).",
]


def classify_bcor_variant(variant: dict) -> dict:
    """Classify a variant in BCOR as experimentally-validated and/or computationally-predicted LoF.

    Uses VEP annotation columns available in the current pipeline output.
    Several criteria cannot be evaluated due to missing annotations; these are noted in
    the returned 'unevaluable_criteria' list.

    Args:
        variant: dict with VEP annotation columns from the annotated ranked TSV
                 (Consequence, SIFT, PolyPhen, CLIN_SIG, gnomADg_AF, etc.)

    Returns dict with:
        exp_lof: bool — any experimental criterion fired
        comp_lof: bool — any computational criterion fired
        exp_criteria_fired: list[str] — human-readable descriptions of fired experimental criteria
        comp_criteria_fired: list[str] — human-readable descriptions of fired computational criteria
        unevaluable_criteria: list[str] — criteria that could not be assessed (missing annotations)
    """
    exp_criteria_fired: list[str] = []
    comp_criteria_fired: list[str] = []
    unevaluable_criteria: list[str] = []

    # --- Experimental: ClinVar pathogenic + review status ---
    clin_sig = variant.get("CLIN_SIG", "").strip()
    if clin_sig in CLINVAR_PATHOGENIC_SIGS:
        # CLNREVSTAT not in pipeline output; we note the partial signal but cannot confirm
        unevaluable_criteria.append(
            f"Experimental (ClinVar): CLIN_SIG={clin_sig!r} is pathogenic, "
            "but CLNREVSTAT is unavailable — cannot confirm ≥1-star review status"
        )
    # (If CLNREVSTAT becomes available, the full criterion fires here)

    # --- Computational C-A: truncating consequence ---
    consequence_str = variant.get("Consequence", "")
    consequences = set(c.strip() for c in consequence_str.split("&") if c.strip())
    truncating_found = consequences & TRUNCATING_CONSEQUENCES
    if truncating_found:
        comp_criteria_fired.append(
            f"C-A (truncating): {', '.join(sorted(truncating_found))}"
            " — LOFTEE unavailable, HC restriction not applied"
        )

    # --- Computational C-B: missense damaging ---
    if "missense_variant" in consequences:
        sift = variant.get("SIFT", "").strip()
        polyphen = variant.get("PolyPhen", "").strip()

        if sift.lower().startswith("deleterious"):
            comp_criteria_fired.append(f"C-B (missense): SIFT={sift!r}")
        if polyphen.lower().startswith("probably_damaging") or polyphen.lower().startswith("possibly_damaging"):
            comp_criteria_fired.append(f"C-B (missense): PolyPhen={polyphen!r}")

        for ann in ["REVEL", "BayesDel", "AlphaMissense", "CADD_phred"]:
            unevaluable_criteria.append(f"C-B (missense): {ann} not in pipeline output")

    # --- Computational C-C: splice damaging ---
    unevaluable_criteria.append("C-C (splice): SpliceAI_DS scores not in pipeline output")

    exp_lof = len(exp_criteria_fired) > 0
    comp_lof = len(comp_criteria_fired) > 0

    return {
        "exp_lof": exp_lof,
        "comp_lof": comp_lof,
        "exp_criteria_fired": exp_criteria_fired,
        "comp_criteria_fired": comp_criteria_fired,
        "unevaluable_criteria": unevaluable_criteria,
    }
