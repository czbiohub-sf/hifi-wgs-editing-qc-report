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

# ClinVar review statuses meeting ≥1-star threshold (ClinGen criteria)
CLINVAR_REVIEW_STATUSES = frozenset([
    "criteria_provided,_single_submitter",
    "criteria_provided,multiple_submitters,no_conflicts",
    "reviewed_by_expert_panel",
    "practice_guideline",
])

# Annotations still absent from pipeline output
BCOR_MISSING_ANNOTATION_NOTES = [
    "LOFTEE — High-confidence LoF filter for truncating variants (C-A is reported without LOFTEE HC restriction).",
]

# Actual TSV column names for pathogenicity scores (differ from canonical tool names)
_REVEL_COL = "REVEL_score"
_BAYESDEL_COL = "BayesDel_noAF_score"
_ALPHAMISSENSE_COL = "AlphaMissense_score"
_CADD_COL = "CADD_phred"
_CLNSIG_COL = "ClinVar_CLNSIG"
_CLNREVSTAT_COL = "ClinVar_CLNREVSTAT"
_SPLICEAI_COLS = ("SpliceAI_DS_AG", "SpliceAI_DS_AL", "SpliceAI_DS_DG", "SpliceAI_DS_DL")


def _try_float(val: str | None) -> float | None:
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def classify_bcor_variant(variant: dict) -> dict:
    """Classify a variant in BCOR as experimentally-validated and/or computationally-predicted LoF.

    Args:
        variant: dict with annotation columns from the annotated ranked TSV.

    Returns dict with:
        exp_lof: bool
        comp_lof: bool
        exp_criteria_fired: list[str]
        comp_criteria_fired: list[str]
        unevaluable_criteria: list[str]
    """
    exp_criteria_fired: list[str] = []
    comp_criteria_fired: list[str] = []
    unevaluable_criteria: list[str] = []

    # --- Experimental: ClinVar pathogenic + ≥1-star review status ---
    clin_sig = variant.get(_CLNSIG_COL, "").strip()
    clnrevstat = variant.get(_CLNREVSTAT_COL, "").strip()
    if clin_sig in CLINVAR_PATHOGENIC_SIGS:
        if clnrevstat in CLINVAR_REVIEW_STATUSES:
            exp_criteria_fired.append(f"ClinVar: {clin_sig} ({clnrevstat})")
        else:
            unevaluable_criteria.append(
                f"ClinVar: CLNSIG={clin_sig!r} but review status {clnrevstat!r} "
                "does not meet ≥1-star threshold"
            )

    # --- Computational C-A: truncating consequence ---
    consequence_str = variant.get("Consequence", "")
    consequences = set(c.strip() for c in consequence_str.split("&") if c.strip())
    truncating_found = consequences & TRUNCATING_CONSEQUENCES
    if truncating_found:
        comp_criteria_fired.append(
            f"C-A (truncating): {', '.join(sorted(truncating_found))}"
            " [LOFTEE unavailable — HC restriction not applied]"
        )

    # --- Computational C-B: missense damaging ---
    if "missense_variant" in consequences:
        sift = variant.get("SIFT", "").strip()
        polyphen = variant.get("PolyPhen", "").strip()
        revel = _try_float(variant.get(_REVEL_COL, ""))
        bayesdel = _try_float(variant.get(_BAYESDEL_COL, ""))
        alphamissense = _try_float(variant.get(_ALPHAMISSENSE_COL, ""))
        cadd = _try_float(variant.get(_CADD_COL, ""))

        if sift.lower().startswith("deleterious"):
            comp_criteria_fired.append(f"C-B: SIFT={sift}")
        if polyphen.lower().startswith("probably_damaging") or polyphen.lower().startswith("possibly_damaging"):
            comp_criteria_fired.append(f"C-B: PolyPhen={polyphen}")
        if revel is not None and revel >= 0.5:
            comp_criteria_fired.append(f"C-B: REVEL={revel:.3f}")
        if bayesdel is not None and bayesdel >= 0.16:
            comp_criteria_fired.append(f"C-B: BayesDel={bayesdel:.3f}")
        if alphamissense is not None and alphamissense >= 0.564:
            comp_criteria_fired.append(f"C-B: AlphaMissense={alphamissense:.3f}")
        if cadd is not None and cadd >= 25:
            comp_criteria_fired.append(f"C-B: CADD_phred={cadd:.1f}")

    # --- Computational C-C: splice damaging ---
    max_splice = max(
        (_try_float(variant.get(col, "")) or 0.0 for col in _SPLICEAI_COLS),
        default=0.0,
    )
    if max_splice >= 0.5:
        comp_criteria_fired.append(f"C-C (splice): max SpliceAI DS={max_splice:.3f}")

    exp_lof = len(exp_criteria_fired) > 0
    comp_lof = len(comp_criteria_fired) > 0

    return {
        "exp_lof": exp_lof,
        "comp_lof": comp_lof,
        "exp_criteria_fired": exp_criteria_fired,
        "comp_criteria_fired": comp_criteria_fired,
        "unevaluable_criteria": unevaluable_criteria,
    }
