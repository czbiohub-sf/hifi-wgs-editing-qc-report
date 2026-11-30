"""Loss of Function classification for additional genes of interest, and shared
gene-overlap / status-level helpers used by both the p53-pathway check (tp53_criteria.py)
and the additional-gene LoF check below.

Called by core.py for genes beyond TP53, which uses a dedicated curated database.
Currently supports BCOR; other genes can be added following the same pattern.
"""
from __future__ import annotations

from typing import Any


# Per-gene / overall status level labels, shared between the p53-pathway check and the
# additional-gene pathway-partner check so both render identical status text/CSS classes.
LEVEL_LABELS = {0: "pass", 1: "caution", 2: "fail"}
STATUS_CLASSES = {0: "val-good", 1: "val-caution", 2: "val-bad"}


def vaf_float(vaf_str) -> float:
    """Parse VAF string to float, returning 0.0 on failure."""
    try:
        return float(vaf_str)
    except (TypeError, ValueError):
        return 0.0


def gene_variant_overlap(
    symbol: str,
    chrom: str,
    start: int,
    end: int,
    all_small: list[dict[str, Any]],
    all_sv: list[dict[str, Any]],
    all_cnv: list[dict[str, Any]],
    sex: str = "",
) -> tuple[list[dict], list[dict], list[dict]]:
    """Filter already-parsed small variants/SVs/CNV calls to those overlapping a gene region.

    Returns (small_variants, sv_variants, cnv_overlaps), each normalized to the field
    names expected by the LoF/p53-pathway report templates.

    Each CNV overlap carries `expected_hemizygous`: one copy of chrX/chrY in a male sample
    is the normal state, not a finding. Without it every male line reports its single X as
    a BCOR "variant for review".
    """
    small_variants = [
        {
            "chrom": v["CHROM"], "pos": v["POS"], "ref": v["REF"], "alt": v["ALT"],
            "genotype": v.get("genotype", ""), "depth": v.get("depth", ""),
            "vaf": v.get("vaf", ""), "family_other_count": v.get("family_other_count"),
        }
        for v in all_small if v.get("SYMBOL") == symbol
    ]

    sv_variants = [
        {
            "chrom": v.get("SV_chrom", ""), "pos": v.get("SV_start", ""),
            "ref": v.get("REF", ""), "alt": v.get("ALT", ""),
            "genotype": v.get("genotype", ""), "depth": v.get("depth", ""),
            "vaf": v.get("vaf", ""), "family_other_count": v.get("family_other_count"),
        }
        for v in all_sv if symbol in v.get("Gene_name", "").split("/")
    ]

    is_male = str(sex).upper() == "MALE"
    cnv_overlaps = [
        {**c, "expected_hemizygous": bool(
            is_male and c["chrom"] in ("chrX", "chrY") and c.get("copy_number") == 1
        )}
        for c in all_cnv
        if c["chrom"] == chrom and c["start"] < end and c["end"] > start
    ]

    return small_variants, sv_variants, cnv_overlaps


def check_additional_gene_pathway(
    gene_config: dict, sample_data: dict[str, Any]
) -> list[dict[str, Any]]:
    """Build pathway-partner gene overlap results for an additional-gene LoF check.

    Mirrors the p53-pathway per-gene result shape (status/status_class/small_variants/
    sv_variants/cnv_overlaps), but with a simple presence-based status level (1 if any
    overlapping variant/CNV is found, else 0) rather than the p53-specific CN thresholds.
    """
    all_small = sample_data.get("small_variants", [])
    all_sv = sample_data.get("structural_variants", [])
    all_cnv = sample_data.get("cnv_calls") or []

    pathway_gene_results = []
    for pg in gene_config.get("functional_partner_genes", []):
        pg_symbol = pg["symbol"]
        pg_chrom = pg["chrom"]
        pg_start = pg["start"]
        pg_end = pg["end"]

        pg_small, pg_sv, pg_cnv = gene_variant_overlap(
            pg_symbol, pg_chrom, pg_start, pg_end, all_small, all_sv, all_cnv,
            sex=sample_data.get("sex", ""),
        )

        has_small = len(pg_small) > 0
        has_sv = len(pg_sv) > 0
        # An expected single X/Y in a male line is not a finding to review.
        has_cnv = any(not c.get("expected_hemizygous") for c in pg_cnv)
        pg_level = 1 if (has_small or has_sv or has_cnv) else 0
        pathway_gene_results.append({
            "symbol": pg_symbol,
            "chrom": pg_chrom,
            "start": pg_start,
            "end": pg_end,
            "role": pg.get("note", ""),
            "small_variants": pg_small,
            "sv_variants": pg_sv,
            "cnv_overlaps": pg_cnv,
            "has_small": has_small,
            "has_sv": has_sv,
            "has_cnv": has_cnv,
            "has_findings": has_small or has_sv or has_cnv,
            "status": LEVEL_LABELS[pg_level],
            "status_class": STATUS_CLASSES[pg_level],
        })

    return pathway_gene_results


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
        exp_criteria: list of {"label", "value", "passed"} (ClinVar)
        comp_criteria: list of {"label", "value", "passed"} (Truncating, SIFT, PolyPhen,
                       REVEL, BayesDel, AlphaMissense, CADD, SpliceAI)
        exp_criteria_count: int
        comp_criteria_count: int
        exp_lof: bool — True if any exp_criteria entry passed
        comp_lof: bool — True if any comp_criteria entry passed
        unevaluable_criteria: list[str]
    """
    unevaluable_criteria: list[str] = []

    # --- Experimental: ClinVar pathogenic + ≥1-star review status ---
    clin_sig = variant.get(_CLNSIG_COL, "").strip()
    clnrevstat = variant.get(_CLNREVSTAT_COL, "").strip()
    clinvar_passed = clin_sig in CLINVAR_PATHOGENIC_SIGS and clnrevstat in CLINVAR_REVIEW_STATUSES
    if clin_sig in CLINVAR_PATHOGENIC_SIGS and clnrevstat not in CLINVAR_REVIEW_STATUSES:
        unevaluable_criteria.append(
            f"ClinVar: CLNSIG={clin_sig!r} but review status {clnrevstat!r} "
            "does not meet ≥1-star threshold"
        )

    exp_criteria = [
        {
            "label": "ClinVar",
            "value": f"{clin_sig} ({clnrevstat})" if clin_sig else "—",
            "passed": clinvar_passed,
        },
    ]

    # --- Computational C-A: truncating consequence ---
    consequence_str = variant.get("Consequence", "")
    consequences = set(c.strip() for c in consequence_str.split("&") if c.strip())
    truncating_found = consequences & TRUNCATING_CONSEQUENCES
    is_missense = "missense_variant" in consequences

    sift = variant.get("SIFT", "").strip()
    polyphen = variant.get("PolyPhen", "").strip()
    revel = _try_float(variant.get(_REVEL_COL, ""))
    bayesdel = _try_float(variant.get(_BAYESDEL_COL, ""))
    alphamissense = _try_float(variant.get(_ALPHAMISSENSE_COL, ""))
    cadd = _try_float(variant.get(_CADD_COL, ""))
    max_splice = max(
        (_try_float(variant.get(col, "")) or 0.0 for col in _SPLICEAI_COLS),
        default=0.0,
    )

    comp_criteria = [
        {
            "label": "Truncating",
            "value": ", ".join(sorted(truncating_found)) if truncating_found else (consequence_str or "—"),
            "passed": bool(truncating_found),
        },
        {
            "label": "SIFT",
            "value": sift or "—",
            "passed": is_missense and sift.lower().startswith("deleterious"),
        },
        {
            "label": "PolyPhen",
            "value": polyphen or "—",
            "passed": is_missense and (
                polyphen.lower().startswith("probably_damaging")
                or polyphen.lower().startswith("possibly_damaging")
            ),
        },
        {
            "label": "REVEL",
            "value": f"{revel:.3f}" if revel is not None else "—",
            "passed": is_missense and revel is not None and revel >= 0.5,
        },
        {
            "label": "BayesDel",
            "value": f"{bayesdel:.3f}" if bayesdel is not None else "—",
            "passed": is_missense and bayesdel is not None and bayesdel >= 0.16,
        },
        {
            "label": "AlphaMissense",
            "value": f"{alphamissense:.3f}" if alphamissense is not None else "—",
            "passed": is_missense and alphamissense is not None and alphamissense >= 0.564,
        },
        {
            "label": "CADD",
            "value": f"{cadd:.1f}" if cadd is not None else "—",
            "passed": is_missense and cadd is not None and cadd >= 25,
        },
        {
            "label": "SpliceAI",
            "value": f"{max_splice:.3f}",
            "passed": max_splice >= 0.5,
        },
    ]

    return {
        "exp_criteria": exp_criteria,
        "comp_criteria": comp_criteria,
        "exp_criteria_count": sum(c["passed"] for c in exp_criteria),
        "comp_criteria_count": sum(c["passed"] for c in comp_criteria),
        "exp_lof": any(c["passed"] for c in exp_criteria),
        "comp_lof": any(c["passed"] for c in comp_criteria),
        "unevaluable_criteria": unevaluable_criteria,
    }
