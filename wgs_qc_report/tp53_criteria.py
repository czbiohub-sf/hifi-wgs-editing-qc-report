"""TP53 Loss of Function criteria, computed directly from IARC MutationView row fields.

Single source of truth for TP53 LoF thresholds — used both by prepare_tp53_db.py (to
decide which MutationView rows are flaggable) and by core.py (to render a per-criterion
breakdown at report time). Computing per-criterion pass/fail here, from the same raw
MutationView columns, means the report never depends on a precomputed boolean column
in tp53_flaggable.csv.gz staying in sync with these thresholds.

Criteria are consolidated from the underlying MutationView columns where multiple columns
represent the same assay/evidence type (DNE_LOFclass + DNEclass are both dominant-negative
assay calls; the N1/N2/N3 transactivation panels are the same >=20%-WT-retention assay run
in different cell systems), so the report shows one row per distinct line of evidence.
"""
from __future__ import annotations


def _try_float(val) -> float | None:
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def _quantitative_mean(row: dict, columns: list[str]) -> float | None:
    """Mean of available numeric values for the given columns.

    Returns None if ALL contributing columns are missing/non-numeric (criterion skipped
    rather than failed).
    """
    values = [v for v in (_try_float(row.get(col, "")) for col in columns) if v is not None]
    return sum(values) / len(values) if values else None


def classify_tp53_detail(row: dict) -> dict:
    """Per-criterion LoF breakdown for a TP53 MutationView row.

    Returns dict with:
      exp_criteria: list of {"label", "value", "passed"} (TransactClass, DNE, SFClass, TAssay)
      comp_criteria: list of {"label", "value", "passed"} (SIFT, PolyPhen, BayesDel, REVEL,
                     AGVGD, SpliceAI, Truncating)
      exp_lof: bool — True if any exp_criteria entry passed
      comp_lof: bool — True if any comp_criteria entry passed
    """
    transactivation_class = row.get("TransactivationClass", "").strip()
    dne_lof_class = row.get("DNE_LOFclass", "").strip()
    dne_class = row.get("DNEclass", "").strip()
    sf_class = row.get("StructureFunctionClass", "").strip()

    n1 = _quantitative_mean(row, [
        "WAF1nWT", "MDM2nWT", "BAXnWT", "h1433snWT",
        "AIP1nWT", "GADD45nWT", "NOXAnWT", "P53R2nWT",
    ])
    n2 = _quantitative_mean(row, [
        "WAF1nWT_Saos2", "MDM2nWT_Saos2", "BAXnWT_Saos2",
        "h1433snWT_Saos2", "AIP1nWT_Saos2", "PUMAnWT_Saos2",
    ])
    n3 = _quantitative_mean(row, ["SubG1nWT_Saos2"])
    tassay_parts = [
        f"{label}={val:.0f}%" for label, val in (("N1", n1), ("N2", n2), ("N3", n3)) if val is not None
    ]

    dne_parts = [v for v in (dne_lof_class, dne_class) if v]

    exp_criteria = [
        {
            "label": "TransactClass",
            "value": transactivation_class or "—",
            "passed": transactivation_class == "non-functional",
        },
        {
            "label": "DNE",
            "value": " / ".join(dne_parts) if dne_parts else "—",
            "passed": dne_lof_class in ("DNE_LOF", "notDNE_LOF") or dne_class.lower() == "yes",
        },
        {
            "label": "SFClass",
            "value": sf_class or "—",
            "passed": sf_class == "non-functional",
        },
        {
            "label": "TAssay",
            "value": ", ".join(tassay_parts) if tassay_parts else "—",
            "passed": any(v is not None and v <= 20 for v in (n1, n2, n3)),
        },
    ]

    sift_class = row.get("SIFTClass", "").strip()
    polyphen2 = row.get("Polyphen2", "").strip()
    bayesdel = _try_float(row.get("BayesDel", ""))
    revel = _try_float(row.get("REVEL", ""))
    agvgd_class = row.get("AGVGDClass", "").strip()
    splice_vals = [
        v for v in (
            _try_float(row.get(col, ""))
            for col in ("SpliceAI_DS_AL", "SpliceAI_DS_AG", "SpliceAI_DS_DG", "SpliceAI_DS_DL")
        )
        if v is not None
    ]
    splice_max = max(splice_vals) if splice_vals else None
    effect = row.get("Effect", "").strip()
    effect_group3 = row.get("EffectGroup3", "").strip()

    comp_criteria = [
        {
            "label": "SIFT",
            "value": sift_class or "—",
            "passed": sift_class.lower() == "damaging",
        },
        {
            "label": "PolyPhen",
            "value": polyphen2 or "—",
            "passed": polyphen2 in ("D", "P"),
        },
        {
            "label": "BayesDel",
            "value": f"{bayesdel:.3f}" if bayesdel is not None else "—",
            "passed": bayesdel is not None and bayesdel >= 0.16,
        },
        {
            "label": "REVEL",
            "value": f"{revel:.3f}" if revel is not None else "—",
            "passed": revel is not None and revel > 0.5,
        },
        {
            "label": "AGVGD",
            "value": agvgd_class or "—",
            "passed": bool(agvgd_class) and agvgd_class not in ("C0", "NA"),
        },
        {
            "label": "SpliceAI",
            "value": f"{splice_max:.3f}" if splice_max is not None else "—",
            "passed": splice_max is not None and splice_max >= 0.5,
        },
        {
            "label": "Truncating",
            "value": effect or "—",
            "passed": effect.lower() in ("fs", "splice", "nonsense") or effect_group3 == "4",
        },
    ]

    return {
        "exp_criteria": exp_criteria,
        "comp_criteria": comp_criteria,
        "exp_criteria_count": sum(c["passed"] for c in exp_criteria),
        "comp_criteria_count": sum(c["passed"] for c in comp_criteria),
        "exp_lof": any(c["passed"] for c in exp_criteria),
        "comp_lof": any(c["passed"] for c in comp_criteria),
    }


def classify_tp53_lof(row: dict) -> tuple[bool, bool]:
    """(exp_lof, comp_lof) booleans — thin wrapper over classify_tp53_detail for callers
    (e.g. prepare_tp53_db.py) that only need the overall flags, not the per-criterion detail.
    """
    detail = classify_tp53_detail(row)
    return detail["exp_lof"], detail["comp_lof"]
