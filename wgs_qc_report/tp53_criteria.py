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

import csv
import gzip
import re
from pathlib import Path
from typing import Any, Optional

from .lof_analysis import LEVEL_LABELS, STATUS_CLASSES, gene_variant_overlap, vaf_float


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


def parse_g_description(g_desc: str) -> Optional[dict]:
    """Parse g_description_GRCh38 for any HGVS variant type.

    Returns dict with 'start', 'end', 'type', and optionally 'ref'/'alt', or None.
    Handles: SNV (A>T), del, dup, ins, delins (single and range forms).
    """
    if not g_desc or g_desc in ("NA", ""):
        return None

    m = re.match(r"^g\.(\d+)([A-Z])>([A-Z])$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "snv", "ref": m.group(2), "alt": m.group(3)}

    m = re.match(r"^g\.(\d+)del$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "del"}

    m = re.match(r"^g\.(\d+)_(\d+)del$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "del"}

    m = re.match(r"^g\.(\d+)dup$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "dup"}

    m = re.match(r"^g\.(\d+)_(\d+)dup$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "dup"}

    m = re.match(r"^g\.(\d+)_(\d+)ins(\S+)$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "ins"}

    m = re.match(r"^g\.(\d+)_(\d+)delins(\S+)$", g_desc)
    if m:
        return {"start": int(m.group(1)), "end": int(m.group(2)), "type": "delins"}

    m = re.match(r"^g\.(\d+)delins(\S+)$", g_desc)
    if m:
        pos = int(m.group(1))
        return {"start": pos, "end": pos, "type": "delins"}

    return None


def vcf_variant_range(pos: int, ref: str, alt: str) -> tuple[int, int, str]:
    """Convert VCF (pos, ref, alt) to HGVS-equivalent affected genomic range.

    VCF indels include an anchor base; this strips it to get the actual affected range.
    Returns (hgvs_start, hgvs_end, variant_class) where class is 'snv', 'del', 'ins', or 'delins'.
    """
    if len(ref) == 1 and len(alt) == 1:
        return pos, pos, "snv"

    # Find common prefix length (shared anchor bases)
    min_len = min(len(ref), len(alt))
    prefix = 0
    while prefix < min_len and ref[prefix] == alt[prefix]:
        prefix += 1

    # Find common suffix length
    suffix = 0
    while suffix < min_len - prefix and ref[-(suffix + 1)] == alt[-(suffix + 1)]:
        suffix += 1

    ref_core = ref[prefix: len(ref) - suffix if suffix else len(ref)]
    alt_core = alt[prefix: len(alt) - suffix if suffix else len(alt)]
    core_pos = pos + prefix

    if not alt_core:
        # Pure deletion
        return core_pos, core_pos + len(ref_core) - 1, "del"
    elif not ref_core:
        # Pure insertion — HGVS places it between (core_pos-1) and core_pos
        return core_pos - 1, core_pos, "ins"
    else:
        # Complex substitution (delins or MNV)
        return core_pos, core_pos + len(ref_core) - 1, "delins"


def load_tp53_db(db_path: Path, logger=None) -> dict[str, Any]:
    """Load precomputed TP53 flaggable mutations from tp53_flaggable.csv.gz.

    Generated by prepare_tp53_db.py: entries passing >= 1 experimental or
    computational LoF criterion, with validated polymorphisms pre-excluded.
    Includes a criteria_met column.

    Returns dict with keys:
      'available': bool — True if DB was found and loaded
      'snv_dict':  {(pos, ref, alt): row} for O(1) exact SNV matching
      'indel_list': [{'parsed': {...}, 'row': {...}}] for range-based indel matching

    Callers (core.py) are responsible for caching the result; this function always
    re-reads from disk.
    """
    empty = {"available": False, "snv_dict": {}, "indel_list": []}

    if not db_path.exists():
        if logger:
            logger.warning(
                f"TP53 flaggable DB not found: {db_path}. Run prepare_tp53_db.py to generate it."
            )
        return empty

    snv_dict: dict[tuple[int, str, str], dict] = {}
    indel_list: list[dict] = []

    try:
        with gzip.open(db_path, "rt", newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                g_desc = row.get("g_description_GRCh38", "")
                parsed = parse_g_description(g_desc)
                if parsed is None:
                    continue
                if parsed["type"] == "snv":
                    key = (parsed["start"], parsed["ref"], parsed["alt"])
                    snv_dict[key] = row
                else:
                    indel_list.append({"parsed": parsed, "row": row})
    except Exception as e:
        if logger:
            logger.warning(f"Failed to load TP53 flaggable DB: {e}")
        return empty

    return {"available": True, "snv_dict": snv_dict, "indel_list": indel_list}


def find_tp53_lof_variants(tp53_variants: list[dict], db: dict[str, Any]) -> list[dict]:
    """Match a sample's TP53-region variants against the flaggable DB and annotate hits.

    tp53_variants: variant dicts (from ReportGenerator._search_variants_in_region),
    already VAF-filtered by the caller.
    db: as returned by load_tp53_db().

    Returns the list of flagged (matched) variants, each annotated with tp53_* fields.
    """
    snv_dict = db["snv_dict"]
    indel_list = db["indel_list"]

    flagged_variants = []
    for variant in tp53_variants:
        try:
            pos = int(variant.get("pos", 0))
        except (ValueError, TypeError):
            continue
        ref = variant.get("ref", "")
        alt = variant.get("alt", "")

        vcf_start, vcf_end, vcf_type = vcf_variant_range(pos, ref, alt)

        if vcf_type == "snv":
            db_match = snv_dict.get((vcf_start, ref, alt))
        else:
            # Exact coordinate + type match against indel entries
            db_match = None
            for entry in indel_list:
                p = entry["parsed"]
                if vcf_type == p["type"] and vcf_start == p["start"] and vcf_end == p["end"]:
                    db_match = entry["row"]
                    break

        if db_match is None:
            continue

        # Recomputed from the DB row's raw MutationView columns (not the row's own
        # precomputed exp_lof/comp_lof columns) so per-criterion detail stays correct
        # even if tp53_flaggable.csv.gz predates a criteria change.
        criteria_detail = classify_tp53_detail(db_match)
        flagged_variants.append({
            **variant,
            "tp53_effect": db_match.get("Effect", ""),
            "tp53_codon": db_match.get("Codon_number", ""),
            "tp53_prot": db_match.get("ProtDescription", ""),
            "tp53_hotspot": db_match.get("Hotspot", ""),
            "tp53_exp_criteria": criteria_detail["exp_criteria"],
            "tp53_comp_criteria": criteria_detail["comp_criteria"],
            "tp53_exp_criteria_count": criteria_detail["exp_criteria_count"],
            "tp53_comp_criteria_count": criteria_detail["comp_criteria_count"],
            "tp53_exp_lof": criteria_detail["exp_lof"],
            "tp53_comp_lof": criteria_detail["comp_lof"],
            "tp53_cosmic_link": db_match.get("COSMIClink", ""),
            "tp53_clinvar_link": db_match.get("CLINVARlink", ""),
        })

    return flagged_variants


def check_p53_pathway(
    sample_data: dict[str, Any],
    p53_pathway_genes: list[dict],
    del_cn_threshold: float,
    amp_cn_threshold: float,
) -> dict[str, Any]:
    """Check P53 pathway gene integrity using variant report data and CNV calls.

    Variants shown are the same subset already displayed in variant-report.html,
    filtered to those overlapping each pathway gene.

    Returns a dict with overall status, per-gene results, and a has_findings flag.
    """
    all_cnv_calls = sample_data.get("cnv_calls") or []

    # Use the same already-loaded, already-filtered data as the variant report.
    all_small = sample_data.get("small_variants", [])
    all_sv = sample_data.get("structural_variants", [])

    # Status levels: 0=PASS, 1=CAUTION, 2=FAIL
    overall_level = 0

    gene_results = []

    for gene in p53_pathway_genes:
        symbol = gene["symbol"]
        chrom = gene["chrom"]
        start = gene["start"]
        end = gene["end"]

        small_variants, sv_variants, cnv_overlaps = gene_variant_overlap(
            symbol, chrom, start, end, all_small, all_sv, all_cnv_calls,
            sex=sample_data.get("sex", ""),
        )

        gene_level = 0  # per-gene status level

        # One copy of chrX/chrY in a male sample is the normal state. It is excluded from
        # has_cnv below, so the status loops must skip it too or a gene would be flagged
        # CAUTION while its tile reports no copy-number change.
        reportable_cnv = [c for c in cnv_overlaps if not c.get("expected_hemizygous")]

        # Evaluate FAIL conditions
        if symbol == "TP53":
            for c in reportable_cnv:
                if c["copy_number"] == 0:
                    gene_level = max(gene_level, 2)  # FAIL: homozygous deletion
                elif c["copy_number"] <= del_cn_threshold:
                    gene_level = max(gene_level, 1)  # CAUTION: hemizygous deletion
        if symbol in ("MDM2", "MDM4"):
            for c in reportable_cnv:
                if c["copy_number"] > 8:
                    gene_level = max(gene_level, 2)  # FAIL: high-level amplification
                elif c["copy_number"] > amp_cn_threshold:
                    gene_level = max(gene_level, 1)  # CAUTION: gain
        if symbol in ("ATM", "CDKN2A", "CHEK2"):
            for c in reportable_cnv:
                if c["copy_number"] <= del_cn_threshold:
                    gene_level = max(gene_level, 1)  # CAUTION: deletion

        # CAUTION conditions for small variants / SVs apply to all genes
        if small_variants:
            gene_level = max(gene_level, 1)
        if sv_variants:
            gene_level = max(gene_level, 1)

        overall_level = max(overall_level, gene_level)

        has_small = len(small_variants) > 0
        has_sv = len(sv_variants) > 0
        # An expected single X/Y in a male line is not a finding to review.
        has_cnv = len(reportable_cnv) > 0

        gene_results.append({
            "symbol": symbol,
            "chrom": chrom,
            "start": start,
            "end": end,
            "role": gene["role"],
            "flag_amplification": gene["flag_amplification"],
            "flag_deletion": gene["flag_deletion"],
            "small_variants": small_variants,
            "sv_variants": sv_variants,
            "cnv_overlaps": cnv_overlaps,
            "has_small": has_small,
            "has_sv": has_sv,
            "has_cnv": has_cnv,
            "has_findings": has_small or has_sv or has_cnv,
            "status": LEVEL_LABELS[gene_level],
            "status_class": STATUS_CLASSES[gene_level],
        })

    status_labels = {0: "PASS", 1: "CAUTION", 2: "FAIL"}
    status_classes = {0: "val-good", 1: "val-caution", 2: "val-bad"}
    has_findings = overall_level > 0

    return {
        "status": status_labels[overall_level],
        "status_class": status_classes[overall_level],
        "gene_results": gene_results,
        "has_findings": has_findings,
    }
