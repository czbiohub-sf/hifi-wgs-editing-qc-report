"""CRISPR-read integration classification fallback logic.

Used when the pipeline's pre-computed `edit_qc_categories_tsv` is unavailable.
Approximates the pipeline's BLASTn-based categorization using coverage data
from the wide faithful TSV. Called by core.py.
"""
from __future__ import annotations

from typing import Optional

from .config import MIN_COVERAGE


def categorize_integration(parts_data: dict[str, dict], target_len: int) -> str:
    """
    Categorize a read based on CRISPR part integration evidence.

    Fallback logic used when the pipeline categories TSV is unavailable.
    Approximates the pipeline's BLASTn-based categorization using coverage
    data from the wide faithful TSV.  Key thresholds match the pipeline:
      HDR gap ≤ 5 bp, WT gap ≤ 20 bp, min_flank = 50 bp.

    Returns: "faithful", "failed", "misintegration", or "insufficient"
    """
    GAP_TOLERANCE = 25

    left_ha = parts_data.get("left_HA", {})
    right_ha = parts_data.get("right_HA", {})
    payload = parts_data.get("payload", {})
    hdr_template = parts_data.get("HDR_template", {})

    # Misintegration: any part has > 1 hit
    for part_name, part in parts_data.items():
        if "template" not in part_name.lower() and part.get("num_hits", 0) > 1:
            return "misintegration"

    left_coords = _parse_coords(left_ha.get("hit_coords", ""))
    right_coords = _parse_coords(right_ha.get("hit_coords", ""))
    payload_coords = _parse_coords(payload.get("hit_coords", ""))
    hdr_coords = _parse_coords(hdr_template.get("hit_coords", ""))

    # Get strand from any available part
    strand_coord = hdr_coords or left_coords or payload_coords or right_coords
    is_negative = strand_coord["strand"] == "-" if strand_coord else False

    # Failed integration: both arms present with ≤20bp gap AND no payload
    # (matches pipeline WT_THR=20; gap measured in target reference coordinates)
    if (
        left_coords
        and right_coords
        and left_ha.get("cov", 0) >= MIN_COVERAGE
        and right_ha.get("cov", 0) >= MIN_COVERAGE
        and not (payload_coords and payload.get("cov", 0) >= MIN_COVERAGE)
    ):
        gap = right_coords["start"] - left_coords["end"]
        if gap <= 20:
            return "failed"

    # Faithful: payload + at least one arm with good coverage
    if payload_coords and payload.get("cov", 0) >= MIN_COVERAGE:
        has_left = left_coords and left_ha.get("cov", 0) >= MIN_COVERAGE
        has_right = right_coords and right_ha.get("cov", 0) >= MIN_COVERAGE

        if has_left or has_right:
            # Check order expectations
            if _check_integration_order(left_coords, payload_coords, right_coords, is_negative, GAP_TOLERANCE):
                if has_left and has_right:
                    return "faithful"

                # Missing arm excused if offcut and covered by HDR template
                hdr_cov_ok = hdr_coords and hdr_template.get("cov", 0) >= MIN_COVERAGE * 0.9

                if has_left and not has_right:
                    # Check if missing/partial right_HA would be offcut from read end
                    if right_coords:
                        # Alignment exists but coverage is low — check if truncated at read boundary
                        if is_negative:
                            offcut = right_coords["start"] <= GAP_TOLERANCE
                        else:
                            offcut = right_coords["end"] >= target_len - GAP_TOLERANCE
                        if offcut:
                            observed = right_coords["end"] - right_coords["start"]
                            adjusted_min = MIN_COVERAGE * (observed / right_ha.get("len", 1))
                            if right_ha.get("cov", 0) >= adjusted_min:
                                hdr_excuses = hdr_cov_ok and (
                                    hdr_coords["start"] <= GAP_TOLERANCE if is_negative
                                    else hdr_coords["end"] >= target_len - GAP_TOLERANCE
                                )
                                return "faithful" if hdr_excuses else "insufficient"
                    else:
                        if is_negative:
                            offcut = payload_coords["start"] < right_ha.get("len", 0) + GAP_TOLERANCE
                            hdr_excuses = hdr_cov_ok and hdr_coords["start"] <= GAP_TOLERANCE
                        else:
                            offcut = payload_coords["end"] + right_ha.get("len", 0) + GAP_TOLERANCE > target_len
                            hdr_excuses = hdr_cov_ok and hdr_coords["end"] >= target_len - GAP_TOLERANCE
                        if offcut and hdr_excuses:
                            return "faithful"
                        elif offcut:
                            return "insufficient"

                if has_right and not has_left:
                    # Check if missing/partial left_HA would be offcut from read end
                    if left_coords:
                        # Alignment exists but coverage is low — check if truncated at read boundary
                        if is_negative:
                            offcut = left_coords["end"] >= target_len - GAP_TOLERANCE
                        else:
                            offcut = left_coords["start"] <= GAP_TOLERANCE
                        if offcut:
                            observed = left_coords["end"] - left_coords["start"]
                            adjusted_min = MIN_COVERAGE * (observed / left_ha.get("len", 1))
                            if left_ha.get("cov", 0) >= adjusted_min:
                                hdr_excuses = hdr_cov_ok and (
                                    hdr_coords["end"] >= payload_coords["end"] + GAP_TOLERANCE if is_negative
                                    else hdr_coords["start"] <= payload_coords["start"] + GAP_TOLERANCE
                                )
                                return "faithful" if hdr_excuses else "insufficient"
                    else:
                        if is_negative:
                            offcut = payload_coords["end"] + left_ha.get("len", 0) + GAP_TOLERANCE > target_len
                            hdr_excuses = hdr_cov_ok and hdr_coords["end"] >= payload_coords["end"] + GAP_TOLERANCE
                        else:
                            offcut = payload_coords["start"] < left_ha.get("len", 0) + GAP_TOLERANCE
                            hdr_excuses = hdr_cov_ok and hdr_coords["start"] <= payload_coords["start"] + GAP_TOLERANCE
                        if offcut and hdr_excuses:
                            return "faithful"
                        elif offcut:
                            return "insufficient"

    # Insufficient: one arm present but other parts would be offcut
    if left_coords and left_ha.get("cov", 0) >= MIN_COVERAGE and not payload_coords and not right_coords:
        if _would_parts_be_offcut_from_arm(
            left_coords,
            "left",
            payload.get("len", 0),
            right_ha.get("len", 0),
            target_len,
            is_negative,
            GAP_TOLERANCE,
        ):
            return "insufficient"

    if right_coords and right_ha.get("cov", 0) >= MIN_COVERAGE and not payload_coords and not left_coords:
        offcut_result = _would_parts_be_offcut_from_arm(
            right_coords,
            "right",
            payload.get("len", 0),
            left_ha.get("len", 0),
            target_len,
            is_negative,
            GAP_TOLERANCE,
        )
        if offcut_result:
            return "insufficient"

    # Insufficient: payload partially offcut with appropriate coverage for observed length
    if payload_coords and payload.get("cov", 0) < MIN_COVERAGE:
        observed_len = payload_coords["end"] - payload_coords["start"]
        expected_cov = observed_len / payload.get("len", 1)
        if abs(payload.get("cov", 0) - expected_cov) < 0.05:  # Coverage matches observed length
            at_boundary = (
                payload_coords["start"] < GAP_TOLERANCE or payload_coords["end"] > target_len - GAP_TOLERANCE
            )
            if at_boundary:
                return "insufficient"

    return "misintegration"


def _check_integration_order(
    left_coords: Optional[dict],
    payload_coords: dict,
    right_coords: Optional[dict],
    is_negative: bool,
    gap_tol: int,
) -> bool:
    """Check if parts follow expected order based on strand direction."""
    if is_negative:
        # Negative strand: right_HA, payload, left_HA
        if right_coords and payload_coords["start"] - right_coords["end"] > gap_tol:
            return False
        if left_coords and left_coords["start"] - payload_coords["end"] > gap_tol:
            return False
    else:
        # Positive strand: left_HA, payload, right_HA
        if left_coords and payload_coords["start"] - left_coords["end"] > gap_tol:
            return False
        if right_coords and right_coords["start"] - payload_coords["end"] > gap_tol:
            return False
    return True


def _would_parts_be_offcut_from_arm(
    arm_coords: dict,
    arm_type: str,
    payload_len: int,
    other_arm_len: int,
    target_len: int,
    is_negative: bool,
    gap_tol: int,
) -> bool:
    """Check if missing parts would fall off template end given one arm present."""
    # Negative strand: right_HA, payload, left_HA order on template
    # Positive strand: left_HA, payload, right_HA order on template

    if arm_type == "left":
        if is_negative:
            # Negative: left is 3' end, parts before it toward template start
            available = arm_coords["start"]
        else:
            # Positive: left is 5' end, parts after it toward template end
            available = target_len - arm_coords["end"]
    else:  # right arm
        if is_negative:
            # Negative: right is 5' end, parts after it toward template end
            available = target_len - arm_coords["end"]
        else:
            # Positive: right is 3' end, parts before it toward template start
            available = arm_coords["start"]

    return available < payload_len + other_arm_len + gap_tol


def _parse_coords(coords_str: str) -> Optional[dict]:
    """Parse coordinate string: 'query_start-query_end:target_start-target_end:strand'"""
    if not coords_str:
        return None
    try:
        parts = coords_str.split(":")
        if len(parts) >= 2:
            target_coords = parts[1].split("-")
            return {
                "start": int(target_coords[0]),
                "end": int(target_coords[1]),
                "strand": parts[2] if len(parts) > 2 else "+",
            }
    except (ValueError, IndexError):
        pass
    return None
