"""One-line verdicts for the on-target, off-target and LOH sections.

Each function returns {"state": "good" | "warn", "text": str}. The summary tiles, the
edit validation page and summary.tsv all read the result, so the wording and the
pass/flag decision stay identical across pages.
"""

from typing import Any, Optional

GOOD_MARK = "✓"
WARN_MARK = "⚠"

LOH_RETAINED_MIN_FRACTION = 0.5


def _verdict(ok: bool, text: str) -> dict[str, str]:
    return {"state": "good" if ok else "warn", "text": f"{GOOD_MARK if ok else WARN_MARK} {text}"}


def on_target_verdict(faithful: int, unedited: int, misintegration: int) -> dict[str, str]:
    """Verdict from counts of informative reads in each outcome category."""
    total = faithful + unedited + misintegration
    if total == 0:
        return _verdict(False, "No informative reads span the edit site.")
    if faithful == total:
        return _verdict(True, f"All {total:,} spanning reads show the correct insertion.")
    if faithful == 0:
        return _verdict(False, f"0 of {total:,} spanning reads carry the correct insertion.")
    lead = f"{faithful:,} of {total:,} reads carry the correct insertion"
    if unedited and misintegration:
        return _verdict(False, f"{lead}; {unedited:,} are unedited and {misintegration:,} show misintegration.")
    if unedited:
        return _verdict(False, f"{lead}; {unedited:,} are unedited.")
    return _verdict(False, f"{lead}; {misintegration:,} show misintegration.")


def off_target_verdict(n_variants: int) -> dict[str, str]:
    """Verdict from the number of de novo variants at predicted off-target cut sites."""
    if n_variants == 0:
        return _verdict(True, "No de novo variants at any predicted off-target site")
    if n_variants == 1:
        return _verdict(False, "1 de novo variant lies next to a predicted off-target cut site, review it below")
    return _verdict(False, f"{n_variants:,} de novo variants lie next to predicted off-target cut sites, review them below")


def loh_sides(loh_data: dict[str, Any], cut_strand: str) -> list[dict[str, Any]]:
    """Left/right (lower/higher genome coordinate) rows from the pipeline's upstream/downstream counts.

    The pipeline names sides relative to the guide strand: upstream is left of the cut
    for "+" and right of the cut for "-".
    """
    up = {"intact": loh_data.get("upstream_het_intact"), "total": loh_data.get("upstream_het_total"),
          "pct": loh_data.get("upstream_pct")}
    down = {"intact": loh_data.get("downstream_het_intact"), "total": loh_data.get("downstream_het_total"),
            "pct": loh_data.get("downstream_pct")}
    left, right = (up, down) if cut_strand != "-" else (down, up)
    sides = []
    for label, side in (("Left of cut site", left), ("Right of cut site", right)):
        total = side["total"]
        possible_loh: Optional[bool] = None
        if side["intact"] is not None and total:
            possible_loh = side["intact"] / total < LOH_RETAINED_MIN_FRACTION
        sides.append({"name": label, "short": label.split(" ")[0].lower(), **side, "possible_loh": possible_loh})
    return sides


def loh_verdict(sides: list[dict[str, Any]]) -> Optional[dict[str, str]]:
    """Verdict from loh_sides(); None if neither side has a call."""
    called = [s for s in sides if s["possible_loh"] is not None]
    if not called:
        return None
    flagged = [s["short"] for s in called if s["possible_loh"]]
    if not flagged:
        return _verdict(True, "Parental-heterozygous SNVs retained on both sides of the cut.")
    where = "on both sides" if len(flagged) == 2 else flagged[0]
    return _verdict(False, f"Possible LoH {where} of the cut site.")


CNV_FLAG_MIN_PCT = 15.0
CNV_WHOLE_CHROMOSOME_MIN_PCT = 90.0
CNV_INHERITED_MIN_FRACTION = 0.5


def _chrom_sort_key(chrom: str) -> tuple[int, str]:
    name = chrom[3:] if chrom.startswith("chr") else chrom
    order = int(name) if name.isdigit() else {"X": 23, "Y": 24}.get(name, 99)
    return order, name


def _plural(n: int, one: str, many: str) -> str:
    return f"{n:,} {one if n == 1 else many}"


def cnv_chromosome_lines(calls: list[dict[str, Any]], has_parent: bool) -> list[dict[str, Any]]:
    """One line per chromosome and copy number whose listed segments cover >= CNV_FLAG_MIN_PCT of it.

    Only segments outside difficult-mapping sequence are summed, so the figure matches the
    rows shown by default. "Inherited" means at least half of the summed length is in
    segments marked inherited. Each line carries `chrom` and `copy_number` so the table can
    colour the matching rows.
    """
    groups: dict[tuple[str, Any], dict[str, Any]] = {}
    for call in calls:
        if call.get("difficult_mapping"):
            continue
        g = groups.setdefault((call["chrom"], call["copy_number"]),
                              {"pct": 0.0, "n": 0, "size": 0, "inherited_size": 0,
                               "expected": call.get("expected_copy_number", 2)})
        g["pct"] += float(call["pct_of_chrom"])
        g["n"] += 1
        g["size"] += call["size"]
        if call.get("inherited"):
            g["inherited_size"] += call["size"]

    lines = []
    for (chrom, cn), g in sorted(groups.items(), key=lambda kv: (_chrom_sort_key(kv[0][0]), kv[0][1])):
        if g["pct"] < CNV_FLAG_MIN_PCT:
            continue
        kind = "gain" if cn > g["expected"] else "loss"
        copies = "copy" if cn == 1 else "copies"
        segments = _plural(g["n"], "segment", "segments")
        inherited = has_parent and g["inherited_size"] / g["size"] >= CNV_INHERITED_MIN_FRACTION
        stats = f"{g['pct']:.1f}% at {cn} {copies} across {segments}"
        if inherited:
            state, text = "note", f"ℹ {chrom}: inherited {kind} ({stats}; present in parental line)."
        elif has_parent:
            scope = "whole-chromosome" if g["pct"] >= CNV_WHOLE_CHROMOSOME_MIN_PCT else "partial"
            state, text = "warn", f"{WARN_MARK} {chrom}: {scope} {kind} not in parental line ({stats})."
        else:
            state, text = "warn", f"{WARN_MARK} {chrom}: {stats}; no parental line to assess inheritance."
        lines.append({"chrom": chrom, "copy_number": cn, "state": state, "flagged": state == "warn", "text": text})
    return lines


def cnv_review_calls(calls: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Segments for the summary: not inherited, overlapping a gene, with breakpoint evidence, outside difficult-mapping sequence."""
    return [c for c in calls
            if not c.get("inherited") and c.get("genes") and c.get("bp_evidence") and not c.get("difficult_mapping")]


def cnv_review_verdict(n: int, has_parent: bool) -> dict[str, str]:
    """Verdict from the number of segments returned by cnv_review_calls()."""
    kind = "de novo gene-overlapping CNV" if has_parent else "gene-overlapping CNV"
    tail = "" if has_parent else " (no parental line)"
    if n == 0:
        return _verdict(True, f"0 {kind}s with breakpoint evidence.")
    return _verdict(False, f"{n:,} {kind}{'' if n == 1 else 's'} with breakpoint evidence{tail}.")


def cnv_hidden_text(n_hidden: int) -> str:
    verb = "is" if n_hidden == 1 else "are"
    return (f"{_plural(n_hidden, 'segment', 'segments')} in low-mappability or segmental-duplication "
            f"sequence {verb} hidden; check \"Show difficult regions\" to display {'it' if n_hidden == 1 else 'them'}.")


def read_qc_verdict(classes: dict[str, str]) -> Optional[dict[str, str]]:
    """Status line for the read QC tile from the CSS classes of the four read metrics.

    A low mean depth takes precedence. Otherwise metrics outside their range are listed:
    "out of range" if any is in the bad class, "borderline" if all are in the caution class.
    """
    if classes.get("mean_depth"):
        return {"state": "warn", "text": f"{WARN_MARK} Low coverage: some variants may be missed"}
    names = {"read_length": "mean read length", "read_quality": "mean read quality",
             "mapped_percent": "mapped %"}
    bad = [names[k] for k in names if classes.get(k) == "val-bad"]
    caution = [names[k] for k in names if classes.get(k) and classes.get(k) != "val-bad"]
    if bad:
        return {"state": "warn", "text": f"{WARN_MARK} Mean depth is in range; {', '.join(bad)} out of range (see Read QC page)."}
    if caution:
        return {"state": "warn", "text": f"{WARN_MARK} Mean depth is in range; {', '.join(caution)} borderline (see Read QC page)."}
    return {"state": "good", "text": f"{GOOD_MARK} Sufficient for all analyses below"}
