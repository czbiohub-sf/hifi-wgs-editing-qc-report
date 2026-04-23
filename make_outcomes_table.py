#!/usr/bin/env python3
"""
Generate an edit outcomes summary table as HTML using great-tables.

Usage:
    python make_outcomes_table.py outputs.json report_dir/ [-o outcomes.html]
"""

import argparse
import sys
from pathlib import Path

import polars as pl
from great_tables import GT, style, loc


def count_offtarget_sites(sample_id: str, report_dir: Path) -> int:
    """Count off-target sites from the per-sample -offtarget.bed (off-target only, no header)."""
    bed = report_dir / f"{sample_id}_report" / "data" / "offtarget" / f"{sample_id}-offtarget.bed"
    if bed.exists():
        with open(bed) as f:
            return sum(1 for line in f if line.strip())
    return 0


def misint_color(ratio: float) -> str | None:
    """Map misintegration ratio [0, 1] to a hex fill color (white → orange-red).

    Returns None when ratio is 0 (no fill override needed).
    """
    if ratio <= 0:
        return None
    ratio = min(ratio, 1.0)
    # white (255,255,255) → Bootstrap danger-ish red (220, 53, 69)
    r = int(255 + (220 - 255) * ratio)
    g = int(255 + (53 - 255) * ratio)
    b = int(255 + (69 - 255) * ratio)
    return f"#{r:02X}{g:02X}{b:02X}"


def faithful_color(ratio: float) -> str | None:
    """Map faithful HDR ratio [0, 1] to a hex fill color (white → green).

    Returns None when ratio is 0 (no fill override needed).
    """
    if ratio <= 0:
        return None
    ratio = min(ratio, 1.0)
    # white (255,255,255) → Bootstrap success-ish green (40, 167, 69)
    r = int(255 + (40 - 255) * ratio)
    g = int(255 + (167 - 255) * ratio)
    b = int(255 + (69 - 255) * ratio)
    return f"#{r:02X}{g:02X}{b:02X}"


def main():
    parser = argparse.ArgumentParser(description="Build edit outcomes summary HTML table.")
    parser.add_argument("report_dir", help="Path to the report output directory (contains edit-summary.tsv)")
    parser.add_argument("-o", "--output", default="outcomes-summary.html", help="Output HTML file (default: outcomes-summary.html)")
    args = parser.parse_args()

    report_dir = Path(args.report_dir)

    # ── Load edit-summary.tsv ──────────────────────────────────────────────────
    summary_tsv = report_dir / "edit-summary.tsv"
    if not summary_tsv.exists():
        sys.exit(f"Error: edit-summary.tsv not found in {report_dir}")

    summary_df = pl.read_csv(summary_tsv, separator="\t", infer_schema_length=0)

    # ── Build rows ─────────────────────────────────────────────────────────────
    rows = []
    for row in summary_df.iter_rows(named=True):
        sample_id = str(row["sample"])
        faithful = int(row["faithful_edit"])
        no_edit = int(row["no_edit"])
        misintegration = int(row["misintegration"])
        inconclusive = int(row["inconclusive"])
        # Informative reads exclude inconclusive; percentages are relative to these.
        informative_reads = int(row.get("informative_reads") or (faithful + no_edit + misintegration))

        def pct(n: int) -> float:
            return round(n / informative_reads * 100, 1) if informative_reads > 0 else 0.0

        # Misintegration severity relative to classified reads (faithful + misintegration)
        classified = faithful + misintegration
        misint_ratio = misintegration / classified if classified > 0 else 0.0

        # Off-target
        n_sites = count_offtarget_sites(sample_id, report_dir)
        n_ot_variants = int(row.get("off_target_variants") or row.get("num_concerning_offtarget") or 0)
        n_flagged_ot = int(row.get("flagged_off_target_variants") or row.get("num_concerning_offtarget") or 0)

        # LoH intact ratios from TSV
        loh_up = str(row.get("loh_upstream_intact") or "") or "N/A"
        loh_dn = str(row.get("loh_downstream_intact") or "") or "N/A"

        # TP53 LoF flagged
        tp53_flagged = int(row.get("tp53_lof_flagged") or 0)

        # Rewrite sample ID: "czML1089_WGSML0001" → "czML1089 (WGSML0001)"
        parts = sample_id.split("_")
        display_id = parts[1] + (" (" + " ".join(parts[2:]) + ")" if len(parts) > 1 else "")

        faithful_ratio = faithful / informative_reads if informative_reads > 0 else 0.0

        rows.append(
            {
                "Sample": display_id,
                "Faithful %": pct(faithful),
                "No Edit %": pct(no_edit),
                "Misintegration %": pct(misintegration),
                "# Informative Reads": informative_reads,
                "# OT Sites": n_sites,
                "# OT Variants": n_ot_variants,
                "# Flagged OT": n_flagged_ot,
                "Up": loh_up,
                "Down": loh_dn,
                "TP53 LoF": tp53_flagged,
                "Remarks": "",
                "_misint_ratio": misint_ratio,
                "_faithful_ratio": faithful_ratio,
                "_ot_var_raw": n_ot_variants,
                "_flagged_ot_raw": n_flagged_ot,
                "_tp53_raw": tp53_flagged,
            }
        )

    df = pl.DataFrame(rows)

    # Per-row misintegration fill colors (gradient by severity)
    misint_colors: dict[int, str] = {}
    for i, r in enumerate(rows):
        color = misint_color(r["_misint_ratio"])
        if color:
            misint_colors[i] = color

    # Per-row faithful fill colors (gradient white → green)
    faithful_colors: dict[int, str] = {}
    for i, r in enumerate(rows):
        color = faithful_color(r["_faithful_ratio"])
        if color:
            faithful_colors[i] = color

    def _loh_low(val: str) -> bool:
        try:
            return float(val) < 30.0
        except (ValueError, TypeError):
            return False

    loh_up_rows = [i for i, r in enumerate(rows) if _loh_low(r["Up"])]
    loh_dn_rows = [i for i, r in enumerate(rows) if _loh_low(r["Down"])]

    ot_rows = [i for i, r in enumerate(rows) if r["_ot_var_raw"] > 0]
    flagged_ot_rows = [i for i, r in enumerate(rows) if r["_flagged_ot_raw"] > 0]
    tp53_rows = [i for i, r in enumerate(rows) if r["_tp53_raw"] > 0]

    display_cols = [
        "Sample",
        "Faithful %",
        "No Edit %",
        "Misintegration %",
        "# Informative Reads",
        "# OT Sites",
        "# OT Variants",
        "# Flagged OT",
        "Up",
        "Down",
        "TP53 LoF",
        "Remarks",
    ]

    gt = (
        GT(df[display_cols])
        .tab_header(title="Edit Outcomes Summary")
        .tab_spanner(
            label="On-Target Integration",
            columns=["Faithful %", "No Edit %", "Misintegration %", "# Informative Reads"],
        )
        .tab_spanner(
            label="Off-Target",
            columns=["# OT Sites", "# OT Variants", "# Flagged OT"],
        )
        .tab_spanner(
            label="Intact Het",
            columns=["Up", "Down"],
        )
        .tab_spanner(
            label="Safety",
            columns=["TP53 LoF"],
        )
        .fmt_number(
            columns=["Faithful %", "No Edit %", "Misintegration %"],
            decimals=1,
        )
        .cols_label(
            **{
                "# OT Sites": "# Sites Checked",
                "# OT Variants": "# Variants",
                "# Flagged OT": "# Flagged",
                "TP53 LoF": "TP53 LoF Flagged",
            }
        )
        .cols_align(align="center", columns=display_cols[1:])
        .cols_align(align="left", columns=["Sample"])
        # Alternating row shading
        .opt_row_striping()
        .tab_options(
            row_striping_background_color="#F5F5F5",
            # Horizontal separator lines between every row
            table_body_hlines_style="solid",
            table_body_hlines_width="1px",
            table_body_hlines_color="#DDDDDD",
            # Heavier line above and below the body
            table_body_border_top_style="solid",
            table_body_border_top_width="2px",
            table_body_border_top_color="#888888",
            table_body_border_bottom_style="solid",
            table_body_border_bottom_width="2px",
            table_body_border_bottom_color="#888888",
            # Line below column-label / spanner area
            column_labels_border_bottom_style="solid",
            column_labels_border_bottom_width="1px",
            column_labels_border_bottom_color="#AAAAAA",
        )
    )

    # Faithful HDR gradient fill (per row, white → green)
    for row_idx, color in faithful_colors.items():
        gt = gt.tab_style(
            style=style.fill(color=color),
            locations=loc.body(columns=["Faithful %"], rows=[row_idx]),
        )

    # Misintegration gradient fill (per row, overrides stripe)
    for row_idx, color in misint_colors.items():
        gt = gt.tab_style(
            style=style.fill(color=color),
            locations=loc.body(columns=["Misintegration %"], rows=[row_idx]),
        )

    # Off-target variants found > 0 → yellow caution
    if ot_rows:
        gt = gt.tab_style(
            style=style.fill(color="#FFF3CD"),
            locations=loc.body(columns=["# OT Variants"], rows=ot_rows),
        )

    # Flagged off-target > 0 → red
    if flagged_ot_rows:
        gt = gt.tab_style(
            style=style.fill(color="#F8D7DA"),
            locations=loc.body(columns=["# Flagged OT"], rows=flagged_ot_rows),
        )

    # TP53 LoF flagged > 0 → light red
    if tp53_rows:
        gt = gt.tab_style(
            style=style.fill(color="#F8D7DA"),
            locations=loc.body(columns=["TP53 LoF"], rows=tp53_rows),
        )

    # Intact Het < 30% → yellow caution
    if loh_up_rows:
        gt = gt.tab_style(
            style=style.fill(color="#FFF3CD"),
            locations=loc.body(columns=["Up"], rows=loh_up_rows),
        )
    if loh_dn_rows:
        gt = gt.tab_style(
            style=style.fill(color="#FFF3CD"),
            locations=loc.body(columns=["Down"], rows=loh_dn_rows),
        )

    html_out = gt.as_raw_html()
    Path(args.output).write_text(html_out, encoding="utf-8")
    print(f"Written: {args.output}")


if __name__ == "__main__":
    main()
