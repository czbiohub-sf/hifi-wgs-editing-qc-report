"""Genome-wide read depth plot from a mosdepth regions BED."""

import logging
from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

from .cnvpytor_plot import CHROM_LABELS, MAIN_CHROMS

_logger = logging.getLogger(__name__)

_CHROM_COLORS = ["#333333", "#999999"]


def generate_depth_plot(
    depth_bed: str,
    sample_id: str,
    output_dir: Path,
    bin_size: int = 1_000_000,
    edit_chrom: Optional[str] = None,
    edit_pos: Optional[int] = None,
) -> str:
    """Plot length-weighted mean depth in ``bin_size`` windows across main chromosomes.

    Returns relative path ``resources/plots/<sample_id>.depth.png`` or empty string on failure.
    """
    try:
        df = pl.read_csv(
            depth_bed, separator="\t", has_header=False, comment_prefix="#",
            columns=[0, 1, 2, 3], new_columns=["chrom", "start", "end", "depth"],
            schema_overrides={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "depth": pl.Float64},
        )
    except Exception as e:
        _logger.warning(f"Failed to read depth BED {depth_bed}: {e}")
        return ""

    # Weight by interval length so variable-size mosdepth regions average correctly
    binned = (
        df.filter(pl.col("chrom").is_in(MAIN_CHROMS))
        .with_columns(
            (pl.col("start") // bin_size).alias("bin"),
            (pl.col("end") - pl.col("start")).alias("len"),
        )
        .group_by("chrom", "bin")
        .agg(((pl.col("depth") * pl.col("len")).sum() / pl.col("len").sum()).alias("depth"))
    )
    if binned.is_empty():
        _logger.warning(f"No main-chromosome depth records in {depth_bed}")
        return ""

    by_chrom = {c: g.sort("bin") for (c,), g in binned.group_by("chrom")}
    chroms = [c for c in MAIN_CHROMS if c in by_chrom]
    genome_median = float(binned["depth"].median())

    fig, ax = plt.subplots(figsize=(10, 3.2), dpi=150)
    offset = 0
    mids = []
    edges = []
    offsets: dict[str, int] = {}
    for i, chrom in enumerate(chroms):
        g = by_chrom[chrom]
        bins = g["bin"].to_numpy()
        offsets[chrom] = offset
        ax.scatter(offset + bins, g["depth"].to_numpy(), s=2, linewidths=0,
                   color=_CHROM_COLORS[i % 2], rasterized=True)
        n = int(bins.max()) + 1
        mids.append(offset + n / 2)
        offset += n
        edges.append(offset)

    for edge in edges[:-1]:
        ax.axvline(edge, color="#dddddd", linewidth=0.5, zorder=0)
    ax.axhline(genome_median, color="#555555", linewidth=0.8, linestyle="--")

    y_max = genome_median * 2.5
    if edit_chrom in offsets and edit_pos is not None:
        x = offsets[edit_chrom] + edit_pos // bin_size
        ax.axvline(x, color="#e6194b", linewidth=1.2)
        ax.text(x + offset * 0.003, y_max * 0.97, "edit", color="#e6194b", fontsize=8, va="top")

    ax.set_xlim(0, offset)
    ax.set_ylim(0, y_max)
    ax.set_xticks(mids)
    ax.set_xticklabels([CHROM_LABELS.get(c, c) for c in chroms], fontsize=7)
    ax.tick_params(axis="x", length=0)
    ax.tick_params(axis="y", labelsize=7)
    ax.set_ylabel("mean depth", fontsize=8)
    ax.set_title(f"{sample_id} read depth ({bin_size // 1_000_000} Mb bins; dashed line = genome median {genome_median:.1f}x)",
                 fontsize=9, loc="left")
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    fig.tight_layout(pad=0.4)

    plots_dir = output_dir / "resources" / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)
    out_path = plots_dir / f"{sample_id}.depth.png"
    fig.savefig(out_path, facecolor="white")
    plt.close(fig)
    _logger.info(f"Generated depth plot: {out_path}")
    return f"resources/plots/{out_path.name}"
