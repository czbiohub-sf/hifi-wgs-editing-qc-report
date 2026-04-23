"""Custom CNVpytor genome-wide manhattan plot generator."""

import bisect
import logging
from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np

_logger = logging.getLogger(__name__)

# Chromosomes to display, in order
MAIN_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_LABELS = {f"chr{i}": str(i) for i in range(1, 23)}
CHROM_LABELS["chrX"] = "X"
CHROM_LABELS["chrY"] = "Y"

# Alternating grayscale colors for neutral bins
_CHROM_COLORS = ["#222222", "#888888"]

# Blue for DUP, red for DEL
_DUP_COLOR = "#2166ac"
_DEL_COLOR = "#d6604d"


class CNVpytorManhattanPlot:
    """Generates a styled genome-wide CNV manhattan plot from a CNVpytor .pytor file."""

    BIN_SIZE = 100_000
    # Fraction of diploid level that triggers DUP/DEL coloring
    DUP_FACTOR = 1.3
    DEL_FACTOR = 0.7
    # Y-axis ceiling as multiple of diploid level
    Y_MAX_FACTOR = 4.0
    # Alpha for bins inside difficult regions
    DIFFICULT_ALPHA = 0.4
    NORMAL_ALPHA = 0.85

    def __init__(self, pytor_file: str):
        self.pytor_file = pytor_file
        self._io = None
        self._max_m: Optional[float] = None
        self._chrom_signals: dict[str, np.ndarray] = {}

    def _open(self):
        from cnvpytor.io import IO, FLAG_GC_CORR
        self._FLAG_GC_CORR = FLAG_GC_CORR
        try:
            from cnvpytor.io import FLAG_USEMASK
            self._FLAG_USEMASK = FLAG_USEMASK
        except ImportError:
            self._FLAG_USEMASK = 0
        self._io = IO(self.pytor_file, ro=True)

    def _load_signals(self) -> list[str]:
        """Load GC-corrected RD signals for all available main chromosomes."""
        from cnvpytor.io import FLAG_GC_CORR
        available = set(self._io.chromosomes_with_signal(self.BIN_SIZE, "RD", FLAG_GC_CORR) or [])
        chroms = [c for c in MAIN_CHROMS if c in available]
        for c in chroms:
            sig = self._io.get_signal(c, self.BIN_SIZE, "RD", FLAG_GC_CORR)
            if sig is not None and len(sig) > 0:
                self._chrom_signals[c] = np.array(sig, dtype=float)
        return [c for c in chroms if c in self._chrom_signals]

    def _get_max_m(self) -> float:
        from cnvpytor.io import FLAG_GC_CORR
        try:
            max_m, _ = self._io.rd_normal_level(self.BIN_SIZE, FLAG_GC_CORR)
            if max_m and max_m > 0:
                return float(max_m)
        except Exception:
            pass
        # Fallback: median of all values
        all_vals = [v for sig in self._chrom_signals.values() for v in sig if not np.isnan(v)]
        if all_vals:
            return float(np.median(all_vals))
        return 1.0

    @staticmethod
    def _bin_fully_difficult(chrom: str, bin_idx: int, bin_size: int, intervals: dict) -> bool:
        """Return True if [bin_idx*bin_size, (bin_idx+1)*bin_size) is fully covered by difficult intervals."""
        region = intervals.get(chrom)
        if region is None:
            alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
            region = intervals.get(alt)
        if not region:
            return False
        starts, ends = region
        bin_start = bin_idx * bin_size
        bin_end = (bin_idx + 1) * bin_size
        # walk through overlapping intervals and check if they fully cover the bin
        idx = bisect.bisect_right(ends, bin_start)
        covered_up_to = bin_start
        while idx < len(starts):
            if starts[idx] > covered_up_to:
                break
            covered_up_to = max(covered_up_to, ends[idx])
            if covered_up_to >= bin_end:
                return True
            idx += 1
        return False

    def _bin_colors(
        self,
        chrom: str,
        chrom_idx: int,
        vals: np.ndarray,
        max_m: float,
        difficult_intervals: Optional[dict],
    ) -> np.ndarray:
        """Return an RGBA array (N, 4) for the bins of a chromosome."""
        dup_thresh = max_m * self.DUP_FACTOR
        del_thresh = max_m * self.DEL_FACTOR
        base_color = _CHROM_COLORS[chrom_idx % 2]
        base_rgba = np.array(mcolors.to_rgba(base_color))
        dup_rgba = np.array(mcolors.to_rgba(_DUP_COLOR))
        del_rgba = np.array(mcolors.to_rgba(_DEL_COLOR))
        nan_rgba = np.array([0.8, 0.8, 0.8, 0.25])

        n = len(vals)
        rgba = np.empty((n, 4), dtype=float)

        for bi in range(n):
            v = vals[bi]
            difficult = (
                self._bin_fully_difficult(chrom, bi, self.BIN_SIZE, difficult_intervals)
                if difficult_intervals
                else False
            )
            alpha = self.DIFFICULT_ALPHA if difficult else self.NORMAL_ALPHA

            if np.isnan(v):
                rgba[bi] = nan_rgba
            elif v >= dup_thresh:
                rgba[bi] = dup_rgba
                rgba[bi, 3] = alpha
            elif v <= del_thresh:
                rgba[bi] = del_rgba
                rgba[bi, 3] = alpha
            else:
                rgba[bi] = base_rgba
                rgba[bi, 3] = alpha

        return rgba

    def generate(
        self,
        sample_id: str,
        output_dir: Path,
        edit_chrom: Optional[str] = None,
        edit_pos: Optional[int] = None,
        difficult_intervals: Optional[dict] = None,
    ) -> str:
        """Generate and save the manhattan plot PNG.

        Returns relative path ``resources/plots/<sample_id>.cnvpytor.manhattan.png``
        on success, or empty string on failure.
        """
        try:
            self._open()
        except ImportError as e:
            _logger.warning(f"cnvpytor not available, skipping manhattan plot: {e}")
            return ""
        except Exception as e:
            _logger.warning(f"Failed to open pytor file {self.pytor_file}: {e}")
            return ""

        try:
            chroms = self._load_signals()
        except Exception as e:
            _logger.warning(f"Failed to load RD signals from {self.pytor_file}: {e}")
            return ""

        if not chroms:
            _logger.warning(f"No RD signal found in pytor file: {self.pytor_file}")
            return ""

        max_m = self._get_max_m()
        y_max = max_m * self.Y_MAX_FACTOR

        fig, ax = plt.subplots(figsize=(16, 8), dpi=100)
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")

        apos = 0
        xtick_mids = []
        xtick_edges = [0]
        chrom_offsets: dict[str, int] = {}

        for ci, chrom in enumerate(chroms):
            sig = self._chrom_signals[chrom]
            n_bins = len(sig)
            chrom_offsets[chrom] = apos

            pos_arr = np.arange(apos, apos + n_bins)
            rgba = self._bin_colors(chrom, ci, sig, max_m, difficult_intervals)

            valid = ~np.isnan(sig)
            ax.scatter(
                pos_arr[valid], sig[valid],
                c=rgba[valid],
                s=1.5, linewidths=0, zorder=2,
                rasterized=True,
            )

            xtick_mids.append(apos + n_bins // 2)
            apos += n_bins
            xtick_edges.append(apos)

        # Chromosome boundary lines
        for edge in xtick_edges[1:-1]:
            ax.axvline(edge, color="#dddddd", linewidth=0.5, zorder=1)

        # Diploid reference line
        ax.axhline(max_m, color="#555555", linewidth=0.8, linestyle="--", zorder=3, alpha=0.6)

        # Edit target vertical line
        if edit_chrom and edit_pos is not None and edit_chrom in chrom_offsets:
            edit_bin = edit_pos // self.BIN_SIZE
            edit_x = chrom_offsets[edit_chrom] + edit_bin
            ax.axvline(edit_x, color="#e6194b", linewidth=1.5, linestyle="-", zorder=5, alpha=0.85)
            ax.text(
                edit_x + apos * 0.002, y_max * 0.97,
                "edit", color="#e6194b", fontsize=7, va="top", zorder=5,
            )

        # Axes
        ax.set_ylim(0, y_max)
        ax.set_xlim(0, apos)

        ax.set_xticks(xtick_mids)
        ax.set_xticklabels(
            [CHROM_LABELS.get(c, c) for c in chroms],
            fontsize=8,
        )
        ax.tick_params(axis="x", length=0, pad=2)

        y_ticks = [max_m * cn / 2 for cn in range(5) if max_m * cn / 2 <= y_max]
        ax.set_yticks(y_ticks)
        ax.set_yticklabels([f"CN{cn}" for cn in range(len(y_ticks))], fontsize=8)
        ax.yaxis.grid(True, color="#eeeeee", linewidth=0.5, zorder=0)
        ax.set_axisbelow(True)

        for spine in ("top", "right", "bottom"):
            ax.spines[spine].set_visible(False)

        ax.set_title(
            f"{sample_id} — Read Depth (100 kb bins, GC-corrected)",
            fontsize=10, loc="left", pad=6,
        )

        fig.tight_layout(pad=0.5)

        plots_dir = output_dir / "resources" / "plots"
        plots_dir.mkdir(parents=True, exist_ok=True)
        out_path = plots_dir / f"{sample_id}.cnvpytor.manhattan.png"
        fig.savefig(out_path, dpi=100, bbox_inches="tight", facecolor="white")
        plt.close(fig)

        _logger.info(f"Generated CNVpytor manhattan plot: {out_path}")
        return f"resources/plots/{sample_id}.cnvpytor.manhattan.png"
