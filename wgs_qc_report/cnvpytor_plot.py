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

from .cnv_outliers import bin_coverage, hidden_mask

_logger = logging.getLogger(__name__)

# Chromosomes to display, in order
MAIN_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_LABELS = {f"chr{i}": str(i) for i in range(1, 23)}
CHROM_LABELS["chrX"] = "X"
CHROM_LABELS["chrY"] = "Y"

# Alternating grayscale colors for neutral bins
_CHROM_COLORS = ["#000000", "#999999"]

# Outlier bins hidden in the main plot are drawn in the all-bins plot in the color of the
# track that explains them (same colors as the benchmark figures).
_TRACK_COLORS = {
    "repeat": "#9b59b6",
    "gap": "#a65628",
    "satellite": "#f6c128",
    "segdup": "#5c6ab1",
    "both": "#86a73f",
}
_TRACK_LABELS = [("satellite", "Satellite"), ("segdup", "SegDup"), ("both", "Satellite+SegDup"),
                 ("gap", "Gap"), ("repeat", "RepeatMasker")]
_FONT = 0.75   # font scale for the 12.1 x 6.1 in figure
HIT_MIN_WIDTH_FRACTION = 0.012


class CNVpytorManhattanPlot:
    """Generates a styled genome-wide CNV manhattan plot from a CNVpytor .pytor file."""

    BIN_SIZE = 100_000
    # Y-axis ceiling: diploid mean + 2 CN units above
    Y_CN_MAX = 4   # show up to CN4
    # Alpha for bins inside difficult regions
    DIFFICULT_ALPHA = 0.4
    NORMAL_ALPHA = 0.85

    def __init__(self, pytor_file: str):
        self.pytor_file = pytor_file
        self._io = None
        self._chrom_signals: dict[str, np.ndarray] = {}
        self._hidden: dict[str, np.ndarray] = {}
        self._max_m: float = 1.0
        self.n_hidden_bins: int = 0
        self.all_bins_plot: str = ""
        self._render_args = None
        self._outline_clusters: list[dict] = []
        self._chrom_offsets: dict[str, int] = {}
        self._total_bins = 0
        self._trans = None
        self._fig_px = (1, 1)

    def _open(self):
        from cnvpytor.io import IO, FLAG_GC_CORR
        self._FLAG_GC_CORR = FLAG_GC_CORR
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
        """Return diploid (CN=2) mean RD level."""
        from cnvpytor.io import FLAG_GC_CORR
        try:
            max_m, _ = self._io.rd_normal_level(self.BIN_SIZE, FLAG_GC_CORR)
            if max_m and max_m > 0:
                return float(max_m)
        except Exception:
            pass
        # Fallback: median of autosome values
        auto_vals = [
            v for c, sig in self._chrom_signals.items()
            for v in sig
            if c not in ("chrX", "chrY") and not np.isnan(v)
        ]
        if auto_vals:
            return float(np.median(auto_vals))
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
        difficult_intervals: Optional[dict],
    ) -> np.ndarray:
        """Return an RGBA array (N, 4) for the bins of a chromosome."""
        base_color = _CHROM_COLORS[chrom_idx % 2]
        base_rgba = np.array(mcolors.to_rgba(base_color))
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
            else:
                rgba[bi] = base_rgba
                rgba[bi, 3] = alpha

        return rgba

    def generate(
        self,
        sample_id: str,
        output_dir: Path,
        sex: str = "FEMALE",
        edit_chrom: Optional[str] = None,
        edit_pos: Optional[int] = None,
        difficult_intervals: Optional[dict] = None,
        tracks: Optional[dict[str, str]] = None,
        chrom_sizes: Optional[dict[str, int]] = None,
    ) -> str:
        """Generate and save the manhattan plot PNG.

        Strong depth outliers that lie mostly in unmappable or repeat sequence (see cnv_outliers)
        are left out of the main plot. render_all_bins() writes a second plot with every bin.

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
        self._max_m = max_m

        self._hidden = {}
        self._track_cov = {}
        if chrom_sizes and tracks:
            sizes = tuple(sorted(chrom_sizes.items()))
            hide_sex = sex if sex in ("MALE", "FEMALE") else None
            for name, path in tracks.items():
                self._track_cov[name] = bin_coverage((path,), self.BIN_SIZE, sizes)
            self._hidden = hidden_mask(
                self._chrom_signals, max_m, self.BIN_SIZE, hide_sex,
                bin_coverage(tuple(tracks[k] for k in ("satellite", "segdup", "gap") if k in tracks),
                             self.BIN_SIZE, sizes),
                self._track_cov.get("repeat", {}),
            )
        self.n_hidden_bins = int(sum(int(m.sum()) for m in self._hidden.values()))

        rel = self._render(sample_id, output_dir, chroms, difficult_intervals, edit_chrom, edit_pos,
                           f"{sample_id}.cnvpytor.manhattan.png", hide=True)
        self._render_args = (sample_id, output_dir, chroms, difficult_intervals, edit_chrom, edit_pos)
        return rel

    def _outlier_track_colors(self, chrom: str, n_bins: int) -> np.ndarray:
        """Per-bin color of the track that explains an outlier bin; None where no track applies."""
        from .cnv_outliers import HIDE_MIN_FRACTION_REPEAT, HIDE_MIN_FRACTION_UNMAPPABLE

        def frac(name):
            arr = self._track_cov.get(name, {}).get(chrom)
            out = np.zeros(n_bins)
            if arr is not None:
                out[:min(n_bins, len(arr))] = arr[:n_bins]
            return out

        sat = frac("satellite") >= HIDE_MIN_FRACTION_UNMAPPABLE
        dup = frac("segdup") >= HIDE_MIN_FRACTION_UNMAPPABLE
        gap = frac("gap") >= HIDE_MIN_FRACTION_UNMAPPABLE
        rep = frac("repeat") >= HIDE_MIN_FRACTION_REPEAT
        colors = np.full(n_bins, None, dtype=object)
        colors[rep] = _TRACK_COLORS["repeat"]
        colors[gap] = _TRACK_COLORS["gap"]
        colors[sat] = _TRACK_COLORS["satellite"]
        colors[dup] = _TRACK_COLORS["segdup"]
        colors[sat & dup] = _TRACK_COLORS["both"]
        return colors

    def _cnv_clusters(self, calls: list[dict]) -> list[dict]:
        """Link rectangles for CNV table rows on the main plot, as percentages of the image.

        Each call needs chrom, start, end, copy_number, row_id; optional `hidden_reason` (why the
        table hides the row by default; empty if shown). Only calls with at least one plotted
        bin (not hidden, midpoint inside the segment) get a box, so segments the reader cannot
        see on the plot have none. Adjacent segments on one chromosome with the same copy number
        and the same table visibility (gap up to one bin) merge into one box that links to the
        first row. The box is as wide as the segment (at least HIT_MIN_WIDTH_FRACTION of the
        axis) and as tall as the plotted bins inside it.
        """
        b = self.BIN_SIZE
        cn_unit = self._max_m / 2
        y_cap = cn_unit * self.Y_CN_MAX
        min_w = HIT_MIN_WIDTH_FRACTION * self._total_bins

        items = []
        for call in sorted(calls, key=lambda c: (c["chrom"], c["start"])):
            chrom = call["chrom"]
            sig = self._chrom_signals.get(chrom)
            if sig is None or chrom not in self._chrom_offsets:
                continue
            lo = max(0, -(-(call["start"] - b // 2) // b))
            hi = min(len(sig) - 1, (call["end"] - b // 2 - 1) // b)
            if hi < lo:
                continue
            vals = sig[lo:hi + 1]
            hidden = self._hidden.get(chrom)
            if hidden is not None:
                vals = vals[~hidden[lo:hi + 1]]
            vals = vals[~np.isnan(vals)]
            if vals.size == 0:
                continue
            items.append({"call": call, "ymin": float(vals.min()), "ymax": float(vals.max())})

        clusters: list[dict] = []
        for it in items:
            c = it["call"]
            muted = bool(c.get("hidden_reason"))
            last = clusters[-1] if clusters else None
            if (last and last["chrom"] == c["chrom"] and last["cn"] == c["copy_number"]
                    and last["muted"] == muted and c["start"] - last["end"] <= b):
                last["end"] = max(last["end"], c["end"])
                last["ymin"] = min(last["ymin"], it["ymin"])
                last["ymax"] = max(last["ymax"], it["ymax"])
                last["n"] += 1
                if c.get("hidden_reason"):
                    for r in c["hidden_reason"].split(", "):
                        if r not in last["reasons"]:
                            last["reasons"].append(r)
            else:
                clusters.append({
                    "chrom": c["chrom"], "start": c["start"], "end": c["end"], "cn": c["copy_number"],
                    "row_id": c["row_id"], "muted": muted, "n": 1, "ymin": it["ymin"], "ymax": it["ymax"],
                    "reasons": [r for r in (c.get("hidden_reason") or "").split(", ") if r],
                })

        for cl in clusters:
            off = self._chrom_offsets[cl["chrom"]]
            x0, x1 = off + cl["start"] / b, off + cl["end"] / b
            if x1 - x0 < min_w:
                x0, x1 = (x0 + x1) / 2 - min_w / 2, (x0 + x1) / 2 + min_w / 2
            pad = 0.08 * cn_unit
            cl["x0"], cl["x1"] = x0, x1
            cl["y0"], cl["y1"] = max(cl["ymin"] - pad, 0.0), min(cl["ymax"] + pad, y_cap)
        return clusters

    def hit_boxes(self, calls: list[dict]) -> list[dict]:
        """Link rectangles for CNV table rows on the main plot, as percentages of the image.

        See _cnv_clusters for which rows get a box and how adjacent segments merge.
        """
        if self._trans is None:
            return []
        W, H = self._fig_px
        boxes = []
        for cl in self._cnv_clusters(calls):
            (px0, py0), (px1, py1) = self._trans.transform([(cl["x0"], cl["y0"]), (cl["x1"], cl["y1"])])
            label = f"{cl['chrom']}:{cl['start']:,}-{cl['end']:,}"
            if cl["n"] > 1:
                label += f", {cl['n']} segments (links to the first)"
            if cl["muted"]:
                label += f"; hidden in table: {', '.join(cl['reasons'])}"
            boxes.append({
                "row_id": cl["row_id"], "label": label, "muted": cl["muted"],
                "left": 100 * px0 / W, "top": 100 * (1 - py1 / H),
                "width": 100 * (px1 - px0) / W, "height": 100 * (py1 - py0) / H,
            })
        # Larger boxes first so smaller ones stay clickable on top
        boxes.sort(key=lambda h: -(h["width"] * h["height"]))
        return boxes

    def render_all_bins(self, calls: list[dict]) -> str:
        """Plot with every bin: hidden outliers colored by track, CNVs shown in the table outlined in red.

        `calls` is the full annotated call list; rows with a non-empty `hidden_reason` are not outlined.
        Returns the relative path, or "" when no bins were hidden.
        """
        if not self.n_hidden_bins or self._render_args is None:
            return ""
        shown = [c for c in calls if not c.get("hidden_reason")]
        self._outline_clusters = [cl for cl in self._cnv_clusters(shown)]
        self.all_bins_plot = self._render(*self._render_args, f"{self._render_args[0]}.cnvpytor.manhattan.all_bins.png", hide=False)
        return self.all_bins_plot

    def segment_depth(self, chrom: str, start: int, end: int) -> Optional[float]:
        """Median depth of the plotted bins whose midpoint lies in [start, end), as copy number.

        Hidden bins are excluded. None when the segment contains no bin midpoint (segments
        shorter than about one bin) or no valid bin.
        """
        sig = self._chrom_signals.get(chrom)
        if sig is None or self._max_m <= 0:
            return None
        b0 = max(0, -(-(start - self.BIN_SIZE // 2) // self.BIN_SIZE))
        b1 = (end - self.BIN_SIZE // 2 - 1) // self.BIN_SIZE
        if b1 < b0:
            return None
        vals = sig[b0:b1 + 1]
        hidden = self._hidden.get(chrom)
        if hidden is not None:
            vals = vals[~hidden[b0:b1 + 1]]
        vals = vals[~np.isnan(vals)]
        if vals.size == 0:
            return None
        return float(np.median(vals) / (self._max_m / 2))

    def _render(self, sample_id, output_dir, chroms, difficult_intervals, edit_chrom, edit_pos,
                filename: str, hide: bool) -> str:
        max_m = self._max_m
        # CN unit in RD space; y axis goes from 0 to Y_CN_MAX
        cn_unit = max_m / 2  # RD per copy
        y_max = cn_unit * self.Y_CN_MAX

        fig, ax = plt.subplots(figsize=(12.12, 6.06), dpi=100)
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")

        has_outliers = False
        apos = 0
        xtick_mids = []
        xtick_edges = [0]
        chrom_offsets: dict[str, int] = {}

        for ci, chrom in enumerate(chroms):
            sig = self._chrom_signals[chrom]
            n_bins = len(sig)
            chrom_offsets[chrom] = apos

            pos_arr = np.arange(apos, apos + n_bins)
            rgba = self._bin_colors(chrom, ci, sig, difficult_intervals)

            valid = ~np.isnan(sig)
            if chrom in self._hidden:
                outlier = valid & self._hidden[chrom]
                if hide:
                    valid &= ~self._hidden[chrom]
                elif outlier.any():
                    colors = self._outlier_track_colors(chrom, n_bins)
                    colored = outlier & np.array([c is not None for c in colors])
                    if colored.any():
                        ax.scatter(
                            pos_arr[colored], sig[colored],
                            c=list(colors[colored]), s=7, linewidths=0, zorder=4, rasterized=True,
                        )
                        has_outliers = True
                        valid &= ~colored
            ax.scatter(
                pos_arr[valid], sig[valid],
                c=rgba[valid],
                s=5, linewidths=0, zorder=2,
                rasterized=True,
            )

            xtick_mids.append(apos + n_bins // 2)
            apos += n_bins
            xtick_edges.append(apos)

        # Chromosome boundary lines
        for edge in xtick_edges[1:-1]:
            ax.axvline(edge, color="#dddddd", linewidth=0.5, zorder=1)

        # Diploid reference line at CN2
        ax.axhline(max_m, color="#555555", linewidth=0.8, linestyle="--", zorder=3, alpha=0.6)

        # Edit target vertical line
        if edit_chrom and edit_pos is not None and edit_chrom in chrom_offsets:
            edit_bin = edit_pos // self.BIN_SIZE
            edit_x = chrom_offsets[edit_chrom] + edit_bin
            ax.axvline(edit_x, color="#e6194b", linewidth=1.5, linestyle="-", zorder=5, alpha=0.85)
            ax.text(
                edit_x + apos * 0.002, y_max * 0.97,
                "edit", color="#e6194b", fontsize=11, va="top", zorder=5,
            )

        if not hide:
            from matplotlib.patches import Rectangle
            for cl in self._outline_clusters:
                ax.add_patch(Rectangle(
                    (cl["x0"], cl["y0"]), cl["x1"] - cl["x0"], cl["y1"] - cl["y0"],
                    fill=False, edgecolor="red", linewidth=1.5, alpha=0.5, zorder=6,
                ))
        if has_outliers or (hide and self.n_hidden_bins):
            from matplotlib.lines import Line2D
            # The main plot draws the legend fully transparent so both plots have identical
            # axes placement and the page does not shift when toggling between them.
            alpha = 0.0 if hide else 1.0
            leg = ax.legend(
                handles=[Line2D([], [], marker="o", linestyle="", markersize=4, color=_TRACK_COLORS[k], label=l, alpha=alpha)
                         for k, l in _TRACK_LABELS],
                title="Outlier bins hidden in the main plot, by overlapping sequence",
                title_fontsize=9, fontsize=9, loc="lower right", bbox_to_anchor=(1.0, 1.0),
                ncol=5, frameon=False, handletextpad=0.2, columnspacing=1.0, borderaxespad=0.1,
            )
            if hide:
                for t in leg.get_texts() + [leg.get_title()]:
                    t.set_alpha(0.0)

        # Axes
        ax.set_ylim(0, y_max)
        ax.set_xlim(0, apos)

        ax.set_xticks(xtick_mids)
        ax.set_xticklabels(
            [CHROM_LABELS.get(c, c) for c in chroms],
            fontsize=10.5,
        )
        ax.tick_params(axis="x", length=0, pad=2)

        # Y axis: CN ticks 0..Y_CN_MAX with label "RD [CN]"
        y_ticks = [cn_unit * cn for cn in range(self.Y_CN_MAX + 1)]
        ax.set_yticks(y_ticks)
        ax.set_yticklabels([str(cn) for cn in range(self.Y_CN_MAX + 1)], fontsize=12)
        ax.set_ylabel("RD [CN] (Depth Normalized to Copy Num)", fontsize=13)
        ax.yaxis.grid(True, color="#eeeeee", linewidth=0.5, zorder=0)
        ax.set_axisbelow(True)

        for spine in ("top", "right", "bottom"):
            ax.spines[spine].set_visible(False)

        ax.set_title(
            f"{sample_id} — Read Depth (100 kb bins, GC-corrected)" if hide else sample_id,
            fontsize=15, loc="left", pad=6,
        )

        fig.tight_layout(pad=0.5)
        if hide:
            fig.canvas.draw()
            self._chrom_offsets = chrom_offsets
            self._total_bins = apos
            self._trans = ax.transData.frozen()
            self._fig_px = (fig.get_figwidth() * fig.dpi, fig.get_figheight() * fig.dpi)

        plots_dir = output_dir / "resources" / "plots"
        plots_dir.mkdir(parents=True, exist_ok=True)
        out_path = plots_dir / filename
        fig.savefig(out_path, dpi=100, facecolor="white")
        plt.close(fig)

        _logger.info(f"Generated CNVpytor manhattan plot: {out_path}")
        return f"resources/plots/{filename}"
