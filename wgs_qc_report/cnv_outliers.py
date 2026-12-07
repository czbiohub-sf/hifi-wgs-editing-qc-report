"""Outlier-bin hiding for the CNVpytor read-depth plot.

A bin is hidden when its depth is a strong outlier genome-wide (modified z-score above
OUTLIER_MODIFIED_Z) and it lies mostly in sequence where read mapping is unreliable:
satellite repeats, segmental duplications or assembly gaps (HIDE_MIN_FRACTION_UNMAPPABLE), or
RepeatMasker repeats (HIDE_MIN_FRACTION_REPEAT).
"""

import functools
import gzip
import logging
import os
from typing import Optional

import numpy as np

from .expected_cn import split_by_expected_cn

_logger = logging.getLogger(__name__)

OUTLIER_MODIFIED_Z = 3.5
HIDE_MIN_FRACTION_UNMAPPABLE = 0.5
HIDE_MIN_FRACTION_REPEAT = 0.7


@functools.lru_cache(maxsize=8)
def bin_coverage(paths: tuple[str, ...], bin_size: int, chrom_sizes: tuple[tuple[str, int], ...]) -> dict[str, np.ndarray]:
    """Fraction of each bin covered by the union of the BED files in `paths`, per chromosome.

    Missing files are skipped with a warning. Chromosome names keep the files' form ("chr1").
    """
    sizes = dict(chrom_sizes)
    per_chrom: dict[str, list[tuple[int, int]]] = {}
    for path in paths:
        if not path or not os.path.exists(path):
            _logger.warning(f"Outlier-hiding reference not found: {path!r} (run download_giab_segdup.sh)")
            continue
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as fh:
            for line in fh:
                parts = line.split("\t", 3)
                if len(parts) < 3 or parts[0] not in sizes:
                    continue
                per_chrom.setdefault(parts[0], []).append((int(parts[1]), int(parts[2])))

    out: dict[str, np.ndarray] = {}
    for chrom, intervals in per_chrom.items():
        n_bins = sizes[chrom] // bin_size + 1
        covered = np.zeros(n_bins)
        intervals.sort()
        cur_s, cur_e = intervals[0]
        merged = []
        for s, e in intervals[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                merged.append((cur_s, cur_e))
                cur_s, cur_e = s, e
        merged.append((cur_s, cur_e))
        for s, e in merged:
            b0, b1 = s // bin_size, (e - 1) // bin_size
            if b0 == b1:
                covered[b0] += e - s
                continue
            covered[b0] += (b0 + 1) * bin_size - s
            covered[b1] += e - b1 * bin_size
            covered[b0 + 1:b1] = bin_size
        out[chrom] = covered / bin_size
    return out


def expected_rd_fraction(chrom: str, bin_idx: int, bin_size: int, sex: Optional[str]) -> float:
    """Expected copy number / 2 at the middle of a bin (1.0 for a diploid bin)."""
    mid = bin_idx * bin_size + bin_size // 2
    pieces = split_by_expected_cn(chrom, mid, mid + 1, sex)
    return pieces[0][2] / 2.0


def outlier_mask(signals: dict[str, np.ndarray], max_m: float, bin_size: int, sex: Optional[str]) -> dict[str, np.ndarray]:
    """Per-chromosome boolean arrays: True where the bin is a genome-wide depth outlier.

    Deviation is (depth - expected depth) / diploid depth, so sex chromosomes are judged
    against their expected copy number.
    """
    dev: dict[str, np.ndarray] = {}
    for chrom, sig in signals.items():
        exp = np.array([expected_rd_fraction(chrom, i, bin_size, sex) for i in range(len(sig))])
        dev[chrom] = (sig - exp * max_m) / max_m
    pooled = np.concatenate([d[~np.isnan(d)] for d in dev.values()])
    if pooled.size == 0:
        return {c: np.zeros(len(s), dtype=bool) for c, s in signals.items()}
    med = np.median(pooled)
    mad = np.median(np.abs(pooled - med))
    if mad == 0:
        return {c: np.zeros(len(s), dtype=bool) for c, s in signals.items()}
    return {c: np.nan_to_num(np.abs(0.6745 * (d - med) / mad), nan=0.0) > OUTLIER_MODIFIED_Z for c, d in dev.items()}


def hidden_mask(
    signals: dict[str, np.ndarray],
    max_m: float,
    bin_size: int,
    sex: Optional[str],
    unmappable: dict[str, np.ndarray],
    repeats: dict[str, np.ndarray],
) -> dict[str, np.ndarray]:
    """Bins to hide: depth outliers mostly inside unmappable or repeat sequence."""
    outliers = outlier_mask(signals, max_m, bin_size, sex)
    hidden = {}
    for chrom, sig in signals.items():
        n = len(sig)
        frac_u = unmappable.get(chrom, np.zeros(n))[:n]
        frac_r = repeats.get(chrom, np.zeros(n))[:n]
        frac_u = np.pad(frac_u, (0, n - len(frac_u)))
        frac_r = np.pad(frac_r, (0, n - len(frac_r)))
        hidden[chrom] = outliers[chrom] & ((frac_u >= HIDE_MIN_FRACTION_UNMAPPABLE) | (frac_r >= HIDE_MIN_FRACTION_REPEAT))
    return hidden
