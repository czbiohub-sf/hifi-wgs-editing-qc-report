"""Expected copy number by sex (GRCh38), used as the baseline for CNV calls.

Male intervals are the pipeline's sawfish expected-CN BED (expected_cn.hg38.XY.bed): chrX and chrY
pseudoautosomal regions (PAR) at 2 and 0, non-PAR chrX and chrY at 1. Female is chrX at 2 and
chrY at 0 throughout (expected_cn.hg38.XX.bed was not checked). Chromosomes not listed are at 2.
"""

from typing import Optional

# (start, end, expected copy number), 0-based half-open
EXPECTED_CN_INTERVALS: dict[str, dict[str, list[tuple[int, int, int]]]] = {
    "MALE": {
        "chrX": [(0, 2781479, 2), (2781479, 155701382, 1), (155701382, 156040895, 2)],
        "chrY": [(0, 2781479, 0), (2781479, 56887902, 1), (56887902, 57227415, 0)],
    },
    "FEMALE": {
        "chrX": [(0, 156040895, 2)],
        "chrY": [(0, 57227415, 0)],
    },
}

DEFAULT_EXPECTED_CN = 2

# Sawfish segment coordinates are snapped to 1 kb, so a segment that crosses a PAR boundary leaves a
# piece shorter than this on the far side; that piece is a rounding artifact, not a call.
MIN_SPLIT_PIECE_BP = 1000


def split_by_expected_cn(
    chrom: str, start: int, end: int, sex: Optional[str]
) -> list[tuple[int, int, int]]:
    """Split [start, end) at expected-CN boundaries; returns (start, end, expected_cn) pieces.

    With unknown sex, or on a chromosome without listed intervals, the whole span is one piece
    at the default expected copy number of 2.
    """
    intervals = EXPECTED_CN_INTERVALS.get((sex or "").upper(), {}).get(chrom)
    if not intervals:
        return [(start, end, DEFAULT_EXPECTED_CN)]
    pieces: list[tuple[int, int, int]] = []
    pos = start
    for i_start, i_end, expected in intervals:
        lo, hi = max(pos, i_start), min(end, i_end)
        if lo < hi:
            pieces.append((lo, hi, expected))
            pos = hi
    if pos < end:
        pieces.append((pos, end, DEFAULT_EXPECTED_CN))
    if len(pieces) > 1:
        pieces = [p for p in pieces if p[1] - p[0] >= MIN_SPLIT_PIECE_BP] or pieces
    return pieces


_HOMOZYGOUS_GENOTYPE = {"0/0": "0", "0|0": "0", "1/1": "1", "1|1": "1"}


def is_hemizygous(chrom: str, pos: int, sex: Optional[str]) -> bool:
    """True where a male sample is expected to have one copy (chrX/chrY outside the PARs). pos is 1-based."""
    if (sex or "").upper() != "MALE":
        return False
    for start, end, expected in EXPECTED_CN_INTERVALS["MALE"].get(chrom, []):
        if start < pos <= end:
            return expected == 1
    return False


def display_genotype(variant: dict, sex: Optional[str]) -> str:
    """Genotype as shown in tables: a homozygous call in a hemizygous region is written as one allele."""
    genotype = variant.get("genotype") or ""
    chrom = variant.get("chrom") or variant.get("SV_chrom") or variant.get("CHROM")
    pos = variant.get("pos") or variant.get("SV_start") or variant.get("POS")
    try:
        pos = int(str(pos).replace(",", ""))
    except (TypeError, ValueError):
        return genotype
    if chrom and genotype in _HOMOZYGOUS_GENOTYPE and is_hemizygous(chrom, pos, sex):
        return _HOMOZYGOUS_GENOTYPE[genotype]
    return genotype
