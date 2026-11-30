"""CNV call annotation: breakpoint evidence, gene names, and inherited status."""

from __future__ import annotations

import gzip
import logging
import re
from typing import Any, Optional

logger = logging.getLogger(__name__)

_MAIN_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}

# Minimum reciprocal overlap fraction to consider two CNV regions as matching
_OVERLAP_THRESHOLD = 0.50


def _overlap_fraction(a_start: int, a_end: int, b_start: int, b_end: int) -> float:
    """Fraction of region A that overlaps region B."""
    overlap = max(0, min(a_end, b_end) - max(a_start, b_start))
    a_len = a_end - a_start
    return overlap / a_len if a_len > 0 else 0.0


def _is_deletion(cn: int) -> bool:
    return cn < 2


def _open_vcf(path: str):
    """Open a plain or gzip VCF and yield non-comment lines."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            yield line


# ---------------------------------------------------------------------------
# Phased per-sample SV VCF  (breakpoint evidence)
# ---------------------------------------------------------------------------

def parse_phased_sv_vcf(vcf_path: str) -> list[dict[str, Any]]:
    """
    Parse per-sample phased_sv_vcf for DEL/DUP calls.

    Returns list of dicts with keys:
        chrom, start, end, svtype, svlen, gq, svclaim, filter
    """
    if not vcf_path:
        return []
    records: list[dict[str, Any]] = []
    try:
        fmt_keys: list[str] = []
        for line in _open_vcf(vcf_path):
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                # header — sample column is index 9
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            chrom, pos, _, _, alt, _, flt, info_str, fmt_str, sample_str = (
                parts[0], parts[1], parts[2], parts[3], parts[4],
                parts[5], parts[6], parts[7], parts[8], parts[9],
            )
            if chrom not in _MAIN_CHROMS:
                continue

            info = dict(
                item.split("=", 1) if "=" in item else (item, "1")
                for item in info_str.split(";")
            )
            svtype = info.get("SVTYPE", "")
            if svtype not in ("DEL", "DUP", "INS"):
                continue

            start = int(pos)
            try:
                end = int(info["END"])
            except (KeyError, ValueError):
                raw_svlen = info.get("SVLEN", "0").split(",")[0]
                svlen = abs(int(raw_svlen)) if raw_svlen else 0
                end = start + svlen if svlen else start + 1

            # Extract GQ from FORMAT/sample
            fmt_keys = fmt_str.split(":")
            sample_vals = sample_str.split(":")
            sample = dict(zip(fmt_keys, sample_vals))
            try:
                gq = int(sample.get("GQ", 0))
            except ValueError:
                gq = 0

            gt = sample.get("GT", "./.")
            # Skip if sample has no alt allele
            alleles = re.split(r"[|/]", gt)
            if not any(a not in (".", "0") for a in alleles):
                continue

            records.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "svtype": svtype,
                "svlen": end - start,
                "gq": gq,
                "svclaim": info.get("SVCLAIM", ""),
                "filter": flt,
            })
    except Exception as e:
        logger.warning(f"Error parsing phased SV VCF {vcf_path}: {e}")
    return records


# ---------------------------------------------------------------------------
# Tertiary joint VCF  (gene annotations via BCSQ)
# ---------------------------------------------------------------------------

def _parse_bcsq_genes(bcsq_str: str) -> list[str]:
    """Extract unique gene names from a BCSQ INFO value.

    BCSQ format: sv:cds|GENE1||protein_coding|+||,sv:cds|GENE2||...
    """
    genes: list[str] = []
    for token in bcsq_str.split(","):
        # gene name is second pipe-delimited field
        fields = token.split("|")
        if len(fields) >= 2 and fields[1] and fields[1] not in genes:
            genes.append(fields[1])
    return genes


def parse_tertiary_sv_vcf_genes(vcf_path: str) -> list[dict[str, Any]]:
    """
    Parse joint tertiary VCF for gene annotations (BCSQ field).

    Returns list of dicts with keys:
        chrom, start, end, svtype, genes (list[str])
    """
    if not vcf_path:
        return []
    records: list[dict[str, Any]] = []
    try:
        for line in _open_vcf(vcf_path):
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos = parts[0], parts[1]
            if chrom not in _MAIN_CHROMS:
                continue
            info_str = parts[7]
            info = dict(
                item.split("=", 1) if "=" in item else (item, "1")
                for item in info_str.split(";")
            )
            svtype = info.get("SVTYPE", "")
            if svtype not in ("DEL", "DUP"):
                continue
            bcsq = info.get("BCSQ", "")
            genes = _parse_bcsq_genes(bcsq) if bcsq else []
            start = int(pos)
            try:
                end = int(info["END"])
            except (KeyError, ValueError):
                raw_svlen = info.get("SVLEN", "0").split(",")[0]
                svlen = abs(int(raw_svlen)) if raw_svlen else 0
                end = start + svlen if svlen else start + 1
            records.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "svtype": svtype,
                "genes": genes,
            })
    except Exception as e:
        logger.warning(f"Error parsing tertiary SV VCF {vcf_path}: {e}")
    return records


# ---------------------------------------------------------------------------
# AnnotSV TSV  (gene fallback when tertiary VCF BCSQ is absent)
# ---------------------------------------------------------------------------

def parse_annotsv_genes(tsv_path: str) -> list[dict[str, Any]]:
    """
    Parse AnnotSV annotated TSV for gene-level overlap fallback.

    AnnotSV produces one row per overlapping gene per SV (plus a "full" row).
    We collapse to one record per unique (chrom, start, end, svtype) and
    collect all non-empty Gene_name values.

    Column indices (0-based): 0=AnnotSV_ID, 1=SV_chrom, 2=SV_start, 3=SV_end,
    5=SV_type, 17=Gene_name. SV_chrom has no "chr" prefix.
    """
    if not tsv_path:
        return []

    # Keyed by (chrom, start, end, svtype) → set of gene names
    seen: dict[tuple, set[str]] = {}
    try:
        with open(tsv_path) as fh:
            header = fh.readline()
            if not header:
                return []
            cols = header.rstrip("\n").split("\t")
            # Locate columns by name for robustness
            def col(name: str) -> int:
                try:
                    return cols.index(name)
                except ValueError:
                    return -1
            c_chrom = col("SV_chrom")
            c_start = col("SV_start")
            c_end   = col("SV_end")
            c_type  = col("SV_type")
            c_gene  = col("Gene_name")
            if any(c < 0 for c in (c_chrom, c_start, c_end, c_type, c_gene)):
                logger.warning(f"AnnotSV TSV missing expected columns: {tsv_path}")
                return []

            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= max(c_chrom, c_start, c_end, c_type, c_gene):
                    continue
                raw_chrom = parts[c_chrom]
                chrom = raw_chrom if raw_chrom.startswith("chr") else f"chr{raw_chrom}"
                if chrom not in _MAIN_CHROMS:
                    continue
                svtype = parts[c_type]
                if svtype not in ("DEL", "DUP"):
                    continue
                try:
                    start, end = int(parts[c_start]), int(parts[c_end])
                except ValueError:
                    continue
                gene_field = parts[c_gene].strip()
                key = (chrom, start, end, svtype)
                if key not in seen:
                    seen[key] = set()
                if gene_field:
                    for g in gene_field.split(";"):
                        g = g.strip()
                        if g:
                            seen[key].add(g)
    except Exception as e:
        logger.warning(f"Error parsing AnnotSV TSV {tsv_path}: {e}")
        return []

    return [
        {"chrom": k[0], "start": k[1], "end": k[2], "svtype": k[3], "genes": sorted(v)}
        for k, v in seen.items()
    ]


# ---------------------------------------------------------------------------
# Ensembl GFF3  (gene name fallback for depth-only CNV calls)
# ---------------------------------------------------------------------------

def parse_gff3_protein_coding_genes(gff3_path: str) -> dict[str, list[tuple[int, int, str]]]:
    """
    Parse Ensembl GFF3 for protein-coding gene intervals.

    The file may be plain text even when named *.gz (pipeline quirk).
    Returns a dict: chrom → sorted list of (start, end, gene_name) tuples (0-based half-open).
    """
    if not gff3_path:
        return {}

    import os
    result: dict[str, list[tuple[int, int, str]]] = {}
    try:
        # Detect actual compression regardless of filename
        with open(gff3_path, "rb") as probe:
            magic = probe.read(2)
        opener = gzip.open if magic == b"\x1f\x8b" else open

        with opener(gff3_path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                if parts[2] != "gene":
                    continue
                attrs = parts[8]
                if "biotype=protein_coding" not in attrs:
                    continue
                # Extract Name= attribute
                name = ""
                for token in attrs.split(";"):
                    if token.startswith("Name="):
                        name = token[5:]
                        break
                if not name:
                    continue
                chrom = parts[0]
                if chrom not in _MAIN_CHROMS:
                    continue
                try:
                    # GFF3 is 1-based inclusive; convert to 0-based half-open
                    start = int(parts[3]) - 1
                    end = int(parts[4])
                except ValueError:
                    continue
                result.setdefault(chrom, []).append((start, end, name))

        for chrom in result:
            result[chrom].sort()
    except Exception as e:
        logger.warning(f"Error parsing GFF3 {gff3_path}: {e}")
    return result


def _genes_overlapping_region(
    gene_index: dict[str, list[tuple[int, int, str]]],
    chrom: str,
    start: int,
    end: int,
) -> list[str]:
    """Return sorted gene names whose intervals overlap [start, end)."""
    genes: list[str] = []
    for g_start, g_end, name in gene_index.get(chrom, []):
        if g_start >= end:
            break  # sorted, no further overlaps possible
        if g_end > start and name not in genes:
            genes.append(name)
    return genes


# ---------------------------------------------------------------------------
# CNVpytor calls TSV
# ---------------------------------------------------------------------------

def parse_cnvpytor_calls(tsv_path: str) -> list[dict[str, Any]]:
    """
    Parse CNVpytor calls TSV (no header).

    Col 0: "deletion" | "duplication"
    Col 1: "chrN:start-end"

    Returns list of dicts with keys: chrom, start, end, cnv_type
    """
    if not tsv_path:
        return []
    records: list[dict[str, Any]] = []
    try:
        with open(tsv_path) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                cnv_type = parts[0].lower()
                region = parts[1]
                m = re.match(r"^(chr[^:]+):(\d+)-(\d+)$", region)
                if not m:
                    continue
                chrom, start, end = m.group(1), int(m.group(2)), int(m.group(3))
                if chrom not in _MAIN_CHROMS:
                    continue
                records.append({
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "cnv_type": cnv_type,
                })
    except Exception as e:
        logger.warning(f"Error parsing CNVpytor calls {tsv_path}: {e}")
    return records


# ---------------------------------------------------------------------------
# Main annotation function
# ---------------------------------------------------------------------------

def annotate_cnv_calls(
    calls: list[dict[str, Any]],
    phased_svs: list[dict[str, Any]],
    tertiary_gene_records: list[dict[str, Any]],
    cnvpytor_calls: list[dict[str, Any]],
    parent_calls: list[dict[str, Any]],
    annotsv_records: Optional[list[dict[str, Any]]] = None,
    gff3_gene_index: Optional[dict[str, list[tuple[int, int, str]]]] = None,
) -> list[dict[str, Any]]:
    """
    Enrich each depth-based CNV call with:
      - bp_evidence: best overlapping breakpoint SV (or None)
      - genes: list of gene names (tertiary BCSQ → AnnotSV fallback)
      - cnvpytor_match: bool
      - inherited: bool (same-direction parent CNV with ≥50% overlap)
      - parent_coverage: float
      - parent_copy_number: int | None

    Gene lookup order:
      1. tertiary_sv_filtered_vcf BCSQ (most reliable, includes inherited SVs)
      2. AnnotSV annotated TSV (covers qual-filtered SVs not in tertiary)
      3. GFF3 protein-coding gene index (position overlap fallback for depth-only calls)

    A call is "inherited" when the parent has a same-direction CNV (both
    DEL-direction or both DUP-direction) that covers ≥50% of this region.
    """
    # Build per-chrom indices for fast lookup
    def _index(records: list[dict]) -> dict[str, list[dict]]:
        idx: dict[str, list] = {}
        for r in records:
            idx.setdefault(r["chrom"], []).append(r)
        return idx

    sv_idx = _index(phased_svs)
    gene_idx = _index(tertiary_gene_records)
    annotsv_idx = _index(annotsv_records) if annotsv_records else {}
    cnv_idx = _index(cnvpytor_calls)
    parent_idx = _index(parent_calls)

    def _collect_genes(chrom: str, start: int, end: int, call_is_del: bool,
                       idx: dict) -> list[str]:
        genes: list[str] = []
        for rec in idx.get(chrom, []):
            rec_is_del = rec["svtype"] == "DEL"
            if rec_is_del != call_is_del:
                continue
            if _overlap_fraction(start, end, rec["start"], rec["end"]) >= _OVERLAP_THRESHOLD:
                for g in rec["genes"]:
                    if g not in genes:
                        genes.append(g)
        return genes

    for call in calls:
        chrom = call["chrom"]
        start = int(call["start"])
        end = int(call["end"])
        call_is_del = _is_deletion(call["copy_number"])

        # --- breakpoint evidence ---
        best_bp: Optional[dict] = None
        best_bp_overlap = 0.0
        for sv in sv_idx.get(chrom, []):
            sv_is_del = sv["svtype"] == "DEL"
            if sv_is_del != call_is_del:
                continue
            ov = _overlap_fraction(start, end, sv["start"], sv["end"])
            if ov >= _OVERLAP_THRESHOLD and ov > best_bp_overlap:
                best_bp_overlap = ov
                best_bp = sv
        call["bp_evidence"] = best_bp

        # --- gene annotations ---
        # 1. Tertiary VCF BCSQ
        genes = _collect_genes(chrom, start, end, call_is_del, gene_idx)
        # Also try with breakpoint coords if different from depth coords
        if best_bp and not genes:
            genes = _collect_genes(chrom, best_bp["start"], best_bp["end"],
                                   call_is_del, gene_idx)
        # 2. AnnotSV TSV fallback
        if not genes:
            genes = _collect_genes(chrom, start, end, call_is_del, annotsv_idx)
            if best_bp and not genes:
                genes = _collect_genes(chrom, best_bp["start"], best_bp["end"],
                                       call_is_del, annotsv_idx)
        # 3. GFF3 position overlap fallback
        if not genes and gff3_gene_index is not None:
            bp_start = best_bp["start"] if best_bp else start
            bp_end   = best_bp["end"]   if best_bp else end
            genes = _genes_overlapping_region(gff3_gene_index, chrom, bp_start, bp_end)
        call["genes"] = genes

        # --- CNVpytor concordance ---
        cnvpytor_match = False
        for cpv in cnv_idx.get(chrom, []):
            cpv_is_del = cpv["cnv_type"] == "deletion"
            if cpv_is_del != call_is_del:
                continue
            if _overlap_fraction(start, end, cpv["start"], cpv["end"]) >= _OVERLAP_THRESHOLD:
                cnvpytor_match = True
                break
        call["cnvpytor_match"] = cnvpytor_match

        # --- inherited status ---
        max_parent_overlap = 0.0
        best_parent_cn: Optional[int] = None
        for pc in parent_idx.get(chrom, []):
            parent_is_del = _is_deletion(pc["copy_number"])
            if parent_is_del != call_is_del:
                continue
            ov = _overlap_fraction(start, end, pc["start"], pc["end"])
            if ov > max_parent_overlap:
                max_parent_overlap = ov
                best_parent_cn = pc["copy_number"]
        call["parent_coverage"] = max_parent_overlap * 100.0
        call["parent_copy_number"] = best_parent_cn
        call["inherited"] = max_parent_overlap >= _OVERLAP_THRESHOLD

    return calls


def mark_expected_hemizygous(calls: list[dict[str, Any]], sex: str) -> list[dict[str, Any]]:
    """Flag the single copy of chrX/chrY a male line is expected to have.

    One copy there is the normal state, not a deletion, so these rows must not be highlighted
    as a karyotype abnormality. Sets ``expected_hemizygous`` on every call (False elsewhere).
    """
    is_male = str(sex).upper() == "MALE"
    for call in calls:
        call["expected_hemizygous"] = bool(
            is_male and call["chrom"] in ("chrX", "chrY") and call["copy_number"] == 1
        )
    return calls


def summarize_chromosomes(
    calls: list[dict[str, Any]],
    chrom_sizes: dict[str, int],
    threshold_pct: float,
    whole_chrom_pct: float,
) -> tuple[list[dict[str, Any]], set[tuple[str, int]]]:
    """Total up each chromosome's regions by copy number and report the substantial ones.

    A chromosome-scale gain or loss reaches the report as many adjacent regions — a trisomy can
    arrive as ~30 rows, none of them individually large — so a per-row size threshold never fires
    on the one finding that matters. Adding the regions up per (chromosome, copy number) catches it.

    Returns (summaries, flagged) where summaries are display-ready dicts ordered by chromosome and
    flagged holds the (chrom, copy_number) pairs whose rows should be highlighted.
    """
    totals: dict[tuple[str, int], dict[str, Any]] = {}
    for call in calls:
        if call.get("expected_hemizygous"):
            continue  # the normal single X/Y of a male line is not a copy-number finding
        key = (call["chrom"], call["copy_number"])
        agg = totals.setdefault(key, {"bp": 0, "regions": 0})
        agg["bp"] += call["size"]
        agg["regions"] += 1

    def _chrom_order(chrom: str) -> tuple[int, str]:
        body = chrom[3:]
        return (int(body), "") if body.isdigit() else (99, body)

    summaries = []
    flagged = set()
    for (chrom, cn), agg in sorted(totals.items(), key=lambda kv: (_chrom_order(kv[0][0]), kv[0][1])):
        chrom_size = chrom_sizes.get(chrom)
        if not chrom_size:
            continue
        pct = agg["bp"] / chrom_size * 100
        if pct < threshold_pct:
            continue
        flagged.add((chrom, cn))
        direction = "gain" if cn > 2 else "loss"
        scale = "whole-chromosome" if pct >= whole_chrom_pct else "large segmental"
        summaries.append({
            "chrom": chrom,
            "copy_number": cn,
            "pct": pct,
            "regions": agg["regions"],
            "bp": agg["bp"],
            "text": (
                f"{chrom}: {pct:.1f}% of the chromosome at {cn} "
                f"cop{'y' if cn == 1 else 'ies'} ({agg['regions']} "
                f"region{'' if agg['regions'] == 1 else 's'}) "
                f"— consistent with a {scale} {direction}."
            ),
        })
    return summaries, flagged
