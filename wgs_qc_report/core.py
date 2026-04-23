"""Main ReportGenerator class for WGS QC report generation."""

import csv
import html as html_module
import json
import logging
import os
import re
import shutil
from pathlib import Path
from typing import Any, Optional

import matplotlib
from jinja2 import Environment, FileSystemLoader

matplotlib.use("Agg")
from datetime import datetime

import matplotlib.pyplot as plt
import polars as pl

from . import __version__
from .config import (
    ENSEMBL_GFF3,
    FILE_COPY_CONFIG,
    LOWMAP_SEGDUP_BED,
    MAX_SMALL_VARIANTS,
    MAX_STRUCTURAL_VARIANTS,
    LOF_ADDITIONAL_GENES,
    MIN_COVERAGE,
    P53_AMP_CN_THRESHOLD,
    P53_DEL_CN_THRESHOLD,
    P53_PATHWAY_GENES,
    REPORT_GENERATORS,
    THRESHOLDS,
    TP53_FLAGGABLE_DB,
)
from .cnv_analysis import annotate_cnv_calls, parse_annotsv_genes, parse_cnvpytor_calls, parse_gff3_protein_coding_genes, parse_phased_sv_vcf, parse_tertiary_sv_vcf_genes
from .cnvpytor_plot import CNVpytorManhattanPlot
from .igv_builder import merge_overlapping_regions
from .lof_analysis import classify_bcor_variant
from .profiler import NullPhaseTimer, PhaseTimer
from .utils import BcftoolsHelper, PlotCache, extract_tarball_strip_prefix, file_exists

csv.field_size_limit(10000000)


def _vaf_float(vaf_str) -> float:
    """Parse VAF string to float, returning 0.0 on failure."""
    try:
        return float(vaf_str)
    except (TypeError, ValueError):
        return 0.0


def _parse_g_description(g_desc: str) -> Optional[dict]:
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


def _vcf_variant_range(pos: int, ref: str, alt: str) -> tuple[int, int, str]:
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


class ReportGenerator:
    def __init__(
        self,
        pipeline_dir: str,
        output_dir: str = "reports",
        base_path_rewrite: Optional[str] = None,
        force_regenerate_plots: bool = False,
        version: Optional[str] = None,
        profile: bool = False,
    ):
        """
        Initialize report generator.

        Args:
            pipeline_dir: Directory containing inputs.json and outputs.json
            output_dir: Output directory for reports
            base_path_rewrite: New base path to rewrite absolute paths
            force_regenerate_plots: Force regeneration of depth plots even if they exist
            version: Version string for reports (defaults to package version)
        """
        self.pipeline_dir = Path(pipeline_dir)
        self.output_dir = Path(output_dir)
        self.base_path_rewrite = base_path_rewrite
        self.force_regenerate_plots = force_regenerate_plots
        self.version = version or __version__
        self.phase_timer = PhaseTimer() if profile else NullPhaseTimer()
        self._profile = profile
        self._igv_cache = {}  # Cache IGV track data per sample_report_dir
        self._difficult_mapping_intervals = None

        logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
        self.logger = logging.getLogger(__name__)

        self.inputs = self._load_json("inputs.json")
        self.outputs = self._load_json("outputs.json")
        self.samples = self.inputs["humanwgs_family.family"]["samples"]

        template_dir = Path(__file__).parent.parent / "templates"
        self.jinja_env = Environment(loader=FileSystemLoader(template_dir),
            trim_blocks=True, lstrip_blocks=True)

    def _load_json(self, filename: str) -> dict:
        """Load and parse JSON file."""
        filepath = self.pipeline_dir / filename
        if not filepath.exists():
            raise FileNotFoundError(f"Required file not found: {filepath}")

        with open(filepath) as f:
            return json.load(f)

    def _rewrite_path(self, path: str) -> str:
        """Rewrite absolute path if base_path_rewrite is specified."""
        if not self.base_path_rewrite or not os.path.isabs(path):
            return path

        path_obj = Path(path)
        parts = path_obj.parts
        if "out" in parts:
            out_idx = parts.index("out")
            relative_path = Path(*parts[out_idx:])
            return str(Path(self.base_path_rewrite) / relative_path)

        return path

    def _add_version_metadata(self, html_content: str) -> str:
        """Inject version metadata into HTML report."""
        timestamp = datetime.now().isoformat()
        metadata = f"<!-- Generated by wgs-qc-report v{self.version} on {timestamp} -->\n"

        # Insert after <head> tag
        if "<head>" in html_content:
            html_content = html_content.replace("<head>", f"<head>\n{metadata}", 1)

        return html_content

    def _write_html_report(self, template, context: dict, output_path: Path) -> str:
        """Render a Jinja2 template and write the HTML report file."""
        html_content = template.render(context)
        html_content = self._add_version_metadata(html_content)
        with open(output_path, "w") as f:
            f.write(html_content)
        return str(output_path)

    def _get_edit_info(self, sample_data: dict[str, Any]) -> dict[str, Any]:
        """Extract edit info from expected edit file for a sample."""
        edit_info: dict[str, Any] = {
            "has_expected_edit": False,
            "edit_id": "N/A",
            "edit_length": 0,
            "edit_type": "",
            "target_symbol": "",
            "target_chr": "",
            "target_start": "",
            "target_end": "",
        }
        expect_edit_file = sample_data.get("expect_edit")
        if expect_edit_file:
            expect_edit_path = self.pipeline_dir / expect_edit_file
            if expect_edit_path.exists():
                try:
                    with open(expect_edit_path) as f:
                        expect_edit_data = json.load(f)
                    edits = expect_edit_data.get("edits", [])
                    if edits:
                        first_edit = edits[0]
                        edit_info["has_expected_edit"] = True
                        edit_info["edit_id"] = first_edit.get("id", "N/A")
                        edit_data = first_edit.get("edit", {})
                        edit_info["edit_length"] = len(edit_data.get("payload", ""))
                        edit_info["edit_type"] = edit_data.get("type", "")
                        target = first_edit.get("target", {})
                        edit_info["target_symbol"] = target.get("symbol", "")
                        edit_info["target_chr"] = target.get("chr", "")
                        edit_info["target_start"] = target.get("start", "")
                        edit_info["target_end"] = target.get("end", "")
                except Exception as e:
                    self.logger.warning(f"Error reading expected edit file: {e}")
        return edit_info

    def _base_context(self, sample_data: dict[str, Any], active_page: str) -> dict[str, Any]:
        """Build shared template context for navbar and header info."""
        if "_edit_info" not in sample_data:
            sample_data["_edit_info"] = self._get_edit_info(sample_data)
        if "_generation_date" not in sample_data:
            sample_data["_generation_date"] = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        return {
            "sample": sample_data,
            "active_page": active_page,
            "edit_info": sample_data["_edit_info"],
            "generation_date": sample_data["_generation_date"],
            "show_parent_warning": self._should_show_parent_warning(sample_data),
        }

    def _get_quality_class(self, value: float, metric: str) -> str:
        """Get CSS class for quality color coding."""
        if metric not in THRESHOLDS:
            return ""

        thresholds = THRESHOLDS[metric]
        if value >= thresholds["good"]:
            return ""
        elif value >= thresholds["caution"]:
            return "val-caution"
        else:
            return "val-bad"

    def _safe_get_output(self, key: str, sample_idx: int, default=None):
        """Safely get output value with error handling."""
        try:
            if sample_idx == -1:
                return self.outputs.get(key, "")
            else:
                values = self.outputs.get(key, [])
                if sample_idx < len(values):
                    return values[sample_idx]
                else:
                    self.logger.warning(f"Missing data for {key}[{sample_idx}]")
                    return default
        except (IndexError, KeyError):
            self.logger.warning(f"Error accessing {key}[{sample_idx}]")
            return default

    def _get_output(self, key: str, sample_idx: int) -> Optional[str]:
        """Get pipeline output value and rewrite path if needed."""
        value = self._safe_get_output(key, sample_idx)
        return self._rewrite_path(value) if value else None

    def extract_sample_data(self, sample_idx: int) -> dict[str, Any]:
        """Extract all relevant data for a sample."""
        sample = self.samples[sample_idx]

        data = {
            "sample_id": sample["sample_id"],
            "sex": sample.get("sex", "Unknown"),
            "father_id": sample.get("father_id"),
            "mother_id": sample.get("mother_id"),
        }

        data["ccs_stats"] = self._extract_ccs_stats(sample.get("ccs_stats", []))

        stat_keys = {
            "num_reads": ("humanwgs_family.stat_read_count", "0"),
            "mean_depth": ("humanwgs_family.stat_depth_mean", "0.0"),
            "mapped_percent": ("humanwgs_family.stat_mapped_read_percent", "0.0"),
            "read_length_median": ("humanwgs_family.stat_read_length_median", "0"),
            "read_quality_mean": ("humanwgs_family.stat_read_quality_mean", "0.0"),
            "sv_ins_count": ("humanwgs_family.stat_sv_INS_count", "0"),
            "sv_del_count": ("humanwgs_family.stat_sv_DEL_count", "0"),
        }
        stats = {
            key: self._safe_get_output(output_key, sample_idx, default)
            for key, (output_key, default) in stat_keys.items()
        }

        try:
            stats["mean_depth"] = float(stats["mean_depth"]) if stats["mean_depth"] else 0.0
            stats["mapped_percent"] = float(stats["mapped_percent"]) if stats["mapped_percent"] else 0.0
            stats["read_length_median"] = int(float(stats["read_length_median"])) if stats["read_length_median"] else 0
            stats["read_quality_mean"] = float(stats["read_quality_mean"]) if stats["read_quality_mean"] else 0.0
            stats["num_reads"] = int(stats["num_reads"]) if stats["num_reads"] else 0
        except (ValueError, TypeError) as e:
            self.logger.warning(f"Error converting stats for sample {sample_idx}: {e}")
            stats.update(
                {
                    "mean_depth": 0.0,
                    "mapped_percent": 0.0,
                    "read_length_median": 0,
                    "read_quality_mean": 0.0,
                    "num_reads": 0,
                }
            )

        stats["read_length_class"] = self._get_quality_class(stats["read_length_median"], "read_length")
        stats["read_quality_class"] = self._get_quality_class(stats["read_quality_mean"], "read_quality")
        stats["mapped_percent_class"] = self._get_quality_class(stats["mapped_percent"], "mapped_percent")
        stats["mean_depth_class"] = self._get_quality_class(stats["mean_depth"], "mean_depth")

        data.update(stats)

        file_keys = {
            "read_length_plot": "humanwgs_family.read_length_plot",
            "read_quality_plot": "humanwgs_family.read_quality_plot",
            "mosdepth_region_bed": "humanwgs_family.mosdepth_region_bed",
            "small_variants_ranked": "humanwgs_family.small_variant_annotated_ranked_tsv",
            "small_variants_concerning": "humanwgs_family.small_variant_annotated_filtered_tsv",
            "structural_variants_concerning": "humanwgs_family.sv_annotated_concerning_tsv",
            "sv_annotated_ccg_ranked": "humanwgs_family.sv_annotated_ccg_ranked_tsv",
            "parent_filtered_small_variant_vcf": "humanwgs_family.parent_filtered_small_variant_vcf",
            "parent_filtered_sv_vcf": "humanwgs_family.parent_filtered_sv_vcf",
            "cnv_bedgraph": "humanwgs_family.sv_copynum_bedgraph",
            "phased_sv_vcf": "humanwgs_family.phased_sv_vcf",
            "tertiary_sv_filtered_vcf": "humanwgs_family.tertiary_sv_filtered_vcf",
            "cnvpytor_calls_tsv": "humanwgs_family.cnvpytor_calls_tsv",
            "sv_annotated_tsv": "humanwgs_family.sv_annotated_tsv",
        }
        for key, output_key in file_keys.items():
            data[key] = self._safe_get_output(output_key, sample_idx)

        data["truvari_sv_consistency_report"] = self._safe_get_output(
            "humanwgs_family.truvari_sv_consistency_report_txt", -1
        )
        data["truvari_small_variant_consistency_report"] = self._safe_get_output(
            "humanwgs_family.truvari_small_variant_consistency_report_txt", -1
        )

        path_keys = list(file_keys.keys()) + [
            "truvari_sv_consistency_report",
            "truvari_small_variant_consistency_report",
        ]
        for key in path_keys:
            if data[key]:
                data[key] = self._rewrite_path(data[key])

        return data

    def _extract_ccs_stats(self, ccs_stats_files: list[str]) -> dict[str, Any]:
        """Extract CCS statistics from JSON report files."""
        if not ccs_stats_files:
            return {}

        combined_stats = {
            "zmw_input": 0,
            "zmw_passed": 0,
            "zmw_failed": 0,
            "yield_percent": 0.0,
            "mean_hifi_passes": 0.0,
            "mean_hifi_read_length": 0,
        }

        total_files = 0
        for ccs_file in ccs_stats_files:
            ccs_path = self.pipeline_dir / ccs_file
            if not ccs_path.exists():
                self.logger.warning(f"CCS stats file not found: {ccs_path}")
                continue

            try:
                with open(ccs_path) as f:
                    ccs_data = json.load(f)

                # Extract key metrics from attributes
                attributes = ccs_data.get("attributes", [])
                stats = {attr["id"]: attr["value"] for attr in attributes}

                combined_stats["zmw_input"] += stats.get("ccs_processing.zmw_input", 0)
                combined_stats["zmw_passed"] += stats.get("ccs_processing.zmw_passed_yield", 0)
                combined_stats["zmw_failed"] += stats.get("ccs_processing.zmw_filtered_yield", 0)

                if "ccs_processing.mean_npasses_q20" in stats:
                    combined_stats["mean_hifi_passes"] += stats["ccs_processing.mean_npasses_q20"]
                if "ccs_processing.mean_ccs_readlength_q20" in stats:
                    combined_stats["mean_hifi_read_length"] += stats["ccs_processing.mean_ccs_readlength_q20"]

                total_files += 1

            except Exception as e:
                self.logger.warning(f"Error reading CCS stats file {ccs_path}: {e}")

        if total_files > 0:
            combined_stats["mean_hifi_passes"] /= total_files
            combined_stats["mean_hifi_read_length"] = int(combined_stats["mean_hifi_read_length"] / total_files)

        if combined_stats["zmw_input"] > 0:
            combined_stats["yield_percent"] = round(
                (combined_stats["zmw_passed"] / combined_stats["zmw_input"]) * 100, 2
            )

        combined_stats["yield_class"] = self._get_quality_class(combined_stats["yield_percent"], "yield_percent")
        combined_stats["passes_class"] = self._get_quality_class(combined_stats["mean_hifi_passes"], "hifi_passes")
        combined_stats["length_class"] = self._get_quality_class(combined_stats["mean_hifi_read_length"], "read_length")

        return combined_stats

    def _calculate_parent_filtering_stats(self, sample_data: dict[str, Any]) -> dict[str, Any]:
        """Calculate statistics about parent variant filtering."""
        sample_id = sample_data.get("sample_id", "")

        original_sv_count = self._get_truvari_variant_count(sample_data.get("truvari_sv_consistency_report"), sample_id)
        original_small_count = self._get_truvari_variant_count(
            sample_data.get("truvari_small_variant_consistency_report"), sample_id
        )

        remaining_sv_count = BcftoolsHelper.count_variants(sample_data.get("parent_filtered_sv_vcf"))
        remaining_small_count = BcftoolsHelper.count_variants(sample_data.get("parent_filtered_small_variant_vcf"))

        return {
            "parent_sv_filtered": max(0, original_sv_count - remaining_sv_count),
            "parent_small_variants_filtered": max(0, original_small_count - remaining_small_count),
        }

    def _get_truvari_variant_count(self, report_file: str, sample_id: str) -> int:
        """Extract variant count for a sample from truvari consistency report txt file."""
        if not file_exists(report_file):
            return 0

        try:
            with open(report_file) as f:
                in_file_section = False
                for line in f:
                    if line.startswith("#File\tNumCalls"):
                        in_file_section = True
                        continue

                    if in_file_section and line.startswith("#"):
                        break

                    if in_file_section and sample_id in line and ".vcf.gz" in line:
                        parts = line.strip().split("\t")
                        if len(parts) >= 2:
                            try:
                                return int(parts[-1])
                            except ValueError:
                                continue
        except Exception as e:
            self.logger.warning(f"Error reading truvari report {report_file}: {e}")

        return 0

    def _load_difficult_mapping_regions(self, bed_file: str) -> dict:
        """Load a BED file of difficult-mapping regions into per-chrom sorted interval arrays.

        Uses merge_overlapping_regions to merge intervals, then builds per-chrom
        (starts, ends) arrays for fast bisect point-in-interval lookup.

        Returns:
            Dict mapping chrom -> (starts_list, ends_list).  Empty dict if unavailable.
        """
        if self._difficult_mapping_intervals is not None:
            return self._difficult_mapping_intervals

        import bisect
        import gzip

        if not file_exists(bed_file):
            self.logger.warning(
                f"Difficult mapping BED not found: {bed_file!r} "
                f"(resolved from cwd={os.getcwd()!r}). "
                "Difficult-mapping annotation will be DISABLED (all variants will appear as not difficult-mapping). "
                "Download the file with: ./download_giab_segdup.sh"
            )
            return {}

        raw_regions: list[tuple[str, int, int]] = []
        opener = gzip.open if bed_file.endswith(".gz") else open
        try:
            with opener(bed_file, "rt") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split("\t", 3)
                    if len(parts) < 3:
                        continue
                    raw_regions.append((parts[0], int(parts[1]), int(parts[2])))
        except Exception as e:
            self.logger.warning(f"Error loading difficult mapping regions from {bed_file}: {e}")
            return {}

        merged = merge_overlapping_regions(raw_regions)

        result: dict[str, tuple[list[int], list[int]]] = {}
        for chrom, start, end in merged:
            if chrom not in result:
                result[chrom] = ([], [])
            result[chrom][0].append(start)
            result[chrom][1].append(end)
        self.logger.info(
            f"Loaded difficult mapping regions from {bed_file!r}: "
            f"{len(raw_regions)} raw intervals -> {sum(len(v[0]) for v in result.values())} merged intervals across {len(result)} chromosomes"
        )
        self._difficult_mapping_intervals = result
        return result

    def _is_difficult_mapping(self, chrom: str, pos: int, intervals: dict) -> bool:
        """Return True if pos (1-based) overlaps any difficult-mapping interval for chrom."""
        import bisect

        region = intervals.get(chrom)
        if region is None:
            alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
            region = intervals.get(alt)
        if not region:
            return False
        starts, ends = region
        idx = bisect.bisect_right(starts, pos) - 1
        return idx >= 0 and ends[idx] >= pos

    def _load_parent_genotypes(self, vcf_path: str) -> dict:
        """Build a lookup dict of parent genotypes from INFO fields of a parent-annotated VCF.

        The VCF is expected to have INFO/parent_GT, INFO/parent_AD, INFO/parent_AC fields
        (annotated by the pipeline from the parent sample's genotype), plus INFO/COUNT
        (number of family/cohort samples carrying the variant).
        Returns dict keyed by (CHROM, POS, REF, ALT).
        """
        if not file_exists(vcf_path):
            return {}
        try:
            import subprocess as _sp
            result = _sp.run(
                ["bcftools", "query", "-f",
                 "%CHROM\t%POS\t%REF\t%ALT\t%INFO/parent_GT\t%INFO/parent_AD\t%INFO/parent_AC\t%INFO/COUNT\n",
                 vcf_path],
                capture_output=True, text=True, timeout=120,
            )
            genotypes = {}
            for line in result.stdout.splitlines():
                parts = line.strip().split("\t")
                if len(parts) < 4:
                    continue
                chrom, pos, ref, alt = parts[0], parts[1], parts[2], parts[3]
                gt = parts[4] if len(parts) > 4 else ""
                ad = parts[5] if len(parts) > 5 else ""
                ac = parts[6] if len(parts) > 6 else ""
                count = parts[7] if len(parts) > 7 else ""
                # bcftools emits "." for missing INFO fields
                genotypes[(chrom, pos, ref, alt)] = {
                    "parent_GT": gt if gt != "." else "",
                    "parent_AD": ad if ad != "." else "",
                    "parent_AC": ac if ac != "." else "",
                    # Other family/cohort samples carrying the variant (COUNT excludes self).
                    "family_other_count": self._count_to_other(count),
                }
            return genotypes
        except Exception as e:
            self.logger.warning(f"Could not load parent genotypes from {vcf_path}: {e}")
            return {}

    @staticmethod
    def _count_to_other(count_str: str) -> Optional[int]:
        """Convert an INFO/COUNT string (samples in family with the variant, incl. self)
        into the number of OTHER samples carrying it. Returns None if unparseable."""
        try:
            c = int(count_str)
        except (TypeError, ValueError):
            return None
        return max(c - 1, 0)

    def _load_sv_family_counts(self, vcf_path: str) -> dict:
        """Build a lookup of family recurrence for SVs from a parent-filtered SV VCF.

        SV INFO/COUNT can undercount large SVs when truvari cannot match them across all
        samples, so take max(COUNT, len(homalt)+len(hetalt)) as the effective family count.
        Returns dict keyed by (CHROM-without-chr-prefix, POS) -> number of other samples.
        """
        if not file_exists(vcf_path):
            return {}
        try:
            import subprocess as _sp
            result = _sp.run(
                ["bcftools", "query", "-f",
                 "%CHROM\t%POS\t%INFO/COUNT\t%INFO/homalt\t%INFO/hetalt\n",
                 vcf_path],
                capture_output=True, text=True, timeout=120,
            )
            counts = {}
            for line in result.stdout.splitlines():
                parts = line.strip().split("\t")
                if len(parts) < 2:
                    continue
                chrom, pos = parts[0], parts[1]
                count = parts[2] if len(parts) > 2 else ""
                homalt = parts[3] if len(parts) > 3 else ""
                hetalt = parts[4] if len(parts) > 4 else ""

                def _carrier_len(val: str) -> int:
                    return len(val.split(",")) if val and val != "." else 0

                alt_count = _carrier_len(homalt) + _carrier_len(hetalt)
                try:
                    c = int(count)
                except (TypeError, ValueError):
                    c = 0
                effective = max(c, alt_count)
                key = (chrom[3:] if chrom.startswith("chr") else chrom, pos)
                counts[key] = max(effective - 1, 0) if effective else None
            return counts
        except Exception as e:
            self.logger.warning(f"Could not load SV family counts from {vcf_path}: {e}")
            return {}

    def _parse_small_variants(
        self, variant_file: str, max_variants: int = None, mosdepth_bed: str = "",
        difficult_mapping_intervals: Optional[dict] = None,
        parent_genotypes: Optional[dict] = None,
    ) -> list[dict[str, Any]]:
        """Parse small variants from TSV file.

        Args:
            variant_file: Path to variants TSV file
            max_variants: Maximum number of variants to parse
            mosdepth_bed: Path to mosdepth bed file for depth fallback

        Returns:
            List of variant dictionaries
        """
        if not file_exists(variant_file):
            self.logger.warning(f"Small variants file not found: {variant_file}")
            return []

        if max_variants is None:
            max_variants = MAX_SMALL_VARIANTS

        variants = []
        try:
            with open(variant_file) as f:
                reader = csv.DictReader(f, delimiter="\t")
                for i, row in enumerate(reader):
                    if i >= max_variants:
                        break

                    sift = row.get("SIFT", "")
                    polyphen = row.get("PolyPhen", "")

                    if (sift and sift.startswith("tolerated(")) or (polyphen and polyphen.startswith("benign(")):
                        continue

                    format_field = row.get("FORMAT", "")
                    sample_field = row.get("sample", "")
                    chrom = row.get("CHROM", "")
                    pos = row.get("POS", "")
                    ref = row.get("REF", "")
                    alt = row.get("ALT", "")

                    genotype, depth, vaf, gq = self._parse_variant_format(
                        format_field, sample_field, chrom, pos, ref, alt, mosdepth_bed
                    )

                    difficult_mapping = (
                        self._is_difficult_mapping(chrom, int(pos), difficult_mapping_intervals)
                        if difficult_mapping_intervals is not None
                        else None
                    )
                    variant = {
                        "CHROM": chrom,
                        "POS": pos,
                        "REF": ref,
                        "ALT": alt,
                        "genotype": genotype,
                        "depth": depth,
                        "vaf": vaf,
                        "gq": gq,
                        "Consequence": row.get("Consequence", ""),
                        "IMPACT": row.get("IMPACT", ""),
                        "SYMBOL": row.get("SYMBOL", ""),
                        "Gene": row.get("Gene", ""),
                        "Amino_acids": row.get("Amino_acids", ""),
                        "Existing_variation": row.get("Existing_variation", ""),
                        "gnomADg_AF": row.get("gnomADg_AF", ""),
                        "biotype": row.get("BIOTYPE", ""),
                        "difficult_mapping": difficult_mapping,
                        "SIFT": row.get("SIFT", ""),
                        "PolyPhen": row.get("PolyPhen", ""),
                        "VARIANT_CLASS": row.get("VARIANT_CLASS", ""),
                    }
                    if parent_genotypes is not None:
                        pg = parent_genotypes.get((chrom, pos, ref, alt), {})
                        variant["parent_GT"] = pg.get("parent_GT", "")
                        variant["parent_AD"] = pg.get("parent_AD", "")
                        variant["parent_AC"] = pg.get("parent_AC", "")
                        variant["family_other_count"] = pg.get("family_other_count")
                    else:
                        variant["parent_GT"] = ""
                        variant["parent_AD"] = ""
                        variant["parent_AC"] = ""
                        variant["family_other_count"] = None
                    variants.append(variant)
        except Exception as e:
            self.logger.error(f"Error parsing small variants file {variant_file}: {e}")

        return variants

    def _parse_structural_variants(
        self, variant_file: str, max_variants: int = None, sample_idx: int = 0, mosdepth_bed: str = ""
    ) -> list[dict[str, Any]]:
        """Parse structural variants from TSV file.

        Args:
            variant_file: Path to structural variants TSV file
            max_variants: Maximum number of variants to parse
            sample_idx: Sample index for identifying sample column
            mosdepth_bed: Path to mosdepth bed file for depth fallback

        Returns:
            List of variant dictionaries
        """
        if not file_exists(variant_file):
            self.logger.warning(f"Structural variants file not found: {variant_file}")
            return []

        if max_variants is None:
            max_variants = MAX_STRUCTURAL_VARIANTS

        variants = []
        try:
            with open(variant_file) as f:
                reader = csv.DictReader(f, delimiter="\t")
                for i, row in enumerate(reader):
                    if i >= max_variants:
                        break

                    format_field = row.get("FORMAT", "")
                    sample_id = self.samples[sample_idx]["sample_id"] if sample_idx < len(self.samples) else ""
                    sample_values = row.get(sample_id, "")

                    # Extract variant location for mosdepth fallback
                    chrom = row.get("SV_chrom", "")
                    pos = row.get("SV_start", "")
                    ref = row.get("REF", "")
                    alt = row.get("ALT", "")

                    genotype, depth, vaf, _gq = self._parse_variant_format(
                        format_field, sample_values, chrom, pos, ref, alt, mosdepth_bed
                    )

                    variant = {
                        "AnnotSV_ID": row.get("AnnotSV_ID", ""),
                        "SV_chrom": chrom,
                        "SV_start": pos,
                        "SV_length": row.get("SV_length", ""),
                        "SV_type": row.get("SV_type", ""),
                        "REF": ref if len(ref) < 100000 else f"{len(ref)}bp omitted (see VCF)",
                        "ALT": alt if len(alt) < 100000 else f"{len(alt)}bp omitted (see VCF)",
                        "depth": depth,
                        "genotype": genotype,
                        "vaf": vaf,
                        "Gene_name": row.get("Gene_name", ""),
                        "Overlapped_CDS_length": row.get("Overlapped_CDS_length", ""),
                        "Overlapped_CDS_percent": row.get("Overlapped_CDS_percent", ""),
                        "Frameshift": row.get("Frameshift", ""),
                        "GenCC_classification": row.get("GenCC_classification", ""),
                        "GenCC_disease": row.get("GenCC_disease", ""),
                        "ACMG_class": row.get("ACMG_class", ""),
                        "AnnotSV_ranking_score": row.get("AnnotSV_ranking_score", ""),
                        "OMIM_phenotype": row.get("OMIM_phenotype", ""),
                        "LOEUF_bin": row.get("LOEUF_bin", ""),
                    }
                    variants.append(variant)
        except Exception as e:
            self.logger.error(f"Error parsing structural variants file {variant_file}: {e}")

        return variants

    def _parse_ccg_ranked_variants(self, ccg_file: str, sample_idx: int = 0) -> dict[str, list[dict[str, Any]]]:
        """Parse CCG ranked structural variants TSV and group by AnnotSV_ID."""
        if not file_exists(ccg_file):
            self.logger.warning(f"CCG ranked variants file not found: {ccg_file}")
            return {}

        ccg_variants = {}
        try:
            with open(ccg_file) as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    annotsv_id = row.get("AnnotSV_ID", "")
                    if annotsv_id:
                        if annotsv_id not in ccg_variants:
                            ccg_variants[annotsv_id] = []

                        format_field = row.get("FORMAT", "")
                        sample_id = self.samples[sample_idx]["sample_id"] if sample_idx < len(self.samples) else ""
                        sample_values = row.get(sample_id, "")
                        genotype, depth, vaf, _gq = self._parse_variant_format(format_field, sample_values)

                        ccg_detail = {
                            "AnnotSV_type": row.get("AnnotSV_type", ""),
                            "Gene_name": row.get("Gene_name", ""),
                            "Overlapped_CDS_length": row.get("Overlapped_CDS_length", ""),
                            "Location": row.get("Location", ""),
                            "genotype": genotype,
                            "depth": depth,
                            "vaf": vaf,
                            "Intersected_gene": row.get("Intersected_gene", ""),
                            "Frameshift": row.get("Frameshift", ""),
                            "Exon_count": row.get("Exon_count", ""),
                            "GenCC_disease": row.get("GenCC_disease", ""),
                            "GenCC_classification": row.get("GenCC_classification", ""),
                            "OMIM_phenotype": row.get("OMIM_phenotype", ""),
                        }
                        ccg_variants[annotsv_id].append(ccg_detail)
        except Exception as e:
            self.logger.error(f"Error parsing CCG ranked variants file {ccg_file}: {e}")

        return ccg_variants

    def _query_mosdepth_region(self, chrom: str, pos: int, ref: str, alt: str, mosdepth_bed: str) -> Optional[float]:
        """Query mosdepth bed file for average depth in variant region using tabix.

        Args:
            chrom: Chromosome
            pos: Position (1-based)
            ref: Reference allele
            alt: Alternate allele
            mosdepth_bed: Path to mosdepth bed file (must be bgzipped and indexed)

        Returns:
            Average depth for the region, or None if unavailable
        """
        if not mosdepth_bed or not file_exists(mosdepth_bed):
            return None

        # Calculate variant length - for deletions use ref length, for insertions treat as single position
        var_len = len(ref) if len(ref) > len(alt) else 1

        # Query the variant region (1-based coordinates for tabix)
        # For single position variants, query that position
        # For longer variants, query the span of the variant
        start_pos = pos
        end_pos = pos + var_len - 1 if var_len > 1 else pos

        try:
            import subprocess

            # Use tabix to query the region, assume "chr" naming (wrong if ref update)
            cmd = ["tabix", mosdepth_bed, f"chr{chrom}:{start_pos}-{end_pos}"]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=5)

            if result.returncode != 0:
                self.logger.debug(f"tabix query failed for chr{chrom}:{start_pos}-{end_pos}")
                return None

            if not result.stdout.strip():
                self.logger.debug(f"No depth data found for chr{chrom}:{start_pos}-{end_pos}")
                return None

            # Parse the BED output and calculate average depth
            # Format: chrom start end depth
            depths = []
            for line in result.stdout.strip().split("\n"):
                fields = line.split("\t")
                if len(fields) >= 4:
                    try:
                        depth_val = float(fields[3])
                        depths.append(depth_val)
                    except ValueError:
                        continue

            if depths:
                avg_depth = sum(depths) / len(depths)
                return round(avg_depth, 2)

        except (subprocess.TimeoutExpired, FileNotFoundError) as e:
            self.logger.debug(f"Error querying mosdepth: {e}")
        except Exception as e:
            self.logger.debug(f"Unexpected error querying mosdepth: {e}")

        return None

    def _parse_variant_format(
        self,
        format_field: str,
        sample_field: str,
        chrom: str = "",
        pos: str = "",
        ref: str = "",
        alt: str = "",
        mosdepth_bed: str = "",
    ) -> tuple:
        """Parse FORMAT and sample fields to extract genotype, depth, and VAF.

        Args:
            format_field: VCF FORMAT field
            sample_field: Sample-specific values
            chrom: Chromosome (for mosdepth fallback)
            pos: Position (for mosdepth fallback)
            ref: Reference allele (for mosdepth fallback)
            alt: Alternate allele (for mosdepth fallback)
            mosdepth_bed: Path to mosdepth bed file (for depth fallback)

        Returns:
            Tuple of (genotype, depth, vaf, gq)
        """
        genotype = "N/A"
        depth = "N/A"
        vaf = "N/A"
        gq = "N/A"

        if not format_field or not sample_field:
            return genotype, depth, vaf

        try:
            format_keys = format_field.split(":")
            sample_values = sample_field.split(":")

            if len(format_keys) == len(sample_values):
                field_map = dict(zip(format_keys, sample_values))
                genotype = field_map.get("GT", "N/A")
                gq_raw = field_map.get("GQ", "")
                if gq_raw and gq_raw != ".":
                    try:
                        gq = int(gq_raw)
                    except ValueError:
                        pass

                ad_field = field_map.get("AD", "")
                dp_field = field_map.get("DP", "")

                # Try to calculate depth and VAF from AD and DP fields
                if ad_field:
                    try:
                        ad_values = ad_field.split(",")

                        if len(ad_values) >= 2:
                            # Calculate alt depth from all alternate alleles (should have split sites, but...)
                            alt_depth = sum(int(val) for val in ad_values[1:] if val.isdigit())

                            # Calculate total depth from AD values (handles missing ref with '.')
                            total_ad_depth = sum(int(val) for val in ad_values if val.isdigit())

                            dp_value = int(dp_field) if dp_field and dp_field.isdigit() else 0

                            # Determine which depth value to use as denominator
                            denominator = 0

                            # Default case: If DP >= sum(AD), use DP (VCF spec compliant)
                            if dp_value >= total_ad_depth and dp_value > 0:
                                denominator = dp_value
                            # Special case: sum(AD) > DP (VCF spec violation)
                            elif total_ad_depth > dp_value and total_ad_depth > 0:
                                if dp_value > 0:
                                    self.logger.warning(
                                        f"VCF spec violation at {chrom}:{pos}: sum(AD)={total_ad_depth} > DP={dp_value}. "
                                        f"Using sum(AD) as denominator for VAF calculation."
                                    )
                                denominator = total_ad_depth
                            # Edge case: MNP with missing ref AD and DP=0
                            elif total_ad_depth == 0 and dp_value == 0:
                                ref_ad_missing = ad_values[0] == "."
                                is_mnp = ref and len(ref) > 1

                                if is_mnp and ref_ad_missing:
                                    # For MNPs with missing ref AD, depth and VAF are unreliable
                                    self.logger.warning(
                                        f"MNP at {chrom}:{pos} has missing reference AD (likely from GLnexus joint calling). "
                                        f"Depth and VAF set to N/A."
                                    )

                            # Calculate depth and VAF if we have a valid denominator
                            if denominator > 0:
                                depth = str(denominator)
                                vaf = round(alt_depth / denominator, 3)

                    except (ValueError, ZeroDivisionError) as e:
                        self.logger.debug(f"Error calculating VAF: {e}")
                        vaf = "N/A"

                # If no AD field but DP is available, use DP for depth only
                if depth == "N/A" and dp_field and dp_field.isdigit():
                    depth = dp_field

                # Fallback to mosdepth if DP and AD are both unavailable
                if depth == "N/A" and mosdepth_bed and chrom and pos:
                    try:
                        pos_int = int(pos)
                        mosdepth_depth = self._query_mosdepth_region(chrom, pos_int, ref, alt, mosdepth_bed)
                        if mosdepth_depth is not None:
                            depth = mosdepth_depth
                            self.logger.debug(f"Using mosdepth fallback for {chrom}:{pos}: depth={depth}")
                    except ValueError:
                        self.logger.debug(f"Invalid position for mosdepth query: {pos}")

        except Exception as e:
            self.logger.debug(f"Error parsing variant format: {e}")

        return genotype, depth, vaf, gq

    def _calculate_variant_length_and_type(self, ref: str, alt: str, info: str) -> tuple:
        """Calculate variant length and type from REF/ALT or INFO fields.

        For complex breakends and structural variants without SVLEN in INFO,
        returns None for length rather than calculating from alt/ref lengths.
        """
        info_dict = {}
        for info_item in info.split(";"):
            if "=" in info_item:
                key, value = info_item.split("=", 1)
                info_dict[key] = value

        var_type = info_dict.get("SVTYPE", "")

        length = None
        if "SVLEN" in info_dict:
            try:
                length = abs(int(info_dict["SVLEN"]))
            except ValueError:
                length = None

        # If we have SVTYPE but no SVLEN, don't calculate from alt/ref for complex variants
        if var_type:
            # For structural variants with SVTYPE, only use SVLEN
            # Don't fallback to alt/ref length for complex breakends
            return length, var_type

        # For simple variants without SVTYPE, calculate from REF/ALT
        ref_len = len(ref)
        alt_len = len(alt)

        if ref_len == alt_len == 1:
            var_type = "SNV"
            length = 1
        elif ref_len > alt_len:
            var_type = "DEL"
            length = ref_len - alt_len
        elif alt_len > ref_len:
            var_type = "INS"
            length = alt_len - ref_len
        else:
            var_type = "COMPLEX"
            length = None  # Complex variants without SVLEN have unknown length

        return length, var_type

    def _create_report_directories(self, sample_report_dir: Path) -> None:
        """Create complete report directory structure."""
        directories = [
            "resources/plots",
            "data/cnv",
            "data/cpg",
            "data/depth",
            "data/edit_qc",
            "data/offtarget",
            "data/variant/small_variant",
            "data/variant/sv",
        ]

        for dir_path in directories:
            (sample_report_dir / dir_path).mkdir(parents=True, exist_ok=True)

    def _copy_file_to_report(self, source_path: str, sample_report_dir: Path, relative_dest: str) -> str:
        """Copy a file to the report directory and return relative path."""
        if not file_exists(source_path):
            self.logger.warning(f"File not found: {source_path}")
            return ""

        dest_path = sample_report_dir / relative_dest
        dest_path.parent.mkdir(parents=True, exist_ok=True)

        try:
            shutil.copy2(source_path, dest_path)
            return relative_dest
        except Exception as e:
            self.logger.warning(f"Error copying {source_path}: {e}")
            return ""

    def _find_parent_sample_id(self, sample_data: dict[str, Any]) -> Optional[str]:
        """Find appropriate parent sample ID, preferring same-sex parent."""
        father_id = sample_data.get("father_id")
        mother_id = sample_data.get("mother_id")
        sample_sex = sample_data.get("sex", "").upper()

        # If no parents, return None
        if not father_id and not mother_id:
            return None

        # If only one parent, use that
        if father_id and not mother_id:
            return father_id
        if mother_id and not father_id:
            return mother_id

        # If both parents exist, prefer same sex
        if sample_sex == "MALE" and father_id:
            return father_id
        if sample_sex == "FEMALE" and mother_id:
            return mother_id

        # Default to father if sex unknown or doesn't match
        return father_id

    def _find_parent_sample_index(self, parent_sample_id: str) -> Optional[int]:
        """Return the 0-based index of parent_sample_id in self.samples, or None."""
        for idx, sample in enumerate(self.samples):
            if sample["sample_id"] == parent_sample_id:
                return idx
        return None

    def _should_show_parent_warning(self, sample_data: dict[str, Any]) -> bool:
        """Determine if parent quality warning should be shown.

        Warning is shown when:
        - No parent sample is specified, OR
        - Parent sample has mean depth < 20x
        """
        parent_sample_id = self._find_parent_sample_id(sample_data)

        # No parent specified
        if not parent_sample_id:
            return True

        # Find parent sample index and check depth
        for idx, sample in enumerate(self.samples):
            if sample["sample_id"] == parent_sample_id:
                parent_depth = self._safe_get_output("humanwgs_family.stat_depth_mean", idx)
                if parent_depth:
                    try:
                        depth_value = float(parent_depth)
                        if depth_value < 20.0:
                            return True
                    except (ValueError, TypeError):
                        return True
                break

        return False

    def _get_parent_cnv_bedgraph(self, sample_data: dict[str, Any]) -> Optional[str]:
        """Get parent CNV bedgraph file path using parent sample matching."""
        parent_sample_id = self._find_parent_sample_id(sample_data)

        if not parent_sample_id:
            return None

        # Find parent sample index
        for idx, sample in enumerate(self.samples):
            if sample["sample_id"] == parent_sample_id:
                parent_cnv = self._safe_get_output("humanwgs_family.sv_copynum_bedgraph", idx)
                if parent_cnv:
                    return self._rewrite_path(parent_cnv)
                break

        return None

    def _get_edit_site_locations(self, sample_data: dict[str, Any]) -> list[dict[str, Any]]:
        """Extract edit site genomic locations from expected_edit JSON file.

        Returns:
            List of edit site dictionaries with chrom, start, end, edit_id fields
        """
        expect_edit_file = sample_data.get("expect_edit")
        if not expect_edit_file:
            return []

        expect_edit_path = self.pipeline_dir / expect_edit_file
        if not expect_edit_path.exists():
            return []

        try:
            with open(expect_edit_path) as f:
                expect_edit_data = json.load(f)

            edits = expect_edit_data.get("edits", [])
            if not edits:
                return []

            edit_sites = []
            for edit in edits:
                target = edit.get("target", {})
                chrom = target.get("chr")
                start = target.get("start")
                end = target.get("end")

                if chrom and start is not None and end is not None:
                    edit_sites.append(
                        {"chrom": chrom, "start": int(start), "end": int(end), "edit_id": edit.get("id", "edit")}
                    )

            return edit_sites

        except Exception as e:
            self.logger.warning(f"Failed to extract edit site locations: {e}")
            return []

    @staticmethod
    def _build_igv_sample_data(sample_data: dict[str, Any]) -> dict[str, Any]:
        """Build IGV sample data from report sample data.

        Extracts and maps IGV-required data from sample_data dictionary.

        Args:
            sample_data: Sample data dictionary from report generation

        Returns:
            Dictionary with IGV-required data keys
        """
        return {
            "small_variant_vcf": sample_data.get("parent_filtered_small_variant_vcf"),
            "sv_vcf": sample_data.get("parent_filtered_sv_vcf"),
            "depth_bed": sample_data.get("mosdepth_region_bed"),
            "cnv_bedgraph": sample_data.get("cnv_bedgraph"),
            "parent_cnv_bedgraph": sample_data.get("parent_cnv_bedgraph"),
            "small_variants": sample_data.get("small_variants"),
            "structural_variants": sample_data.get("structural_variants"),
            "cnv_calls": sample_data.get("cnv_calls"),
            "offtarget_sites": sample_data.get("offtarget_sites"),
            "offtarget_sites_bed": sample_data.get("offtarget_sites_bed"),
            "edit_sites": sample_data.get("edit_sites"),
        }

    def _build_igv_context(self, igv_data: dict[str, Any]) -> dict[str, Any]:
        """Build IGV template context from prepared IGV data.

        Args:
            igv_data: IGV data dictionary from _prepare_igv_tracks()

        Returns:
            Dictionary with IGV context for template rendering
        """
        from .config import IGV_JS_CDN

        return {
            "igv_tracks": igv_data.get("tracks", []),
            "igv_regions": igv_data.get("regions", []),
            "igv_roi": igv_data.get("roi", []),
            "has_igv": igv_data.get("has_tracks", False),
            "igv_js_cdn": IGV_JS_CDN,
        }

    def _prepare_igv_tracks(
        self, sample_data: dict[str, Any], sample_report_dir: Path, exclude_tracks: list[str] = None
    ) -> dict[str, Any]:
        """
        Generate and embed IGV tracks for sample.

        Results are cached per sample_report_dir — the expensive track building
        (multi-resolution depth BED, VCF filtering) runs once and is reused by
        all report generators for the same sample.

        Args:
            sample_data: Sample data dict
            sample_report_dir: Report directory
            exclude_tracks: List of track types to exclude (e.g., ['small_variants'])

        Returns:
            Dict with 'tracks' (igv.js track configurations) and 'regions' (notable regions)
        """
        cache_key = str(sample_report_dir)
        if cache_key in self._igv_cache:
            self.logger.info("Using cached IGV track data")
            return self._igv_cache[cache_key]

        from .igv_builder import IGVTrackBuilder, build_notable_regions_bed

        if exclude_tracks is None:
            exclude_tracks = []

        try:
            parent_cnv = self._get_parent_cnv_bedgraph(sample_data)
            if parent_cnv:
                sample_data["parent_cnv_bedgraph"] = parent_cnv

            edit_sites = self._get_edit_site_locations(sample_data)
            if edit_sites:
                sample_data["edit_sites"] = edit_sites

            temp_dir = sample_report_dir / "temp_igv"
            temp_dir.mkdir(parents=True, exist_ok=True)
            notable_regions_bed = temp_dir / "notable_regions.bed"

            build_notable_regions_bed(sample_data, notable_regions_bed, logger=self.logger)

            igv_sample_data = self._build_igv_sample_data(sample_data)

            builder = IGVTrackBuilder(igv_sample_data, sample_report_dir, self.logger)
            track_data = builder.generate_tracks(notable_regions_bed)

            tracks = []

            if "small_variant_vcf" in track_data and "small_variants" not in exclude_tracks:
                tracks.append(
                    {
                        "name": "Small Variants",
                        "type": "variant",
                        "format": "vcf",
                        "url": track_data["small_variant_vcf"],
                        "displayMode": "EXPANDED",
                    }
                )

            if "sv_vcf" in track_data and "structural_variants" not in exclude_tracks:
                tracks.append(
                    {
                        "name": "Structural Variants",
                        "type": "variant",
                        "format": "vcf",
                        "url": track_data["sv_vcf"],
                        "colorBy": "SVTYPE",
                        "displayMode": "EXPANDED",
                    }
                )

            if "depth_bed" in track_data:
                tracks.append(
                    {
                        "name": "Read Depth",
                        "type": "wig",
                        "format": "bedgraph",
                        "url": track_data["depth_bed"],
                        "color": "rgb(0,0,150)",
                        "min": 0,
                        "max": 100,
                    }
                )

            if "cnv_bedgraph" in track_data:
                tracks.append(
                    {
                        "name": "Copy Number (Sample)",
                        "type": "wig",
                        "format": "bedgraph",
                        "url": track_data["cnv_bedgraph"],
                        "graphType": "bar",
                        "color": "__COLOR_FUNCTION__",
                        "height": 25,
                        "min": 0,
                        "max": 4,
                    }
                )

            if "parent_cnv_bedgraph" in track_data:
                tracks.append(
                    {
                        "name": "Copy Number (Parent)",
                        "type": "wig",
                        "format": "bedgraph",
                        "url": track_data["parent_cnv_bedgraph"],
                        "graphType": "bar",
                        "color": "__COLOR_FUNCTION_DARK__",  # Placeholder for JS function
                        "height": 25,
                        "min": 0,
                        "max": 4,
                    }
                )

            if "offtarget_sites_bed" in track_data:
                tracks.append(
                    {
                        "name": "Off-Target Guide Sites",
                        "type": "annotation",
                        "format": "bed",
                        "url": track_data["offtarget_sites_bed"],
                        "color": "rgb(255,100,100)",
                        "height": 36,
                        "displayMode": "EXPANDED",
                    }
                )

            if "giab_segdup_bed" in track_data:
                tracks.append(
                    {
                        "name": "GIAB Segmental Duplications",
                        "type": "annotation",
                        "format": "bed",
                        "url": track_data["giab_segdup_bed"],
                        "color": "rgb(200,200,0)",
                        "height": 50,
                    }
                )

            if "lowmap_segdup_bed" in track_data:
                tracks.append(
                    {
                        "name": "Low Map + SegDup",
                        "type": "annotation",
                        "format": "bed",
                        "url": track_data["lowmap_segdup_bed"],
                        "color": "rgb(255,140,0)",
                        "height": 50,
                    }
                )

            all_regions = self._extract_notable_regions(sample_data, include_all=True)

            roi = []
            if notable_regions_bed.exists() and all_regions:
                roi_features = []
                with open(notable_regions_bed) as f:
                    for line in f:
                        parts = line.strip().split("\t")
                        if len(parts) >= 3:
                            bed_chrom = parts[0]
                            bed_start = int(parts[1])
                            bed_end = int(parts[2])

                            overlapping_labels = []
                            for region in all_regions:
                                if region["chrom"] == bed_chrom:
                                    if not (region["end"] < bed_start or region["start"] > bed_end):
                                        overlapping_labels.append(region.get("label", ""))

                            description = (
                                "; ".join(overlapping_labels)
                                if overlapping_labels
                                else f"{bed_chrom}:{bed_start}-{bed_end}"
                            )

                            roi_features.append(
                                {"chr": bed_chrom, "start": bed_start, "end": bed_end, "name": description}
                            )

                if roi_features:
                    roi.append(
                        {"name": "Notable Regions", "color": "rgba(255, 255, 0, 0.15)", "features": roi_features}
                    )

            regions = [r for r in all_regions if r.get("bookmark", False)]

            builder.cleanup()

            result = {
                "tracks": tracks,
                "regions": regions,
                "roi": roi,
                "has_tracks": len(tracks) > 0,
            }
            self._igv_cache[cache_key] = result
            return result

        except Exception as e:
            self.logger.error(f"Error preparing IGV tracks: {e}", exc_info=True)
            # Cleanup temp directory on error
            try:
                temp_dir = sample_report_dir / "temp_igv"
                if temp_dir.exists():
                    import shutil

                    shutil.rmtree(temp_dir)
            except:
                pass
            return {"tracks": [], "regions": [], "roi": roi if "roi" in locals() else [], "has_tracks": False}

    def _extract_notable_regions(self, sample_data: dict[str, Any], include_all: bool = False) -> list[dict[str, Any]]:
        """
        Extract notable regions with labels.

        Args:
            sample_data: Sample data dict
            include_all: If True, include all regions. If False, limit by category for bookmarks.

        Returns:
            List of region dicts with chrom, start, end, label, bookmark fields
        """
        from .config import IGV_CNV_PERCENT_THRESHOLD, IGV_CNV_SIZE_THRESHOLD

        regions = []

        small_variants = sample_data.get("small_variants", [])
        if not include_all:
            small_variants = [v for v in small_variants if v.get("IMPACT") == "HIGH"][:50]

        for variant in small_variants:
            chrom = variant["CHROM"]
            pos = int(variant["POS"])
            gene = variant.get("SYMBOL", variant.get("Gene", "Unknown"))
            impact = variant.get("IMPACT", "")
            is_high = impact == "HIGH"
            regions.append(
                {
                    "label": f"{impact} Impact SNV: {gene} ({chrom}:{pos})"
                    if impact
                    else f"SNV: {gene} ({chrom}:{pos})",
                    "chrom": chrom,
                    "start": max(0, pos - 100),
                    "end": pos + 100,
                    "category": "small_variant",
                    "bookmark": is_high,
                }
            )

        sv_list = sample_data.get("structural_variants", [])
        if not include_all:
            sv_list = sv_list[:50]

        for variant in sv_list:
            chrom = variant["SV_chrom"]
            start = int(variant["SV_start"])
            length = int(variant.get("SV_length", 1000))
            sv_type = variant.get("SV_type", "SV")
            gene = variant.get("Gene_name", "Unknown")
            regions.append(
                {
                    "label": f"{sv_type}: {gene} ({chrom}:{start})",
                    "chrom": chrom,
                    "start": max(0, start - 1000),
                    "end": start + length + 1000,
                    "category": "structural_variant",
                    "bookmark": True,
                }
            )

        for cnv in sample_data.get("cnv_calls", []):
            chrom = cnv["chrom"]
            start = int(cnv["start"])
            end = int(cnv["end"])
            size = end - start
            pct = float(cnv.get("pct_of_chrom", 0))
            cn = cnv.get("copy_number", "?")
            is_large = size >= IGV_CNV_SIZE_THRESHOLD or pct >= IGV_CNV_PERCENT_THRESHOLD

            if include_all or is_large:
                regions.append(
                    {
                        "label": f"CNV (CN={cn}): {chrom}:{start}-{end} ({size / 1e6:.1f}Mb)",
                        "chrom": chrom,
                        "start": max(0, start - 10000),
                        "end": end + 10000,
                        "category": "cnv",
                        "bookmark": is_large,
                    }
                )

        for edit in sample_data.get("edit_sites", []):
            regions.append(
                {
                    "label": f"Edit Site: {edit.get('edit_id', 'edit')} ({edit['chrom']}:{edit['start']})",
                    "chrom": edit["chrom"],
                    "start": max(0, edit["start"] - 1000),
                    "end": edit["end"] + 1000,
                    "category": "edit_site",
                    "bookmark": True,
                }
            )

        offtarget_list = sample_data.get("offtarget_sites", [])
        if not include_all:
            offtarget_list = offtarget_list[:20]

        for i, site in enumerate(offtarget_list):
            chrom = site["chrom"]
            start = int(site["start"])
            end = int(site["end"])
            regions.append(
                {
                    "label": f"Off-target Site {i + 1}: {chrom}:{start}-{end}",
                    "chrom": chrom,
                    "start": max(0, start - 100),
                    "end": end + 100,
                    "category": "offtarget_site",
                    "bookmark": True,
                }
            )

        for variant in sample_data.get("p53_pathway_variants", []):
            chrom = variant["chrom"]
            try:
                pos = int(variant["pos"])
            except (ValueError, TypeError):
                continue
            var_type = variant.get("type", "variant")
            regions.append(
                {
                    "label": f"P53 {var_type}: {chrom}:{pos}",
                    "chrom": chrom,
                    "start": max(0, pos - 500),
                    "end": pos + 500,
                    "category": "p53_variant",
                    "bookmark": True,
                }
            )

        return regions

    def _copy_plot_file(self, source_path: str, sample_report_dir: Path, plot_name: str) -> str:
        """Copy plot file to sample report directory and return relative path."""
        if not file_exists(source_path):
            self.logger.warning(f"Plot file not found: {source_path}")
            return ""

        plots_dir = sample_report_dir / "resources" / "plots"
        plots_dir.mkdir(parents=True, exist_ok=True)

        dest_path = plots_dir / f"{plot_name}.png"
        shutil.copy2(source_path, dest_path)

        return f"resources/plots/{plot_name}.png"

    def _plot_kk_outcome_lengths(
        self,
        outcome_list_path: str,
        intended_edit_length: Optional[int],
        output_path: Path,
    ) -> bool:
        """Parse knock-knock outcome_list.txt and plot % of reads vs length change,
        stacked by outcome category.  Returns True on success.
        """
        import collections

        _HDR_COLOR = "#2e7d32"  # mid-dark green for HDR
        _PALETTE = [
            "#1565c0", "#6a1b9a", "#e65100", "#ad1457",
            "#00695c", "#f9a825", "#37474f", "#558b2f",
        ]

        # Map read_name -> (length: int|None, category: str); dedup by first occurrence
        read_data: dict = {}
        try:
            with open(outcome_list_path) as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    parts = line.strip().split("\t")
                    if len(parts) < 2:
                        continue
                    read_name = parts[0]
                    if read_name in read_data:
                        continue
                    val = parts[1]
                    category = parts[4].strip() if len(parts) > 4 else "unknown"
                    length = None
                    if val != "None":
                        try:
                            length = int(val)
                        except ValueError:
                            pass
                    read_data[read_name] = (length, category)
        except Exception as e:
            self.logger.warning(f"Failed to parse outcome_list.txt: {e}")
            return False

        # Only plot reads with a non-None length
        plotable = [(length, cat) for length, cat in read_data.values() if length is not None]
        if not plotable:
            return False

        # Collect unique categories (sorted, HDR first for color assignment)
        all_cats = sorted({cat for _, cat in plotable})
        if "HDR" in all_cats:
            all_cats = ["HDR"] + [c for c in all_cats if c != "HDR"]

        palette_iter = iter(_PALETTE)
        cat_colors = {}
        for cat in all_cats:
            cat_colors[cat] = _HDR_COLOR if cat == "HDR" else next(palette_iter, "#888888")

        # Build per-(length, category) counts; total = reads with a length value
        counts: dict = collections.defaultdict(lambda: collections.defaultdict(int))
        for length, cat in plotable:
            counts[length][cat] += 1
        total = len(plotable)

        lengths = sorted(counts.keys())
        x_min = min(lengths) - 100
        x_max = max(lengths) + 100
        bar_width = max(2, (x_max - x_min) / 150)

        fig, ax = plt.subplots(figsize=(4, 2), dpi=150)

        bottoms = {l: 0.0 for l in lengths}
        legend_handles = []
        for cat in all_cats:
            heights = [counts[l].get(cat, 0) / total * 100 for l in lengths]
            if all(h == 0 for h in heights):
                continue
            bars = ax.bar(
                lengths, heights, width=bar_width,
                bottom=[bottoms[l] for l in lengths],
                color=cat_colors[cat], label=cat,
            )
            for l, h in zip(lengths, heights):
                bottoms[l] += h
            legend_handles.append(bars)

        ax.set_xlim(x_min, x_max)
        ax.set_ylim(0, 100)

        if intended_edit_length is not None:
            ax.axvline(
                intended_edit_length,
                color="#AAAAAA",
                linestyle="--",
                linewidth=1,
                zorder=0,
            )
            # Place label just above the top spine, in data x / axes y coordinates
            from matplotlib.transforms import blended_transform_factory
            trans = blended_transform_factory(ax.transData, ax.transAxes)
            ax.annotate(
                "intended edit",
                xy=(intended_edit_length, 1.0),
                xytext=(intended_edit_length, 1.02),
                xycoords=trans,
                textcoords=trans,
                ha="center",
                va="bottom",
                fontsize=6,
                color="#888888",
                annotation_clip=False,
            )

        ax.set_xlabel("Read length change from unedited (bp)", fontsize=7)
        ax.set_ylabel("% of reads", fontsize=7)
        ax.tick_params(labelsize=6)
        ax.legend(fontsize=5, loc="upper right", framealpha=0.7, borderpad=0.4,
                  handlelength=1, handleheight=0.8)

        fig.tight_layout()
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        return True

    def _extract_knock_knock_outcomes(
        self, sample_idx: int, sample_id: str, sample_report_dir: Path,
        intended_edit_length: Optional[int] = None,
    ) -> dict[str, Any]:
        """Extract knock-knock outcome tarballs and return data for template."""
        result: dict[str, Any] = {"all_lengths_path": None, "outcomes": []}

        # Generate our own lengths plot from outcome_list.txt if available
        outcome_list_txt = self._get_output("humanwgs_family.knock_knock_outcome_list_txt", sample_idx)
        if outcome_list_txt and file_exists(outcome_list_txt):
            plot_out = sample_report_dir / "resources" / "plots" / f"{sample_id}_kk_all_lengths.png"
            if self._plot_kk_outcome_lengths(outcome_list_txt, intended_edit_length, plot_out):
                result["all_lengths_path"] = f"resources/plots/{sample_id}_kk_all_lengths.png"

        # Fall back to pipeline-generated plot if we didn't produce our own
        if result["all_lengths_path"] is None:
            all_lengths_png = self._get_output("humanwgs_family.knock_knock_edit_lengths_png", sample_idx)
            if all_lengths_png and file_exists(all_lengths_png):
                result["all_lengths_path"] = self._copy_plot_file(
                    all_lengths_png, sample_report_dir, f"{sample_id}_kk_all_lengths"
                )

        kk_dir = sample_report_dir / "resources" / "knock_knock_outcomes"

        for output_key in (
            "humanwgs_family.knock_knock_outcome_png_tarball",
            "humanwgs_family.knock_knock_outcome_diagrams_html_tarball",
        ):
            tarball_path = self._get_output(output_key, sample_idx)
            if tarball_path and file_exists(tarball_path):
                if not extract_tarball_strip_prefix(tarball_path, kk_dir):
                    self.logger.warning(f"Failed to extract knock-knock tarball: {tarball_path}")

        if not kk_dir.exists():
            return result

        outcomes = []
        for cat_dir in sorted(kk_dir.iterdir()):
            if not cat_dir.is_dir():
                continue
            if not re.match(r"^category\d+$", cat_dir.name):
                continue

            # Derive display name from the diagrams.html title tag (most reliable source)
            html_file = cat_dir / "diagrams.html"
            display_name = cat_dir.name  # fallback
            if html_file.exists():
                try:
                    title_match = re.search(r"<title>(.*?)</title>", html_file.read_text(errors="replace"))
                    if title_match:
                        display_name = title_match.group(1)
                except Exception:
                    pass

            if display_name == "uninformative":
                continue

            rel_png = f"resources/knock_knock_outcomes/{cat_dir.name}/first_examples.png"
            rel_html = f"resources/knock_knock_outcomes/{cat_dir.name}/diagrams.html"
            if not (cat_dir / "first_examples.png").exists():
                rel_png = None
            if not html_file.exists():
                rel_html = None
            if rel_png or rel_html:
                outcomes.append({
                    "category": cat_dir.name,
                    "name": display_name,
                    "png_path": rel_png,
                    "html_path": rel_html,
                })

        result["outcomes"] = outcomes
        return result

    def _parse_loh_summary(self, sample_idx: int) -> Optional[dict[str, Any]]:
        """Parse loss-of-heterozygosity summary TSV for a sample."""
        loh_tsv = self._get_output("humanwgs_family.loh_summary", sample_idx)
        if not loh_tsv or not file_exists(loh_tsv):
            return None
        fields: dict[str, str] = {}
        try:
            with open(loh_tsv) as f:
                for line in f:
                    line = line.strip()
                    if line and "\t" in line:
                        key, value = line.split("\t", 1)
                        fields[key] = value
        except Exception as e:
            self.logger.warning(f"Error parsing LoH summary {loh_tsv}: {e}")
            return None

        def safe_int(v: Optional[str]) -> Optional[int]:
            try:
                return int(v) if v is not None else None
            except (ValueError, TypeError):
                return None

        def safe_float(v: Optional[str]) -> Optional[float]:
            try:
                return round(float(v), 2) if v is not None else None
            except (ValueError, TypeError):
                return None

        def parse_ratio(v):
            """Parse 'N/M' ratio string into (intact, total) ints."""
            if v and "/" in str(v):
                parts = str(v).split("/", 1)
                try:
                    return int(parts[0]), int(parts[1])
                except (ValueError, TypeError):
                    pass
            return None, None

        up_intact, up_total = parse_ratio(fields.get("upstream_het_intact_ratio"))
        dn_intact, dn_total = parse_ratio(fields.get("downstream_het_intact_ratio"))

        # pct values are 0-1 floats in the new format; multiply to get display %
        def pct_display(v):
            f = safe_float(v)
            return round(f * 100, 1) if f is not None else None

        return {
            "upstream_region": fields.get("upstream_region", "N/A"),
            "downstream_region": fields.get("downstream_region", "N/A"),
            "upstream_het_total": up_total or safe_int(fields.get("upstream_parent_het_total")),
            "upstream_het_intact": up_intact or safe_int(fields.get("upstream_both_het")),
            "upstream_pct": pct_display(fields.get("upstream_het_intact_pct")),
            "downstream_het_total": dn_total or safe_int(fields.get("downstream_parent_het_total")),
            "downstream_het_intact": dn_intact or safe_int(fields.get("downstream_both_het")),
            "downstream_pct": pct_display(fields.get("downstream_het_intact_pct")),
        }

    def _list_loh_bedgraph_chroms(self, bedgraph_path: str, exclude: Optional[str] = None) -> list[str]:
        """Return the distinct chromosomes present in a LoH bedgraph, in file order."""
        chroms: list[str] = []
        seen: set[str] = set()
        try:
            with open(bedgraph_path) as fh:
                for line in fh:
                    chrom = line.split("\t", 1)[0]
                    if chrom and chrom != exclude and chrom not in seen:
                        seen.add(chrom)
                        chroms.append(chrom)
        except Exception as e:
            self.logger.debug(f"Could not list LoH bedgraph chromosomes: {e}")
        return chroms

    def _generate_loh_rainfall_plot(
        self,
        bedgraph_path: str,
        chrom: str,
        cut_pos: Optional[int],
        sample_report_dir: Path,
        mosdepth_bed: str = "",
    ) -> Optional[str]:
        """
        Generate a chromosome-wide LoH rainfall SVG from a windowed het bedgraph.

        Bedgraph format: chrom  start  end  fraction_intact_het
        Windows with no parent het SNPs are represented as fraction = NaN/missing.

        Returns the relative path to the saved SVG, or None on failure.
        """
        try:
            positions = []
            fractions = []
            with open(bedgraph_path) as fh:
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 4 or parts[0] != chrom:
                        continue
                    try:
                        mid = (int(parts[1]) + int(parts[2])) / 2
                        frac = float(parts[3])
                    except (ValueError, IndexError):
                        continue
                    positions.append(mid)
                    fractions.append(frac)

            if not positions:
                self.logger.warning(f"No LoH bedgraph data found for {chrom}")
                return None

            positions_mb = [p / 1e6 for p in positions]
            pct = [f * 100 for f in fractions]

            # Parse mosdepth BED to find low-depth regions >100kb on this chromosome.
            # Consecutive zero/near-zero windows are merged; merged spans >100kb are flagged.
            low_depth_spans: list[tuple[float, float]] = []  # (start_mb, end_mb)
            _LOW_DEPTH_THRESHOLD = 6.0   # depth below this is considered low
            _MIN_SPAN_BP = 100_000
            if mosdepth_bed and file_exists(mosdepth_bed):
                try:
                    import gzip as _gzip
                    _open = _gzip.open if mosdepth_bed.endswith(".gz") else open
                    span_start: Optional[int] = None
                    span_end: Optional[int] = None
                    with _open(mosdepth_bed, "rt") as _fh:
                        for _line in _fh:
                            _parts = _line.rstrip("\n").split("\t")
                            if len(_parts) < 4 or _parts[0] != chrom:
                                # flush any open span when leaving chrom
                                if span_start is not None and _parts[0] != chrom:
                                    if span_end - span_start >= _MIN_SPAN_BP:
                                        low_depth_spans.append((span_start / 1e6, span_end / 1e6))
                                    span_start = span_end = None
                                continue
                            try:
                                _s, _e, _d = int(_parts[1]), int(_parts[2]), float(_parts[3])
                            except (ValueError, IndexError):
                                continue
                            if _d < _LOW_DEPTH_THRESHOLD:
                                if span_start is None:
                                    span_start, span_end = _s, _e
                                else:
                                    span_end = _e
                            else:
                                if span_start is not None:
                                    if span_end - span_start >= _MIN_SPAN_BP:
                                        low_depth_spans.append((span_start / 1e6, span_end / 1e6))
                                    span_start = span_end = None
                    if span_start is not None and span_end - span_start >= _MIN_SPAN_BP:
                        low_depth_spans.append((span_start / 1e6, span_end / 1e6))
                except Exception as _e:
                    self.logger.debug(f"Could not parse mosdepth for LoH plot: {_e}")

            # Determine per-point color: gray inside any low-depth span
            def _in_low_depth(pos: float) -> bool:
                return any(s <= pos <= e for s, e in low_depth_spans)

            colors = ["#AAAAAA" if _in_low_depth(p) else "#000000" for p in positions_mb]

            import matplotlib.lines as mlines
            import matplotlib.patches as mpatches

            fig, ax = plt.subplots(figsize=(8, 4), dpi=150)

            # Draw low-depth shading first (behind dots)
            for s_mb, e_mb in low_depth_spans:
                ax.axvspan(s_mb, e_mb, color="#DDDDDD", alpha=0.5, linewidth=0, zorder=0)

            ax.scatter(positions_mb, pct, s=6, c=colors, alpha=0.7, linewidths=0, zorder=2)
            ax.axhline(100.0, color="#888888", linewidth=0.8, linestyle="--", zorder=1)

            legend_handles = []
            if cut_pos is not None:
                ax.axvline(cut_pos / 1e6, color="#C0392B", linewidth=1.2, linestyle="-", zorder=3)
                legend_handles.append(
                    mlines.Line2D([], [], color="#C0392B", linewidth=1.2, label="Cut site")
                )
            if low_depth_spans:
                legend_handles.append(
                    mpatches.Patch(facecolor="#DDDDDD", edgecolor="none", label="Low depth (>100kb)")
                )

            x_min_mb, x_max_mb = min(positions_mb), max(positions_mb)
            ax.set_xlabel(f"{chrom} position (Mbp)")
            ax.set_ylabel("% het intact")
            ax.set_ylim(0, 115)
            ax.set_xlim(x_min_mb, x_max_mb)

            # Shade the ±100kb local zoom window so readers can relate it to the local plot
            if cut_pos is not None:
                zoom_lo = (cut_pos - 100_000) / 1e6
                zoom_hi = (cut_pos + 100_000) / 1e6
                ax.axvspan(zoom_lo, zoom_hi, color="#1565C0", alpha=0.10, linewidth=0, zorder=1)

            if legend_handles:
                ax.legend(handles=legend_handles, loc="upper right", fontsize=7, framealpha=0.7)
            ax.set_title("% of intact parent-heterozygous SNV\n(100kbp bins across chromosome)", fontsize=14)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            fig.tight_layout()

            plot_dir = sample_report_dir / "resources" / "plots"
            plot_dir.mkdir(parents=True, exist_ok=True)
            sample_stem = sample_report_dir.name.removesuffix('_report')
            out_path = plot_dir / f"{sample_stem}_loh_rainfall_{chrom}.svg"
            fig.savefig(out_path, format="svg", bbox_inches="tight")
            plt.close(fig)

            return f"resources/plots/{out_path.name}"
        except Exception as e:
            self.logger.error(f"Error generating LoH rainfall plot: {e}")
            return None

    def _generate_loh_local_plot(
        self,
        joint_vcf: str,
        joint_vcf_index: Optional[str],
        chrom: str,
        cut_pos: int,
        sample_idx: int,
        parent_idx: int,
        loh_data: dict,
        sample_report_dir: Path,
        window_bp: int = 100_000,
        cut_strand: str = "+",
    ) -> Optional[str]:
        """
        Generate a local LoH plot spanning the pipeline's upstream/downstream counting regions.
        Queries the joint small-variant VCF for parent-het SNPs; y = raw VAF, marker color = depth.
        Falls back to ±window_bp if the pipeline regions are unavailable or unparseable.
        Returns the relative path to the saved SVG, or None on failure.
        """
        try:
            import subprocess

            def _parse_region_coords(region_str: str) -> Optional[tuple[int, int]]:
                """Parse 'chrom:start-end' → (start, end) ints, or None."""
                try:
                    _, coords = region_str.split(":", 1)
                    s, e = coords.replace(",", "").split("-", 1)
                    return int(s), int(e)
                except Exception:
                    return None

            up_region = loh_data.get("upstream_region", "N/A")
            dn_region = loh_data.get("downstream_region", "N/A")
            up_coords = _parse_region_coords(up_region) if up_region != "N/A" else None
            dn_coords = _parse_region_coords(dn_region) if dn_region != "N/A" else None

            if up_coords and dn_coords:
                x_lo = min(up_coords[0], dn_coords[0])
                x_hi = max(up_coords[1], dn_coords[1])
            else:
                x_lo = max(1, cut_pos - window_bp)
                x_hi = cut_pos + window_bp

            region = f"{chrom}:{x_lo}-{x_hi}"
            vcf_arg = joint_vcf
            if joint_vcf_index and file_exists(joint_vcf_index):
                vcf_arg = f"{joint_vcf}##idx##{joint_vcf_index}"

            # GT, AD (ref,alt allele depths), DP per sample
            result = subprocess.run(
                ["bcftools", "query", "-r", region,
                 "-f", "%POS[\t%GT\t%AD\t%DP]\n", vcf_arg],
                capture_output=True, text=True, check=True,
            )

            def _is_het(gt: str) -> bool:
                alleles = gt.replace("|", "/").split("/")
                return len(set(alleles)) > 1 and "." not in alleles

            def _vaf_from_ad(ad: str) -> Optional[float]:
                try:
                    counts = [int(x) for x in ad.split(",") if x not in (".", "")]
                    if len(counts) < 2 or sum(counts) == 0:
                        return None
                    return counts[1] / sum(counts)
                except (ValueError, TypeError):
                    return None

            snp_positions: list[int] = []
            snp_vaf: list[float] = []
            snp_depth: list[float] = []

            fields_per_sample = 3   # GT, AD, DP
            for line in result.stdout.splitlines():
                parts = line.strip().split("\t")
                if len(parts) < 1 + (max(sample_idx, parent_idx) + 1) * fields_per_sample:
                    continue
                pos = int(parts[0])
                p_gt = parts[1 + parent_idx * fields_per_sample]
                if not _is_het(p_gt):
                    continue

                s_ad     = parts[2 + sample_idx * fields_per_sample]
                s_dp_raw = parts[3 + sample_idx * fields_per_sample]

                vaf = _vaf_from_ad(s_ad)
                if vaf is None:
                    continue

                try:
                    depth_val = float(s_dp_raw) if s_dp_raw not in (".", "") else float("nan")
                except ValueError:
                    depth_val = float("nan")

                snp_positions.append(pos)
                snp_vaf.append(vaf)
                snp_depth.append(depth_val)

            if not snp_positions:
                self.logger.warning(f"No parent-het SNPs found in local LoH window {region}")
                return None

            import numpy as np
            pos_arr   = np.array(snp_positions, dtype=float)
            vaf_arr   = np.array(snp_vaf,       dtype=float)
            depth_arr = np.array(snp_depth,      dtype=float)

            valid_depth = depth_arr[~np.isnan(depth_arr)]
            depth_max = float(valid_depth.max()) if len(valid_depth) else 1.0

            depth_cmap = plt.cm.get_cmap("plasma")
            depth_norm = plt.Normalize(vmin=0, vmax=depth_max)

            fig, ax = plt.subplots(figsize=(7, 2.2), dpi=150)

            ax.axvline(cut_pos, color="#C62828", linewidth=1.0, linestyle="--", zorder=5)
            ax.axhline(0.5, color="#888888", linewidth=0.6, linestyle=":", zorder=1)

            sc = ax.scatter(pos_arr, vaf_arr, c=depth_arr, cmap=depth_cmap, norm=depth_norm,
                            s=6, linewidths=0, zorder=3)
            cbar = fig.colorbar(sc, ax=ax, orientation="vertical", pad=0.02, shrink=0.85)
            cbar.set_label("Depth", fontsize=7)
            cbar.ax.tick_params(labelsize=6)

            ax.set_xlim(x_lo, x_hi)
            ax.set_ylim(-0.02, 1.02)
            ax.set_ylabel("VAF", fontsize=8)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{x/1e6:.3f}"))
            plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
            ax.set_xlabel(f"{chrom} position (Mbp)", fontsize=8)
            ax.set_title("VAF of parent-heterozygous SNVs\n(±100kbp local neighborhood)", fontsize=11, pad=3)

            _lk = [("upstream_het_intact", "?"), ("upstream_het_total", "?"), ("upstream_pct", ""),
                   ("downstream_het_intact", "?"), ("downstream_het_total", "?"), ("downstream_pct", "")]
            up_n, up_tot, up_pct, dn_n, dn_tot, dn_pct = (loh_data.get(k, d) for k, d in _lk)
            if cut_strand == "+":
                left_label  = f"← upstream  {up_n}/{up_tot} ({up_pct}%)"
                right_label = f"downstream →  {dn_n}/{dn_tot} ({dn_pct}%)"
            else:
                left_label  = f"← downstream  {dn_n}/{dn_tot} ({dn_pct}%)"
                right_label = f"upstream →  {up_n}/{up_tot} ({up_pct}%)"
            label_x_off = (x_hi - x_lo) * 0.02
            ax.text(cut_pos - label_x_off, 0.02, left_label,
                    transform=ax.get_xaxis_transform(),
                    va="bottom", ha="right", fontsize=7, color="#444444")
            ax.text(cut_pos + label_x_off, 0.02, right_label,
                    transform=ax.get_xaxis_transform(),
                    va="bottom", ha="left", fontsize=7, color="#444444")

            plot_dir = sample_report_dir / "resources" / "plots"
            plot_dir.mkdir(parents=True, exist_ok=True)
            sample_stem = sample_report_dir.name.removesuffix("_report")
            out_path = plot_dir / f"{sample_stem}_loh_local.svg"
            fig.savefig(out_path, format="svg", bbox_inches="tight")
            plt.close(fig)

            return f"resources/plots/{out_path.name}"
        except Exception as e:
            self.logger.error(f"Error generating local LoH plot: {e}")
            return None

    def _copy_data_files(self, sample_data: dict[str, Any], sample_report_dir: Path) -> dict[str, str]:
        """Copy all data files to report directory using configuration."""
        file_mapping = {}
        sample_id = sample_data["sample_id"]
        sample_idx = sample_data.get("sample_idx", 0)
        parent_id = self._find_parent_sample_id(sample_data) or "parent"

        for config in FILE_COPY_CONFIG:
            if "output_key" in config:
                source_path = self._safe_get_output(
                    config["output_key"], sample_idx if config.get("use_sample_idx") else -1
                )
                if source_path:
                    source_path = self._rewrite_path(source_path)
            else:
                source_path = sample_data.get(config["source_key"])

            if not source_path:
                continue

            dest_pattern = config["dest_pattern"]
            dest_pattern = dest_pattern.replace("{basename}", os.path.basename(source_path))
            dest_pattern = dest_pattern.replace("{sample_id}", sample_id)
            dest_pattern = dest_pattern.replace("{father_id}", parent_id)

            dest = self._copy_file_to_report(source_path, sample_report_dir, dest_pattern)
            if dest:
                file_mapping[config["key"]] = dest

                if config.get("has_index"):
                    idx_ext = config.get("index_ext", ".tbi")

                    # Try to get index path from outputs.json first
                    idx_path = None
                    if "output_key" in config:
                        idx_output_key = config["output_key"] + "_index"
                        idx_path = self._safe_get_output(
                            idx_output_key, sample_idx if config.get("use_sample_idx") else -1
                        )
                        if idx_path:
                            idx_path = self._rewrite_path(idx_path)

                    if file_exists(idx_path):
                        idx_dest_pattern = dest_pattern + idx_ext
                        if "{basename}" in config["dest_pattern"]:
                            idx_dest_pattern = config["dest_pattern"].replace("{basename}", os.path.basename(idx_path))
                            idx_dest_pattern = idx_dest_pattern.replace("{sample_id}", sample_id)
                            idx_dest_pattern = idx_dest_pattern.replace("{father_id}", parent_id)
                        idx_dest = self._copy_file_to_report(idx_path, sample_report_dir, idx_dest_pattern)
                        if idx_dest:
                            file_mapping[config["key"] + "_index"] = idx_dest

        return file_mapping

    def generate_read_qc_report(self, sample_data: dict[str, Any], sample_report_dir: Path) -> str:
        """Generate read QC HTML report for a sample."""
        template = self.jinja_env.get_template("read-qc-template.html.jinja")

        read_length_plot = self._copy_plot_file(
            sample_data["read_length_plot"],
            sample_report_dir,
            f"{sample_data['sample_id']}_read_length",
        )
        read_quality_plot = self._copy_plot_file(
            sample_data["read_quality_plot"],
            sample_report_dir,
            f"{sample_data['sample_id']}_read_quality",
        )

        depth_data_path = "N/A"
        if sample_data.get("mosdepth_region_bed"):
            depth_basename = os.path.basename(sample_data["mosdepth_region_bed"])
            depth_data_path = f"data/depth/{depth_basename}"

        igv_data = self._prepare_igv_tracks(sample_data, sample_report_dir)
        # Clear cache so subsequent reports recompute with full variant/region data
        self._igv_cache.pop(str(sample_report_dir), None)

        context = self._base_context(sample_data, "read-qc")
        context.update({
            "page_title": "Read QC Report",
            "extra_info_rows": [
                {"label": "Number of Reads", "value": sample_data.get("num_reads", "N/A")},
                {"label": "Median Read Length (bp)", "value": sample_data.get("read_length_median", "N/A"),
                 "class": sample_data.get("read_length_class", ""), "tooltip": "optimal range (PacBio HiFi): 9000\u201318000"},
                {"label": "Median Read Quality", "value": sample_data.get("read_quality_mean", "N/A"),
                 "class": sample_data.get("read_quality_class", ""), "tooltip": "optimal range: 30+"},
                {"label": "Mapped Percent", "value": f"{sample_data.get('mapped_percent', 'N/A')}%",
                 "class": sample_data.get("mapped_percent_class", ""), "tooltip": "optimal range: 99+%"},
                {"label": "Mean Depth", "value": sample_data.get("mean_depth", "N/A"),
                 "class": sample_data.get("mean_depth_class", ""), "tooltip": "optimal range: 22+"},
            ],
            "read_length_plot_path": read_length_plot,
            "read_quality_plot_path": read_quality_plot,
            "depth_data_path": depth_data_path,
            "depth_plots": [],
        })

        igv_context = self._build_igv_context(igv_data)
        igv_context["igv_roi"] = []
        context.update(igv_context)

        return self._write_html_report(template, context, sample_report_dir / "read-qc.html")

    def _parse_sample_variant_stats(self, stats_file_path: str, sample_id: str) -> Optional[dict]:
        """Parse variant pipeline stats for a sample from the family stats TSV."""
        if not stats_file_path:
            return None
        path = Path(self._rewrite_path(stats_file_path))
        if not path.exists():
            self.logger.warning(f"Stats file not found: {path}")
            return None
        try:
            with open(path) as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    if row.get("sample_id") != sample_id:
                        continue
                    def _int(val):
                        try:
                            return int(val) if val and val.strip() else None
                        except (ValueError, TypeError):
                            return None
                    snv_raw_parts = [_int(row.get("SNV_count")), _int(row.get("INDEL_count"))]
                    snv_raw = sum(v for v in snv_raw_parts if v is not None) if any(v is not None for v in snv_raw_parts) else None
                    sv_raw_parts = [_int(row.get(k)) for k in ("sv_DUP_count", "sv_DEL_count", "sv_INS_count", "sv_INV_count", "sv_SWAP_count", "sv_BND_count")]
                    sv_raw = sum(v for v in sv_raw_parts if v is not None) if any(v is not None for v in sv_raw_parts) else None
                    return {
                        "snv": {
                            "raw": snv_raw,
                            "quality_filtered": _int(row.get("quality_filtered_SNV_count")),
                            "parent_filtered": _int(row.get("parent_filtered_SNV_count")),
                            "qual_filtered": _int(row.get("qual_filtered_small_variant_count")),
                            "concern_filtered": _int(row.get("concerning_SNV_count")),
                        },
                        "sv": {
                            "raw": sv_raw,
                            "quality_filtered": _int(row.get("quality_filtered_SV_count")),
                            "parent_filtered": _int(row.get("parent_filtered_SV_count")),
                            "qual_filtered": _int(row.get("qual_filtered_SV_count")),
                            "concern_filtered": _int(row.get("concerning_SV_count")),
                        },
                    }
        except Exception as e:
            self.logger.warning(f"Error parsing stats file {path}: {e}")
        return None

    def generate_variant_report(self, sample_data: dict[str, Any], sample_report_dir: Path) -> str:
        """Generate variant HTML report for a sample."""
        template = self.jinja_env.get_template("variant-report-template.html.jinja")

        snv_plot_path = self._get_output("humanwgs_family.snv_distribution_plot", sample_data.get("sample_idx", 0))
        if snv_plot_path:
            self._copy_plot_file(snv_plot_path, sample_report_dir, f"{sample_data['sample_id']}_snv_distribution")

        igv_data = self._prepare_igv_tracks(sample_data, sample_report_dir)

        stats_file = self._safe_get_output("humanwgs_family.stats_file", -1)
        variant_pipeline_stats = self._parse_sample_variant_stats(stats_file, sample_data["sample_id"])

        snv_stats = variant_pipeline_stats["snv"] if variant_pipeline_stats else None
        sv_stats = variant_pipeline_stats["sv"] if variant_pipeline_stats else None

        _snv_tooltip = (
            "Filters: DeepVariant+GLnexus caller; FILTER=PASS, VAF≥0.1, bcftools norm; \n"
            "parent-filtered (truvari); GQ≥20; \n"
            "VEP HIGH/MODERATE, gnomAD MAX_AF<0.001; SIFT tolerated / PolyPhen benign excluded"
        )
        _sv_tooltip = (
            "Filters: Sawfish+PAV caller; svpack FILTER=PASS, length≥50bp; \n"
            "parent-filtered (truvari); GQ≥20; \n"
            "AnnotSV score≥0.30"
        )

        snv_report_count = len(sample_data.get("small_variants", []))
        sv_report_count = len(sample_data.get("structural_variants", []))
        if snv_stats:
            snv_stats["report_count"] = snv_report_count
        if sv_stats:
            sv_stats["report_count"] = sv_report_count

        context = self._base_context(sample_data, "variants")
        context["page_title"] = "Genomic Variants"
        context.update({
            "extra_info_rows": [
                {"label": "Small Variants for Review",
                 "value": snv_report_count,
                 "tooltip": _snv_tooltip},
                {"label": "Structural Variants for Review",
                 "value": sv_report_count,
                 "tooltip": _sv_tooltip},
            ],
            "snv_pipeline_stats": snv_stats,
            "sv_pipeline_stats": sv_stats,
            **self._build_igv_context(igv_data),
        })
        return self._write_html_report(template, context, sample_report_dir / "variant-report.html")

    def _generate_cnv_plots(self, cnv_bedgraph_path: str, sample_id: str, sample_report_dir: Path) -> list[str]:
        """Generate per-chromosome CNV rectangle plots using matplotlib."""
        if not file_exists(cnv_bedgraph_path):
            self.logger.warning(f"CNV bedgraph file not found: {cnv_bedgraph_path}")
            return []

        plots_dir = sample_report_dir / "resources" / "plots"
        plots_dir.mkdir(parents=True, exist_ok=True)

        # chromosomes to plot
        chromosomes = [
            "chr1",
            "chr2",
            "chr3",
            "chr4",
            "chr5",
            "chr6",
            "chr7",
            "chr8",
            "chr9",
            "chr10",
            "chr11",
            "chr12",
            "chr13",
            "chr14",
            "chr15",
            "chr16",
            "chr17",
            "chr18",
            "chr19",
            "chr20",
            "chr21",
            "chr22",
            "chrX",
            "chrY",
        ]

        try:
            df = pl.read_csv(
                cnv_bedgraph_path,
                separator="\t",
                has_header=False,
                new_columns=["chrom", "start", "end", "copy_number"],
            )

            plot_paths = []

            for chrom in chromosomes:
                chrom_data = df.filter(pl.col("chrom") == chrom)
                if chrom_data.height == 0:
                    continue

                plot_file = plots_dir / f"{sample_id}_{chrom}_cnv.png"
                if not PlotCache.should_regenerate(plot_file, self.force_regenerate_plots):
                    relative_path = f"resources/plots/{plot_file.name}"
                    plot_paths.append(relative_path)
                    self.logger.info(f"Using existing CNV plot: {relative_path}")
                    continue

                fig, ax = plt.subplots(figsize=(12, 3.5))

                chrom_df = chrom_data.to_pandas()

                for _, row in chrom_df.iterrows():
                    start = row["start"]
                    end = row["end"]
                    width = end - start
                    copy_number = row["copy_number"]

                    if copy_number < 2:
                        color = "red"  # Deletion
                    elif copy_number > 2:
                        color = "blue"  # Duplication
                    else:
                        color = "gray"  # Normal

                    rect = plt.Rectangle(
                        (start, 0),
                        width,
                        copy_number,
                        facecolor=color,
                        alpha=0.7,
                        edgecolor=color,
                        linewidth=0.5,
                    )
                    ax.add_patch(rect)

                baseline_handle = ax.axhline(
                    y=2,
                    color="black",
                    linestyle="--",
                    alpha=0.8,
                    linewidth=1,
                    label="Normal (CN=2)",
                )
                duprect_handle = plt.Rectangle(
                    (0, 0), 0, 3, facecolor="blue", alpha=0.7, edgecolor="blue", label="Duplication"
                )
                delrect_handle = plt.Rectangle(
                    (0, 0), 0, 3, facecolor="red", alpha=0.7, edgecolor="red", label="Deletion"
                )

                ax.set_xlim(0, chrom_df["end"].max())
                ax.set_xlabel(f"{chrom} Position (bp)")
                ax.set_ylabel("Copy Number")
                ax.grid(True, alpha=0.3)
                ax.legend(handles=[baseline_handle, duprect_handle, delrect_handle])

                # Format x-axis with MB units, start from 0 - force integer labels
                ax.ticklabel_format(style="plain", axis="x")
                x_ticks = ax.get_xticks()
                ax.set_xticks(x_ticks)
                ax.set_xticklabels([f"{int(x / 1e6)}M" for x in x_ticks])

                y_min = 0
                y_max = max(5, int(chrom_df["copy_number"].max()))
                ax.set_ylim(y_min, y_max)

                # Force integer y-axis labels
                y_ticks = range(int(y_min), int(y_max) + 1)
                ax.set_yticks(y_ticks)
                ax.set_yticklabels([str(int(y)) for y in y_ticks])

                plt.tight_layout()
                plt.savefig(plot_file, dpi=150, bbox_inches="tight")
                plt.close()

                relative_path = f"resources/plots/{plot_file.name}"
                plot_paths.append(relative_path)
                self.logger.info(f"Generated CNV plot: {relative_path}")

            return plot_paths

        except Exception as e:
            self.logger.error(f"Error generating CNV plots for {sample_id}: {e}")
            return []

    def extract_cnv_data(self, sample_idx: int) -> dict[str, Any]:
        """Extract CNV data for a sample."""
        sample_data = self.extract_sample_data(sample_idx)

        # Get CNV file paths (note: uses sv_copynum_bedgraph from pipeline)
        cnv_bedgraph = self._get_output("humanwgs_family.sv_copynum_bedgraph", sample_idx)
        cnvpytor_plot = self._get_output("humanwgs_family.cnvpytor_manhattan_plot", sample_idx)
        cnvpytor_pytor_file = self._get_output("humanwgs_family.cnvpytor_pytor_file", sample_idx)
        cnv_summary_json = self._get_output("humanwgs_family.sv_copynum_summary", sample_idx)

        sample_data["cnv_bedgraph"] = cnv_bedgraph
        sample_data["cnvpytor_manhattan_plot"] = cnvpytor_plot
        sample_data["cnvpytor_pytor_file"] = cnvpytor_pytor_file

        # Parse CNV summary statistics from JSON
        cnv_summary = self._parse_cnv_summary(cnv_summary_json)
        sample_data["cnv_summary"] = cnv_summary

        return sample_data

    def _parse_cnv_summary(self, summary_json_path: str) -> dict[str, Any]:
        """Parse CNV summary statistics from sv_copynum_summary JSON."""
        default_summary = {
            "total_calls": 0,
            "deletions": 0,
            "duplications": 0,
            "total_bp": 0,
            "total_autosome_bp": 0,
        }

        if not file_exists(summary_json_path):
            return default_summary

        try:
            with open(summary_json_path) as f:
                data = json.load(f)

            total_calls = 0
            deletions = 0
            duplications = 0
            total_bp = 0
            # Total length affected excluding the noisier sex chromosomes
            total_autosome_bp = 0

            # Iterate through chromosomes and count CNV regions
            chromosomes = data.get("chromosomes", {})
            for chrom, chrom_data in chromosomes.items():
                norm_chrom = chrom[3:] if chrom.lower().startswith("chr") else chrom
                is_sex_chrom = norm_chrom.upper() in ("X", "Y")
                bases_per_cn = chrom_data.get("bases_per_copy_number", {})

                # Count deletions (CN < 2) and duplications (CN > 2)
                for cn_str, bp_count in bases_per_cn.items():
                    cn = int(cn_str)
                    if cn != 2 and bp_count > 0:  # Non-diploid regions
                        total_calls += 1
                        total_bp += bp_count
                        if not is_sex_chrom:
                            total_autosome_bp += bp_count

                        if cn < 2:
                            deletions += 1
                        elif cn > 2:
                            duplications += 1

            return {
                "total_calls": total_calls,
                "deletions": deletions,
                "duplications": duplications,
                "total_bp": total_bp,
                "total_autosome_bp": total_autosome_bp,
            }

        except Exception as e:
            self.logger.warning(f"Error parsing CNV summary {summary_json_path}: {e}")
            return default_summary

    @staticmethod
    def _expand_msa_seq_name(name: str) -> str:
        """Expand abbreviated MAFFT/CLUSTAL sequence names to human-readable form.

        Pipeline encodes names as {prefix}_{cat_short}{groupnum}{hap}{singleton}x{nreads}.
        e.g. czML1152_h1Ax10 → czML1152_HDR 1A (10)
             czML1175_w2x32  → czML1175_WT 2 (32)
             czML1152_h3sx24 → czML1152_HDR 3s (24)
        """
        import re as _re
        cat_map = {"h": "HDR", "w": "WT", "m": "mis", "p": "partial"}
        m = _re.match(r"^(.+)_(h|w|m|p)(\d+)([A-Za-z]*)(s?)x(\d+)$", name)
        if not m:
            return name
        prefix, cat_short, groupnum, hap, singleton, nreads = m.groups()
        cat = cat_map.get(cat_short, cat_short)
        suffix = hap + singleton
        return f"{prefix}_{cat} {groupnum}{suffix} ({nreads})"

    def _render_msa_html(
        self,
        path: str,
        location: str | None = None,
        left_ha_len: int | None = None,
        child_prefix: str | None = None,
    ) -> str:
        """Parse a CLUSTAL format MSA and return an interactive HTML table.

        Features:
        - Expanded sequence labels (abbreviated pipeline names decoded)
        - Single continuous sequence per row (no block wrapping)
        - 2×2 table: names sidebar | single-scroll sequence panel / label | SVG overview
        - SVG overview: interior gaps (blue), mismatches (red), gRNA triangle, ticks
        """
        try:
            with open(path) as f:
                content = f.read()
        except Exception as e:
            self.logger.warning(f"Could not read MSA file {path}: {e}")
            return ""

        # --- Parse CLUSTAL blocks ---
        raw_lines = content.splitlines()
        blocks: list[list[tuple[str, str]]] = []
        current_block: list[tuple[str, str]] = []

        for line in raw_lines:
            if line.startswith("CLUSTAL"):
                continue
            if not line.strip():
                if current_block:
                    blocks.append(current_block)
                    current_block = []
                continue
            if line[0] == " ":
                continue  # conservation line
            parts = line.split()
            if len(parts) < 2:
                continue
            current_block.append((parts[0], parts[1]))

        if current_block:
            blocks.append(current_block)

        if not blocks:
            return ""

        n_seqs = len(blocks[0])
        raw_names = [blocks[0][i][0] for i in range(n_seqs)]

        # Expand abbreviated names; deduplicate when MAFFT truncates to same string
        name_counts: dict[str, int] = {}
        for name in raw_names:
            name_counts[name] = name_counts.get(name, 0) + 1
        seen: dict[str, int] = {}
        display_names: list[str] = []
        for name in raw_names:
            if name == "HDR_expected":
                display_names.append("expected outcome")
            else:
                expanded = self._expand_msa_seq_name(name)
                if name_counts[name] > 1:
                    seen[name] = seen.get(name, 0) + 1
                    display_names.append(f"{expanded} [{seen[name]}]")
                else:
                    display_names.append(expanded)

        # Concatenate all blocks into full-length sequences
        seqs: list[list[str]] = [[] for _ in range(n_seqs)]
        for block in blocks:
            for i, (_, seq_str) in enumerate(block):
                if i < n_seqs:
                    seqs[i].extend(list(seq_str))

        aln_len = max(len(s) for s in seqs)
        for i in range(n_seqs):
            if len(seqs[i]) < aln_len:
                seqs[i].extend(["-"] * (aln_len - len(seqs[i])))

        # --- HDR extent ---
        hdr_idx = next((i for i, n in enumerate(raw_names) if n == "HDR_expected"), None)
        hdr_start = hdr_end = None
        hdr_non_gap_cols: list[int] = []
        if hdr_idx is not None:
            hdr_non_gap_cols = [col for col in range(aln_len) if seqs[hdr_idx][col] != "-"]
            if hdr_non_gap_cols:
                hdr_start, hdr_end = hdr_non_gap_cols[0], hdr_non_gap_cols[-1]

        # --- Trim flanking context if no mismatches or non-HDR interior gaps in 100bp window ---
        trim_start, trim_end = 0, aln_len - 1
        if hdr_idx is not None and hdr_start is not None and hdr_end is not None:
            non_hdr = [i for i in range(n_seqs) if i != hdr_idx]
            # Pre-compute interior gap cols for non-HDR sequences (on full alignment)
            non_hdr_int_gaps: set[int] = set()
            for i in non_hdr:
                ng = [c for c in range(aln_len) if seqs[i][c] != "-"]
                if len(ng) >= 2:
                    first, last = ng[0], ng[-1]
                    for col in range(first, last + 1):
                        if seqs[i][col] == "-":
                            non_hdr_int_gaps.add(col)
            check_cols = (
                list(range(max(0, hdr_start - 100), hdr_start)) +
                list(range(hdr_end + 1, min(aln_len, hdr_end + 101)))
            )
            has_flank_issue = any(
                c in non_hdr_int_gaps or
                len({seqs[i][c] for i in non_hdr if seqs[i][c] != "-"}) > 1
                for c in check_cols
            )
            if not has_flank_issue:
                trim_start, trim_end = hdr_start, hdr_end

        if trim_start > 0 or trim_end < aln_len - 1:
            seqs = [s[trim_start:trim_end + 1] for s in seqs]
            hdr_non_gap_cols = [c - trim_start for c in hdr_non_gap_cols
                                if trim_start <= c <= trim_end]
            aln_len = trim_end - trim_start + 1

        # --- Disagreement columns ---
        disagree_seqs: list[set[int]] = []
        for col in range(aln_len):
            non_gap_idx = [i for i in range(n_seqs) if seqs[i][col] != "-"]
            non_gap_chars = [seqs[i][col] for i in non_gap_idx]
            if len(non_gap_idx) < 2 or len(set(non_gap_chars)) == 1:
                disagree_seqs.append(set())
            else:
                char_counts: dict[str, int] = {}
                for c in non_gap_chars:
                    char_counts[c] = char_counts.get(c, 0) + 1
                majority_char = max(char_counts, key=lambda c: char_counts[c])
                minority_indices = {i for i in non_gap_idx if seqs[i][col] != majority_char}
                if len(minority_indices) == 1:
                    disagree_seqs.append(minority_indices)
                else:
                    disagree_seqs.append(set(non_gap_idx))

        # gRNA cut column = first alignment column after left_ha_len non-gap HDR positions
        grna_aln_col: int | None = None
        if left_ha_len is not None and hdr_non_gap_cols:
            idx = min(left_ha_len, len(hdr_non_gap_cols) - 1)
            grna_aln_col = hdr_non_gap_cols[idx]

        # Interior gap columns per sequence: within first..last non-gap span but char is '-'
        interior_gap_by_seq: list[set[int]] = [set() for _ in range(n_seqs)]
        for i in range(n_seqs):
            ng = [c for c in range(aln_len) if seqs[i][c] != "-"]
            if len(ng) < 2:
                continue
            first, last = ng[0], ng[-1]
            for col in range(first, last + 1):
                if seqs[i][col] == "-":
                    interior_gap_by_seq[i].add(col)
        interior_gap_cols: set[int] = set().union(*interior_gap_by_seq) if n_seqs > 0 else set()

        # --- HTML helper: render one sequence row with diff/gap spans ---
        def seq_spans(seq: list[str], row_idx: int) -> str:
            html_parts: list[str] = []
            run_chars = ""
            run_cls: str | None = None

            def flush() -> None:
                nonlocal run_chars, run_cls
                if run_chars:
                    esc = html_module.escape(run_chars)
                    if run_cls:
                        html_parts.append(f'<span class="{run_cls}">{esc}</span>')
                    else:
                        html_parts.append(esc)
                    run_chars = ""
                    run_cls = None

            for col in range(aln_len):
                char = seq[col]
                is_diff = row_idx in disagree_seqs[col]
                is_gap = col in interior_gap_by_seq[row_idx]
                cls = "msa-diff" if is_diff else ("msa-int-gap" if is_gap else None)
                if cls != run_cls:
                    flush()
                    run_cls = cls
                run_chars += char
            flush()
            return "".join(html_parts)

        # --- Build SVG overview ---
        # viewBox x maps 1:1 to alignment columns; height 28 SVG units.
        # Layers (bottom to top): background, interior gaps (blue), mismatches (red),
        # tick lines, gRNA triangle.
        vb_h = 28
        bar_h = vb_h - 6   # height of colour bars; bottom 6 units = tick strip

        def _svg_runs(predicate, fill: str) -> list[str]:
            parts: list[str] = []
            start = -1
            for col in range(aln_len + 1):
                active = col < aln_len and predicate(col)
                if active and start < 0:
                    start = col
                elif not active and start >= 0:
                    parts.append(
                        f'<rect x="{start}" width="{col - start}"'
                        f' height="{bar_h}" fill="{fill}"/>'
                    )
                    start = -1
            return parts

        svg_parts: list[str] = [
            f'<svg class="msa-overview-svg" viewBox="0 0 {aln_len} {vb_h}"'
            f' preserveAspectRatio="none" xmlns="http://www.w3.org/2000/svg">',
            f'<rect width="{aln_len}" height="{vb_h}" fill="#f0f0f0"/>',
        ]
        # Interior gap columns — blue
        svg_parts += _svg_runs(lambda c: c in interior_gap_cols, "#deeefe")
        # Mismatch columns — solid red (drawn on top of gaps)
        svg_parts += _svg_runs(lambda c: bool(disagree_seqs[c]), "#c0392b")
        # Tick lines at every 100 alignment columns
        for col in range(0, aln_len, 100):
            svg_parts.append(
                f'<line x1="{col}" y1="{bar_h}" x2="{col}" y2="{vb_h}"'
                f' stroke="#555" stroke-width="1"/>'
            )
        # gRNA cut-site: downward-pointing triangle at top of bar
        if grna_aln_col is not None:
            hw = max(aln_len // 80, 4)  # half-width scales with alignment length
            x = grna_aln_col
            svg_parts.append(
                f'<polygon points="{x - hw},0 {x + hw},0 {x},{bar_h * 0.45}"'
                f' fill="black"/>'
            )
        svg_parts.append("</svg>")
        svg_html = "".join(svg_parts)

        # --- Assemble: 2×2 table  names | seqs-scroll / location | svg-overview ---
        names_divs: list[str] = []
        seqs_divs: list[str] = []
        for i, dname in enumerate(display_names):
            is_hdr = raw_names[i] == "HDR_expected"
            is_child = (
                not is_hdr
                and child_prefix is not None
                and raw_names[i].startswith(child_prefix + "_")
            )
            name_cls = (
                "msa-name msa-hdr-name" if is_hdr
                else "msa-name msa-child-name" if is_child
                else "msa-name"
            )
            seq_cls = (
                "msa-seq-row msa-hdr-row" if is_hdr
                else "msa-seq-row msa-child-row" if is_child
                else "msa-seq-row"
            )
            names_divs.append(f'<div class="{name_cls}">{html_module.escape(dname)}</div>')
            seqs_divs.append(f'<div class="{seq_cls}">{seq_spans(seqs[i], i)}</div>')

        location_html = (
            f'<span class="msa-location">{html_module.escape(location)}</span>'
            if location else ""
        )

        return (
            '<table class="msa-viewer"><tbody>'
            "<tr>"
            f'<td class="msa-names-td">{"".join(names_divs)}</td>'
            f'<td class="msa-seqs-td"><div class="msa-seqs-inner">{"".join(seqs_divs)}</div></td>'
            "</tr>"
            "<tr>"
            f'<td class="msa-overview-label-td">{location_html}</td>'
            f'<td class="msa-overview-td">{svg_html}</td>'
            "</tr>"
            "</tbody></table>"
        )

    def generate_edit_validation_report(self, sample_data: dict[str, Any], sample_report_dir: Path) -> dict[str, Any]:
        """Generate edit validation HTML report for a sample and return QC status."""
        template = self.jinja_env.get_template("edit-validation-template.html.jinja")

        # Default QC status
        qc_status = {"on_target": "NOT EVALUATED", "off_target": "NOT EVALUATED"}

        expect_edit_file = sample_data.get("expect_edit")

        if not expect_edit_file:
            self.logger.warning(f"No expect_edit file for sample {sample_data['sample_id']}")
            return {"report_path": None, "qc_status": qc_status}

        # Load expected edit data
        expect_edit_path = self.pipeline_dir / expect_edit_file
        if not expect_edit_path.exists():
            self.logger.warning(f"Expected edit file not found: {expect_edit_path}")
            return {"report_path": None, "qc_status": qc_status}

        with open(expect_edit_path) as f:
            expect_edit_data = json.load(f)

        sample_idx = sample_data.get("sample_idx", 0)

        edit_qc_tsv = self._get_output(
            "humanwgs_family.edit_qc_wide_faithful_tsv",
            sample_idx,
        )
        edit_qc_categories_tsv = self._get_output(
            "humanwgs_family.edit_qc_categories_tsv",
            sample_idx,
        )

        # Get genbank file paths - use relative paths for portability
        edit_genbank = None
        parent_genbank = None

        edit_genbank_output = self._safe_get_output(
            "humanwgs_family.edit_consensus_genbank", sample_idx
        )
        if edit_genbank_output:
            edit_genbank = f"data/edit_qc/{sample_data['sample_id']}_edit_annotations.gbk"

        parent_genbank_output = self._safe_get_output(
            "humanwgs_family.parent_consensus_genbank", sample_idx
        )
        if parent_genbank_output and sample_data.get("father_id"):
            parent_genbank = f"data/edit_qc/{sample_data['father_id']}_edit_annotations.gbk"

        edit_results = []
        for edit in expect_edit_data.get("edits", []):
            edit_result = self._process_expected_edit(
                edit, sample_data, edit_qc_tsv, sample_report_dir,
                edit_qc_categories_tsv=edit_qc_categories_tsv,
            )
            edit_results.append(edit_result)

        # Use first edit for template (assuming single edit per sample for now)
        if edit_results:
            context = self._base_context(sample_data, "edit-validation")
            context["page_title"] = "Edit Validation Report"
            context.update(edit_results[0])
            context["sample"] = sample_data  # ensure sample_data not overwritten
            context["edit_genbank_path"] = edit_genbank
            context["parent_genbank_path"] = parent_genbank

            # Determine QC status
            # Check if multiple variants found first
            stats = context.get("integration_stats", {})
            faithful = stats.get("faithful_integration", 0)
            no_edit = stats.get("failed_integration", 0)
            misintegration = stats.get("misintegration", 0)
            inconclusive = stats.get("insufficient_evidence", 0)
            total_assessed = faithful + no_edit + misintegration
            def pct(n):
                return round(n / total_assessed * 100, 1) if total_assessed > 0 else None

            qc_status["on_target"] = {
                "reads_covering": total_assessed,
                "inconclusive": inconclusive,
                "faithful_count": faithful,
                "faithful_pct": pct(faithful),
                "no_edit_count": no_edit,
                "no_edit_pct": pct(no_edit),
                "misintegration_count": misintegration,
                "misintegration_pct": pct(misintegration),
                "multiple_variants_found": context.get("multiple_variants_found", False),
            }

            qc_status["off_target"] = {
                "sites_checked": context.get("off_target_sites_checked", 0),
                "total_variants": context.get("off_target_hits", 0),
                "concerning_count": context.get("concerning_off_target_hits", 0),
            }
        else:
            context = self._base_context(sample_data, "edit-validation")
            context["page_title"] = "Edit Validation Report"
            context.update({
                "edit_confirmed": False,
                "on_target_variants": [],
                "off_target_activity": False,
                "guide_sequence": "N/A",
                "off_target_sites_checked": 0,
                "off_target_hits": 0,
                "off_target_variants": [],
                "concerning_off_target_hits": 0,
                "integration_stats": {},
                "edit_genbank_path": edit_genbank,
                "parent_genbank_path": parent_genbank,
            })

        first_edit_info = expect_edit_data.get("edits", [{}])[0].get("edit", {})
        first_edit_target = expect_edit_data.get("edits", [{}])[0].get("target", {})
        payload_length = len(first_edit_info.get("payload", "")) or None
        context["knock_knock"] = self._extract_knock_knock_outcomes(
            sample_idx, sample_data["sample_id"], sample_report_dir,
            intended_edit_length=payload_length,
        )
        loh_data = self._parse_loh_summary(sample_idx)
        # Generate chromosome-wide LoH rainfall plot if bedgraph is available
        if loh_data and sample_report_dir:
            loh_bedgraph = self._get_output("humanwgs_family.loh_chrom_bedgraph", sample_idx)
            edit_chrom = first_edit_target.get("chr")
            edit_cut_pos = first_edit_target.get("start")
            edit_cut_strand = self._safe_get_output("humanwgs_family.predicted_cut_strand", sample_idx) or "+"
            if loh_bedgraph and file_exists(loh_bedgraph) and edit_chrom:
                rainfall_rel = self._generate_loh_rainfall_plot(
                    loh_bedgraph, edit_chrom, edit_cut_pos, sample_report_dir,
                    mosdepth_bed=sample_data.get("mosdepth_region_bed", ""),
                )
                if loh_data and rainfall_rel:
                    loh_data["rainfall_plot"] = rainfall_rel

                other_chroms = self._list_loh_bedgraph_chroms(loh_bedgraph, exclude=edit_chrom)
                all_chrom_plots = []
                for other_chrom in other_chroms:
                    other_rel = self._generate_loh_rainfall_plot(
                        loh_bedgraph, other_chrom, None, sample_report_dir,
                        mosdepth_bed=sample_data.get("mosdepth_region_bed", ""),
                    )
                    if other_rel:
                        all_chrom_plots.append({"chrom": other_chrom, "plot": other_rel})
                if all_chrom_plots:
                    loh_data["all_chrom_plots"] = all_chrom_plots

            # Generate per-SNP local LoH plot from joint VCF if available
            joint_vcf = self._get_output("humanwgs_family.joint_small_variants_vcf", -1)
            joint_vcf_idx = self._get_output("humanwgs_family.joint_small_variants_vcf_index", -1)
            parent_sample_id = self._find_parent_sample_id(sample_data)
            parent_idx_for_loh = (
                self._find_parent_sample_index(parent_sample_id)
                if parent_sample_id else None
            )
            if (joint_vcf and file_exists(joint_vcf) and edit_chrom and edit_cut_pos is not None
                    and parent_idx_for_loh is not None):
                local_rel = self._generate_loh_local_plot(
                    joint_vcf, joint_vcf_idx, edit_chrom, edit_cut_pos,
                    sample_idx, parent_idx_for_loh, loh_data, sample_report_dir,
                    cut_strand=edit_cut_strand,
                )
                if local_rel:
                    loh_data["local_plot"] = local_rel
        context["loh_data"] = loh_data

        igv_data = self._prepare_igv_tracks(sample_data, sample_report_dir)
        context.update(self._build_igv_context(igv_data))

        # Consensus MSA alignment tile
        msa_location = self._safe_get_output("humanwgs_family.predicted_cut_site", sample_idx)
        msa_left_ha_len: int | None = None
        edits_list = expect_edit_data.get("edits", [])
        if edits_list:
            left_ha = edits_list[0].get("edit", {}).get("left_ha", "")
            if left_ha:
                msa_left_ha_len = len(left_ha)
        msa_child_prefix = sample_data["sample_id"].split("_")[0]
        context["msa_html"] = (
            self._render_msa_html(
                sample_data["edit_msa_clustal"],
                location=msa_location,
                left_ha_len=msa_left_ha_len,
                child_prefix=msa_child_prefix,
            )
            if sample_data.get("edit_msa_clustal") else ""
        )

        output_file = self._write_html_report(template, context, sample_report_dir / "edit-validation.html")

        # Extract summary statistics for TSV output
        integration_stats = context.get("integration_stats", {})
        concerning_off_target_hits = context.get("concerning_off_target_hits", 0)
        off_target_hits = context.get("off_target_hits", 0)

        return {
            "report_path": str(output_file),
            "qc_status": qc_status,
            "integration_stats": integration_stats,
            "off_target_hits": off_target_hits,
            "concerning_off_target_hits": concerning_off_target_hits,
            "loh_data": loh_data,
        }

    def _analyze_edit_integration_reads(self, edit_qc_tsv_path: str, edit_id: str) -> dict[str, Any]:
        """
        Analyze read-level CRISPR integration from edit_qc_wide_faithful TSV.

        Categorizes reads into:
        1. Faithful integration: left_HA + payload + right_HA with HDR donor template
        2. Failed integration: left_HA + right_HA + WT_template (no payload)
        3. Misintegration: partial/multiple occurrences of parts
        4. Insufficient evidence: parts too close to read ends
        """
        if not file_exists(edit_qc_tsv_path):
            self.logger.warning(f"Edit QC TSV not found: {edit_qc_tsv_path}")
            return {
                "total_reads": 0,
                "informative_reads": 0,
                "faithful_integration": 0,
                "failed_integration": 0,
                "misintegration": 0,
                "insufficient_evidence": 0,
                "faithful_percentage": 0.0,
            }

        try:
            df = pl.read_csv(edit_qc_tsv_path, separator="\t")

            # Find columns for this edit
            part_names = ["HDR_template", "WT_template", "left_HA", "payload", "right_HA"]
            edit_prefix = edit_id.replace(" ", "_").replace("-", "_")

            # Detect actual edit prefix if columns don't match
            df_cols = set(df.columns)
            test_col = f"{edit_prefix}_HDR_template_len"
            if test_col not in df_cols:
                for col in df_cols:
                    if "_HDR_template_len" in col:
                        edit_prefix = col.split("_HDR_template_len")[0]
                        self.logger.info(f"Using detected edit prefix: {edit_prefix}")
                        break
                else:
                    return {
                        "total_reads": len(df),
                        "informative_reads": 0,
                        "faithful_integration": 0,
                        "failed_integration": 0,
                        "misintegration": 0,
                        "insufficient_evidence": len(df),
                        "faithful_percentage": 0.0,
                    }

            total_reads = len(df)
            faithful_count = 0
            failed_count = 0
            misintegration_count = 0
            insufficient_count = 0

            for row in df.iter_rows(named=True):
                target_len = row.get("target_len") or 0

                parts_data = {}
                for part in part_names:
                    col_base = f"{edit_prefix}_{part}"
                    # Handle None and empty string for numeric fields
                    len_val = row.get(f"{col_base}_len")
                    cov_val = row.get(f"{col_base}_cov")
                    hits_val = row.get(f"{col_base}_num_hits")

                    parts_data[part] = {
                        "len": int(len_val) if len_val not in (None, "", 0) else 0,
                        "cov": float(cov_val) if cov_val not in (None, "", 0) else 0.0,
                        "num_hits": int(hits_val) if hits_val not in (None, "", 0) else 0,
                        "hit_coords": row.get(f"{col_base}_hit_coordinates", "") or "",
                    }

                category = self._categorize_integration(parts_data, target_len)
                target_name=row.get('target_name')
                self.logger.info(f"{target_name}:{category}")
                if category == "faithful":
                    faithful_count += 1
                elif category == "failed":
                    failed_count += 1
                elif category == "misintegration":
                    misintegration_count += 1
                else:  # insufficient
                    insufficient_count += 1

            informative = faithful_count + failed_count + misintegration_count
            faithful_percentage = (faithful_count / informative * 100) if informative > 0 else 0.0

            return {
                "total_reads": total_reads,
                "informative_reads": informative,
                "faithful_integration": faithful_count,
                "failed_integration": failed_count,
                "misintegration": misintegration_count,
                "insufficient_evidence": insufficient_count,
                "faithful_percentage": round(faithful_percentage, 2),
            }

        except Exception as e:
            self.logger.error(f"Error analyzing edit integration reads: {e}")
            return {
                "total_reads": 0,
                "informative_reads": 0,
                "faithful_integration": 0,
                "failed_integration": 0,
                "misintegration": 0,
                "insufficient_evidence": 0,
                "faithful_percentage": 0.0,
            }

    def _analyze_categories_tsv(self, tsv_path: str) -> dict[str, Any]:
        """
        Read pipeline-generated per-read categorization TSV directly.

        TSV columns: read_name, category, evidence, sub_haplotype, group_id,
                     group_size, read_length, left_flank_bp, right_flank_bp
        Categories: HDR, WT, misintegration, inconclusive
        """
        try:
            df = pl.read_csv(tsv_path, separator="\t")
            counts = df["category"].value_counts()
            count_dict = {row["category"]: row["count"] for row in counts.iter_rows(named=True)}
            hdr = count_dict.get("HDR", 0)
            wt = count_dict.get("WT", 0)
            misint = count_dict.get("misintegration", 0)
            inconclusive = count_dict.get("inconclusive", 0)
            total = len(df)
            informative = hdr + wt + misint
            faithful_pct = (hdr / informative * 100) if informative > 0 else 0.0
            return {
                "total_reads": total,
                "informative_reads": informative,
                "faithful_integration": hdr,
                "failed_integration": wt,
                "misintegration": misint,
                "insufficient_evidence": inconclusive,
                "faithful_percentage": round(faithful_pct, 2),
            }
        except Exception as e:
            self.logger.error(f"Error reading categories TSV {tsv_path}: {e}")
            return {
                "total_reads": 0,
                "informative_reads": 0,
                "faithful_integration": 0,
                "failed_integration": 0,
                "misintegration": 0,
                "insufficient_evidence": 0,
                "faithful_percentage": 0.0,
            }

    def _categorize_integration(self, parts_data: dict[str, dict], target_len: int) -> str:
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

        left_coords = self._parse_coords(left_ha.get("hit_coords", ""))
        right_coords = self._parse_coords(right_ha.get("hit_coords", ""))
        payload_coords = self._parse_coords(payload.get("hit_coords", ""))
        hdr_coords = self._parse_coords(hdr_template.get("hit_coords", ""))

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
                if self._check_integration_order(left_coords, payload_coords, right_coords, is_negative, GAP_TOLERANCE):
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
            if self._would_parts_be_offcut_from_arm(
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
            offcut_result = self._would_parts_be_offcut_from_arm(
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
        self,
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
        self,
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

    def _parse_coords(self, coords_str: str) -> Optional[dict]:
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

    def _process_expected_edit(
        self,
        edit: dict[str, Any],
        sample_data: dict[str, Any],
        edit_qc_tsv: str = None,
        sample_report_dir: Path = None,
        edit_qc_categories_tsv: str = None,
    ) -> dict[str, Any]:
        """Process expected edit and find matching variants."""
        target = edit["target"]
        edit_info = edit["edit"]
        edit_id = edit.get("id", "Unknown")

        # Perform read-level integration analysis.
        # Prefer the pipeline's pre-computed categories TSV; fall back to the
        # wide faithful TSV when the categories file is unavailable.
        integration_stats = {}
        if edit_qc_categories_tsv and file_exists(edit_qc_categories_tsv):
            integration_stats = self._analyze_categories_tsv(edit_qc_categories_tsv)
        elif edit_qc_tsv:
            integration_stats = self._analyze_edit_integration_reads(edit_qc_tsv, edit_id)
        # Ensure informative_reads is always present (backward-compat)
        if integration_stats and "informative_reads" not in integration_stats:
            integration_stats["informative_reads"] = (
                integration_stats.get("faithful_integration", 0)
                + integration_stats.get("failed_integration", 0)
                + integration_stats.get("misintegration", 0)
            )

        # Determine which VCF file to search based on edit type and length
        payload_length = len(edit_info.get("payload", ""))
        edit_type = edit_info.get("type")

        if edit_type == "SNV" or (edit_type in ["INS", "DEL"] and payload_length < 50):
            vcf_file_key = "parent_filtered_small_variant_vcf"
        else:
            vcf_file_key = "parent_filtered_sv_vcf"

        # Search for on-target variants
        # we can get `None` length records if BND or complex SVs present
        on_target_variants = self._search_variants_in_region(
            sample_data, vcf_file_key, target["chr"], target["start"], target["end"]
        )

        # Check all variants for length matching (within 5bp tolerance)
        length_matching_variants = [v for v in on_target_variants if abs((v.get("length") or 0) - payload_length) < 5]
        edit_confirmed = len(length_matching_variants) > 0
        multiple_variants_found = len(length_matching_variants) > 1

        # Search for off-target variants using pipeline output
        off_target_variants = []
        off_target_sites_checked = 0
        offtarget_sites = []

        # Parse on-target site from GuideScan CSV if available
        ontarget_site = None
        offtarget_csv = self._get_output("humanwgs_family.offtarget_csv", sample_data.get("sample_idx", 0))
        if offtarget_csv:
            if os.path.exists(offtarget_csv):
                ontarget_site = self._parse_ontarget_from_guidescan_csv(Path(offtarget_csv))

        offtarget_bed = self._get_output("humanwgs_family.offtarget_bed", sample_data.get("sample_idx", 0))
        if offtarget_bed:
            if os.path.exists(offtarget_bed):
                # Parse off-target sites and populate sample_data for use by IGV builder
                offtarget_sites = self._parse_offtarget_bed(Path(offtarget_bed))
                sample_data["offtarget_sites"] = offtarget_sites

                # Write adjusted guide region BED file for IGV (including on-target site)
                if sample_report_dir:
                    adjusted_bed_path = sample_report_dir / "data" / "offtarget" / f"{sample_data['sample_id']}-offtarget-sites.bed"
                    self._write_adjusted_offtarget_bed(offtarget_sites, adjusted_bed_path, ontarget_site)
                    sample_data["offtarget_sites_bed"] = f"data/offtarget/{sample_data['sample_id']}-offtarget-sites.bed"

                # Search for variants in off-target regions (parent-filtered only)
                off_target_variants, off_target_sites_checked, offtarget_sites = (
                    self._search_off_target_variants(sample_data)
                )

        # Ensure offtarget_sites is always set in sample_data
        if "offtarget_sites" not in sample_data:
            sample_data["offtarget_sites"] = []

        concerning_off_target_count = sum(1 for v in off_target_variants if v.get("is_concerning", False))

        # Determine off-target activity based on edit type
        # For large INS/DEL edits: flag if any SVs found at off-target sites
        # For SNV edits: flag if any SVs found OR concerning small variants found at off-target sites
        off_target_activity = False
        sv_found_at_offtarget = any(v.get("type") in ["INS", "DEL", "DUP", "INV", "BND"] for v in off_target_variants)
        concerning_small_variants_found = any(
            v.get("is_concerning", False) and v.get("type") not in ["INS", "DEL", "DUP", "INV", "BND"]
            for v in off_target_variants
        )

        if edit_type in ["INS", "DEL"] and payload_length >= 50:
            # Large INS/DEL: flag if any SVs found
            off_target_activity = sv_found_at_offtarget
        elif edit_type == "SNV":
            # SNV: flag if any SVs found OR concerning small variants found
            off_target_activity = sv_found_at_offtarget or concerning_small_variants_found
        else:
            # Default/fallback: use concerning variant count
            off_target_activity = concerning_off_target_count > 0

        return {
            "edit_id": edit_id,
            "edit_confirmed": edit_confirmed,
            "multiple_variants_found": multiple_variants_found,
            "on_target_variants": on_target_variants,
            "off_target_activity": off_target_activity,
            "guide_sequence": edit_info.get("guide", "N/A"),
            "off_target_sites_checked": off_target_sites_checked,
            "off_target_hits": len(off_target_variants),
            "concerning_off_target_hits": concerning_off_target_count,
            "off_target_variants": off_target_variants,
            "offtarget_sites": offtarget_sites,
            "integration_stats": integration_stats,
        }

    def _search_variants_in_region(
        self,
        sample_data: dict[str, Any],
        vcf_file_key: str,
        chrom: str,
        start: int,
        end: int,
        _indexed_vcf: str = None,
    ) -> list[dict[str, Any]]:
        """Search for variants in a genomic region using bcftools.

        Args:
            _indexed_vcf: Pre-indexed VCF reference for faster repeated queries.
        """
        vcf_file = sample_data.get(vcf_file_key)
        if not file_exists(vcf_file):
            return []
        try:
            lines = BcftoolsHelper.search_region(vcf_file, chrom, start, end,
                                                  _indexed_vcf=_indexed_vcf)
            return self._parse_variant_lines(lines)
        except Exception as e:
            self.logger.error(f"Error searching variants in region {chrom}:{start}-{end}: {e}")
            return []

    def _parse_ontarget_from_guidescan_csv(self, csv_file: Path) -> Optional[dict[str, Any]]:
        """
        Parse on-target site from GuideScan CSV file.
        The on-target site is identified by match_distance == 0.

        Args:
            csv_file: Path to GuideScan CSV output

        Returns:
            Dictionary with on-target site info (chrom, start, end, guide, strand) or None
        """
        if not file_exists(str(csv_file)):
            return None
        try:
            import csv
            with open(csv_file, 'r') as f:
                reader = csv.DictReader(f)
                chrom = ''
                guide_start = 0
                guide_end = 0
                sequence = ''
                strand = ''
                best_match = 3  # find min, just in case intentional mismatches (<3)
                for row in reader:
                    if int(row.get('match_distance', -1)) < best_match:
                        best_match = int(row.get('match_distance', -1))
                        # new candidate on-target site
                        chrom = row.get('match_chrm', '')
                        # adjust -1 for bed zero-indexing
                        position = int(row.get('match_position', 0)) - 1
                        strand = row.get('match_strand', '+')
                        sequence = row.get('match_sequence', '')
                        guide_length = len(sequence) if len(sequence) else 23
                        # making an NGG PAM assumption here
                        guide_start = position + (3 if strand == '-' else 0)
                        guide_end = position + guide_length - 3

                    if best_match == 0:
                        break
                return {
                    'chrom': chrom,
                    'start': guide_start,
                    'end': guide_end,
                    'guide': sequence,
                    'strand': strand
                }
        except Exception as e:
            self.logger.warning(f"Failed to parse on-target site from GuideScan CSV: {e}")

        return None

    def _parse_offtarget_bed(self, bed_file: Path) -> list[dict[str, Any]]:
        """
        Parse off-target sites from BED file and calculate cut sites.

        Args:
            bed_file: Path to off-target BED file

        Returns:
            List of off-target site dicts with keys:
                - chrom: chromosome
                - start: original start position
                - end: original end position
                - guide_start: adjusted guide region start (for 60bp format)
                - guide_end: adjusted guide region end (for 60bp format)
                - strand: strand direction
                - cut_site: predicted cut site position
                - sequence: gRNA sequence (if available)
        """
        if not file_exists(str(bed_file) if bed_file else None):
            return []

        offtarget_sites = []

        try:
            with open(bed_file) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue

                    parts = line.split("\t")
                    if len(parts) < 3:
                        continue

                    chrom = parts[0]
                    start = int(parts[1])
                    end = int(parts[2])
                    sequence = parts[3] if len(parts) > 3 else ""
                    score = parts[4] if len(parts) > 4 else ""
                    strand = parts[5] if len(parts) > 5 else "+"

                    # Detect old format (60bp) vs new format (20bp)
                    region_size = abs(end - start)

                    if region_size == 60:
                        # Old format: adjust by 20bp towards midpoint to get guide region
                        guide_start = start + 20
                        guide_end = end - 20
                    else:
                        # New format (20bp): use as-is (actual gRNA binding site without PAM)
                        guide_start = start
                        guide_end = end

                    # Calculate cut site based on strand
                    # For + strand: 17bp forward from guide start
                    # For - strand: 17bp backward from guide end
                    if strand == "+":
                        cut_site = guide_start + 17
                    else:
                        cut_site = guide_end - 17

                    offtarget_sites.append(
                        {
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "guide_start": guide_start,
                            "guide_end": guide_end,
                            "strand": strand,
                            "cut_site": cut_site,
                            "sequence": sequence,
                            "score": score,
                        }
                    )
        except Exception as e:
            self.logger.error(f"Error parsing off-target BED file: {e}")

        return offtarget_sites

    def _write_adjusted_offtarget_bed(
        self, offtarget_sites: list[dict[str, Any]], output_path: Path, ontarget_site: Optional[dict[str, Any]] = None
    ) -> None:
        """
        Write adjusted guide region BED file for IGV display, including both on-target and off-target sites.

        Args:
            offtarget_sites: List of off-target site dicts from _parse_offtarget_bed
            output_path: Path to write adjusted BED file
            ontarget_site: Optional dict with on-target site info (chrom, start, end, guide, strand)
        """
        try:
            with open(output_path, "w") as f:
                # Write on-target site first if provided
                if ontarget_site:
                    chrom = ontarget_site["chrom"]
                    start = ontarget_site["start"]
                    end = ontarget_site["end"]
                    sequence = ontarget_site.get("guide", "")
                    strand = ontarget_site.get("strand", "+")

                    # Write BED format: chr, start, end, name, score, strand
                    name = f"ON-TARGET_{sequence}_{strand}" if sequence else "ON-TARGET"
                    f.write(f"{chrom}\t{start}\t{end}\t{name}\t1000\t{strand}\n")

                # Write off-target sites
                for site in offtarget_sites:
                    chrom = site["chrom"]
                    guide_start = site["guide_start"]
                    guide_end = site["guide_end"]
                    sequence = site.get("sequence", "")
                    score = site.get("score", "")
                    strand = site.get("strand", "+")

                    # Write BED format: chr, start, end, name, score, strand
                    name = f"{sequence}_{strand}" if sequence else f"guide_{strand}"
                    f.write(f"{chrom}\t{guide_start}\t{guide_end}\t{name}\t{score}\t{strand}\n")
        except Exception as e:
            self.logger.error(f"Error writing adjusted off-target BED file: {e}")

    def _check_p53_pathway(self, sample_data: dict[str, Any]) -> dict[str, Any]:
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

        for gene in P53_PATHWAY_GENES:
            symbol = gene["symbol"]
            chrom = gene["chrom"]
            start = gene["start"]
            end = gene["end"]

            # Small variants: filter by SYMBOL, normalize field names for template
            small_variants = [
                {
                    "chrom": v["CHROM"], "pos": v["POS"], "ref": v["REF"], "alt": v["ALT"],
                    "genotype": v.get("genotype", ""), "depth": v.get("depth", ""),
                    "vaf": v.get("vaf", ""), "family_other_count": v.get("family_other_count"),
                }
                for v in all_small if v.get("SYMBOL") == symbol
            ]

            # SVs: filter by gene name (AnnotSV Gene_name field, "/" delimited)
            sv_variants = [
                {
                    "chrom": v.get("SV_chrom", ""), "pos": v.get("SV_start", ""),
                    "ref": v.get("REF", ""), "alt": v.get("ALT", ""),
                    "genotype": v.get("genotype", ""), "depth": v.get("depth", ""),
                    "vaf": v.get("vaf", ""), "family_other_count": v.get("family_other_count"),
                }
                for v in all_sv if symbol in v.get("Gene_name", "").split("/")
            ]

            # CNV overlaps for this gene (Sawfish bedgraph, already parsed)
            cnv_overlaps = [
                c for c in all_cnv_calls
                if c["chrom"] == chrom and c["start"] < end and c["end"] > start
            ]

            gene_level = 0  # per-gene status level

            # Evaluate FAIL conditions
            if symbol == "TP53":
                for c in cnv_overlaps:
                    if c["copy_number"] == 0:
                        gene_level = max(gene_level, 2)  # FAIL: homozygous deletion
                    elif c["copy_number"] <= P53_DEL_CN_THRESHOLD:
                        gene_level = max(gene_level, 1)  # CAUTION: hemizygous deletion
            if symbol in ("MDM2", "MDM4"):
                for c in cnv_overlaps:
                    if c["copy_number"] > 8:
                        gene_level = max(gene_level, 2)  # FAIL: high-level amplification
                    elif c["copy_number"] > P53_AMP_CN_THRESHOLD:
                        gene_level = max(gene_level, 1)  # CAUTION: gain
            if symbol in ("ATM", "CDKN2A", "CHEK2"):
                for c in cnv_overlaps:
                    if c["copy_number"] <= P53_DEL_CN_THRESHOLD:
                        gene_level = max(gene_level, 1)  # CAUTION: deletion

            # CAUTION conditions for small variants / SVs apply to all genes
            if small_variants:
                gene_level = max(gene_level, 1)
            if sv_variants:
                gene_level = max(gene_level, 1)

            overall_level = max(overall_level, gene_level)

            level_map = {0: "pass", 1: "caution", 2: "fail"}
            status_class_map = {0: "val-good", 1: "val-caution", 2: "val-bad"}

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
                "status": level_map[gene_level],
                "status_class": status_class_map[gene_level],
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

    def _load_tp53_db(self) -> dict[str, Any]:
        """Load precomputed TP53 flaggable mutations from tp53_flaggable.csv.gz.

        Generated by prepare_tp53_db.py: entries passing >= 1 experimental or
        computational LoF criterion, with validated polymorphisms pre-excluded.
        Includes a criteria_met column.

        Returns dict with keys:
          'available': bool — True if DB was found and loaded
          'snv_dict':  {(pos, ref, alt): row} for O(1) exact SNV matching
          'indel_list': [{'parsed': {...}, 'row': {...}}] for range-based indel matching
        Lazily loaded and cached on self._tp53_db_cache.
        """
        if hasattr(self, "_tp53_db_cache"):
            return self._tp53_db_cache

        import gzip as _gzip

        empty = {"available": False, "snv_dict": {}, "indel_list": []}
        db_path = Path(TP53_FLAGGABLE_DB)

        if not db_path.exists():
            self.logger.warning(
                f"TP53 flaggable DB not found: {db_path}. Run prepare_tp53_db.py to generate it."
            )
            self._tp53_db_cache = empty
            return empty

        snv_dict: dict[tuple[int, str, str], dict] = {}
        indel_list: list[dict] = []

        try:
            with _gzip.open(db_path, "rt", newline="") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    g_desc = row.get("g_description_GRCh38", "")
                    parsed = _parse_g_description(g_desc)
                    if parsed is None:
                        continue
                    if parsed["type"] == "snv":
                        key = (parsed["start"], parsed["ref"], parsed["alt"])
                        snv_dict[key] = row
                    else:
                        indel_list.append({"parsed": parsed, "row": row})
        except Exception as e:
            self.logger.warning(f"Failed to load TP53 flaggable DB: {e}")
            self._tp53_db_cache = empty
            return empty

        result = {"available": True, "snv_dict": snv_dict, "indel_list": indel_list}
        self._tp53_db_cache = result
        return result

    def _check_tp53_lof(self, sample_data: dict[str, Any]) -> dict[str, Any]:
        """Check for TP53 Loss of Function mutations using the precomputed flaggable DB.

        Searches parent-filtered small variant VCF for TP53 region variants and matches
        each against the pre-filtered database. SNVs use exact (pos, ref, alt) lookup;
        indels (del, dup, ins, delins) use genomic range overlap.
        DB entries meet any experimental or computational LoF criterion with polymorphisms pre-excluded.

        Returns dict with flagged_variants list, has_findings bool, and db_available bool.
        """
        db = self._load_tp53_db()
        db_available = db["available"]

        if not db_available:
            return {"flagged_variants": [], "has_findings": False, "db_available": False}

        tp53_gene = next((g for g in P53_PATHWAY_GENES if g["symbol"] == "TP53"), None)
        if not tp53_gene:
            return {"flagged_variants": [], "has_findings": False, "db_available": db_available}

        raw_variants = self._search_variants_in_region(
            sample_data, "parent_filtered_small_variant_vcf",
            tp53_gene["chrom"], tp53_gene["start"], tp53_gene["end"],
        )
        tp53_variants = [v for v in raw_variants if _vaf_float(v.get("vaf")) >= 0.15]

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

            vcf_start, vcf_end, vcf_type = _vcf_variant_range(pos, ref, alt)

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

            exp_lof_val = db_match.get("exp_lof", "0") == "1"
            comp_lof_val = db_match.get("comp_lof", "0") == "1"
            flagged_variants.append({
                **variant,
                "tp53_effect": db_match.get("Effect", ""),
                "tp53_codon": db_match.get("Codon_number", ""),
                "tp53_prot": db_match.get("ProtDescription", ""),
                "tp53_hotspot": db_match.get("Hotspot", ""),
                "tp53_transactivation": db_match.get("TransactivationClass", ""),
                "tp53_agvgd": db_match.get("AGVGDClass", ""),
                "tp53_bayesdel": db_match.get("BayesDel", ""),
                "tp53_revel": db_match.get("REVEL", ""),
                "tp53_sift": db_match.get("SIFTClass", ""),
                "tp53_polyphen": db_match.get("Polyphen2", ""),
                "tp53_dne_lof": db_match.get("DNE_LOFclass", ""),
                "tp53_dne": db_match.get("DNEclass", ""),
                "tp53_sf_class": db_match.get("StructureFunctionClass", ""),
                "tp53_effect_group": db_match.get("EffectGroup3", ""),
                "tp53_exp_lof": exp_lof_val,
                "tp53_comp_lof": comp_lof_val,
                "tp53_cosmic_link": db_match.get("COSMIClink", ""),
                "tp53_clinvar_link": db_match.get("CLINVARlink", ""),
            })

        return {
            "flagged_variants": flagged_variants,
            "has_findings": len(flagged_variants) > 0,
            "db_available": db_available,
        }

    def _check_additional_gene_lof(
        self, sample_data: dict[str, Any], gene_config: dict
    ) -> dict[str, Any]:
        """Check for LoF variants in an additional gene of interest (e.g. BCOR).

        Reads the annotated ranked TSV, filters to the target gene and gnomAD AF threshold,
        then applies available LoF classification criteria. Missing annotation columns are
        noted in the result for display in the report.
        """
        import csv as _csv
        import gzip as _gzip

        symbol = gene_config["symbol"]
        gnomad_threshold = gene_config.get("gnomad_af_threshold", 0.0001)

        ranked_tsv = sample_data.get("small_variants_ranked")
        if not ranked_tsv or not file_exists(ranked_tsv):
            return {
                "symbol": symbol,
                "flagged_variants": [],
                "all_variants": [],
                "has_findings": False,
                "tsv_available": False,
                "gnomad_af_threshold": gnomad_threshold,
                "gene_config": gene_config,
            }

        all_variants: list[dict] = []
        try:
            opener = _gzip.open if str(ranked_tsv).endswith(".gz") else open
            with opener(ranked_tsv, "rt", newline="") as f:
                reader = _csv.DictReader(f, delimiter="\t")
                for row in reader:
                    if row.get("SYMBOL", "").strip() != symbol:
                        continue
                    if row.get("PICK", "").strip() != "1":
                        continue

                    # gnomAD rarity prefilter
                    try:
                        af = float(row.get("gnomADg_AF", "") or "")
                        if af >= gnomad_threshold:
                            continue
                    except (ValueError, TypeError):
                        pass  # missing AF passes prefilter

                    # VAF filter (parse from FORMAT/sample columns)
                    fmt = row.get("FORMAT", "")
                    samp = row.get("sample", "")
                    _, _, vaf_str, _ = self._parse_variant_format(fmt, samp)
                    try:
                        if _vaf_float(vaf_str) < 0.15:
                            continue
                    except Exception:
                        pass

                    all_variants.append(row)
        except Exception as e:
            self.logger.error(f"Error reading ranked TSV for {symbol} LoF check: {e}")

        flagged_variants = []
        for v in all_variants:
            classification = classify_bcor_variant(v)
            if classification["exp_lof"] or classification["comp_lof"]:
                flagged_variants.append({**v, **classification})

        # Pathway gene integrity (uses the same variant/CNV data as the variant report)
        pathway_gene_results = []
        all_small = sample_data.get("small_variants", [])
        all_sv = sample_data.get("structural_variants", [])
        all_cnv = sample_data.get("cnv_calls") or []
        level_map = {0: "pass", 1: "caution", 2: "fail"}
        status_class_map = {0: "val-good", 1: "val-caution", 2: "val-bad"}

        for pg in gene_config.get("functional_partner_genes", []):
            pg_symbol = pg["symbol"]
            pg_chrom = pg["chrom"]
            pg_start = pg["start"]
            pg_end = pg["end"]

            pg_small = [
                {
                    "chrom": v["CHROM"], "pos": v["POS"], "ref": v["REF"], "alt": v["ALT"],
                    "genotype": v.get("genotype", ""), "depth": v.get("depth", ""),
                    "vaf": v.get("vaf", ""), "family_other_count": v.get("family_other_count"),
                }
                for v in all_small if v.get("SYMBOL") == pg_symbol
            ]
            pg_sv = [
                {
                    "chrom": v.get("SV_chrom", ""), "pos": v.get("SV_start", ""),
                    "ref": v.get("REF", ""), "alt": v.get("ALT", ""),
                    "genotype": v.get("genotype", ""), "depth": v.get("depth", ""),
                    "vaf": v.get("vaf", ""), "family_other_count": v.get("family_other_count"),
                }
                for v in all_sv if pg_symbol in v.get("Gene_name", "").split("/")
            ]
            pg_cnv = [
                c for c in all_cnv
                if c["chrom"] == pg_chrom and c["start"] < pg_end and c["end"] > pg_start
            ]

            pg_level = 1 if (pg_small or pg_sv or pg_cnv) else 0
            pathway_gene_results.append({
                "symbol": pg_symbol,
                "chrom": pg_chrom,
                "start": pg_start,
                "end": pg_end,
                "role": pg.get("note", ""),
                "small_variants": pg_small,
                "sv_variants": pg_sv,
                "cnv_overlaps": pg_cnv,
                "status": level_map[pg_level],
                "status_class": status_class_map[pg_level],
            })

        return {
            "symbol": symbol,
            "flagged_variants": flagged_variants,
            "all_variants": all_variants,
            "has_findings": len(flagged_variants) > 0,
            "tsv_available": True,
            "gnomad_af_threshold": gnomad_threshold,
            "gene_config": gene_config,
            "pathway_gene_results": pathway_gene_results,
        }

    def generate_lof_report(
        self, sample_data: dict[str, Any], sample_report_dir: Path
    ) -> dict[str, Any]:
        """Generate Loss of Function HTML report (TP53, BCOR, and p53 pathway genes)."""
        template = self.jinja_env.get_template("lof-template.html.jinja")

        # Use pre-computed p53 data if available (from generate_sample_reports pre-IGV step)
        p53_data = sample_data.pop("_cached_p53_data", None) or self._check_p53_pathway(sample_data)
        tp53_lof_data = self._check_tp53_lof(sample_data)
        additional_gene_lof = [
            self._check_additional_gene_lof(sample_data, gene_config)
            for gene_config in LOF_ADDITIONAL_GENES
        ]

        # Ensure p53_pathway_variants are set (already done if pre-computed)
        if "p53_pathway_variants" not in sample_data:
            p53_pathway_variants = []
            for gene_result in p53_data["gene_results"]:
                p53_pathway_variants.extend(gene_result["small_variants"])
                p53_pathway_variants.extend(gene_result["sv_variants"])
            sample_data["p53_pathway_variants"] = p53_pathway_variants

        igv_data = self._prepare_igv_tracks(sample_data, sample_report_dir)

        context = self._base_context(sample_data, "lof")
        context["page_title"] = "Loss of Function Analysis"
        context.update({
            "p53_pathway": p53_data,
            "tp53_lof": tp53_lof_data,
            "additional_gene_lof": additional_gene_lof,
            **self._build_igv_context(igv_data),
        })
        output_file = self._write_html_report(template, context, sample_report_dir / "lof.html")

        return {
            "report_path": str(output_file),
            "p53_data": p53_data,
            "tp53_lof_data": tp53_lof_data,
            "additional_gene_lof_data": additional_gene_lof,
        }

    def _search_off_target_variants(self, sample_data: dict[str, Any]) -> tuple:
        """
        Search for variants in off-target regions using parent-filtered VCF files only.

        Uses offtarget_sites from sample_data (should be pre-populated by _parse_offtarget_bed).
        - SVs are included when either breakpoint (start or end) is within 100bp of the cut site (C2B distance)
        - Small variants are searched within 20bp of the cut site

        Args:
            sample_data: Sample data dict with offtarget_sites and parent-filtered VCF paths

        Returns:
            Tuple of (all_variants, sites_checked_count, offtarget_sites)
        """
        import tempfile
        from collections import defaultdict

        small_vcf = sample_data.get("parent_filtered_small_variant_vcf")
        sv_vcf = sample_data.get("parent_filtered_sv_vcf")

        offtarget_sites = sample_data.get("offtarget_sites", [])

        if not offtarget_sites:
            return [], 0, []

        # Initialize per-site counts
        for site in offtarget_sites:
            site["small_variant_count"] = 0
            site["sv_count"] = 0

        all_variants = []

        # Group sites by chromosome for O(sites_on_chrom) attribution per variant
        sites_by_chrom: dict[str, list] = defaultdict(list)
        for site in offtarget_sites:
            sites_by_chrom[site["chrom"]].append(site)

        try:
            small_bed_path = None
            try:
                with tempfile.NamedTemporaryFile(
                    mode="w", suffix=".small.bed", delete=False
                ) as f:
                    small_bed_path = f.name
                    for site in sorted(offtarget_sites, key=lambda s: (s["chrom"], s["cut_site"])):
                        cut = site["cut_site"]
                        f.write(f"{site['chrom']}\t{max(0, cut - 20)}\t{cut + 20}\n")

                # Batch query: 1 bcftools call covers all small-variant windows
                if file_exists(small_vcf):
                    for line in BcftoolsHelper.search_bed_regions(small_vcf, small_bed_path):
                        fields = line.split("\t")
                        if len(fields) < 2:
                            continue
                        var_chrom, var_pos = fields[0], int(fields[1])
                        best_site, best_dist = None, float("inf")
                        for site in sites_by_chrom.get(var_chrom, []):
                            dist = abs(var_pos - site["cut_site"])
                            if dist <= 20 and dist < best_dist:
                                best_dist, best_site = dist, site
                        if best_site:
                            best_site["small_variant_count"] += 1
                            parsed = self._parse_variant_lines([line])
                            for var in parsed:
                                var["nearest_cut_site"] = best_site["cut_site"]
                            all_variants.extend(parsed)

                # SV overlap query: read all SVs and filter by interval overlap in Python.
                # BED-region queries (bcftools -R) are unreliable for PAV-called SVs because
                # PAV sets INFO/END=POS, so bcftools cannot determine the true record span.
                # The parent-filtered SV VCF is small (~hundreds of records), so a full scan
                # is fast and avoids missing large INVs/DELs that start before the guide region.
                if file_exists(sv_vcf):
                    for line in BcftoolsHelper.run_bcftools_view(sv_vcf).splitlines():
                        if not line.strip():
                            continue
                        fields = line.split("\t")
                        if len(fields) < 8:
                            continue
                        var_chrom, var_pos, info_field = fields[0], int(fields[1]), fields[7]
                        # Compute the reference-span end of the SV.
                        # Use INFO/END only when it is strictly greater than POS; PAV sets
                        # END=POS so fall back to POS + |SVLEN| for all such records.
                        info_kv: dict[str, str] = {}
                        for info_item in info_field.split(";"):
                            if "=" in info_item:
                                k, v = info_item.split("=", 1)
                                info_kv[k] = v
                        var_end = var_pos
                        end_val = info_kv.get("END")
                        if end_val is not None:
                            try:
                                end_int = int(end_val)
                                if end_int > var_pos:
                                    var_end = end_int
                            except ValueError:
                                pass
                        if var_end == var_pos and "SVLEN" in info_kv:
                            try:
                                var_end = var_pos + abs(int(info_kv["SVLEN"]))
                            except ValueError:
                                pass
                        best_site, best_c2b = None, float("inf")
                        for site in sites_by_chrom.get(var_chrom, []):
                            # C2B: cut-to-breakpoint distance; either start or end breakpoint within 100bp
                            c2b = min(abs(var_pos - site["cut_site"]), abs(var_end - site["cut_site"]))
                            if c2b <= 100 and c2b < best_c2b:
                                best_c2b, best_site = c2b, site
                        if best_site:
                            best_site["sv_count"] += 1
                            parsed = self._parse_variant_lines([line])
                            for var in parsed:
                                var["nearest_cut_site"] = best_site["cut_site"]
                                var["ot_distance"] = best_c2b
                            all_variants.extend(parsed)

            finally:
                if small_bed_path:
                    try:
                        os.remove(small_bed_path)
                    except Exception:
                        pass

        except Exception as e:
            self.logger.error(f"Error analyzing off-target sites: {e}")

        # Calculate distance to nearest cut site for small variants (SVs already have ot_distance set as C2B)
        for variant in all_variants:
            if "ot_distance" not in variant and "nearest_cut_site" in variant:
                var_pos = int(variant.get("pos", 0))
                cut_site = variant["nearest_cut_site"]
                variant["ot_distance"] = abs(var_pos - cut_site)

        # Mark variants that appear in concerning variant lists
        all_variants = self._mark_concerning_variants(all_variants, sample_data)

        return all_variants, len(offtarget_sites), offtarget_sites

    def _mark_concerning_variants(
        self, variants: list[dict[str, Any]], sample_data: dict[str, Any]
    ) -> list[dict[str, Any]]:
        """Mark variants that appear in the concerning variant lists."""
        # Build a set of concerning variant identifiers for quick lookup
        concerning_ids = set()

        if "small_variants" in sample_data:
            for var in sample_data["small_variants"]:
                # Use chrom:pos as identifier for small variants
                chrom = var.get("CHROM", "")
                pos = var.get("POS", "")
                if chrom and pos:
                    concerning_ids.add(f"{chrom}:{pos}")

        if "structural_variants" in sample_data:
            for var in sample_data["structural_variants"]:
                # Use chrom:start for structural variants
                chrom = var.get("SV_chrom", "")
                pos = var.get("SV_start", "")
                if chrom and pos:
                    concerning_ids.add(f"{chrom}:{pos}")

        # Mark each variant if it's concerning
        for variant in variants:
            chrom = variant.get("chrom", "")
            pos = variant.get("pos", "")
            variant_id = f"{chrom}:{pos}"
            variant["is_concerning"] = variant_id in concerning_ids

        return variants

    def _parse_variant_lines(self, lines: list[str]) -> list[dict[str, Any]]:
        """Parse variant lines from bcftools output."""
        variants = []
        for line in lines:
            fields = line.split("\t")
            if len(fields) < 10:
                continue

            chrom, pos, _, ref, alt, _, _, info, format_field, sample_field = fields[:10]

            genotype, depth, vaf, gq = self._parse_variant_format(format_field, sample_field)

            length, var_type = self._calculate_variant_length_and_type(ref, alt, info)

            # Parse INFO/COUNT, homalt, hetalt to determine family sample count.
            # COUNT undercounts large SVs when truvari can't match them across all samples,
            # so take max(COUNT, len(homalt) + len(hetalt)) as the effective count.
            info_count = None
            homalt_count = 0
            hetalt_count = 0
            for info_item in info.split(";"):
                if info_item.startswith("COUNT="):
                    try:
                        info_count = int(info_item.split("=", 1)[1])
                    except (ValueError, IndexError):
                        pass
                elif info_item.startswith("homalt="):
                    val = info_item.split("=", 1)[1]
                    homalt_count = len(val.split(",")) if val else 0
                elif info_item.startswith("hetalt="):
                    val = info_item.split("=", 1)[1]
                    hetalt_count = len(val.split(",")) if val else 0
            alt_count = homalt_count + hetalt_count
            if info_count is not None and alt_count > info_count:
                info_count = alt_count
            elif info_count is None and alt_count > 0:
                info_count = alt_count

            variants.append(
                {
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "length": length,
                    "type": var_type,
                    "genotype": genotype,
                    "depth": depth,
                    "vaf": vaf,
                    "gq": gq,
                    "count": info_count,
                    # Number of OTHER family/cohort samples carrying this variant (excludes
                    # this sample). A proxy for sibling recurrence: per-sample carrier identity
                    # is unavailable for small variants, so the family-wide COUNT is used.
                    "family_other_count": max((info_count or 1) - 1, 0),
                    "is_concerning": False,  # Will be set by _mark_concerning_variants
                }
            )
        return variants

    def generate_summary_report(
        self,
        sample_data: dict[str, Any],
        sample_report_dir: Path,
        qc_status: dict[str, str],
        p53_report_data: Optional[dict[str, Any]] = None,
        loh_data: Optional[dict[str, Any]] = None,
    ) -> str:
        """Generate summary HTML report for a sample."""
        template = self.jinja_env.get_template("summary-template.html.jinja")

        cnvpytor_plot_path = ""
        # Prefer the custom-generated plot (written by generate_cnv_report)
        sample_id = sample_data["sample_id"]
        custom_plot = sample_report_dir / "resources" / "plots" / f"{sample_id}.cnvpytor.manhattan.png"
        if custom_plot.exists():
            cnvpytor_plot_path = f"resources/plots/{sample_id}.cnvpytor.manhattan.png"
        elif sample_data.get("cnvpytor_manhattan_plot"):
            cnvpytor_plot_path = self._copy_plot_file(
                sample_data["cnvpytor_manhattan_plot"],
                sample_report_dir,
                f"{sample_id}.cnvpytor.manhattan",
            )

        context = self._base_context(sample_data, "summary")
        context.update({
            "qc_status": qc_status,
            "p53_report": p53_report_data,
            "loh_data": loh_data,
            "cnvpytor_manhattan_plot": cnvpytor_plot_path,
        })

        return self._write_html_report(template, context, sample_report_dir / "summary.html")

    def _parse_cnv_calls(self, cnv_bedgraph_path: str) -> list[dict[str, Any]]:
        """Parse CNV calls from bedgraph and calculate percentage of chromosome."""
        # HG38 chromosome sizes
        chrom_sizes = {
            "chr1": 248956422,
            "chr2": 242193529,
            "chr3": 198295559,
            "chr4": 190214555,
            "chr5": 181538259,
            "chr6": 170805979,
            "chr7": 159345973,
            "chr8": 145138636,
            "chr9": 138394717,
            "chr10": 133797422,
            "chr11": 135086622,
            "chr12": 133275309,
            "chr13": 114364328,
            "chr14": 107043718,
            "chr15": 101991189,
            "chr16": 90338345,
            "chr17": 83257441,
            "chr18": 80373285,
            "chr19": 58617616,
            "chr20": 64444167,
            "chr21": 46709983,
            "chr22": 50818468,
            "chrX": 156040895,
            "chrY": 57227415,
        }

        if not file_exists(cnv_bedgraph_path):
            return []

        cnv_calls = []
        try:
            df = pl.read_csv(
                cnv_bedgraph_path,
                separator="\t",
                has_header=False,
                new_columns=["chrom", "start", "end", "copy_number"],
            )

            # Filter to non-diploid regions only
            df = df.filter(pl.col("copy_number") != 2)

            for row in df.iter_rows(named=True):
                chrom = row["chrom"]

                # Skip non-main chromosomes
                if chrom not in chrom_sizes:
                    continue

                start = row["start"]
                end = row["end"]
                copy_number = row["copy_number"]
                size = end - start

                chrom_size = chrom_sizes[chrom]
                pct_of_chrom = size / chrom_size * 100

                cnv_calls.append(
                    {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "size": size,
                        "copy_number": copy_number,
                        "pct_of_chrom": pct_of_chrom,
                    }
                )

        except Exception as e:
            self.logger.error(f"Error parsing CNV calls from {cnv_bedgraph_path}: {e}")

        return cnv_calls

    def _calculate_overlap_coverage(
        self, call: dict[str, Any], parent_calls: list[dict[str, Any]]
    ) -> tuple[float, Optional[int]]:
        """Calculate maximum coverage of a CNV call by overlapping parent CNV calls.

        Returns:
            Tuple of (coverage_percentage, parent_copy_number)
            parent_copy_number is the CN of the maximally overlapping parent call, or None if no overlap
        """
        if not parent_calls:
            return 0.0, None

        call_chrom = call["chrom"]
        call_start = call["start"]
        call_end = call["end"]
        call_size = call["size"]

        max_overlap = 0
        best_parent_cn = None

        for parent_call in parent_calls:
            # Only check same chromosome
            if parent_call["chrom"] != call_chrom:
                continue

            # Calculate overlap
            overlap_start = max(call_start, parent_call["start"])
            overlap_end = min(call_end, parent_call["end"])

            if overlap_start < overlap_end:
                overlap_size = overlap_end - overlap_start
                if overlap_size > max_overlap:
                    max_overlap = overlap_size
                    best_parent_cn = parent_call["copy_number"]

        coverage_pct = (max_overlap / call_size * 100) if call_size > 0 else 0.0
        return coverage_pct, best_parent_cn

    def generate_cnv_report(self, sample_data: dict[str, Any], sample_report_dir: Path) -> str:
        """Generate CNV HTML report for a sample."""
        template = self.jinja_env.get_template("cnv-report-template.html.jinja")

        # Generate custom CNVpytor manhattan plot from pytor file
        sample_id = sample_data["sample_id"]
        cnvpytor_manhattan = ""
        pytor_file = sample_data.get("cnvpytor_pytor_file")
        if pytor_file and file_exists(pytor_file):
            # Parse edit target for annotation line
            edit_chrom = None
            edit_pos = None
            expect_edit_path = sample_data.get("expect_edit")
            if expect_edit_path and file_exists(expect_edit_path):
                try:
                    with open(expect_edit_path) as f:
                        edit_json = json.load(f)
                    first_target = edit_json.get("edits", [{}])[0].get("target", {})
                    edit_chrom = first_target.get("chr")
                    edit_pos = first_target.get("start")
                except Exception as e:
                    self.logger.warning(f"Could not parse expected edit for manhattan annotation: {e}")

            difficult_intervals = self._load_difficult_mapping_regions(LOWMAP_SEGDUP_BED)
            cnvpytor_manhattan = CNVpytorManhattanPlot(pytor_file).generate(
                sample_id=sample_id,
                output_dir=sample_report_dir,
                sex=sample_data.get("sex", "FEMALE"),
                edit_chrom=edit_chrom,
                edit_pos=edit_pos,
                difficult_intervals=difficult_intervals or None,
            )
        elif sample_data.get("cnvpytor_manhattan_plot"):
            # Fall back to copying the upstream-generated plot
            cnvpytor_manhattan = self._copy_plot_file(
                sample_data["cnvpytor_manhattan_plot"],
                sample_report_dir,
                f"{sample_id}.cnvpytor.manhattan",
            )

        cnv_calls = self._parse_cnv_calls(sample_data.get("cnv_bedgraph"))

        # Find parent
        parent_sample_id = self._find_parent_sample_id(sample_data)
        parent_cnv_calls: list[dict[str, Any]] = []
        if parent_sample_id:
            parent_idx = None
            for idx, sample in enumerate(self.samples):
                if sample["sample_id"] == parent_sample_id:
                    parent_idx = idx
                    break
            if parent_idx is not None:
                parent_cnv_bedgraph = self._get_output("humanwgs_family.sv_copynum_bedgraph", parent_idx)
                if parent_cnv_bedgraph:
                    parent_cnv_calls = self._parse_cnv_calls(parent_cnv_bedgraph)

        # Parse annotation sources
        phased_sv_vcf = sample_data.get("phased_sv_vcf")
        tertiary_vcf = self._rewrite_path(self._safe_get_output("humanwgs_family.tertiary_sv_filtered_vcf", -1)) or None
        cnvpytor_tsv = sample_data.get("cnvpytor_calls_tsv")

        phased_svs = parse_phased_sv_vcf(phased_sv_vcf) if phased_sv_vcf else []
        tertiary_genes = parse_tertiary_sv_vcf_genes(tertiary_vcf) if tertiary_vcf else []
        cnvpytor_calls_parsed = parse_cnvpytor_calls(cnvpytor_tsv) if cnvpytor_tsv else []
        annotsv_tsv = sample_data.get("sv_annotated_tsv")
        annotsv_genes = parse_annotsv_genes(annotsv_tsv) if annotsv_tsv else []

        # GFF3 gene index — parsed once and cached on the instance
        if not hasattr(self, "_gff3_gene_index"):
            self._gff3_gene_index = parse_gff3_protein_coding_genes(ENSEMBL_GFF3)

        # Annotate: adds bp_evidence, genes, cnvpytor_match, inherited, parent_coverage
        cnv_calls = annotate_cnv_calls(
            cnv_calls, phased_svs, tertiary_genes, cnvpytor_calls_parsed, parent_cnv_calls,
            annotsv_records=annotsv_genes,
            gff3_gene_index=self._gff3_gene_index,
        )

        # Add difficult-mapping flag
        difficult_intervals = self._load_difficult_mapping_regions(LOWMAP_SEGDUP_BED)
        for call in cnv_calls:
            midpoint = (call["start"] + call["end"]) // 2
            call["difficult_mapping"] = self._is_difficult_mapping(call["chrom"], midpoint, difficult_intervals)

        sample_data["cnv_calls"] = cnv_calls

        igv_data = self._prepare_igv_tracks(sample_data, sample_report_dir)

        cnv_summary = sample_data.get("cnv_summary", {})
        extra_info_rows = []
        if cnv_summary:
            extra_info_rows = [
                {"label": "Total CNV Calls", "value": cnv_summary.get("total_calls", 0)},
                {"label": "Deletions", "value": cnv_summary.get("deletions", 0)},
                {"label": "Duplications", "value": cnv_summary.get("duplications", 0)},
                {"label": "Total Autosome Length Affected", "value": f"{cnv_summary.get('total_autosome_bp', 0):,} bp"},
            ]

        context = self._base_context(sample_data, "cnv")
        context["page_title"] = "Copy Number Variation Report"
        context["extra_info_rows"] = extra_info_rows
        context.update({
            "parent_sample_id": parent_sample_id,
            "cnvpytor_manhattan_plot": cnvpytor_manhattan,
            "cnv_calls": cnv_calls,
            **self._build_igv_context(igv_data),
        })

        return self._write_html_report(template, context, sample_report_dir / "cnv-report.html")

    def _write_edit_summary_tsv(self, summary_data: list[dict[str, Any]], output_path: Path) -> None:
        """
        Write edit summary data to TSV file.

        Args:
            summary_data: List of dicts with keys: sample_id, faithful_edit, no_edit,
                         misintegration, inconclusive, off_target_variants,
                         flagged_off_target_variants, loh_upstream_intact,
                         loh_downstream_intact, tp53_lof_flagged
            output_path: Path to output TSV file
        """
        with open(output_path, "w") as f:
            f.write(
                "sample\tinformative_reads\tfaithful_edit\tno_edit\tmisintegration\tinconclusive\t"
                "off_target_variants\tflagged_off_target_variants\t"
                "loh_upstream_intact\tloh_downstream_intact\ttp53_lof_flagged\n"
            )

            for row in summary_data:
                f.write(
                    f"{row['sample_id']}\t"
                    f"{row.get('informative_reads', row['faithful_edit'] + row['no_edit'] + row['misintegration'])}\t"
                    f"{row['faithful_edit']}\t"
                    f"{row['no_edit']}\t"
                    f"{row['misintegration']}\t"
                    f"{row['inconclusive']}\t"
                    f"{row['off_target_variants']}\t"
                    f"{row['flagged_off_target_variants']}\t"
                    f"{row.get('loh_upstream_intact', '')}\t"
                    f"{row.get('loh_downstream_intact', '')}\t"
                    f"{row['tp53_lof_flagged']}\n"
                )

    def generate_sample_reports(self, sample_indexes: Optional[list[int]] = None) -> list[str]:
        """Generate reports for all samples using configuration."""
        self.output_dir.mkdir(parents=True, exist_ok=True)
        generated_reports = []
        edit_summary_data = []

        if sample_indexes is None:
            sample_indexes = range(len(self.samples))

        for sample_idx in sample_indexes:
            self.phase_timer.reset()
            self._igv_cache = {}  # Clear IGV cache for each sample

            # Extract basic sample data first (without parsing variants)
            with self.phase_timer.timer("extract_sample_data"):
                sample_data = self.extract_sample_data(sample_idx)
            sample_data["sample_idx"] = sample_idx
            sample_data["expect_edit"] = self.samples[sample_idx].get("expected_edit")
            sample_id = sample_data["sample_id"]

            self.logger.info(f"Generating reports for sample: {sample_id}")

            # Create sample report directory with full structure
            sample_report_dir = self.output_dir / f"{sample_id}_report"
            sample_report_dir.mkdir(exist_ok=True)
            self._create_report_directories(sample_report_dir)

            # Copy data files first
            with self.phase_timer.timer("copy_data_files"):
                try:
                    file_mapping = self._copy_data_files(sample_data, sample_report_dir)
                    self.logger.info(f"Copied {len(file_mapping)} data files to report directory")

                    # Update sample_data with destination paths for files that need to be queried
                    if "depth_bed" in file_mapping:
                        sample_data["mosdepth_region_bed"] = str(sample_report_dir / file_mapping["depth_bed"])
                    if "edit_msa_clustal" in file_mapping:
                        sample_data["edit_msa_clustal"] = str(sample_report_dir / file_mapping["edit_msa_clustal"])
                except Exception as e:
                    self.logger.error(f"Error copying data files for {sample_id}: {e}")

            # Now parse variants with the destination mosdepth bed path
            with self.phase_timer.timer("parse_variants"):
                mosdepth_bed = sample_data.get("mosdepth_region_bed", "")
                self.logger.debug(
                    f"Loading difficult mapping regions from LOWMAP_SEGDUP_BED={LOWMAP_SEGDUP_BED!r} "
                    f"(abs: {os.path.abspath(LOWMAP_SEGDUP_BED)!r})"
                )
                difficult_mapping_intervals = self._load_difficult_mapping_regions(LOWMAP_SEGDUP_BED)
                parent_vcf = sample_data.get("parent_filtered_small_variant_vcf")
                parent_genotypes = self._load_parent_genotypes(parent_vcf) if parent_vcf else {}
                sample_data["small_variants"] = self._parse_small_variants(
                    sample_data.get("small_variants_concerning"),
                    mosdepth_bed=mosdepth_bed,
                    difficult_mapping_intervals=difficult_mapping_intervals,
                    parent_genotypes=parent_genotypes,
                )
                ccg_data = self._parse_ccg_ranked_variants(
                    sample_data.get("sv_annotated_ccg_ranked", ""), sample_idx=sample_idx
                )
                sample_data["structural_variants"] = self._parse_structural_variants(
                    sample_data.get("structural_variants_concerning"),
                    sample_idx=sample_idx,
                    mosdepth_bed=mosdepth_bed,
                )
                sv_vcf = sample_data.get("parent_filtered_sv_vcf")
                sv_family_counts = self._load_sv_family_counts(sv_vcf) if sv_vcf else {}
                for variant in sample_data["structural_variants"]:
                    annotsv_id = variant.get("AnnotSV_ID", "")
                    if annotsv_id in ccg_data:
                        variant["ccg_details"] = ccg_data[annotsv_id]
                    sv_chrom = variant.get("SV_chrom", "")
                    sv_key = (
                        sv_chrom[3:] if sv_chrom.startswith("chr") else sv_chrom,
                        str(variant.get("SV_start", "")),
                    )
                    variant["family_other_count"] = sv_family_counts.get(sv_key)
                sample_data.update(self._calculate_parent_filtering_stats(sample_data))

            # Pre-populate data needed for complete IGV notable regions so
            # the single cached _prepare_igv_tracks call has all region sources.
            with self.phase_timer.timer("pre_igv_data"):
                # CNV calls (needed for CNV breakpoint regions in IGV)
                cnv_bedgraph = self._get_output("humanwgs_family.sv_copynum_bedgraph", sample_idx)
                if cnv_bedgraph:
                    sample_data["cnv_bedgraph"] = cnv_bedgraph
                    sample_data["cnv_calls"] = self._parse_cnv_calls(cnv_bedgraph)

                # LoF gene pathway variants (needed for p53 gene regions in IGV)
                p53_data = self._check_p53_pathway(sample_data)
                p53_pathway_variants = []
                for gene_result in p53_data["gene_results"]:
                    p53_pathway_variants.extend(gene_result["small_variants"])
                    p53_pathway_variants.extend(gene_result["sv_variants"])
                sample_data["p53_pathway_variants"] = p53_pathway_variants
                sample_data["_cached_p53_data"] = p53_data

            qc_status = {"on_target": "NOT EVALUATED", "off_target": "NOT EVALUATED"}
            edit_validation_result = None
            p53_report_result = None

            for report_config in REPORT_GENERATORS:
                # Check if report should be generated
                if not report_config.get("required", True):
                    condition = report_config.get("condition")
                    if condition and not condition(sample_data):
                        continue

                # Derive phase name from method, e.g. "generate_cnv_report" -> "cnv_report"
                phase_name = report_config["method"].removeprefix("generate_")

                try:
                    with self.phase_timer.timer(phase_name):
                        if report_config.get("needs_cnv_data"):
                            data = self.extract_cnv_data(sample_idx)
                            # Carry expect_edit so header navbar shows Edit Validation link
                            data["expect_edit"] = sample_data.get("expect_edit")
                        else:
                            data = sample_data

                        method = getattr(self, report_config["method"])
                        result = method(data, sample_report_dir)

                    # Handle result based on return type
                    if report_config.get("returns_qc_status"):
                        # Edit validation returns dict with report_path and qc_status
                        if result.get("report_path"):
                            generated_reports.append(result["report_path"])
                            qc_status = result["qc_status"]
                            edit_validation_result = result
                            self.logger.info(f"Generated: {result['report_path']}")
                    elif report_config.get("returns_p53_data"):
                        # LoF report returns dict with report_path and p53/lof data
                        if result.get("report_path"):
                            generated_reports.append(result["report_path"])
                            p53_report_result = result
                            self.logger.info(f"Generated: {result['report_path']}")
                    else:
                        generated_reports.append(result)
                        self.logger.info(f"Generated: {result}")

                except Exception as e:
                    self.logger.error(f"Error generating {report_config['name']} for {sample_id}: {e}")

            # Generate summary report (always last, needs QC status)
            with self.phase_timer.timer("summary_report"):
                try:
                    summary_report = self.generate_summary_report(
                        sample_data, sample_report_dir, qc_status,
                        p53_report_data=p53_report_result,
                        loh_data=edit_validation_result.get("loh_data") if edit_validation_result else None,
                    )
                    generated_reports.append(summary_report)
                    self.logger.info(f"Generated: {summary_report}")
                except Exception as e:
                    self.logger.error(f"Error generating summary report for {sample_id}: {e}")

            # Log and save phase timing if profiling is enabled
            self.phase_timer.log_summary(self.logger, sample_id)
            self.phase_timer.save_jsonl(self.output_dir / "profile.jsonl", sample_id, self.version)

            # Collect edit summary data for TSV
            if edit_validation_result:
                integration_stats = edit_validation_result.get("integration_stats", {})
                tp53_lof_flagged = len(
                    (p53_report_result or {}).get("tp53_lof_data", {}).get("flagged_variants", [])
                )
                summary_row = {
                    "sample_id": sample_id,
                    "informative_reads": integration_stats.get("informative_reads", 0),
                    "faithful_edit": integration_stats.get("faithful_integration", 0),
                    "no_edit": integration_stats.get("failed_integration", 0),
                    "misintegration": integration_stats.get("misintegration", 0),
                    "inconclusive": integration_stats.get("insufficient_evidence", 0),
                    "off_target_variants": edit_validation_result.get("off_target_hits", 0),
                    "flagged_off_target_variants": edit_validation_result.get("concerning_off_target_hits", 0),
                    "loh_upstream_intact": self._safe_get_output(
                        "humanwgs_family.loh_het_intact_upstream_ratio", sample_idx
                    ) or "",
                    "loh_downstream_intact": self._safe_get_output(
                        "humanwgs_family.loh_het_intact_downstream_ratio", sample_idx
                    ) or "",
                    "tp53_lof_flagged": tp53_lof_flagged,
                }
                edit_summary_data.append(summary_row)

        # Write edit summary TSV if we have any data
        if edit_summary_data:
            summary_tsv_path = self.output_dir / "edit-summary.tsv"
            self._write_edit_summary_tsv(edit_summary_data, summary_tsv_path)
            self.logger.info(f"Generated edit summary: {summary_tsv_path}")

        return generated_reports
