#!/usr/bin/env python3
"""
WGS QC Report Generation System

Generates HTML reports for WGS CRISPR editing QC pipeline results.
Supports multiple samples and flexible path rewriting.
"""

import json
import os
import sys
import argparse
import shutil
import logging
import csv
import subprocess
from pathlib import Path
from typing import Dict, List, Any, Optional
from jinja2 import Template, Environment, FileSystemLoader
import matplotlib

matplotlib.use("Agg")  # Use non-interactive backend
import matplotlib.pyplot as plt
import polars as pl
from datetime import datetime
from contextlib import contextmanager


class BcftoolsHelper:
    """Utility class for bcftools operations."""

    @staticmethod
    def run_bcftools_view(vcf_file: str, extra_args: List[str] = None) -> str:
        """Run bcftools view with common arguments."""
        cmd = ["bcftools", "view", "-H"]
        if extra_args:
            cmd.extend(extra_args)
        cmd.append(vcf_file)

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if result.returncode != 0:
            raise RuntimeError(f"bcftools failed: {result.stderr}")
        return result.stdout

    @staticmethod
    def count_variants(vcf_file: str) -> int:
        """Count variants in VCF file."""
        if not vcf_file or not os.path.exists(vcf_file):
            return 0
        try:
            output = BcftoolsHelper.run_bcftools_view(vcf_file)
            return len([line for line in output.strip().split("\n") if line.strip()])
        except Exception:
            return 0

    @staticmethod
    def search_region(vcf_file: str, chrom: str, start: int, end: int) -> List[str]:
        """Search variants in genomic region."""
        with BcftoolsHelper._temp_index(vcf_file) as indexed_vcf:
            region = f"{chrom}:{start}-{end}"
            output = BcftoolsHelper.run_bcftools_view(indexed_vcf, ["-r", region])
            return [line for line in output.strip().split("\n") if line.strip()]

    @staticmethod
    def search_bed_regions(vcf_file: str, bed_file: str) -> List[str]:
        """Search variants in BED file regions."""
        with BcftoolsHelper._temp_index(vcf_file) as indexed_vcf:
            output = BcftoolsHelper.run_bcftools_view(indexed_vcf, ["-R", bed_file])
            return [line for line in output.strip().split("\n") if line.strip()]

    @staticmethod
    @contextmanager
    def _temp_index(vcf_file: str):
        """Context manager for temporary VCF index."""
        temp_index = f"/tmp/{os.path.basename(vcf_file)}.{os.getpid()}.csi"
        try:
            # Create index
            cmd = ["bcftools", "index", "-o", temp_index, vcf_file]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            if result.returncode != 0:
                raise RuntimeError(f"Index creation failed: {result.stderr}")

            # Return indexed VCF path
            yield f"{vcf_file}##idx##/{temp_index}"
        finally:
            if os.path.exists(temp_index):
                try:
                    os.remove(temp_index)
                except Exception:
                    pass


class PlotCache:
    """Simple plot caching utility."""

    @staticmethod
    def should_regenerate(plot_file: Path, force_regenerate: bool) -> bool:
        """Check if plot should be regenerated."""
        return force_regenerate or not plot_file.exists()

    @staticmethod
    def get_existing_plots(
        plots_dir: Path, pattern: str, force_regenerate: bool
    ) -> List[str]:
        """Get list of existing plots matching pattern."""
        if force_regenerate:
            return []

        existing = []
        for plot_file in plots_dir.glob(pattern):
            if plot_file.exists():
                existing.append(f"resources/plots/{plot_file.name}")
        return existing


class ReportGenerator:
    """Generate HTML reports from WGS pipeline outputs."""

    # Quality thresholds for color coding
    THRESHOLDS = {
        "read_length": {"good": 15000, "caution": 12000},
        "read_quality": {"good": 29, "caution": 22},
        "mapped_reads": {"good": 4800000, "caution": 4200000},
        "mapped_percent": {"good": 99, "caution": 95},
        "mean_depth": {"good": 30, "caution": 20},
        "hifi_reads": {"good": 6000000, "caution": 5000000},
        "yield_percent": {"good": 50, "caution": 37},
        "hifi_passes": {"good": 6, "caution": 4},
    }

    def __init__(
        self,
        pipeline_dir: str,
        output_dir: str = "reports",
        base_path_rewrite: Optional[str] = None,
        force_regenerate_plots: bool = False,
    ):
        """
        Initialize report generator.

        Args:
            pipeline_dir: Directory containing inputs.json and outputs.json
            output_dir: Output directory for reports
            base_path_rewrite: New base path to rewrite absolute paths
            force_regenerate_plots: Force regeneration of depth plots even if they exist
        """
        self.pipeline_dir = Path(pipeline_dir)
        self.output_dir = Path(output_dir)
        self.base_path_rewrite = base_path_rewrite
        self.force_regenerate_plots = force_regenerate_plots

        # Set up logging
        logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
        self.logger = logging.getLogger(__name__)

        # Load pipeline data
        self.inputs = self._load_json("inputs.json")
        self.outputs = self._load_json("outputs.json")
        self.samples = self.inputs["humanwgs_family.family"]["samples"]

        # Set up Jinja2 environment
        template_dir = Path(__file__).parent / "templates"
        self.jinja_env = Environment(loader=FileSystemLoader(template_dir))

    def _load_json(self, filename: str) -> Dict:
        """Load and parse JSON file."""
        filepath = self.pipeline_dir / filename
        if not filepath.exists():
            raise FileNotFoundError(f"Required file not found: {filepath}")

        with open(filepath, "r") as f:
            return json.load(f)

    def _rewrite_path(self, path: str) -> str:
        """Rewrite absolute path if base_path_rewrite is specified."""
        if not self.base_path_rewrite or not os.path.isabs(path):
            return path

        # Extract relative path from the original absolute path
        path_obj = Path(path)
        # Find the pipeline output directory in the path
        parts = path_obj.parts
        if "out" in parts:
            out_idx = parts.index("out")
            relative_path = Path(*parts[out_idx:])
            return str(Path(self.base_path_rewrite) / relative_path)

        return path

    def _get_quality_class(self, value: float, metric: str) -> str:
        """Get CSS class for quality color coding."""
        if metric not in self.THRESHOLDS:
            return ""

        thresholds = self.THRESHOLDS[metric]
        if value >= thresholds["good"]:
            return "val-good"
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

    def extract_sample_data(self, sample_idx: int) -> Dict[str, Any]:
        """Extract all relevant data for a sample."""
        sample = self.samples[sample_idx]

        # Basic sample info
        data = {
            "sample_id": sample["sample_id"],
            "sex": sample.get("sex", "Unknown"),
            "father_id": sample.get("father_id"),
            "mother_id": sample.get("mother_id"),
        }

        # Extract CCS stats if available
        data["ccs_stats"] = self._extract_ccs_stats(sample.get("ccs_stats", []))

        # Extract statistics with defaults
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

        # Convert to float/int where appropriate
        try:
            stats["mean_depth"] = (
                float(stats["mean_depth"]) if stats["mean_depth"] else 0.0
            )
            stats["mapped_percent"] = (
                float(stats["mapped_percent"]) if stats["mapped_percent"] else 0.0
            )
            stats["read_length_median"] = (
                int(float(stats["read_length_median"]))
                if stats["read_length_median"]
                else 0
            )
            stats["read_quality_mean"] = (
                float(stats["read_quality_mean"]) if stats["read_quality_mean"] else 0.0
            )
            stats["num_reads"] = int(stats["num_reads"]) if stats["num_reads"] else 0
        except (ValueError, TypeError) as e:
            self.logger.warning(f"Error converting stats for sample {sample_idx}: {e}")
            # Set default values if conversion fails
            stats.update(
                {
                    "mean_depth": 0.0,
                    "mapped_percent": 0.0,
                    "read_length_median": 0,
                    "read_quality_mean": 0.0,
                    "num_reads": 0,
                }
            )

        # Add quality classes
        stats["read_length_class"] = self._get_quality_class(
            stats["read_length_median"], "read_length"
        )
        stats["read_quality_class"] = self._get_quality_class(
            stats["read_quality_mean"], "read_quality"
        )
        stats["mapped_percent_class"] = self._get_quality_class(
            stats["mapped_percent"], "mapped_percent"
        )
        stats["mean_depth_class"] = self._get_quality_class(
            stats["mean_depth"], "mean_depth"
        )

        data.update(stats)

        # File paths
        file_keys = {
            'read_length_plot': 'humanwgs_family.read_length_plot',
            'read_quality_plot': 'humanwgs_family.read_quality_plot',
            'mosdepth_region_bed': 'humanwgs_family.mosdepth_region_bed',
            'small_variants_concerning': 'humanwgs_family.small_variant_annotated_filtered_tsv',
            'structural_variants_concerning': 'humanwgs_family.sv_annotated_concerning_tsv',
            'sv_annotated_ccg_ranked': 'humanwgs_family.sv_annotated_ccg_ranked_tsv',
            'parent_filtered_small_variant_vcf': 'humanwgs_family.parent_filtered_small_variant_vcf',
            'parent_filtered_sv_vcf': 'humanwgs_family.parent_filtered_sv_vcf',
            'cnv_bedgraph': 'humanwgs_family.sv_copynum_bedgraph',
        }
        for key, output_key in file_keys.items():
            data[key] = self._safe_get_output(output_key, sample_idx)

        # Global files (sample_idx = -1)
        data["truvari_sv_consistency_report"] = self._safe_get_output(
            "humanwgs_family.truvari_sv_consistency_report_txt", -1
        )
        data["truvari_small_variant_consistency_report"] = self._safe_get_output(
            "humanwgs_family.truvari_small_variant_consistency_report_txt", -1
        )

        # Rewrite paths if needed
        path_keys = list(file_keys.keys()) + [
            "truvari_sv_consistency_report",
            "truvari_small_variant_consistency_report",
        ]
        for key in path_keys:
            if data[key]:
                data[key] = self._rewrite_path(data[key])

        return data

    def _extract_ccs_stats(self, ccs_stats_files: List[str]) -> Dict[str, Any]:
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
                with open(ccs_path, "r") as f:
                    ccs_data = json.load(f)

                # Extract key metrics from attributes
                attributes = ccs_data.get("attributes", [])
                stats = {attr["id"]: attr["value"] for attr in attributes}

                combined_stats["zmw_input"] += stats.get("ccs_processing.zmw_input", 0)
                combined_stats["zmw_passed"] += stats.get(
                    "ccs_processing.zmw_passed_yield", 0
                )
                combined_stats["zmw_failed"] += stats.get(
                    "ccs_processing.zmw_filtered_yield", 0
                )

                # Accumulate pass and length stats for averaging
                if "ccs_processing.mean_npasses_q20" in stats:
                    combined_stats["mean_hifi_passes"] += stats[
                        "ccs_processing.mean_npasses_q20"
                    ]
                if "ccs_processing.mean_ccs_readlength_q20" in stats:
                    combined_stats["mean_hifi_read_length"] += stats[
                        "ccs_processing.mean_ccs_readlength_q20"
                    ]

                total_files += 1

            except Exception as e:
                self.logger.warning(f"Error reading CCS stats file {ccs_path}: {e}")

        # Calculate averages and percentages
        if total_files > 0:
            combined_stats["mean_hifi_passes"] /= total_files
            combined_stats["mean_hifi_read_length"] = int(
                combined_stats["mean_hifi_read_length"] / total_files
            )

        if combined_stats["zmw_input"] > 0:
            combined_stats["yield_percent"] = round(
                (combined_stats["zmw_passed"] / combined_stats["zmw_input"]) * 100, 2
            )

        # Add quality classes
        combined_stats["yield_class"] = self._get_quality_class(
            combined_stats["yield_percent"], "yield_percent"
        )
        combined_stats["passes_class"] = self._get_quality_class(
            combined_stats["mean_hifi_passes"], "hifi_passes"
        )
        combined_stats["length_class"] = self._get_quality_class(
            combined_stats["mean_hifi_read_length"], "read_length"
        )

        return combined_stats

    def _calculate_parent_filtering_stats(
        self, sample_data: Dict[str, Any]
    ) -> Dict[str, Any]:
        """Calculate statistics about parent variant filtering."""
        stats = {"parent_sv_filtered": 0, "parent_small_variants_filtered": 0}

        sample_id = sample_data.get("sample_id", "")

        # Get original variant counts from truvari consistency reports
        original_sv_count = self._get_truvari_variant_count(
            sample_data.get("truvari_sv_consistency_report"), sample_id
        )
        original_small_count = self._get_truvari_variant_count(
            sample_data.get("truvari_small_variant_consistency_report"), sample_id
        )

        # Count remaining variants after parent filtering using bcftools
        remaining_sv_count = self._count_vcf_variants(
            sample_data.get("parent_filtered_sv_vcf")
        )
        remaining_small_count = self._count_vcf_variants(
            sample_data.get("parent_filtered_small_variant_vcf")
        )

        # Calculate filtered counts (original - remaining)
        stats["parent_sv_filtered"] = max(0, original_sv_count - remaining_sv_count)
        stats["parent_small_variants_filtered"] = max(
            0, original_small_count - remaining_small_count
        )

        return stats

    def _get_truvari_variant_count(self, report_file: str, sample_id: str) -> int:
        """Extract variant count for a sample from truvari consistency report txt file."""
        if not report_file or not os.path.exists(report_file):
            return 0

        try:
            with open(report_file, "r") as f:
                in_file_section = False
                for line in f:
                    # Start of file listing section
                    if line.startswith("#File\tNumCalls"):
                        in_file_section = True
                        continue

                    # End of file listing section
                    if in_file_section and line.startswith("#"):
                        break

                    # Look for lines with sample_id in the filename and NumCalls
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

    def _run_bcftools_view(self, vcf_file: str, extra_args: list = None) -> str:
        """Run bcftools view with error handling."""
        cmd = ["bcftools", "view", "-H"]
        if extra_args:
            cmd.extend(extra_args)
        cmd.append(vcf_file)

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if result.returncode != 0:
            self.logger.warning(f"bcftools failed on {vcf_file}: {result.stderr}")
            return ""
        return result.stdout

    def _count_vcf_variants(self, vcf_file: str) -> int:
        """Count variants in VCF file using bcftools."""
        if not vcf_file or not os.path.exists(vcf_file):
            return 0

        try:
            output = self._run_bcftools_view(vcf_file)
            return (
                len([line for line in output.strip().split("\n") if line.strip()])
                if output
                else 0
            )
        except Exception as e:
            self.logger.warning(f"Error counting variants in {vcf_file}: {e}")
            return 0

    def _parse_small_variants(
        self, variant_file: str, max_variants: int = 1000000
    ) -> List[Dict[str, Any]]:
        """Parse small variants from TSV file."""
        if not variant_file or not os.path.exists(variant_file):
            self.logger.warning(f"Small variants file not found: {variant_file}")
            return []

        variants = []
        try:
            with open(variant_file, "r") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for i, row in enumerate(reader):
                    if (
                        i >= max_variants
                    ):  # Limit number of variants to avoid huge reports
                        break

                    # Filter out tolerated/benign variants based on SIFT and PolyPhen
                    sift = row.get("SIFT", "")
                    polyphen = row.get("PolyPhen", "")

                    # Skip if SIFT says tolerated or PolyPhen says benign
                    if sift and sift.startswith("tolerated("):
                        continue
                    if polyphen and polyphen.startswith("benign("):
                        continue

                    # Extract genotype, depth, and VAF from FORMAT field
                    format_field = row.get("FORMAT", "")
                    sample_field = row.get("sample", "")
                    genotype, depth, vaf = self._parse_variant_format(
                        format_field, sample_field
                    )

                    variant = {
                        "CHROM": row.get("CHROM", ""),
                        "POS": row.get("POS", ""),
                        "REF": row.get("REF", ""),
                        "ALT": row.get("ALT", ""),
                        "genotype": genotype,
                        "depth": depth,
                        "vaf": vaf,
                        "Consequence": row.get("Consequence", ""),
                        "IMPACT": row.get("IMPACT", ""),
                        "SYMBOL": row.get("SYMBOL", ""),
                        "Gene": row.get("Gene", ""),
                        "Amino_acids": row.get("Amino_acids", ""),
                        "Existing_variation": row.get("Existing_variation", ""),
                        "gnomADg_AF": row.get("gnomADg_AF", ""),
                    }
                    variants.append(variant)
        except Exception as e:
            self.logger.error(f"Error parsing small variants file {variant_file}: {e}")

        return variants

    def _parse_structural_variants(
        self, variant_file: str, max_variants: int = 1000, sample_idx: int = 0
    ) -> List[Dict[str, Any]]:
        """Parse structural variants from TSV file."""
        if not variant_file or not os.path.exists(variant_file):
            self.logger.warning(f"Structural variants file not found: {variant_file}")
            return []

        variants = []
        try:
            with open(variant_file, "r") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for i, row in enumerate(reader):
                    if i >= max_variants:  # Limit number of variants
                        break

                    # Extract genotype, depth, and VAF from FORMAT field
                    format_field = row.get("FORMAT", "")
                    sample_id = (
                        self.samples[sample_idx]["sample_id"]
                        if sample_idx < len(self.samples)
                        else ""
                    )
                    sample_values = row.get(
                        sample_id, ""
                    )  # Get sample column dynamically
                    genotype, depth, vaf = self._parse_variant_format(
                        format_field, sample_values
                    )

                    variant = {
                        "AnnotSV_ID": row.get("AnnotSV_ID", ""),
                        "SV_chrom": row.get("SV_chrom", ""),
                        "SV_start": row.get("SV_start", ""),
                        "SV_length": row.get("SV_length", ""),
                        "SV_type": row.get("SV_type", ""),
                        "REF": row.get("REF", ""),
                        "ALT": row.get("ALT", ""),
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
            self.logger.error(
                f"Error parsing structural variants file {variant_file}: {e}"
            )

        return variants

    def _parse_ccg_ranked_variants(
        self, ccg_file: str, sample_idx: int = 0
    ) -> Dict[str, List[Dict[str, Any]]]:
        """Parse CCG ranked structural variants TSV and group by AnnotSV_ID."""
        if not ccg_file or not os.path.exists(ccg_file):
            self.logger.warning(f"CCG ranked variants file not found: {ccg_file}")
            return {}

        ccg_variants = {}
        try:
            with open(ccg_file, "r") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    annotsv_id = row.get("AnnotSV_ID", "")
                    if annotsv_id:
                        if annotsv_id not in ccg_variants:
                            ccg_variants[annotsv_id] = []

                        format_field = row.get("FORMAT", "")
                        sample_id = (
                            self.samples[sample_idx]["sample_id"]
                            if sample_idx < len(self.samples)
                            else ""
                        )
                        sample_values = row.get(
                            sample_id, ""
                        )  # Get sample column dynamically
                        genotype, depth, vaf = self._parse_variant_format(
                            format_field, sample_values
                        )

                        ccg_detail = {
                            "AnnotSV_type": row.get("AnnotSV_type", ""),
                            "Gene_name": row.get("Gene_name", ""),
                            "Overlapped_CDS_length": row.get(
                                "Overlapped_CDS_length", ""
                            ),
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

    def _parse_variant_format(self, format_field: str, sample_field: str) -> tuple:
        """Parse FORMAT and sample fields to extract genotype, depth, and VAF."""
        genotype = "N/A"
        depth = "N/A"
        vaf = "N/A"

        if not format_field or not sample_field:
            return genotype, depth, vaf

        try:
            format_keys = format_field.split(":")
            sample_values = sample_field.split(":")

            if len(format_keys) == len(sample_values):
                field_map = dict(zip(format_keys, sample_values))
                genotype = field_map.get("GT", "N/A")

                # Get depth - prioritize DP over AD for total depth
                depth = field_map.get("DP", "N/A")

                # Calculate VAF from AD and DP
                ad_field = field_map.get("AD", "")
                dp_field = field_map.get("DP", "")

                if ad_field and dp_field and ad_field != "N/A" and dp_field != "N/A":
                    try:
                        # AD field format is typically "REF,ALT" or "REF,ALT1,ALT2,..."
                        ad_values = ad_field.split(",")
                        dp_value = int(dp_field)

                        if len(ad_values) >= 2 and dp_value > 0:
                            # Sum all ALT allele depths (everything except REF which is first)
                            alt_depth = sum(
                                int(val) for val in ad_values[1:] if val.isdigit()
                            )
                            vaf = round(alt_depth / dp_value, 3)
                    except (ValueError, ZeroDivisionError) as e:
                        self.logger.debug(f"Error calculating VAF: {e}")
                        vaf = "N/A"

        except Exception as e:
            self.logger.debug(f"Error parsing variant format: {e}")

        return genotype, depth, vaf

    def _calculate_variant_length_and_type(
        self, ref: str, alt: str, info: str
    ) -> tuple:
        """Calculate variant length and type from REF/ALT or INFO fields."""
        # Parse INFO field for structural variants
        info_dict = {}
        for info_item in info.split(";"):
            if "=" in info_item:
                key, value = info_item.split("=", 1)
                info_dict[key] = value

        # Check if this is a structural variant (has SVTYPE and SVLEN)
        if "SVTYPE" in info_dict and "SVLEN" in info_dict:
            var_type = info_dict["SVTYPE"]
            try:
                length = abs(int(info_dict["SVLEN"]))
            except ValueError:
                length = 0
        else:
            # This is a small variant - calculate from REF/ALT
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
                length = max(ref_len, alt_len)

        return length, var_type

    def extract_variant_data(self, sample_idx: int) -> Dict[str, Any]:
        """Extract variant data for a sample."""
        sample_data = self.extract_sample_data(sample_idx)

        # Add sample index and original sample data for edit validation
        sample_data["sample_idx"] = sample_idx
        sample_data["expect_edit"] = self.samples[sample_idx].get("expected_edit")

        # Parse concerning variants (these are already filtered)
        sample_data["small_variants"] = self._parse_small_variants(
            sample_data.get("small_variants_concerning")
        )

        # Parse CCG ranked data first
        ccg_data = self._parse_ccg_ranked_variants(
            sample_data.get("sv_annotated_ccg_ranked", ""), sample_idx=sample_idx
        )

        # Parse structural variants and integrate CCG details
        sample_data["structural_variants"] = self._parse_structural_variants(
            sample_data.get("structural_variants_concerning"),
            max_variants=1000,
            sample_idx=sample_idx,
        )

        # Add CCG details to structural variants
        for variant in sample_data["structural_variants"]:
            annotsv_id = variant.get("AnnotSV_ID", "")
            if annotsv_id in ccg_data:
                variant["ccg_details"] = ccg_data[annotsv_id]

        # Calculate parent filtering statistics
        sample_data.update(self._calculate_parent_filtering_stats(sample_data))

        return sample_data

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

    def _copy_file_to_report(
        self, source_path: str, sample_report_dir: Path, relative_dest: str
    ) -> str:
        """Copy a file to the report directory and return relative path."""
        if not source_path or not os.path.exists(source_path):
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

    def _copy_plot_file(
        self, source_path: str, sample_report_dir: Path, plot_name: str
    ) -> str:
        """Copy plot file to sample report directory and return relative path."""
        if not source_path or not os.path.exists(source_path):
            self.logger.warning(f"Plot file not found: {source_path}")
            return ""

        plots_dir = sample_report_dir / "resources" / "plots"
        plots_dir.mkdir(parents=True, exist_ok=True)

        dest_path = plots_dir / f"{plot_name}.png"
        shutil.copy2(source_path, dest_path)

        return f"resources/plots/{plot_name}.png"

    def _copy_data_files(
        self, sample_data: Dict[str, Any], sample_report_dir: Path
    ) -> Dict[str, str]:
        """Copy all data files to report directory and return mapping of paths."""
        file_mapping = {}
        sample_id = sample_data["sample_id"]

        # Copy VCF files with indices
        if sample_data.get("parent_filtered_small_variant_vcf"):
            vcf_path = sample_data["parent_filtered_small_variant_vcf"]
            dest = self._copy_file_to_report(
                vcf_path,
                sample_report_dir,
                f"data/variant/small_variant/{os.path.basename(vcf_path)}",
            )
            if dest:
                file_mapping["small_variant_vcf"] = dest
                # Copy index if exists
                idx_path = vcf_path + ".tbi"
                if os.path.exists(idx_path):
                    self._copy_file_to_report(
                        idx_path,
                        sample_report_dir,
                        f"data/variant/small_variant/{os.path.basename(idx_path)}",
                    )

        if sample_data.get("parent_filtered_sv_vcf"):
            vcf_path = sample_data["parent_filtered_sv_vcf"]
            dest = self._copy_file_to_report(
                vcf_path,
                sample_report_dir,
                f"data/variant/sv/{os.path.basename(vcf_path)}",
            )
            if dest:
                file_mapping["sv_vcf"] = dest
                # Copy index if exists
                idx_path = vcf_path + ".tbi"
                if os.path.exists(idx_path):
                    self._copy_file_to_report(
                        idx_path,
                        sample_report_dir,
                        f"data/variant/sv/{os.path.basename(idx_path)}",
                    )

        # Copy TSV files
        if sample_data.get("small_variants_concerning"):
            dest = self._copy_file_to_report(
                sample_data["small_variants_concerning"],
                sample_report_dir,
                f"data/variant/{sample_id}.parent_filtered.small_variant.concerning.tsv",
            )
            if dest:
                file_mapping["small_variant_tsv"] = dest

        if sample_data.get("structural_variants_concerning"):
            dest = self._copy_file_to_report(
                sample_data["structural_variants_concerning"],
                sample_report_dir,
                f"data/variant/{sample_id}.parent_filtered.sv.annotsv.ranked_concerning.tsv",
            )
            if dest:
                file_mapping["sv_tsv"] = dest

        if sample_data.get("sv_annotated_ccg_ranked"):
            dest = self._copy_file_to_report(
                sample_data["sv_annotated_ccg_ranked"],
                sample_report_dir,
                f"data/variant/{sample_id}.parent_filtered.sv.annotsv_CCG.ranked.tsv",
            )
            if dest:
                file_mapping["sv_ccg_tsv"] = dest

        # Copy CNV bedgraph
        if sample_data.get("cnv_bedgraph"):
            dest = self._copy_file_to_report(
                sample_data["cnv_bedgraph"],
                sample_report_dir,
                f"data/cnv/{os.path.basename(sample_data['cnv_bedgraph'])}",
            )
            if dest:
                file_mapping["cnv_bedgraph"] = dest

        # Copy CpG files if they exist
        cpg_bed = self._safe_get_output(
            "humanwgs_family.cpg_combined_bed", sample_data.get("sample_idx", 0)
        )
        if cpg_bed:
            cpg_bed = self._rewrite_path(cpg_bed)
            dest = self._copy_file_to_report(
                cpg_bed, sample_report_dir, f"data/cpg/{os.path.basename(cpg_bed)}"
            )
            if dest:
                file_mapping["cpg_bed"] = dest
                # Copy index if exists
                idx_path = cpg_bed + ".tbi"
                if os.path.exists(idx_path):
                    self._copy_file_to_report(
                        idx_path,
                        sample_report_dir,
                        f"data/cpg/{os.path.basename(idx_path)}",
                    )

        # Copy edit QC files if they exist
        edit_qc_tsv = self._safe_get_output(
            "humanwgs_family.edit_qc_wide_faithful_tsv",
            sample_data.get("sample_idx", 0),
        )
        if edit_qc_tsv:
            edit_qc_tsv = self._rewrite_path(edit_qc_tsv)
            dest = self._copy_file_to_report(
                edit_qc_tsv,
                sample_report_dir,
                f"data/edit_qc/{sample_id}_edit_parts_summary_wide_faithful.tsv",
            )
            if dest:
                file_mapping["edit_qc_tsv"] = dest

        edit_genbank = self._safe_get_output(
            "humanwgs_family.edit_consensus_genbank", sample_data.get("sample_idx", 0)
        )
        if edit_genbank:
            edit_genbank = self._rewrite_path(edit_genbank)
            dest = self._copy_file_to_report(
                edit_genbank,
                sample_report_dir,
                f"data/edit_qc/{sample_id}_edit_annotations.gbk",
            )
            if dest:
                file_mapping["edit_genbank"] = dest

        parent_genbank = self._safe_get_output(
            "humanwgs_family.parent_consensus_genbank", sample_data.get("sample_idx", 0)
        )
        if parent_genbank:
            parent_genbank = self._rewrite_path(parent_genbank)
            dest = self._copy_file_to_report(
                parent_genbank,
                sample_report_dir,
                f"data/edit_qc/{sample_data.get('father_id', 'parent')}_edit_annotations.gbk",
            )
            if dest:
                file_mapping["parent_genbank"] = dest

        # Copy off-target BED
        offtarget_bed = self._safe_get_output(
            "humanwgs_family.offtarget_bed", sample_data.get("sample_idx", 0)
        )
        if offtarget_bed:
            offtarget_bed = self._rewrite_path(offtarget_bed)
            dest = self._copy_file_to_report(
                offtarget_bed,
                sample_report_dir,
                f"data/offtarget/{sample_id}-offtarget.bed",
            )
            if dest:
                file_mapping["offtarget_bed"] = dest

        # Copy mosdepth region BED files for depth data
        mosdepth_bed = self._safe_get_output(
            "humanwgs_family.mosdepth_region_bed", sample_data.get("sample_idx", 0)
        )
        if mosdepth_bed:
            mosdepth_bed = self._rewrite_path(mosdepth_bed)
            dest = self._copy_file_to_report(
                mosdepth_bed,
                sample_report_dir,
                f"data/depth/{os.path.basename(mosdepth_bed)}",
            )
            if dest:
                file_mapping["depth_bed"] = dest
                # Copy index if exists
                idx_path = mosdepth_bed + ".csi"
                if os.path.exists(idx_path):
                    self._copy_file_to_report(
                        idx_path,
                        sample_report_dir,
                        f"data/depth/{os.path.basename(idx_path)}",
                    )

        return file_mapping

    def generate_read_qc_report(
        self, sample_data: Dict[str, Any], sample_report_dir: Path
    ) -> str:
        """Generate read QC HTML report for a sample."""
        template = self.jinja_env.get_template("read-qc-template.html.jinja")

        # Copy plot files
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

        # Get depth data path from file mapping
        depth_data_path = "N/A"
        if sample_data.get("mosdepth_region_bed"):
            depth_basename = os.path.basename(sample_data["mosdepth_region_bed"])
            depth_data_path = f"data/depth/{depth_basename}"

        # Prepare template context
        context = {
            "sample": sample_data,
            "read_length_plot_path": read_length_plot,
            "read_quality_plot_path": read_quality_plot,
            "depth_data_path": depth_data_path,
            "depth_plots": [],
        }

        # Render template
        html_content = template.render(context)

        # Write to file
        output_file = sample_report_dir / "read-qc.html"
        with open(output_file, "w") as f:
            f.write(html_content)

        return str(output_file)

    def generate_variant_report(
        self, sample_data: Dict[str, Any], sample_report_dir: Path
    ) -> str:
        """Generate variant HTML report for a sample."""
        template = self.jinja_env.get_template("variant-report-template.html.jinja")

        # Copy SNV distribution plot if available
        snv_plot = ""
        snv_plot_path = self._safe_get_output(
            "humanwgs_family.snv_distribution_plot", sample_data.get("sample_idx", 0)
        )
        if snv_plot_path:
            snv_plot_path = self._rewrite_path(snv_plot_path)
            snv_plot = self._copy_plot_file(
                snv_plot_path,
                sample_report_dir,
                f"{sample_data['sample_id']}_snv_distribution",
            )

        # Prepare template context
        context = {
            "sample": sample_data,
        }

        # Render template
        html_content = template.render(context)

        # Write to file
        output_file = sample_report_dir / "variant-report.html"
        with open(output_file, "w") as f:
            f.write(html_content)

        return str(output_file)

    def _generate_cnv_plots(
        self, cnv_bedgraph_path: str, sample_id: str, sample_report_dir: Path
    ) -> List[str]:
        """Generate per-chromosome CNV rectangle plots using matplotlib."""
        if not cnv_bedgraph_path or not os.path.exists(cnv_bedgraph_path):
            self.logger.warning(f"CNV bedgraph file not found: {cnv_bedgraph_path}")
            return []

        # Create plots directory
        plots_dir = sample_report_dir / "resources" / "plots"
        plots_dir.mkdir(parents=True, exist_ok=True)

        # Define chromosomes to plot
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
            # Read bedgraph file using polars
            df = pl.read_csv(
                cnv_bedgraph_path,
                separator="\t",
                has_header=False,
                new_columns=["chrom", "start", "end", "copy_number"],
            )

            plot_paths = []

            for chrom in chromosomes:
                # Check if we have data for this chromosome
                chrom_data = df.filter(pl.col("chrom") == chrom)
                if chrom_data.height == 0:
                    continue

                # Check if plot already exists
                plot_file = plots_dir / f"{sample_id}_{chrom}_cnv.png"
                if not PlotCache.should_regenerate(
                    plot_file, self.force_regenerate_plots
                ):
                    relative_path = f"resources/plots/{plot_file.name}"
                    plot_paths.append(relative_path)
                    self.logger.info(f"Using existing CNV plot: {relative_path}")
                    continue

                # Create rectangle plot with height ~440px
                fig, ax = plt.subplots(figsize=(12, 5.5))

                # Get chromosome data as pandas DataFrame
                chrom_df = chrom_data.to_pandas()

                # Draw rectangles for each CNV region
                for _, row in chrom_df.iterrows():
                    start = row["start"]
                    end = row["end"]
                    width = end - start
                    copy_number = row["copy_number"]

                    # Color based on copy number
                    if copy_number < 2:
                        color = "red"  # Deletion
                    elif copy_number > 2:
                        color = "blue"  # Duplication
                    else:
                        color = "gray"  # Normal

                    # Draw rectangle from start to end, with height representing copy number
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

                # Add horizontal line at CN=2 (normal diploid)
                ax.axhline(
                    y=2,
                    color="black",
                    linestyle="--",
                    alpha=0.8,
                    linewidth=1,
                    label="Normal (CN=2)",
                )

                # Set axis properties
                ax.set_xlim(0, chrom_df["end"].max())
                ax.set_xlabel(f"{chrom} Position (bp)")
                ax.set_ylabel("Copy Number")
                ax.grid(True, alpha=0.3)
                ax.legend()

                # Format x-axis with MB units, start from 0 - force integer labels
                ax.ticklabel_format(style="plain", axis="x")
                x_ticks = ax.get_xticks()
                ax.set_xticks(x_ticks)
                ax.set_xticklabels([f"{int(x / 1e6)}M" for x in x_ticks])

                # Set y-axis limits and format with integer labels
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

    def extract_cnv_data(self, sample_idx: int) -> Dict[str, Any]:
        """Extract CNV data for a sample."""
        sample_data = self.extract_sample_data(sample_idx)

        # Get CNV file paths (note: uses sv_copynum_bedgraph from pipeline)
        cnv_bedgraph = self._safe_get_output(
            "humanwgs_family.sv_copynum_bedgraph", sample_idx
        )
        cnvpytor_plot = self._safe_get_output(
            "humanwgs_family.cnvpytor_manhattan_plot", sample_idx
        )
        cnv_summary_json = self._safe_get_output(
            "humanwgs_family.sv_copynum_summary", sample_idx
        )

        if cnv_bedgraph:
            cnv_bedgraph = self._rewrite_path(cnv_bedgraph)
        if cnvpytor_plot:
            cnvpytor_plot = self._rewrite_path(cnvpytor_plot)
        if cnv_summary_json:
            cnv_summary_json = self._rewrite_path(cnv_summary_json)

        sample_data["cnv_bedgraph"] = cnv_bedgraph
        sample_data["cnvpytor_manhattan_plot"] = cnvpytor_plot

        # Parse CNV summary statistics from JSON
        cnv_summary = self._parse_cnv_summary(cnv_summary_json)
        sample_data["cnv_summary"] = cnv_summary

        return sample_data

    def _parse_cnv_summary(self, summary_json_path: str) -> Dict[str, Any]:
        """Parse CNV summary statistics from sv_copynum_summary JSON."""
        default_summary = {
            "total_calls": 0,
            "deletions": 0,
            "duplications": 0,
            "total_bp": 0,
        }

        if not summary_json_path or not os.path.exists(summary_json_path):
            return default_summary

        try:
            with open(summary_json_path, "r") as f:
                data = json.load(f)

            total_calls = 0
            deletions = 0
            duplications = 0
            total_bp = 0

            # Iterate through chromosomes and count CNV regions
            chromosomes = data.get("chromosomes", {})
            for chrom, chrom_data in chromosomes.items():
                bases_per_cn = chrom_data.get("bases_per_copy_number", {})

                # Count deletions (CN < 2) and duplications (CN > 2)
                for cn_str, bp_count in bases_per_cn.items():
                    cn = int(cn_str)
                    if cn != 2 and bp_count > 0:  # Non-diploid regions
                        total_calls += 1
                        total_bp += bp_count

                        if cn < 2:
                            deletions += 1
                        elif cn > 2:
                            duplications += 1

            return {
                "total_calls": total_calls,
                "deletions": deletions,
                "duplications": duplications,
                "total_bp": total_bp,
            }

        except Exception as e:
            self.logger.warning(f"Error parsing CNV summary {summary_json_path}: {e}")
            return default_summary

    def generate_edit_validation_report(
        self, sample_data: Dict[str, Any], sample_report_dir: Path
    ) -> Dict[str, Any]:
        """Generate edit validation HTML report for a sample and return QC status."""
        template = self.jinja_env.get_template("edit-validation-template.html.jinja")

        # Default QC status
        qc_status = {"on_target": "NOT EVALUATED", "off_target": "NOT EVALUATED"}

        # Get expect_edit data from sample
        expect_edit_file = sample_data.get("expect_edit")

        if not expect_edit_file:
            self.logger.warning(
                f"No expect_edit file for sample {sample_data['sample_id']}"
            )
            return {"report_path": None, "qc_status": qc_status}

        # Load expected edit data
        expect_edit_path = self.pipeline_dir / expect_edit_file
        if not expect_edit_path.exists():
            self.logger.warning(f"Expected edit file not found: {expect_edit_path}")
            return {"report_path": None, "qc_status": qc_status}

        with open(expect_edit_path, "r") as f:
            expect_edit_data = json.load(f)

        # Get edit QC TSV path
        edit_qc_tsv = self._safe_get_output(
            "humanwgs_family.edit_qc_wide_faithful_tsv",
            sample_data.get("sample_idx", 0),
        )
        if edit_qc_tsv:
            edit_qc_tsv = self._rewrite_path(edit_qc_tsv)

        # Get genbank file paths
        edit_genbank = self._safe_get_output(
            "humanwgs_family.edit_consensus_genbank", sample_data.get("sample_idx", 0)
        )
        parent_genbank = self._safe_get_output(
            "humanwgs_family.parent_consensus_genbank", sample_data.get("sample_idx", 0)
        )
        if edit_genbank:
            edit_genbank = self._rewrite_path(edit_genbank)
        if parent_genbank:
            parent_genbank = self._rewrite_path(parent_genbank)

        # Process each edit
        edit_results = []
        for edit in expect_edit_data.get("edits", []):
            edit_result = self._process_expected_edit(edit, sample_data, edit_qc_tsv)
            edit_results.append(edit_result)

        # Use first edit for template (assuming single edit per sample for now)
        if edit_results:
            context = edit_results[0]
            context["sample"] = sample_data
            context["edit_genbank_path"] = edit_genbank
            context["parent_genbank_path"] = parent_genbank

            # Determine QC status
            # PASS if faithful integration >= 80%
            if context.get("integration_stats", {}).get("faithful_percentage", 0) >= 80:
                qc_status["on_target"] = "PASS"
            else:
                qc_status["on_target"] = "FAIL"

            # Off-target status
            if context.get("off_target_activity", False):
                qc_status["off_target"] = "POSSIBLE OFF-TARGET ACTIVITY"
            else:
                qc_status["off_target"] = "NONE FOUND"
        else:
            context = {
                "sample": sample_data,
                "edit_confirmed": False,
                "on_target_variants": [],
                "off_target_activity": False,
                "guide_sequence": "N/A",
                "off_target_sites_checked": 0,
                "off_target_hits": 0,
                "off_target_variants": [],
                "integration_stats": {},
                "edit_genbank_path": edit_genbank,
                "parent_genbank_path": parent_genbank,
            }

        # Render template
        html_content = template.render(context)

        # Write to file
        output_file = sample_report_dir / "edit-validation.html"
        with open(output_file, "w") as f:
            f.write(html_content)

        return {"report_path": str(output_file), "qc_status": qc_status}

    def _analyze_edit_integration_reads(
        self, edit_qc_tsv_path: str, edit_id: str
    ) -> Dict[str, Any]:
        """
        Analyze read-level CRISPR integration from edit_qc_wide_faithful TSV.

        Integration criteria:
        1. Each part must have num_hits == 1 or 0 (if at read end)
        2. If num_hits == 0, other parts must be within part_len bases of read end
        3. Coverage >= 0.980 for all found parts
        4. If both left_HA and right_HA present, payload MUST be present
        """
        if not edit_qc_tsv_path or not os.path.exists(edit_qc_tsv_path):
            self.logger.warning(f"Edit QC TSV not found: {edit_qc_tsv_path}")
            return {
                "total_reads": 0,
                "faithful_integration": 0,
                "misintegration": 0,
                "faithful_percentage": 0.0,
            }

        try:
            # Read TSV file
            df = pl.read_csv(edit_qc_tsv_path, separator="\t")

            # Find columns for this edit
            part_names = ["HDR_template", "left_HA", "payload", "right_HA"]
            edit_prefix = edit_id.replace(" ", "_").replace("-", "_")

            # Check if columns exist
            expected_cols = []
            for part in part_names:
                col_base = f"{edit_prefix}_{part}"
                expected_cols.extend(
                    [
                        f"{col_base}_len",
                        f"{col_base}_cov",
                        f"{col_base}_num_hits",
                        f"{col_base}_hit_coordinates",
                    ]
                )

            # Verify columns exist
            df_cols = set(df.columns)
            missing_cols = [col for col in expected_cols if col not in df_cols]
            if missing_cols:
                self.logger.warning(
                    f"Missing expected columns: {missing_cols[:3]}... (showing first 3)"
                )
                # Try to find matching columns with different edit ID
                # Look for any columns ending with the part names
                found_prefix = None
                for col in df_cols:
                    if "_HDR_template_len" in col:
                        found_prefix = col.split("_HDR_template_len")[0]
                        break

                if found_prefix:
                    self.logger.info(f"Using detected edit prefix: {found_prefix}")
                    edit_prefix = found_prefix
                else:
                    return {
                        "total_reads": len(df),
                        "faithful_integration": 0,
                        "misintegration": len(df),
                        "faithful_percentage": 0.0,
                    }

            total_reads = len(df)
            faithful_count = 0
            misintegration_count = 0

            # Analyze each read
            for row in df.iter_rows(named=True):
                target_len = row.get("target_len", 0)

                # Get part data
                parts_data = {}
                for part in part_names:
                    col_base = f"{edit_prefix}_{part}"
                    parts_data[part] = {
                        "len": row.get(f"{col_base}_len", 0) or 0,
                        "cov": row.get(f"{col_base}_cov", 0) or 0,
                        "num_hits": row.get(f"{col_base}_num_hits", 0) or 0,
                        "hit_coords": row.get(f"{col_base}_hit_coordinates", ""),
                    }

                # Check integration criteria
                is_faithful = self._check_faithful_integration(parts_data, target_len)

                if is_faithful:
                    faithful_count += 1
                else:
                    misintegration_count += 1

            faithful_percentage = (
                (faithful_count / total_reads * 100) if total_reads > 0 else 0.0
            )

            return {
                "total_reads": total_reads,
                "faithful_integration": faithful_count,
                "misintegration": misintegration_count,
                "faithful_percentage": round(faithful_percentage, 2),
            }

        except Exception as e:
            self.logger.error(f"Error analyzing edit integration reads: {e}")
            return {
                "total_reads": 0,
                "faithful_integration": 0,
                "misintegration": 0,
                "faithful_percentage": 0.0,
            }

    def _check_faithful_integration(
        self, parts_data: Dict[str, Dict], target_len: int
    ) -> bool:
        """
        Check if a read shows faithful integration based on CRISPR parts.

        Criteria:
        1. num_hits == 1 or 0 for all parts
        2. If num_hits == 0, check if part could be off read end
        3. cov >= 0.980 for all found parts
        4. If both HAs present, payload MUST be present
        """
        MIN_COVERAGE = 0.980

        # Criterion 1 & 2: Check num_hits
        for part_name, part_data in parts_data.items():
            num_hits = part_data["num_hits"]

            # Must be exactly 0 or 1
            if num_hits > 1:
                return False

            # If 0 hits, verify it could be off the read end
            if num_hits == 0:
                part_len = part_data["len"]
                # Check if other parts' coordinates suggest this part is off the end
                # If part length > distance from end of read, it's acceptable
                # This is a simplified check - real implementation might parse coordinates
                if part_len > 0:
                    # If part has non-zero length but no hits, check if it's plausibly missing
                    # Look at hit coordinates of other parts
                    other_coords = []
                    for other_part, other_data in parts_data.items():
                        if other_part != part_name and other_data["hit_coords"]:
                            other_coords.append(other_data["hit_coords"])

                    # If we have coordinates from other parts, check distance to read end
                    if other_coords and target_len > 0:
                        # Parse last coordinate to see if part could extend beyond read
                        try:
                            # Format: "0-750:12778-13528:+"
                            last_coord = other_coords[-1]
                            if ":" in last_coord:
                                parts_coords = last_coord.split(":")
                                if len(parts_coords) >= 2:
                                    dest_range = parts_coords[1]
                                    if "-" in dest_range:
                                        dest_end = int(dest_range.split("-")[1])
                                        distance_to_end = target_len - dest_end
                                        # If distance to end < part length, part could be truncated
                                        if distance_to_end >= part_len:
                                            return False  # Part should have been found
                        except (ValueError, IndexError):
                            pass  # Can't parse, assume it's OK

        # Criterion 3: Check coverage >= 0.980 for found parts
        for part_name, part_data in parts_data.items():
            if part_data["num_hits"] > 0:
                if part_data["cov"] < MIN_COVERAGE:
                    return False

        # Criterion 4: If both HAs present, payload MUST be present
        left_ha_present = parts_data["left_HA"]["num_hits"] > 0
        right_ha_present = parts_data["right_HA"]["num_hits"] > 0
        payload_present = parts_data["payload"]["num_hits"] > 0

        if left_ha_present and right_ha_present and not payload_present:
            return False

        return True

    def _process_expected_edit(
        self, edit: Dict[str, Any], sample_data: Dict[str, Any], edit_qc_tsv: str = None
    ) -> Dict[str, Any]:
        """Process expected edit and find matching variants."""
        target = edit["target"]
        edit_info = edit["edit"]
        edit_id = edit.get("id", "Unknown")

        # Perform read-level integration analysis
        integration_stats = {}
        if edit_qc_tsv:
            integration_stats = self._analyze_edit_integration_reads(
                edit_qc_tsv, edit_id
            )

        # Determine which VCF file to search based on edit type and length
        payload_length = len(edit_info.get("payload", ""))
        edit_type = edit_info.get("type")

        if edit_type == "SNV" or (edit_type in ["INS", "DEL"] and payload_length < 50):
            vcf_file_key = "parent_filtered_small_variant_vcf"
        else:
            vcf_file_key = "parent_filtered_sv_vcf"

        # Search for on-target variants
        on_target_variants = self._search_variants_in_region(
            sample_data, vcf_file_key, target["chr"], target["start"], target["end"]
        )
        # Look for a single insert with roughly same length as payload.
        edit_confirmed = (
            len(on_target_variants) > 0
            and abs(on_target_variants[0]["length"] - payload_length) < 5
        )

        # Search for off-target variants using pipeline output
        off_target_variants = []
        off_target_sites_checked = 0

        # Use pipeline offtarget_bed from outputs
        offtarget_bed = self._safe_get_output(
            "humanwgs_family.offtarget_bed", sample_data.get("sample_idx", 0)
        )
        offtarget_sites = []
        if offtarget_bed:
            offtarget_bed = self._rewrite_path(offtarget_bed)
            if os.path.exists(offtarget_bed):
                off_target_variants, off_target_sites_checked, offtarget_sites = (
                    self._search_off_target_variants(
                        sample_data, vcf_file_key, Path(offtarget_bed)
                    )
                )

        return {
            "edit_id": edit_id,
            "edit_confirmed": edit_confirmed,
            "on_target_variants": on_target_variants,
            "off_target_activity": len(off_target_variants) > 0,
            "guide_sequence": edit_info.get("guide", "N/A"),
            "off_target_sites_checked": off_target_sites_checked,
            "off_target_hits": len(off_target_variants),
            "off_target_variants": off_target_variants,
            "offtarget_sites": offtarget_sites,
            "integration_stats": integration_stats,
        }

    def _search_variants_in_region(
        self,
        sample_data: Dict[str, Any],
        vcf_file_key: str,
        chrom: str,
        start: int,
        end: int,
    ) -> List[Dict[str, Any]]:
        """Search for variants in a genomic region using bcftools."""
        vcf_file = sample_data.get(vcf_file_key)
        if not vcf_file or not os.path.exists(vcf_file):
            return []

        try:
            lines = BcftoolsHelper.search_region(vcf_file, chrom, start, end)
            return self._parse_variant_lines(lines)
        except Exception as e:
            self.logger.error(
                f"Error searching variants in region {chrom}:{start}-{end}: {e}"
            )
            return []

    def _search_off_target_variants(
        self, sample_data: Dict[str, Any], vcf_file_key: str, bed_file: Path
    ) -> tuple:
        """Search for variants in off-target regions defined by BED file."""
        small_vcf = sample_data.get("parent_filtered_small_variant_vcf")
        sv_vcf = sample_data.get("parent_filtered_sv_vcf")

        if not bed_file or not os.path.exists(bed_file):
            return [], 0, []

        # Read BED regions and analyze each
        offtarget_sites = []
        all_variants = []

        try:
            with open(bed_file, "r") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue

                    parts = line.split("\t")
                    if len(parts) < 3:
                        continue

                    chrom, start, end = parts[0], int(parts[1]), int(parts[2])

                    # Count variants in this region
                    small_var_count = 0
                    sv_count = 0

                    if small_vcf and os.path.exists(small_vcf):
                        small_variants = BcftoolsHelper.search_region(
                            small_vcf, chrom, start, end
                        )
                        small_var_count = len(small_variants)
                        all_variants.extend(self._parse_variant_lines(small_variants))

                    if sv_vcf and os.path.exists(sv_vcf):
                        sv_variants = BcftoolsHelper.search_region(
                            sv_vcf, chrom, start, end
                        )
                        sv_count = len(sv_variants)
                        all_variants.extend(self._parse_variant_lines(sv_variants))

                    offtarget_sites.append(
                        {
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "small_variant_count": small_var_count,
                            "sv_count": sv_count,
                        }
                    )
        except Exception as e:
            self.logger.error(f"Error analyzing off-target sites: {e}")

        return all_variants, len(offtarget_sites), offtarget_sites

    def _parse_variant_lines(self, lines: List[str]) -> List[Dict[str, Any]]:
        """Parse variant lines from bcftools output."""
        variants = []
        for line in lines:
            fields = line.split("\t")
            if len(fields) < 10:
                continue

            chrom, pos, _, ref, alt, _, _, info, format_field, sample_field = fields[
                :10
            ]

            # Parse FORMAT field
            genotype, depth, vaf = self._parse_variant_format(
                format_field, sample_field
            )

            # Calculate variant length and type
            length, var_type = self._calculate_variant_length_and_type(ref, alt, info)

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
                }
            )
        return variants

    def generate_summary_report(
        self,
        sample_data: Dict[str, Any],
        sample_report_dir: Path,
        qc_status: Dict[str, str],
        report_files: List[Dict[str, str]],
    ) -> str:
        """Generate summary HTML report for a sample."""
        template = self.jinja_env.get_template("summary-template.html.jinja")

        # Extract edit information
        edit_info = {"has_expected_edit": False, "edit_id": "N/A", "edit_length": 0}

        expect_edit_file = sample_data.get("expect_edit")
        if expect_edit_file:
            expect_edit_path = self.pipeline_dir / expect_edit_file
            if expect_edit_path.exists():
                try:
                    with open(expect_edit_path, "r") as f:
                        expect_edit_data = json.load(f)

                    edits = expect_edit_data.get("edits", [])
                    if edits:
                        first_edit = edits[0]
                        edit_info["has_expected_edit"] = True
                        edit_info["edit_id"] = first_edit.get("id", "N/A")

                        # Calculate edit length
                        edit_data = first_edit.get("edit", {})
                        payload_len = len(edit_data.get("payload", ""))
                        edit_info["edit_length"] = (
                            payload_len  # this is expected insert length
                        )
                except Exception as e:
                    self.logger.warning(f"Error reading expected edit file: {e}")

        # Prepare template context
        context = {
            "sample": sample_data,
            "edit_info": edit_info,
            "qc_status": qc_status,
            "report_files": report_files,
            "generation_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        }

        # Render template
        html_content = template.render(context)

        # Write to file
        output_file = sample_report_dir / "summary.html"
        with open(output_file, "w") as f:
            f.write(html_content)

        return str(output_file)

    def generate_cnv_report(
        self, sample_data: Dict[str, Any], sample_report_dir: Path
    ) -> str:
        """Generate CNV HTML report for a sample."""
        template = self.jinja_env.get_template("cnv-report-template.html.jinja")

        # Copy CNVpytor manhattan plot
        cnvpytor_manhattan = ""
        if sample_data.get("cnvpytor_manhattan_plot"):
            cnvpytor_manhattan = self._copy_plot_file(
                sample_data["cnvpytor_manhattan_plot"],
                sample_report_dir,
                f"{sample_data['sample_id']}.cnvpytor.manhattan",
            )

        # Generate per-chromosome CNV plots from bedgraph
        cnv_plots = self._generate_cnv_plots(
            sample_data.get("cnv_bedgraph"), sample_data["sample_id"], sample_report_dir
        )

        # Prepare template context
        context = {
            "sample": sample_data,
            "cnvpytor_manhattan_plot": cnvpytor_manhattan,
            "cnv_plots": cnv_plots,
            "cnv_summary": sample_data.get("cnv_summary", {}),
            "generation_date": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        }

        # Render template
        html_content = template.render(context)

        # Write to file
        output_file = sample_report_dir / "cnv-report.html"
        with open(output_file, "w") as f:
            f.write(html_content)

        return str(output_file)

    def generate_sample_reports(self) -> List[str]:
        """Generate reports for all samples."""
        self.output_dir.mkdir(parents=True, exist_ok=True)
        generated_reports = []

        for sample_idx in range(len(self.samples)):
            sample_data = self.extract_variant_data(sample_idx)
            sample_id = sample_data["sample_id"]

            self.logger.info(f"Generating reports for sample: {sample_id}")

            # Create sample report directory with full structure
            sample_report_dir = self.output_dir / f"{sample_id}_report"
            sample_report_dir.mkdir(exist_ok=True)

            # Create directory structure
            self._create_report_directories(sample_report_dir)

            # Copy data files
            try:
                file_mapping = self._copy_data_files(sample_data, sample_report_dir)
                self.logger.info(
                    f"Copied {len(file_mapping)} data files to report directory"
                )
            except Exception as e:
                self.logger.error(f"Error copying data files for {sample_id}: {e}")

            # Track generated report files for summary
            report_files = []
            qc_status = {"on_target": "NOT EVALUATED", "off_target": "NOT EVALUATED"}

            # Generate read QC report
            try:
                read_qc_report = self.generate_read_qc_report(
                    sample_data, sample_report_dir
                )
                generated_reports.append(read_qc_report)
                report_files.append(
                    {
                        "name": "Read QC Report",
                        "description": "Sequencing read quality metrics and statistics",
                        "path": "read-qc.html",
                    }
                )
                self.logger.info(f"Generated: {read_qc_report}")
            except Exception as e:
                self.logger.error(
                    f"Error generating read QC report for {sample_id}: {e}"
                )

            # Generate edit validation report (if expect_edit exists)
            if sample_data.get("expect_edit"):
                try:
                    edit_validation_result = self.generate_edit_validation_report(
                        sample_data, sample_report_dir
                    )
                    if edit_validation_result["report_path"]:
                        generated_reports.append(edit_validation_result["report_path"])
                        qc_status = edit_validation_result["qc_status"]
                        report_files.append(
                            {
                                "name": "Edit Validation Report",
                                "description": "CRISPR edit integration analysis and variant validation",
                                "path": "edit-validation.html",
                            }
                        )
                        self.logger.info(
                            f"Generated: {edit_validation_result['report_path']}"
                        )
                except Exception as e:
                    self.logger.error(
                        f"Error generating edit validation report for {sample_id}: {e}"
                    )

            # Generate variant report
            try:
                variant_report = self.generate_variant_report(
                    sample_data, sample_report_dir
                )
                generated_reports.append(variant_report)
                report_files.append(
                    {
                        "name": "Variant Report",
                        "description": "Concerning genomic variants after parent filtering",
                        "path": "variant-report.html",
                    }
                )
                self.logger.info(f"Generated: {variant_report}")
            except Exception as e:
                self.logger.error(
                    f"Error generating variant report for {sample_id}: {e}"
                )

            # Generate CNV report
            try:
                cnv_data = self.extract_cnv_data(sample_idx)
                cnv_report = self.generate_cnv_report(cnv_data, sample_report_dir)
                generated_reports.append(cnv_report)
                report_files.append(
                    {
                        "name": "CNV Report",
                        "description": "Copy number variation analysis",
                        "path": "cnv-report.html",
                    }
                )
                self.logger.info(f"Generated: {cnv_report}")
            except Exception as e:
                self.logger.error(f"Error generating CNV report for {sample_id}: {e}")

            # Generate summary report (last, needs QC status from edit validation)
            try:
                summary_report = self.generate_summary_report(
                    sample_data, sample_report_dir, qc_status, report_files
                )
                generated_reports.append(summary_report)
                self.logger.info(f"Generated: {summary_report}")
            except Exception as e:
                self.logger.error(
                    f"Error generating summary report for {sample_id}: {e}"
                )

        return generated_reports


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(description="Generate WGS QC HTML reports")
    parser.add_argument(
        "pipeline_dir", help="Directory containing inputs.json and outputs.json"
    )
    parser.add_argument(
        "-o",
        "--output",
        default="reports",
        help="Output directory for reports (default: reports)",
    )
    parser.add_argument(
        "--rewrite-base-path", help="Rewrite absolute paths with this base path"
    )
    parser.add_argument(
        "--force-regenerate-plots",
        action="store_true",
        help="Force regeneration of depth plots even if they exist",
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Enable verbose logging"
    )

    args = parser.parse_args()

    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    try:
        generator = ReportGenerator(
            pipeline_dir=args.pipeline_dir,
            output_dir=args.output,
            base_path_rewrite=args.rewrite_base_path,
            force_regenerate_plots=args.force_regenerate_plots,
        )

        reports = generator.generate_sample_reports()

        print(f"Generated {len(reports)} reports:")
        for report in reports:
            print(f"  - {report}")

    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
