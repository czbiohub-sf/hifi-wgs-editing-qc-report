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
matplotlib.use('Agg')  # Use non-interactive backend
import matplotlib.pyplot as plt
import polars as pl
from datetime import datetime


class ReportGenerator:
    """Generate HTML reports from WGS pipeline outputs."""
    
    # Quality thresholds for color coding
    THRESHOLDS = {
        'read_length': {'good': 15000, 'caution': 12000},
        'read_quality': {'good': 29, 'caution': 22},
        'mapped_reads': {'good': 4800000, 'caution': 4200000},
        'mapped_percent': {'good': 99, 'caution': 95},
        'mean_depth': {'good': 30, 'caution': 20},
        'hifi_reads': {'good': 6000000, 'caution': 5000000},
        'hifi_passes': {'good': 6, 'caution': 4},
    }
    
    def __init__(self, pipeline_dir: str, output_dir: str = "reports", 
                 base_path_rewrite: Optional[str] = None, force_regenerate_plots: bool = False):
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
        logging.basicConfig(level=logging.INFO, 
                          format='%(levelname)s: %(message)s')
        self.logger = logging.getLogger(__name__)
        
        # Load pipeline data
        self.inputs = self._load_json('inputs.json')
        self.outputs = self._load_json('outputs.json')
        self.samples = self.inputs['humanwgs_family.family']['samples']
        
        # Set up Jinja2 environment
        template_dir = Path(__file__).parent / 'templates'
        self.jinja_env = Environment(loader=FileSystemLoader(template_dir))
    
    def _load_json(self, filename: str) -> Dict:
        """Load and parse JSON file."""
        filepath = self.pipeline_dir / filename
        if not filepath.exists():
            raise FileNotFoundError(f"Required file not found: {filepath}")
        
        with open(filepath, 'r') as f:
            return json.load(f)
    
    def _rewrite_path(self, path: str) -> str:
        """Rewrite absolute path if base_path_rewrite is specified."""
        if not self.base_path_rewrite or not os.path.isabs(path):
            return path
        
        # Extract relative path from the original absolute path
        path_obj = Path(path)
        # Find the pipeline output directory in the path
        parts = path_obj.parts
        if 'out' in parts:
            out_idx = parts.index('out')
            relative_path = Path(*parts[out_idx:])
            return str(Path(self.base_path_rewrite) / relative_path)
        
        return path
    
    def _get_quality_class(self, value: float, metric: str) -> str:
        """Get CSS class for quality color coding."""
        if metric not in self.THRESHOLDS:
            return ''
        
        thresholds = self.THRESHOLDS[metric]
        if value >= thresholds['good']:
            return 'val-good'
        elif value >= thresholds['caution']:
            return 'val-caution'
        else:
            return 'val-bad'
    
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
            'sample_id': sample['sample_id'],
            'sex': sample.get('sex', 'Unknown'),
            'father_id': sample.get('father_id'),
            'mother_id': sample.get('mother_id'),
        }
        
        # Extract CCS stats if available
        data['ccs_stats'] = self._extract_ccs_stats(sample.get('ccs_stats', []))
        
        # Extract statistics with defaults
        stats = {
            'num_reads': self._safe_get_output('humanwgs_family.stat_num_reads', sample_idx, '0'),
            'mean_depth': self._safe_get_output('humanwgs_family.stat_mean_depth', sample_idx, '0.0'),
            'mapped_percent': self._safe_get_output('humanwgs_family.stat_mapped_percent', sample_idx, '0.0'),
            'read_length_median': self._safe_get_output('humanwgs_family.stat_read_length_median', sample_idx, '0'),
            'read_quality_mean': self._safe_get_output('humanwgs_family.stat_read_quality_mean', sample_idx, '0.0'),
            'sv_ins_count': self._safe_get_output('humanwgs_family.stat_sv_INS_count', sample_idx, '0'),
            'sv_del_count': self._safe_get_output('humanwgs_family.stat_sv_DEL_count', sample_idx, '0'),
        }
        
        # Convert to float/int where appropriate
        try:
            stats['mean_depth'] = float(stats['mean_depth']) if stats['mean_depth'] else 0.0
            stats['mapped_percent'] = float(stats['mapped_percent']) if stats['mapped_percent'] else 0.0
            stats['read_length_median'] = int(float(stats['read_length_median'])) if stats['read_length_median'] else 0
            stats['read_quality_mean'] = float(stats['read_quality_mean']) if stats['read_quality_mean'] else 0.0
            stats['num_reads'] = int(stats['num_reads']) if stats['num_reads'] else 0
        except (ValueError, TypeError) as e:
            self.logger.warning(f"Error converting stats for sample {sample_idx}: {e}")
            # Set default values if conversion fails
            stats.update({
                'mean_depth': 0.0,
                'mapped_percent': 0.0,
                'read_length_median': 0,
                'read_quality_mean': 0.0,
                'num_reads': 0
            })
        
        # Add quality classes
        stats['read_length_class'] = self._get_quality_class(stats['read_length_median'], 'read_length')
        stats['read_quality_class'] = self._get_quality_class(stats['read_quality_mean'], 'read_quality')
        stats['mapped_percent_class'] = self._get_quality_class(stats['mapped_percent'], 'mapped_percent')
        stats['mean_depth_class'] = self._get_quality_class(stats['mean_depth'], 'mean_depth')
        
        data.update(stats)
        
        # File paths
        data['read_length_plot'] = self._safe_get_output('humanwgs_family.read_length_plot', sample_idx)
        data['read_quality_plot'] = self._safe_get_output('humanwgs_family.read_quality_plot', sample_idx)
        data['mosdepth_region_bed'] = self._safe_get_output('humanwgs_family.mosdepth_region_bed', sample_idx)
        data['small_variants_concerning'] = self._safe_get_output('humanwgs_family.small_variant_annotated_filtered_tsv', sample_idx)
        data['structural_variants_concerning'] = self._safe_get_output('humanwgs_family.sv_annotated_concerning_tsv', sample_idx)
        data['sv_annotated_ccg_ranked'] = self._safe_get_output('humanwgs_family.sv_annotated_ccg_ranked_tsv', sample_idx)        
        data['parent_filtered_small_variant_vcf'] = self._safe_get_output('humanwgs_family.parent_filtered_small_variant_vcf', sample_idx)
        data['parent_filtered_sv_vcf'] = self._safe_get_output('humanwgs_family.parent_filtered_sv_vcf', sample_idx)
        data['truvari_sv_consistency_report'] = self._safe_get_output('humanwgs_family.truvari_sv_consistency_report_txt', -1)
        data['truvari_small_variant_consistency_report'] = self._safe_get_output('humanwgs_family.truvari_small_variant_consistency_report_txt', -1)
        
        # Rewrite paths if needed
        path_keys = ['read_length_plot', 'read_quality_plot', 'mosdepth_region_bed', 'small_variants_concerning', 
                     'structural_variants_concerning', 'sv_annotated_ccg_ranked', 'parent_filtered_small_variant_vcf', 
                     'parent_filtered_sv_vcf', 'truvari_sv_consistency_report', 'truvari_small_variant_consistency_report']
        for key in path_keys:
            if data[key]:
                data[key] = self._rewrite_path(data[key])
        
        return data
    
    def _extract_ccs_stats(self, ccs_stats_files: List[str]) -> Dict[str, Any]:
        """Extract CCS statistics from JSON report files."""
        if not ccs_stats_files:
            return {}
        
        combined_stats = {
            'zmw_input': 0,
            'zmw_passed': 0,
            'zmw_failed': 0,
            'yield_percent': 0.0,
            'mean_hifi_passes': 0.0,
            'mean_hifi_read_length': 0,
        }
        
        total_files = 0
        for ccs_file in ccs_stats_files:
            ccs_path = self.pipeline_dir / ccs_file
            if not ccs_path.exists():
                self.logger.warning(f"CCS stats file not found: {ccs_path}")
                continue
                
            try:
                with open(ccs_path, 'r') as f:
                    ccs_data = json.load(f)
                    
                # Extract key metrics from attributes
                attributes = ccs_data.get('attributes', [])
                stats = {attr['id']: attr['value'] for attr in attributes}
                
                combined_stats['zmw_input'] += stats.get('ccs_processing.zmw_input', 0)
                combined_stats['zmw_passed'] += stats.get('ccs_processing.zmw_passed_yield', 0)
                combined_stats['zmw_failed'] += stats.get('ccs_processing.zmw_filtered_yield', 0)
                
                # Accumulate pass and length stats for averaging
                if 'ccs_processing.mean_npasses_q20' in stats:
                    combined_stats['mean_hifi_passes'] += stats['ccs_processing.mean_npasses_q20']
                if 'ccs_processing.mean_ccs_readlength_q20' in stats:
                    combined_stats['mean_hifi_read_length'] += stats['ccs_processing.mean_ccs_readlength_q20']
                
                total_files += 1
                    
            except Exception as e:
                self.logger.warning(f"Error reading CCS stats file {ccs_path}: {e}")
        
        # Calculate averages and percentages
        if total_files > 0:
            combined_stats['mean_hifi_passes'] /= total_files
            combined_stats['mean_hifi_read_length'] = int(combined_stats['mean_hifi_read_length'] / total_files)
        
        if combined_stats['zmw_input'] > 0:
            combined_stats['yield_percent'] = round(
                (combined_stats['zmw_passed'] / combined_stats['zmw_input']) * 100, 2
            )
        
        # Add quality classes
        combined_stats['yield_class'] = self._get_quality_class(combined_stats['yield_percent'], 'mapped_percent')
        combined_stats['passes_class'] = self._get_quality_class(combined_stats['mean_hifi_passes'], 'hifi_passes')
        combined_stats['length_class'] = self._get_quality_class(combined_stats['mean_hifi_read_length'], 'read_length')
        
        return combined_stats
    
    def _calculate_parent_filtering_stats(self, sample_data: Dict[str, Any]) -> Dict[str, Any]:
        """Calculate statistics about parent variant filtering."""
        stats = {
            'parent_sv_filtered': 0,
            'parent_small_variants_filtered': 0
        }
        
        sample_id = sample_data.get('sample_id', '')

        # Get original variant counts from truvari consistency reports
        original_sv_count = self._get_truvari_variant_count(
            sample_data.get('truvari_sv_consistency_report'), sample_id
        )
        original_small_count = self._get_truvari_variant_count(
            sample_data.get('truvari_small_variant_consistency_report'), sample_id
        )
        
        # Count remaining variants after parent filtering using bcftools
        remaining_sv_count = self._count_vcf_variants(sample_data.get('parent_filtered_sv_vcf'))
        remaining_small_count = self._count_vcf_variants(sample_data.get('parent_filtered_small_variant_vcf'))
        
        # Calculate filtered counts (original - remaining)
        stats['parent_sv_filtered'] = max(0, original_sv_count - remaining_sv_count)
        stats['parent_small_variants_filtered'] = max(0, original_small_count - remaining_small_count)
        
        return stats
    
    def _get_truvari_variant_count(self, report_file: str, sample_id: str) -> int:
        """Extract variant count for a sample from truvari consistency report."""
        if not report_file or not os.path.exists(report_file):
            return 0
        
        try:
            with open(report_file, 'r') as f:
                for line in f:
                    if line.startswith('#') or not line.strip():
                        continue
                    # Look for lines like: "/path/to/czML1093.vcf.gz	53566"
                    if sample_id in line and '.vcf.gz' in line:
                        parts = line.strip().split('\t')
                        if len(parts) >= 2:
                            try:
                                return int(parts[-1])
                            except ValueError:
                                continue
        except Exception as e:
            self.logger.warning(f"Error reading truvari report {report_file}: {e}")
        
        return 0
    
    def _count_vcf_variants(self, vcf_file: str) -> int:
        """Count variants in VCF file using bcftools."""
        if not vcf_file or not os.path.exists(vcf_file):
            return 0
        
        try:
            # Use bcftools to count non-header lines
            cmd = ['bcftools', 'view', '-H', vcf_file]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
            
            if result.returncode != 0:
                self.logger.warning(f"Error counting variants in {vcf_file}: {result.stderr}")
                return 0
            
            # Count lines in output
            count = len([line for line in result.stdout.strip().split('\n') if line.strip()])
            return count
            
        except Exception as e:
            self.logger.warning(f"Error counting variants in {vcf_file}: {e}")
            return 0
    
    def _parse_small_variants(self, variant_file: str, max_variants: int = 1000) -> List[Dict[str, Any]]:
        """Parse small variants from TSV file."""
        if not variant_file or not os.path.exists(variant_file):
            self.logger.warning(f"Small variants file not found: {variant_file}")
            return []
        
        variants = []
        try:
            with open(variant_file, 'r') as f:
                reader = csv.DictReader(f, delimiter='\t')
                for i, row in enumerate(reader):
                    if i >= max_variants:  # Limit number of variants to avoid huge reports
                        break
                    
                    # Extract genotype, depth, and VAF from FORMAT field
                    format_field = row.get('FORMAT', '')
                    sample_field = row.get('sample', '')
                    genotype, depth, vaf = self._parse_variant_format(format_field, sample_field)
                    
                    variant = {
                        'CHROM': row.get('CHROM', ''),
                        'POS': row.get('POS', ''),
                        'REF': row.get('REF', ''),
                        'ALT': row.get('ALT', ''),
                        'genotype': genotype,
                        'depth': depth,
                        'vaf': vaf,
                        'Consequence': row.get('Consequence', ''),
                        'IMPACT': row.get('IMPACT', ''),
                        'SYMBOL': row.get('SYMBOL', ''),
                        'Gene': row.get('Gene', ''),
                        'Amino_acids': row.get('Amino_acids', ''),
                        'Existing_variation': row.get('Existing_variation', ''),
                        'gnomADg_AF': row.get('gnomADg_AF', ''),
                    }
                    variants.append(variant)
        except Exception as e:
            self.logger.error(f"Error parsing small variants file {variant_file}: {e}")
        
        return variants
    
    def _parse_structural_variants(self, variant_file: str, max_variants: int = 1000, sample_idx: int = 0) -> List[Dict[str, Any]]:
        """Parse structural variants from TSV file."""
        if not variant_file or not os.path.exists(variant_file):
            self.logger.warning(f"Structural variants file not found: {variant_file}")
            return []
        
        variants = []
        try:
            with open(variant_file, 'r') as f:
                reader = csv.DictReader(f, delimiter='\t')
                for i, row in enumerate(reader):
                    if i >= max_variants:  # Limit number of variants
                        break
                    
                    # Extract genotype, depth, and VAF from FORMAT field 
                    format_field = row.get('FORMAT', '')
                    sample_id = self.samples[sample_idx]['sample_id'] if sample_idx < len(self.samples) else ''
                    sample_values = row.get(sample_id, '')  # Get sample column dynamically
                    genotype, depth, vaf = self._parse_variant_format(format_field, sample_values)
                    
                    variant = {
                        'AnnotSV_ID': row.get('AnnotSV_ID', ''),
                        'SV_chrom': row.get('SV_chrom', ''),
                        'SV_start': row.get('SV_start', ''),
                        'SV_length': row.get('SV_length', ''),
                        'SV_type': row.get('SV_type', ''),
                        'REF': row.get('REF', ''),
                        'ALT': row.get('ALT', ''),
                        'depth': depth,
                        'genotype': genotype,
                        'vaf': vaf,
                        'Gene_name': row.get('Gene_name', ''),
                        'Overlapped_CDS_length': row.get('Overlapped_CDS_length', ''),
                        'Overlapped_CDS_percent': row.get('Overlapped_CDS_percent', ''),
                        'Frameshift': row.get('Frameshift', ''),
                        'GenCC_classification': row.get('GenCC_classification', ''),
                        'GenCC_disease': row.get('GenCC_disease', ''),
                        'ACMG_class': row.get('ACMG_class', ''),
                        'AnnotSV_ranking_score': row.get('AnnotSV_ranking_score', ''),
                        'OMIM_phenotype': row.get('OMIM_phenotype', ''),
                        'LOEUF_bin': row.get('LOEUF_bin', ''),
                    }
                    variants.append(variant)
        except Exception as e:
            self.logger.error(f"Error parsing structural variants file {variant_file}: {e}")
        
        return variants

    def _parse_ccg_ranked_variants(self, ccg_file: str, sample_idx: int = 0) -> Dict[str, List[Dict[str, Any]]]:
        """Parse CCG ranked structural variants TSV and group by AnnotSV_ID."""
        if not ccg_file or not os.path.exists(ccg_file):
            self.logger.warning(f"CCG ranked variants file not found: {ccg_file}")
            return {}
        
        ccg_variants = {}
        try:
            with open(ccg_file, 'r') as f:
                reader = csv.DictReader(f, delimiter='\t')
                for row in reader:
                    annotsv_id = row.get('AnnotSV_ID', '')
                    if annotsv_id:
                        if annotsv_id not in ccg_variants:
                            ccg_variants[annotsv_id] = []

                        format_field = row.get('FORMAT', '')
                        sample_id = self.samples[sample_idx]['sample_id'] if sample_idx < len(self.samples) else ''
                        sample_values = row.get(sample_id, '')  # Get sample column dynamically
                        genotype, depth, vaf = self._parse_variant_format(format_field, sample_values)

                        ccg_detail = {
                            'AnnotSV_type': row.get('AnnotSV_type', ''),
                            'Gene_name': row.get('Gene_name', ''),
                            'Overlapped_CDS_length': row.get('Overlapped_CDS_length', ''),
                            'Location': row.get('Location', ''),
                            'genotype': genotype,
                            'depth': depth,
                            'vaf': vaf,
                            'Intersected_gene': row.get('Intersected_gene', ''),
                            'Frameshift': row.get('Frameshift', ''),
                            'Exon_count': row.get('Exon_count', ''),
                            'GenCC_disease': row.get('GenCC_disease', ''),
                            'GenCC_classification': row.get('GenCC_classification', ''),
                            'OMIM_phenotype': row.get('OMIM_phenotype', ''),
                        }
                        ccg_variants[annotsv_id].append(ccg_detail)
        except Exception as e:
            self.logger.error(f"Error parsing CCG ranked variants file {ccg_file}: {e}")
        
        return ccg_variants
    
    def _parse_variant_format(self, format_field: str, sample_field: str) -> tuple:
        """Parse FORMAT and sample fields to extract genotype, depth, and VAF."""
        genotype = 'N/A'
        depth = 'N/A'
        vaf = 'N/A'
        
        if not format_field or not sample_field:
            return genotype, depth, vaf
        
        try:
            format_keys = format_field.split(':')
            sample_values = sample_field.split(':')
            
            if len(format_keys) == len(sample_values):
                field_map = dict(zip(format_keys, sample_values))
                genotype = field_map.get('GT', 'N/A')
                
                # Get depth - prioritize DP over AD for total depth
                depth = field_map.get('DP', 'N/A')
                
                # Calculate VAF from AD and DP
                ad_field = field_map.get('AD', '')
                dp_field = field_map.get('DP', '')
                
                if ad_field and dp_field and ad_field != 'N/A' and dp_field != 'N/A':
                    try:
                        # AD field format is typically "REF,ALT" or "REF,ALT1,ALT2,..."
                        ad_values = ad_field.split(',')
                        dp_value = int(dp_field)
                        
                        if len(ad_values) >= 2 and dp_value > 0:
                            # Sum all ALT allele depths (everything except REF which is first)
                            alt_depth = sum(int(val) for val in ad_values[1:] if val.isdigit())
                            vaf = round(alt_depth / dp_value, 3)
                    except (ValueError, ZeroDivisionError) as e:
                        self.logger.debug(f"Error calculating VAF: {e}")
                        vaf = 'N/A'
                        
        except Exception as e:
            self.logger.debug(f"Error parsing variant format: {e}")
        
        return genotype, depth, vaf
    
    def _calculate_variant_length_and_type(self, ref: str, alt: str, info: str) -> tuple:
        """Calculate variant length and type from REF/ALT or INFO fields."""
        # Parse INFO field for structural variants
        info_dict = {}
        for info_item in info.split(';'):
            if '=' in info_item:
                key, value = info_item.split('=', 1)
                info_dict[key] = value
        
        # Check if this is a structural variant (has SVTYPE and SVLEN)
        if 'SVTYPE' in info_dict and 'SVLEN' in info_dict:
            var_type = info_dict['SVTYPE']
            try:
                length = abs(int(info_dict['SVLEN']))
            except ValueError:
                length = 0
        else:
            # This is a small variant - calculate from REF/ALT
            ref_len = len(ref)
            alt_len = len(alt)
            
            if ref_len == alt_len == 1:
                var_type = 'SNV'
                length = 1
            elif ref_len > alt_len:
                var_type = 'DEL'
                length = ref_len - alt_len
            elif alt_len > ref_len:
                var_type = 'INS'
                length = alt_len - ref_len
            else:
                var_type = 'COMPLEX'
                length = max(ref_len, alt_len)
        
        return length, var_type
    
    def extract_variant_data(self, sample_idx: int) -> Dict[str, Any]:
        """Extract variant data for a sample."""
        sample_data = self.extract_sample_data(sample_idx)
        
        # Add sample index and original sample data for edit validation
        sample_data['sample_idx'] = sample_idx
        sample_data['expect_edit'] = self.samples[sample_idx].get('expect_edit')
        
        # Parse concerning variants (these are already filtered)
        sample_data['small_variants'] = self._parse_small_variants(
            sample_data.get('small_variants_concerning')
        )
        
        # Parse CCG ranked data first
        ccg_data = self._parse_ccg_ranked_variants(
            sample_data.get('sv_annotated_ccg_ranked', ''),
            sample_idx=sample_idx
        )
        
        # Parse structural variants and integrate CCG details
        sample_data['structural_variants'] = self._parse_structural_variants(
            sample_data.get('structural_variants_concerning'),
            max_variants=1000,
            sample_idx=sample_idx
        )
        
        # Add CCG details to structural variants
        for variant in sample_data['structural_variants']:
            annotsv_id = variant.get('AnnotSV_ID', '')
            if annotsv_id in ccg_data:
                variant['ccg_details'] = ccg_data[annotsv_id]
        
        # Calculate parent filtering statistics
        sample_data.update(self._calculate_parent_filtering_stats(sample_data))
        
        return sample_data
    
    def _copy_plot_file(self, source_path: str, sample_report_dir: Path, plot_name: str) -> str:
        """Copy plot file to sample report directory and return relative path."""
        if not source_path or not os.path.exists(source_path):
            self.logger.warning(f"Plot file not found: {source_path}")
            return ""
        
        plots_dir = sample_report_dir / 'resources' / 'plots'
        plots_dir.mkdir(parents=True, exist_ok=True)
        
        dest_path = plots_dir / f"{plot_name}.png"
        shutil.copy2(source_path, dest_path)
        
        return f"resources/plots/{plot_name}.png"
    
    def _generate_depth_plots(self, mosdepth_bed_file: str, sample_id: str, sample_report_dir: Path) -> List[str]:
        """Generate chromosome depth plots using R script."""
        if not mosdepth_bed_file or not os.path.exists(mosdepth_bed_file):
            self.logger.warning(f"Mosdepth BED file not found: {mosdepth_bed_file}")
            return []
        
        # Create plots directory
        plots_dir = sample_report_dir / 'resources' / 'plots'
        plots_dir.mkdir(parents=True, exist_ok=True)
        
        # Generate plots for a subset of chromosomes to avoid too many plots
        chromosomes = "9,X"  # Focus on key chromosomes
        
        # Check if plots already exist (unless forced regeneration)
        if not self.force_regenerate_plots:
            existing_plots = []
            all_plots_exist = True
            for chrom in chromosomes.split(','):
                plot_file = plots_dir / f"{sample_id}_chr{chrom}_depth.png"
                if plot_file.exists():
                    relative_path = f"resources/plots/{plot_file.name}"
                    existing_plots.append(relative_path)
                    self.logger.info(f"Using existing depth plot: {relative_path}")
                else:
                    all_plots_exist = False
                    break
            
            if all_plots_exist:
                self.logger.info(f"All depth plots already exist for {sample_id}, skipping regeneration")
                return existing_plots
        
        # R script path
        r_script_path = Path(__file__).parent / 'plot_depth.R'
        if not r_script_path.exists():
            self.logger.error(f"R script not found: {r_script_path}")
            return []
        
        try:
            # Run R script
            cmd = [
                'Rscript',
                str(r_script_path),
                mosdepth_bed_file,
                str(plots_dir),
                sample_id,
                chromosomes
            ]
            
            self.logger.info(f"Generating depth plots for {sample_id}...")
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=300  # 5 minute timeout
            )
            
            if result.returncode != 0:
                self.logger.error(f"R script failed: {result.stderr}")
                return []
            
            # Find generated plot files
            plot_files = []
            for chrom in chromosomes.split(','):
                plot_file = plots_dir / f"{sample_id}_chr{chrom}_depth.png"
                if plot_file.exists():
                    # Return relative path from sample report directory
                    relative_path = f"resources/plots/{plot_file.name}"
                    plot_files.append(relative_path)
                    self.logger.info(f"Generated depth plot: {relative_path}")
            
            return plot_files
            
        except subprocess.TimeoutExpired:
            self.logger.error(f"R script timed out for {sample_id}")
            return []
        except Exception as e:
            self.logger.error(f"Error generating depth plots for {sample_id}: {e}")
            return []
    
    def generate_read_qc_report(self, sample_data: Dict[str, Any], sample_report_dir: Path) -> str:
        """Generate read QC HTML report for a sample."""
        template = self.jinja_env.get_template('read-qc-template.html.jinja')
        
        # Copy plot files
        read_length_plot = self._copy_plot_file(
            sample_data['read_length_plot'], 
            sample_report_dir, 
            f"{sample_data['sample_id']}_read_length"
        )
        read_quality_plot = self._copy_plot_file(
            sample_data['read_quality_plot'], 
            sample_report_dir, 
            f"{sample_data['sample_id']}_read_quality"
        )
        
        # Generate depth plots
        depth_plots = self._generate_depth_plots(
            sample_data.get('mosdepth_region_bed'),
            sample_data['sample_id'],
            sample_report_dir
        )
        
        # Prepare template context
        context = {
            'sample': sample_data,
            'read_length_plot_path': read_length_plot,
            'read_quality_plot_path': read_quality_plot,
            'depth_plots': depth_plots,
        }
        
        # Render template
        html_content = template.render(context)
        
        # Write to file
        output_file = sample_report_dir / 'read-qc.html'
        with open(output_file, 'w') as f:
            f.write(html_content)
        
        return str(output_file)
    
    def generate_variant_report(self, sample_data: Dict[str, Any], sample_report_dir: Path) -> str:
        """Generate variant HTML report for a sample."""
        template = self.jinja_env.get_template('variant-report-template.html.jinja')
        
        # Prepare template context
        context = {
            'sample': sample_data,
        }
        
        # Render template
        html_content = template.render(context)
        
        # Write to file
        output_file = sample_report_dir / 'variant-report.html'
        with open(output_file, 'w') as f:
            f.write(html_content)
        
        return str(output_file)
    
    def _parse_cnv_calls(self, cnv_vcf_path: str) -> List[Dict[str, Any]]:
        """Parse CNV calls from VCF file."""
        if not cnv_vcf_path or not os.path.exists(cnv_vcf_path):
            self.logger.warning(f"CNV VCF file not found: {cnv_vcf_path}")
            return []
        
        cnv_calls = []
        try:
            # Use bcftools to parse VCF
            cmd = ['bcftools', 'view', '-H', cnv_vcf_path]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            
            if result.returncode != 0:
                self.logger.error(f"Error parsing CNV VCF: {result.stderr}")
                return []
            
            for line in result.stdout.strip().split('\n'):
                if not line:
                    continue
                
                fields = line.split('\t')
                if len(fields) < 10:
                    continue
                
                chrom, pos, id_field, ref, alt, qual, filter_field, info, format_field, sample = fields[:10]
                
                # Parse INFO field for SVTYPE, END, SVLEN
                info_dict = {}
                for info_item in info.split(';'):
                    if '=' in info_item:
                        key, value = info_item.split('=', 1)
                        info_dict[key] = value
                
                # Parse FORMAT field for copy number
                format_keys = format_field.split(':')
                sample_values = sample.split(':')
                sample_dict = dict(zip(format_keys, sample_values)) if len(format_keys) == len(sample_values) else {}
                
                cnv_call = {
                    'chrom': chrom,
                    'start': int(pos),
                    'end': int(info_dict.get('END', pos)),
                    'length': abs(int(info_dict.get('SVLEN', 0))),
                    'svtype': info_dict.get('SVTYPE', ''),
                    'copy_number': sample_dict.get('CN', 'N/A'),
                    'genotype': sample_dict.get('GT', 'N/A'),
                    'quality': qual
                }
                cnv_calls.append(cnv_call)
                
        except Exception as e:
            self.logger.error(f"Error parsing CNV calls from {cnv_vcf_path}: {e}")
        
        return cnv_calls
    
    def _calculate_cnv_summary(self, cnv_calls: List[Dict[str, Any]]) -> Dict[str, Any]:
        """Calculate summary statistics for CNV calls."""
        if not cnv_calls:
            return {
                'total_calls': 0,
                'deletions': 0,
                'duplications': 0,
                'total_bp': 0
            }
        
        total_calls = len(cnv_calls)
        deletions = sum(1 for call in cnv_calls if call['svtype'] == 'DEL')
        duplications = sum(1 for call in cnv_calls if call['svtype'] == 'DUP')
        total_bp = sum(call['length'] for call in cnv_calls)
        
        return {
            'total_calls': total_calls,
            'deletions': deletions,
            'duplications': duplications,
            'total_bp': total_bp
        }
    
    def _generate_cnv_plots(self, cnv_bedgraph_path: str, sample_id: str, sample_report_dir: Path) -> List[str]:
        """Generate per-chromosome CNV rectangle plots using matplotlib."""
        if not cnv_bedgraph_path or not os.path.exists(cnv_bedgraph_path):
            self.logger.warning(f"CNV bedgraph file not found: {cnv_bedgraph_path}")
            return []
        
        # Create plots directory
        plots_dir = sample_report_dir / 'resources' / 'plots'
        plots_dir.mkdir(parents=True, exist_ok=True)
        
        # Define chromosomes to plot
        chromosomes = ['chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10',
                      'chr11', 'chr12', 'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 
                      'chr20', 'chr21', 'chr22', 'chrX', 'chrY']
        
        try:
            # Read bedgraph file using polars
            df = pl.read_csv(
                cnv_bedgraph_path,
                separator='\t',
                has_header=False,
                new_columns=['chrom', 'start', 'end', 'copy_number']
            )
            
            plot_paths = []
            
            for chrom in chromosomes:
                # Check if we have data for this chromosome
                chrom_data = df.filter(pl.col('chrom') == chrom)
                if chrom_data.height == 0:
                    continue
                
                # Check if plot already exists (unless forced regeneration)
                plot_file = plots_dir / f"{sample_id}_{chrom}_cnv.png"
                if not self.force_regenerate_plots and plot_file.exists():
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
                    start = row['start']
                    end = row['end']
                    width = end - start
                    copy_number = row['copy_number']
                    
                    # Color based on copy number
                    if copy_number < 2:
                        color = 'red'  # Deletion
                    elif copy_number > 2:
                        color = 'blue'  # Duplication
                    else:
                        color = 'gray'  # Normal
                    
                    # Draw rectangle from start to end, with height representing copy number
                    rect = plt.Rectangle((start, 0), width, copy_number, 
                                       facecolor=color, alpha=0.7, edgecolor=color, linewidth=0.5)
                    ax.add_patch(rect)
                
                # Add horizontal line at CN=2 (normal diploid)
                ax.axhline(y=2, color='black', linestyle='--', alpha=0.8, linewidth=1, label='Normal (CN=2)')
                
                # Set axis properties
                ax.set_xlim(0, chrom_df['end'].max())
                ax.set_xlabel(f'{chrom} Position (bp)')
                ax.set_ylabel('Copy Number')
                ax.grid(True, alpha=0.3)
                ax.legend()
                
                # Format x-axis with MB units, start from 0 - force integer labels
                ax.ticklabel_format(style='plain', axis='x')
                x_ticks = ax.get_xticks()
                ax.set_xticks(x_ticks)
                ax.set_xticklabels([f'{int(x/1e6)}M' for x in x_ticks])
                
                # Set y-axis limits and format with integer labels
                y_min = 0
                y_max = max(5, int(chrom_df['copy_number'].max()))
                ax.set_ylim(y_min, y_max)
                
                # Force integer y-axis labels
                y_ticks = range(int(y_min), int(y_max) + 1)
                ax.set_yticks(y_ticks)
                ax.set_yticklabels([str(int(y)) for y in y_ticks])
                
                plt.tight_layout()
                plt.savefig(plot_file, dpi=150, bbox_inches='tight')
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
        
        # Get CNV file paths
        cnv_bedgraph = self._safe_get_output('humanwgs_family.cnv_copynum_bedgraph', sample_idx)
        cnv_vcf = self._safe_get_output('humanwgs_family.cnv_vcf', sample_idx)
        
        if cnv_bedgraph:
            cnv_bedgraph = self._rewrite_path(cnv_bedgraph)
        if cnv_vcf:
            cnv_vcf = self._rewrite_path(cnv_vcf)
        
        sample_data['cnv_bedgraph'] = cnv_bedgraph
        sample_data['cnv_vcf'] = cnv_vcf
        
        # Parse CNV calls for summary
        cnv_calls = self._parse_cnv_calls(cnv_vcf) if cnv_vcf else []
        sample_data['cnv_summary'] = self._calculate_cnv_summary(cnv_calls)
        
        return sample_data
    
    def generate_edit_validation_report(self, sample_data: Dict[str, Any], sample_report_dir: Path) -> str:
        """Generate edit validation HTML report for a sample."""
        template = self.jinja_env.get_template('edit-validation-template.html.jinja')
        
        # Get expect_edit data from sample
        expect_edit_file = sample_data.get('expect_edit')
        
        if not expect_edit_file:
            self.logger.warning(f"No expect_edit file for sample {sample_data['sample_id']}")
            return None
        
        # Load expected edit data
        expect_edit_path = self.pipeline_dir / expect_edit_file
        if not expect_edit_path.exists():
            self.logger.warning(f"Expected edit file not found: {expect_edit_path}")
            return None
        
        with open(expect_edit_path, 'r') as f:
            expect_edit_data = json.load(f)
        
        # Process each edit
        edit_results = []
        for edit in expect_edit_data.get('edits', []):
            edit_result = self._process_expected_edit(edit, sample_data)
            edit_results.append(edit_result)
        
        # Use first edit for template (assuming single edit per sample for now)
        if edit_results:
            context = edit_results[0]
            context['sample'] = sample_data
        else:
            context = {
                'sample': sample_data,
                'edit_confirmed': False,
                'on_target_variants': [],
                'off_target_activity': False,
                'guide_sequence': 'N/A',
                'off_target_sites_checked': 0,
                'off_target_hits': 0,
                'off_target_variants': []
            }
        
        # Render template
        html_content = template.render(context)
        
        # Write to file
        output_file = sample_report_dir / 'edit-validation.html'
        with open(output_file, 'w') as f:
            f.write(html_content)
        
        return str(output_file)
    
    def _process_expected_edit(self, edit: Dict[str, Any], sample_data: Dict[str, Any]) -> Dict[str, Any]:
        """Process expected edit and find matching variants."""
        target = edit['target']
        edit_info = edit['edit']
        
        # Determine which VCF file to search based on edit type and length
        payload_length = len(edit_info.get('payload', ''))
        edit_type = edit_info.get('type')
        
        if edit_type == 'SNV' or (edit_type in ['INS', 'DEL'] and payload_length < 50):
            vcf_file_key = 'parent_filtered_small_variant_vcf'
        else:
            vcf_file_key = 'parent_filtered_sv_vcf'
        
        # Search for on-target variants
        on_target_variants = self._search_variants_in_region(
            sample_data, vcf_file_key, target['chr'], target['start'], target['end']
        )
        
        # Search for off-target variants
        off_target_variants = []
        off_target_sites_checked = 0
        
        if 'offtarget_bed' in edit:
            off_target_bed_path = self.pipeline_dir / edit['offtarget_bed']
            if off_target_bed_path.exists():
                off_target_variants, off_target_sites_checked = self._search_off_target_variants(
                    sample_data, vcf_file_key, off_target_bed_path
                )
        
        return {
            'edit_confirmed': len(on_target_variants) > 0,
            'on_target_variants': on_target_variants,
            'off_target_activity': len(off_target_variants) > 0,
            'guide_sequence': edit_info.get('guide', 'N/A'),
            'off_target_sites_checked': off_target_sites_checked,
            'off_target_hits': len(off_target_variants),
            'off_target_variants': off_target_variants
        }
    
    def _search_variants_in_region(self, sample_data: Dict[str, Any], vcf_file_key: str, chrom: str, start: int, end: int) -> List[Dict[str, Any]]:
        """Search for variants in a genomic region using bcftools."""
        vcf_file = sample_data.get(vcf_file_key)
        if not vcf_file or not os.path.exists(vcf_file):
            return []
        
        variants = []
        temp_index = None
        try:
            # Create temporary index
            temp_index = f"/tmp/{os.path.basename(vcf_file)}.{os.getpid()}.csi"
            index_cmd = ['bcftools', 'index', '-o', temp_index, vcf_file]
            index_result = subprocess.run(index_cmd, capture_output=True, text=True, timeout=60)
            
            if index_result.returncode != 0:
                self.logger.warning(f"Error creating index for {vcf_file}: {index_result.stderr}")
                return []
            
            # Use bcftools to filter by region with indexed VCF
            region = f"{chrom}:{start}-{end}"
            vcf_with_index = f"{vcf_file}##idx##/{temp_index}"
            cmd = ['bcftools', 'view', '-H', '-r', region, vcf_with_index]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            
            if result.returncode != 0:
                self.logger.warning(f"Error searching variants in region {region}: {result.stderr}")
                return []
            
            for line in result.stdout.strip().split('\n'):
                if not line:
                    continue
                
                fields = line.split('\t')
                if len(fields) < 10:
                    continue
                
                chrom_vcf, pos, _, ref, alt, _, _, info, format_field, sample_field = fields[:10]
                
                # Parse FORMAT field
                genotype, depth, vaf = self._parse_variant_format(format_field, sample_field)
                
                # Calculate variant length and type
                length, var_type = self._calculate_variant_length_and_type(ref, alt, info)
                
                variants.append({
                    'chrom': chrom_vcf,
                    'pos': pos,
                    'ref': ref,
                    'alt': alt,
                    'length': length,
                    'type': var_type,
                    'genotype': genotype,
                    'depth': depth,
                    'vaf': vaf
                })
        
        except Exception as e:
            self.logger.error(f"Error searching variants in region {chrom}:{start}-{end}: {e}")
        finally:
            # Clean up temporary index file
            if temp_index and os.path.exists(temp_index):
                try:
                    os.remove(temp_index)
                except Exception as e:
                    self.logger.debug(f"Failed to remove temporary index {temp_index}: {e}")
        
        return variants
    
    def _search_off_target_variants(self, sample_data: Dict[str, Any], vcf_file_key: str, bed_file: Path) -> tuple:
        """Search for variants in off-target regions defined by BED file."""
        vcf_file = sample_data.get(vcf_file_key)
        if not vcf_file or not os.path.exists(vcf_file):
            return [], 0
        
        # Count total off-target sites
        sites_checked = 0
        try:
            with open(bed_file, 'r') as f:
                sites_checked = sum(1 for line in f if line.strip())
        except Exception as e:
            self.logger.warning(f"Error counting off-target sites: {e}")
        
        variants = []
        temp_index = None
        try:
            # Create temporary index
            temp_index = f"/tmp/{os.path.basename(vcf_file)}.{os.getpid()}.csi"
            index_cmd = ['bcftools', 'index', '-o', temp_index, vcf_file]
            index_result = subprocess.run(index_cmd, capture_output=True, text=True, timeout=60)
            
            if index_result.returncode != 0:
                self.logger.warning(f"Error creating index for {vcf_file}: {index_result.stderr}")
                return [], sites_checked
            
            # Use bcftools to filter by BED regions with indexed VCF
            vcf_with_index = f"{vcf_file}##idx##/{temp_index}"
            cmd = ['bcftools', 'view', '-H', '-R', str(bed_file), vcf_with_index]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            
            if result.returncode != 0:
                self.logger.warning(f"Error searching off-target variants: {result.stderr}")
                return [], sites_checked
            
            for line in result.stdout.strip().split('\n'):
                if not line:
                    continue
                
                fields = line.split('\t')
                if len(fields) < 10:
                    continue
                
                chrom, pos, _, ref, alt, _, _, info, format_field, sample_field = fields[:10]
                
                # Parse FORMAT field
                genotype, depth, vaf = self._parse_variant_format(format_field, sample_field)
                
                # Calculate variant length and type
                length, var_type = self._calculate_variant_length_and_type(ref, alt, info)
                
                variants.append({
                    'chrom': chrom,
                    'pos': pos,
                    'ref': ref,
                    'alt': alt,
                    'length': length,
                    'type': var_type,
                    'genotype': genotype,
                    'depth': depth,
                    'vaf': vaf
                })
        
        except Exception as e:
            self.logger.error(f"Error searching off-target variants: {e}")
        finally:
            # Clean up temporary index file
            if temp_index and os.path.exists(temp_index):
                try:
                    os.remove(temp_index)
                except Exception as e:
                    self.logger.debug(f"Failed to remove temporary index {temp_index}: {e}")
        
        return variants, sites_checked

    def generate_cnv_report(self, sample_data: Dict[str, Any], sample_report_dir: Path) -> str:
        """Generate CNV HTML report for a sample."""
        template = self.jinja_env.get_template('cnv-report-template.html.jinja')
        
        # Generate CNV plots
        cnv_plots = self._generate_cnv_plots(
            sample_data.get('cnv_bedgraph'),
            sample_data['sample_id'],
            sample_report_dir
        )
        
        # Prepare template context
        context = {
            'sample': sample_data,
            'cnv_plots': cnv_plots,
            'cnv_summary': sample_data.get('cnv_summary', {}),
            'generation_date': datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
        }
        
        # Render template
        html_content = template.render(context)
        
        # Write to file
        output_file = sample_report_dir / 'cnv-report.html'
        with open(output_file, 'w') as f:
            f.write(html_content)
        
        return str(output_file)
    
    def generate_sample_reports(self) -> List[str]:
        """Generate reports for all samples."""
        self.output_dir.mkdir(parents=True, exist_ok=True)
        generated_reports = []
        
        for sample_idx in range(len(self.samples)):
            sample_data = self.extract_variant_data(sample_idx)
            sample_id = sample_data['sample_id']
            
            self.logger.info(f"Generating reports for sample: {sample_id}")
            
            # Create sample report directory
            sample_report_dir = self.output_dir / f"{sample_id}_report"
            sample_report_dir.mkdir(exist_ok=True)
            
            # Generate read QC report
            try:
                read_qc_report = self.generate_read_qc_report(sample_data, sample_report_dir)
                generated_reports.append(read_qc_report)
                self.logger.info(f"Generated: {read_qc_report}")
            except Exception as e:
                self.logger.error(f"Error generating read QC report for {sample_id}: {e}")
            
            # Generate variant report
            try:
                variant_report = self.generate_variant_report(sample_data, sample_report_dir)
                generated_reports.append(variant_report)
                self.logger.info(f"Generated: {variant_report}")
            except Exception as e:
                self.logger.error(f"Error generating variant report for {sample_id}: {e}")
            
            # Generate edit validation report (if expect_edit exists)
            if sample_data.get('expect_edit'):
                try:
                    edit_validation_report = self.generate_edit_validation_report(sample_data, sample_report_dir)
                    if edit_validation_report:
                        generated_reports.append(edit_validation_report)
                        self.logger.info(f"Generated: {edit_validation_report}")
                except Exception as e:
                    self.logger.error(f"Error generating edit validation report for {sample_id}: {e}")
            
            # Generate CNV report
            try:
                cnv_data = self.extract_cnv_data(sample_idx)
                cnv_report = self.generate_cnv_report(cnv_data, sample_report_dir)
                generated_reports.append(cnv_report)
                self.logger.info(f"Generated: {cnv_report}")
            except Exception as e:
                self.logger.error(f"Error generating CNV report for {sample_id}: {e}")
        
        return generated_reports


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(description='Generate WGS QC HTML reports')
    parser.add_argument('pipeline_dir', 
                       help='Directory containing inputs.json and outputs.json')
    parser.add_argument('-o', '--output', default='reports',
                       help='Output directory for reports (default: reports)')
    parser.add_argument('--rewrite-base-path', 
                       help='Rewrite absolute paths with this base path')
    parser.add_argument('--force-regenerate-plots', action='store_true',
                       help='Force regeneration of depth plots even if they exist')
    parser.add_argument('-v', '--verbose', action='store_true',
                       help='Enable verbose logging')
    
    args = parser.parse_args()
    
    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)
    
    try:
        generator = ReportGenerator(
            pipeline_dir=args.pipeline_dir,
            output_dir=args.output,
            base_path_rewrite=args.rewrite_base_path,
            force_regenerate_plots=args.force_regenerate_plots
        )
        
        reports = generator.generate_sample_reports()
        
        print(f"Generated {len(reports)} reports:")
        for report in reports:
            print(f"  - {report}")
            
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()
