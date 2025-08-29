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
        
        # Rewrite paths if needed
        for key in ['read_length_plot', 'read_quality_plot', 'mosdepth_region_bed', 'small_variants_concerning', 'structural_variants_concerning', 'sv_annotated_ccg_ranked']:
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
            'mean_passes': 0.0,
            'mean_read_length': 0,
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
                if 'ccs_processing.mean_passes' in stats:
                    combined_stats['mean_passes'] += stats['ccs_processing.mean_passes']
                if 'ccs_processing.mean_read_length' in stats:
                    combined_stats['mean_read_length'] += stats['ccs_processing.mean_read_length']
                
                total_files += 1
                    
            except Exception as e:
                self.logger.warning(f"Error reading CCS stats file {ccs_path}: {e}")
        
        # Calculate averages and percentages
        if total_files > 0:
            combined_stats['mean_passes'] /= total_files
            combined_stats['mean_read_length'] = int(combined_stats['mean_read_length'] / total_files)
        
        if combined_stats['zmw_input'] > 0:
            combined_stats['yield_percent'] = round(
                (combined_stats['zmw_passed'] / combined_stats['zmw_input']) * 100, 2
            )
        
        # Add quality classes
        combined_stats['yield_class'] = self._get_quality_class(combined_stats['yield_percent'], 'mapped_percent')
        combined_stats['passes_class'] = self._get_quality_class(combined_stats['mean_passes'], 'hifi_passes')
        combined_stats['length_class'] = self._get_quality_class(combined_stats['mean_read_length'], 'read_length')
        
        return combined_stats
    
    def _calculate_parent_filtering_stats(self, sample_idx: int) -> Dict[str, Any]:
        """Calculate statistics about parent variant filtering."""
        stats = {
            'parent_sv_filtered': 0,
            'parent_small_variants_filtered': 0
        }
        
        # Count parent-filtered SVs
        parent_sv_vcf = self._safe_get_output('humanwgs_family.parent_filtered_sv_vcf', sample_idx)
        if parent_sv_vcf and os.path.exists(parent_sv_vcf):
            try:
                # Count variants in parent-filtered VCF (excluding header lines)
                with open(parent_sv_vcf, 'r') as f:
                    count = sum(1 for line in f if not line.startswith('#'))
                stats['parent_sv_filtered'] = count
            except Exception as e:
                self.logger.warning(f"Error counting parent-filtered SVs: {e}")
        
        # Count parent-filtered small variants
        parent_small_vcf = self._safe_get_output('humanwgs_family.parent_filtered_small_variant_vcf', sample_idx)
        if parent_small_vcf and os.path.exists(parent_small_vcf):
            try:
                with open(parent_small_vcf, 'r') as f:
                    count = sum(1 for line in f if not line.startswith('#'))
                stats['parent_small_variants_filtered'] = count
            except Exception as e:
                self.logger.warning(f"Error counting parent-filtered small variants: {e}")
        
        return stats
    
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

    def _parse_ccg_ranked_variants(self, ccg_file: str) -> Dict[str, List[Dict[str, Any]]]:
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
                        
                        ccg_detail = {
                            'AnnotSV_type': row.get('AnnotSV_type', ''),
                            'Gene_name': row.get('Gene_name', ''),
                            'CDS_length': row.get('CDS_length', ''),
                            'Location': row.get('Location', ''),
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
    
    def extract_variant_data(self, sample_idx: int) -> Dict[str, Any]:
        """Extract variant data for a sample."""
        sample_data = self.extract_sample_data(sample_idx)
        
        # Parse concerning variants (these are already filtered)
        sample_data['small_variants'] = self._parse_small_variants(
            sample_data.get('small_variants_concerning')
        )
        
        # Parse CCG ranked data first
        ccg_data = self._parse_ccg_ranked_variants(
            sample_data.get('sv_annotated_ccg_ranked', '')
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
        sample_data.update(self._calculate_parent_filtering_stats(sample_idx))
        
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
