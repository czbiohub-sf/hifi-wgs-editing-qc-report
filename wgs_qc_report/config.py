"""Configuration constants for WGS QC report generation."""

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

# Integration and variant limits
MIN_COVERAGE = 0.980  # Minimum coverage for faithful CRISPR integration
INTEGRATION_PASS_THRESHOLD = 80  # Percentage threshold for QC PASS
MAX_SMALL_VARIANTS = 1000000  # Maximum small variants to parse
MAX_STRUCTURAL_VARIANTS = 1000  # Maximum structural variants to parse

# File processing limits
DEFAULT_READ_LINE_LIMIT = 2000  # Default line limit for file reads

# Chromosomes to plot for CNV analysis
CHROMOSOMES_TO_PLOT = [
    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6",
    "chr7", "chr8", "chr9", "chr10", "chr11", "chr12",
    "chr13", "chr14", "chr15", "chr16", "chr17", "chr18",
    "chr19", "chr20", "chr21", "chr22", "chrX", "chrY",
]

# File copy configuration for report generation
FILE_COPY_CONFIG = [
    {
        'key': 'small_variant_vcf',
        'source_key': 'parent_filtered_small_variant_vcf',
        'dest_pattern': 'data/variant/small_variant/{basename}',
        'has_index': True,
        'index_ext': '.tbi'
    },
    {
        'key': 'sv_vcf',
        'source_key': 'parent_filtered_sv_vcf',
        'dest_pattern': 'data/variant/sv/{basename}',
        'has_index': True,
        'index_ext': '.tbi'
    },
    {
        'key': 'small_variant_tsv',
        'source_key': 'small_variants_concerning',
        'dest_pattern': 'data/variant/{sample_id}.parent_filtered.small_variant.concerning.tsv',
        'has_index': False
    },
    {
        'key': 'sv_tsv',
        'source_key': 'structural_variants_concerning',
        'dest_pattern': 'data/variant/{sample_id}.parent_filtered.sv.annotsv.ranked_concerning.tsv',
        'has_index': False
    },
    {
        'key': 'sv_ccg_tsv',
        'source_key': 'sv_annotated_ccg_ranked',
        'dest_pattern': 'data/variant/{sample_id}.parent_filtered.sv.annotsv_CCG.ranked.tsv',
        'has_index': False
    },
    {
        'key': 'cnv_bedgraph',
        'source_key': 'cnv_bedgraph',
        'dest_pattern': 'data/cnv/{basename}',
        'has_index': False
    },
    {
        'key': 'cpg_bed',
        'output_key': 'humanwgs_family.cpg_combined_bed',
        'dest_pattern': 'data/cpg/{basename}',
        'has_index': True,
        'index_ext': '.tbi',
        'use_sample_idx': True
    },
    {
        'key': 'edit_qc_tsv',
        'output_key': 'humanwgs_family.edit_qc_wide_faithful_tsv',
        'dest_pattern': 'data/edit_qc/{sample_id}_edit_parts_summary_wide_faithful.tsv',
        'has_index': False,
        'use_sample_idx': True
    },
    {
        'key': 'edit_genbank',
        'output_key': 'humanwgs_family.edit_consensus_genbank',
        'dest_pattern': 'data/edit_qc/{sample_id}_edit_annotations.gbk',
        'has_index': False,
        'use_sample_idx': True
    },
    {
        'key': 'parent_genbank',
        'output_key': 'humanwgs_family.parent_consensus_genbank',
        'dest_pattern': 'data/edit_qc/{father_id}_edit_annotations.gbk',
        'has_index': False,
        'use_sample_idx': True,
        'use_father_id': True
    },
    {
        'key': 'offtarget_bed',
        'output_key': 'humanwgs_family.offtarget_bed',
        'dest_pattern': 'data/offtarget/{sample_id}-offtarget.bed',
        'has_index': False,
        'use_sample_idx': True
    },
    {
        'key': 'depth_bed',
        'output_key': 'humanwgs_family.mosdepth_region_bed',
        'dest_pattern': 'data/depth/{basename}',
        'has_index': True,
        'index_ext': '.csi',
        'use_sample_idx': True
    },
]

# Report generation configuration
REPORT_GENERATORS = [
    {
        'name': 'Read QC Report',
        'method': 'generate_read_qc_report',
        'filename': 'read-qc.html',
        'description': 'Sequencing read quality metrics and statistics',
        'required': True,
        'needs_sample_data': True,
    },
    {
        'name': 'Edit Validation Report',
        'method': 'generate_edit_validation_report',
        'filename': 'edit-validation.html',
        'description': 'CRISPR edit integration analysis and variant validation',
        'required': False,
        'condition': lambda sd: sd.get('expect_edit') is not None,
        'needs_sample_data': True,
        'returns_qc_status': True,
    },
    {
        'name': 'Variant Report',
        'method': 'generate_variant_report',
        'filename': 'variant-report.html',
        'description': 'Concerning genomic variants after parent filtering',
        'required': True,
        'needs_sample_data': True,
    },
    {
        'name': 'CNV Report',
        'method': 'generate_cnv_report',
        'filename': 'cnv-report.html',
        'description': 'Copy number variation analysis',
        'required': True,
        'needs_cnv_data': True,
    },
]
