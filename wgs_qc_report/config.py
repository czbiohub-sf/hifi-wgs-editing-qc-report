"""Configuration constants for WGS QC report generation."""

# Quality thresholds for color coding
THRESHOLDS = {
    "read_length": {"good": 5000, "caution": 1000},
    "read_quality": {"good": 20, "caution": 5},
    "mapped_reads": {"good": 4800000, "caution": 4200000},
    "mapped_percent": {"good": 98.5, "caution": -1},
    "mean_depth": {"good": 20, "caution": 6},
    "hifi_reads": {"good": 6000000, "caution": 5000000},
    "yield_percent": {"good": 50, "caution": 37},
    "hifi_passes": {"good": 6, "caution": 4},
}

# Integration and variant limits
MIN_COVERAGE = 0.975  # Minimum coverage for "faithful" CRISPR integration
INTEGRATION_PASS_THRESHOLD = 80  # Percent faithful integrations required for QC PASS

MAX_SMALL_VARIANTS = 1000000  # Maximum small variants to parse
MAX_STRUCTURAL_VARIANTS = 1000  # Maximum structural variants to parse

# Chromosomes to plot for CNV analysis
CHROMOSOMES_TO_PLOT = [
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

# File copy configuration for report generation
FILE_COPY_CONFIG = [
    {
        "key": "small_variant_vcf",
        "source_key": "parent_filtered_small_variant_vcf",
        "dest_pattern": "data/variant/small_variant/{basename}",
        "has_index": True,
        "index_ext": ".tbi",
    },
    {
        "key": "sv_vcf",
        "source_key": "parent_filtered_sv_vcf",
        "dest_pattern": "data/variant/sv/{basename}",
        "has_index": True,
        "index_ext": ".tbi",
    },
    {
        "key": "small_variant_tsv",
        "source_key": "small_variants_concerning",
        "dest_pattern": "data/variant/{sample_id}.parent_filtered.small_variant.concerning.tsv",
        "has_index": False,
    },
    {
        "key": "sv_tsv",
        "source_key": "structural_variants_concerning",
        "dest_pattern": "data/variant/{sample_id}.parent_filtered.sv.annotsv.ranked_concerning.tsv",
        "has_index": False,
    },
    {
        "key": "sv_ccg_tsv",
        "source_key": "sv_annotated_ccg_ranked",
        "dest_pattern": "data/variant/{sample_id}.parent_filtered.sv.annotsv_CCG.ranked.tsv",
        "has_index": False,
    },
    {"key": "cnv_bedgraph", "source_key": "cnv_bedgraph", "dest_pattern": "data/cnv/{basename}", "has_index": False},
    {
        "key": "cpg_bed",
        "output_key": "humanwgs_family.cpg_combined_bed",
        "dest_pattern": "data/cpg/{basename}",
        "has_index": True,
        "index_ext": ".tbi",
        "use_sample_idx": True,
    },
    {
        "key": "edit_qc_tsv",
        "output_key": "humanwgs_family.edit_qc_wide_faithful_tsv",
        "dest_pattern": "data/edit_qc/{sample_id}_edit_parts_summary_wide_faithful.tsv",
        "has_index": False,
        "use_sample_idx": True,
    },
    {
        "key": "edit_genbank",
        "output_key": "humanwgs_family.edit_consensus_genbank",
        "dest_pattern": "data/edit_qc/{sample_id}_edit_annotations.gbk",
        "has_index": False,
        "use_sample_idx": True,
    },
    {
        "key": "parent_genbank",
        "output_key": "humanwgs_family.parent_consensus_genbank",
        "dest_pattern": "data/edit_qc/{father_id}_edit_annotations.gbk",
        "has_index": False,
        "use_sample_idx": True,
        "use_father_id": True,
    },
    {
        "key": "edit_msa_clustal",
        "output_key": "humanwgs_family.edit_consensus_msa_clustal",
        "dest_pattern": "data/edit_qc/{basename}",
        "has_index": False,
        "use_sample_idx": True,
    },
    {
        "key": "offtarget_bed",
        "output_key": "humanwgs_family.offtarget_bed",
        "dest_pattern": "data/offtarget/{sample_id}-offtarget.bed",
        "has_index": False,
        "use_sample_idx": True,
    },
    {
        "key": "offtarget_csv",
        "output_key": "humanwgs_family.offtarget_csv",
        "dest_pattern": "data/offtarget/{sample_id}-guidescan.csv",
        "has_index": False,
        "use_sample_idx": True,
    },
    {
        "key": "depth_bed",
        "output_key": "humanwgs_family.mosdepth_region_bed",
        "dest_pattern": "data/depth/{basename}",
        "has_index": True,
        "index_ext": ".csi",
        "use_sample_idx": True,
    },
]

# Report generation configuration
REPORT_GENERATORS = [
    {
        "name": "Read QC Report",
        "method": "generate_read_qc_report",
        "filename": "read-qc.html",
        "description": "Sequencing read quality metrics and statistics",
        "required": True,
        "needs_sample_data": True,
    },
    {
        "name": "Edit Validation Report",
        "method": "generate_edit_validation_report",
        "filename": "edit-validation.html",
        "description": "CRISPR edit integration and off-target analysis",
        "required": False,
        "condition": lambda sd: sd.get("expect_edit") is not None,
        "needs_sample_data": True,
        "returns_qc_status": True,
    },
    {
        "name": "LoF Analysis Report",
        "method": "generate_lof_report",
        "filename": "lof.html",
        "description": "Loss of function analysis for TP53, BCOR, and p53 pathway genes",
        "required": True,
        "needs_sample_data": True,
        "returns_p53_data": True,
    },
    {
        "name": "Variant Report",
        "method": "generate_variant_report",
        "filename": "variant-report.html",
        "description": "Concerning genomic variants after parent filtering",
        "required": True,
        "needs_sample_data": True,
    },
    {
        "name": "CNV Report",
        "method": "generate_cnv_report",
        "filename": "cnv-report.html",
        "description": "Copy number variation analysis",
        "required": True,
        "needs_cnv_data": True,
    }
]

# IGV.js embedded viewer configuration
IGV_PADDING = 10000  # Bases to pad around notable regions
IGV_CNV_EDGE_PADDING = 5000  # Padding for CNV breakpoints only (not full span)
IGV_MAX_REGIONS = 100  # Maximum regions per variant type
IGV_MAX_EMBEDDED_SIZE = 6 * 1024 * 1024  # 6 MB max embedded data size
IGV_JS_VERSION = "3.7.0"  # igv.js library version
IGV_JS_CDN = f"https://cdn.jsdelivr.net/npm/igv@{IGV_JS_VERSION}/dist/igv.min.js"
IGV_GIAB_SEGDUP_FILE = "reference_data/GRCh38_segdups.bed.gz"  # Path to GIAB segmental duplication reference (optional)
# Download using: ./download_giab_segdup.sh
# Then set path: IGV_GIAB_SEGDUP_FILE = "reference_data/GRCh38_segdups.bed.gz"
LOWMAP_SEGDUP_BED = "reference_data/GRCh38_alllowmapandsegdupregions.bed.gz"
ENSEMBL_GFF3 = "reference_data/ensembl.GRCh38.101.reformatted.gff3.gz"  # Ensembl GRCh38 gene annotations (protein-coding gene fallback for CNV gene overlap)  # GIAB low-map + segdup regions for difficult mapping annotation
IGV_LOWMAP_SEGDUP_URL = (
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/Union/GRCh38_alllowmapandsegdupregions.bed.gz"  # URL for Low Map + SegDup reference
)
IGV_DEPTH_LOWRES_WINDOW = 100000  # Window size (bp) for low-resolution depth outside ROIs

# IGV bookmark thresholds
IGV_CNV_SIZE_THRESHOLD = 1000000  # CNVs >= 1Mb included in bookmarks
IGV_CNV_PERCENT_THRESHOLD = 5.0  # CNVs affecting >= 5% of chromosome included in bookmarks

# P53 pathway integrity gene panel (GRCh38 coordinates)
P53_PATHWAY_GENES = [
    {"symbol": "TP53",   "chrom": "chr17", "start": 7661779,   "end": 7687546,
     "role": "tumor suppressor",   "flag_amplification": False, "flag_deletion": True},
    {"symbol": "MDM2",   "chrom": "chr12", "start": 68808175,  "end": 68845544,
     "role": "negative regulator of TP53", "flag_amplification": True,  "flag_deletion": False},
    {"symbol": "MDM4",   "chrom": "chr1",  "start": 204516369, "end": 204558120,
     "role": "negative regulator of TP53", "flag_amplification": True,  "flag_deletion": False},
    {"symbol": "ATM",    "chrom": "chr11", "start": 108222804, "end": 108369102,
     "role": "upstream activator of TP53", "flag_amplification": False, "flag_deletion": True},
    {"symbol": "CDKN2A", "chrom": "chr9",  "start": 21967752,  "end": 21995301,
     "role": "upstream regulator of TP53", "flag_amplification": False, "flag_deletion": True},
    {"symbol": "CHEK2",  "chrom": "chr22", "start": 28687738,  "end": 28742422,
     "role": "upstream activator of TP53", "flag_amplification": False, "flag_deletion": True},
]

P53_AMP_CN_THRESHOLD = 4   # CN > threshold → flag amplification for MDM2/MDM4
P53_DEL_CN_THRESHOLD = 1   # CN <= threshold → flag deletion for TP53/ATM/CDKN2A/CHEK2

# Additional LoF-intolerant genes of interest beyond the p53 pathway panel
# Each entry specifies the gene and gnomAD AF rarity prefilter threshold
LOF_ADDITIONAL_GENES = [
    {
        "symbol": "BCOR",
        "chrom": "chrX",
        "start": 39725673,
        "end": 39843489,
        "gnomad_af_threshold": 0.0001,
        "note": "LoF-intolerant (pLI≈1.0, LOEUF≈0.18); rarity prefilter gnomAD v4 genome AF < 0.0001",
        "pathway_genes": [],  # genes whose variant/CNV summary tiles appear within this gene's tab
    },
]

# TP53 Loss of Function check settings
# Generated by prepare_tp53_db.py: variants meeting any experimental or computational LoF criterion,
# polymorphisms pre-excluded. Includes exp_lof and comp_lof columns.
TP53_FLAGGABLE_DB = "reference_data/tp53_flaggable.csv.gz"
