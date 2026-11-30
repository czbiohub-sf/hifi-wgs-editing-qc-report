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
# Percent faithful integrations below which the summary tile colours the row red
# (between this and INTEGRATION_PASS_THRESHOLD the row is yellow). Matches the
# thresholds already used by the edit-validation read-level table.
INTEGRATION_CAUTION_THRESHOLD = 50

# Reference genome, shown in the report header so coordinates are unambiguous.
# The pipeline outputs carry no genome-build field, so this is a constant rather than a
# value read from the run; it is GRCh38 everywhere else in this repo too (GRCH38_CHROM_SIZES,
# the reference_data BEDs, the analysis-detail text). Change all of those together.
REFERENCE_GENOME = "GRCh38"

# Mean depth (x) a parent sample needs before it is usable as a comparison baseline.
PARENT_MIN_DEPTH = 20.0

# How close the correct- and incorrect-insertion read counts must be, as a fraction of the
# reads covering the site, before the summary calls the result an even split between the two
# copies of the gene rather than a mixture.
MIXED_OUTCOME_BALANCE_TOLERANCE = 0.1

# Fraction of parent-heterozygous marker SNPs that must still be heterozygous for a flank to
# count as retained; below this the summary reports possible LOH. Matches the threshold stated
# in the edit-validation LOH analysis detail.
LOH_INTACT_MIN_FRACTION = 0.5

# Plain-language labels for expected-edit types, used in the report header "Edit details" row.
EDIT_TYPE_LABELS = {
    "INS": "insertion",
    "DEL": "deletion",
    "SNV": "substitution",
    "SUB": "substitution",
    "DUP": "duplication",
    "INV": "inversion",
}

# Plain-language descriptions of the sample sex, used in the report header.
SEX_LABELS = {
    "MALE": "Male (XY), one X chromosome expected",
    "FEMALE": "Female (XX)",
}

# ACMG/ClinGen class numbers as AnnotSV reports them, with the word they stand for.
ACMG_CLASS_LABELS = {
    "5": "pathogenic",
    "4": "likely pathogenic",
    "3": "uncertain",
    "2": "likely benign",
    "1": "benign",
}

# Display names for knock-knock outcome categories. The raw names come from the <title> of each
# diagrams.html in the pipeline tarball; anything not listed here is shown unchanged.
KNOCK_KNOCK_OUTCOME_LABELS = {
    "HDR": "Correct insertion (HDR)",
    "incomplete HDR": "Incorrect insertion (incomplete HDR)",
}

# Display names for the consensus-alignment row categories (see _expand_msa_seq_name).
MSA_CATEGORY_LABELS = {
    "h": "correct insertion",
    "w": "unedited",
    "m": "incorrect insertion",
    "p": "partial",
}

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

# GRCh38 chromosome sizes (used for CNV percent-of-chromosome calculations)
GRCH38_CHROM_SIZES = {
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

# CNV report highlighting. A chromosome-scale gain or loss is often reported as many adjacent
# calls (a trisomy can arrive as ~30 rows), so the threshold is applied to the total of all
# same-copy-number regions on a chromosome, not to a single row.
CNV_KARYOTYPE_PCT_THRESHOLD = 15.0  # % of a chromosome at one copy number -> red
CNV_WHOLE_CHROM_PCT = 80.0  # at or above this, call it a whole-chromosome rather than segmental change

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
    {"symbol": "PPM1D",  "chrom": "chr17", "start": 60600183,  "end": 60666280,
     "role": "negative regulator of TP53 signaling", "flag_amplification": False, "flag_deletion": False},
    {"symbol": "CDKN1A", "chrom": "chr6",  "start": 36676460,  "end": 36687337,
     "role": "downstream TP53 cell-cycle arrest effector", "flag_amplification": False, "flag_deletion": False},
    {"symbol": "GADD45A","chrom": "chr1",  "start": 67685201,  "end": 67688334,
     "role": "downstream TP53 DNA-damage/checkpoint effector", "flag_amplification": False, "flag_deletion": False},
    {"symbol": "DDB2",   "chrom": "chr11", "start": 47214465,  "end": 47239217,
     "role": "downstream TP53 DNA-repair effector", "flag_amplification": False, "flag_deletion": False},
    {"symbol": "RRM2B",  "chrom": "chr8",  "start": 102204502, "end": 102238961,
     "role": "downstream TP53 DNA-repair / nucleotide-supply effector", "flag_amplification": False, "flag_deletion": False},
    {"symbol": "BBC3",   "chrom": "chr19", "start": 47220822,  "end": 47232766,
     "role": "downstream TP53 pro-apoptotic effector", "flag_amplification": False, "flag_deletion": False},
    {"symbol": "PMAIP1", "chrom": "chr18", "start": 59899996,  "end": 59904305,
     "role": "downstream TP53 pro-apoptotic effector", "flag_amplification": False, "flag_deletion": False},
    {"symbol": "BAX",    "chrom": "chr19", "start": 48954815,  "end": 48961798,
     "role": "downstream TP53 pro-apoptotic effector", "flag_amplification": False, "flag_deletion": False},
]

P53_AMP_CN_THRESHOLD = 4   # CN > threshold → flag amplification for MDM2/MDM4
P53_DEL_CN_THRESHOLD = 1   # CN <= threshold → flag deletion for TP53/ATM/CDKN2A/CHEK2

# Additional LoF-intolerant genes of interest beyond the p53 pathway panel
# Each entry specifies the gene and gnomAD AF rarity prefilter threshold
LOF_ADDITIONAL_GENES = [
    {
        "symbol": "BCOR",
        "chrom": "chrX",
        "start": 40049815,
        "end": 40177329,
        "gnomad_af_threshold": 0.0001,
        "note": "LoF-intolerant (pLI≈1.0, LOEUF≈0.18); rarity prefilter gnomAD v4 genome AF < 0.0001",
        "functional_partner_genes": [
            {"symbol": "BCOR",   "chrom": "chrX",  "start": 40049815,  "end": 40177329,
             "note": "PRC1.1 scaffold / BCL6 corepressor"},
            {"symbol": "PCGF1",  "chrom": "chr2",  "start": 74505043,  "end": 74507695,
             "note": "core PRC1.1 subunit; direct BCOR partner"},
            {"symbol": "KDM2B",  "chrom": "chr12", "start": 121408461, "end": 121582279,
             "note": "PRC1.1 CpG-island targeting factor"},
            {"symbol": "SKP1",   "chrom": "chr5",  "start": 134148935, "end": 134176964,
             "note": "KDM2B/FBXL10 F-box partner in the KDM2B-SKP1 chromatin-tethering arm of PRC1.1"},
            {"symbol": "RNF2",   "chrom": "chr1",  "start": 185045526, "end": 185102603,
             "note": "catalytic PRC1.1 H2AK119ub1 ligase (RING1B)"},
            {"symbol": "RING1",  "chrom": "chr6",  "start": 33208500,  "end": 33212722,
             "note": "catalytic PRC1.1 H2AK119ub1 ligase (alias: RING1A)"},
            {"symbol": "RYBP",   "chrom": "chr3",  "start": 72371825,  "end": 72446621,
             "note": "PRC1.1 accessory ubiquitylation factor"},
            {"symbol": "YAF2",   "chrom": "chr12", "start": 42157104,  "end": 42238349,
             "note": "PRC1.1 accessory factor (RYBP paralog)"},
            {"symbol": "USP7",   "chrom": "chr16", "start": 8892097,   "end": 8975328,
             "note": "PRC1.1-associated deubiquitinase / stability factor"},
            {"symbol": "TRIM27", "chrom": "chr6",  "start": 28903002,  "end": 28923988,
             "note": "PRC1.1-associated TRIM E3/accessory factor; supports USP7 incorporation into PRC1.1"},
            {"symbol": "BCL6",   "chrom": "chr3",  "start": 187721377, "end": 187745725,
             "note": "DNA-binding recruiter of BCOR to repressed targets"},
            {"symbol": "NCOR2",  "chrom": "chr12", "start": 124324415, "end": 124567589,
             "note": "SMRT corepressor partner in BCL6-BCOR repression"},
            {"symbol": "HDAC1",  "chrom": "chr1",  "start": 32292083,  "end": 32333635,
             "note": "histone deacetylase corepressor in BCOR/BCL6 repression"},
            {"symbol": "HDAC3",  "chrom": "chr5",  "start": 141620876, "end": 141636849,
             "note": "histone deacetylase corepressor in BCOR/BCL6 repression"},
            {"symbol": "HDAC5",  "chrom": "chr17", "start": 44076746,  "end": 44123702,
             "note": "BCOR-interacting class II HDAC reported in BCL6/BCOR corepressor studies"},
        ],
    },
]

# TP53 Loss of Function check settings
# Generated by prepare_tp53_db.py: variants meeting any experimental or computational LoF criterion,
# polymorphisms pre-excluded. Includes exp_lof and comp_lof columns.
TP53_FLAGGABLE_DB = "reference_data/tp53_flaggable.csv.gz"
