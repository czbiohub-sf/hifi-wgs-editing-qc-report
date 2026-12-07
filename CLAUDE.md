# CLAUDE.md. HiFi WGS QC Pipeline: Report Generation

> **purpose** – This file is the onboarding manual for every AI assistant (Claude, Cursor, GPT, etc.) and every human who edits this repository.

## Project overview

Code and templates for generating HTML reports for a Whole Genome Sequencing CRISPR Edit QC pipeline.

## Inputs

Report generation script will take as input a directory consisting of output from the WGS pipeline.

### inputs.json

Input provided by user to the pipeline.
relevant schema:
```json
{
  "humanwgs_family.family": {
    "family_id": "String",
    "samples": [
      {
        "sample_id": "String",
        "hifi_reads": [
          "File"
        ],
        "fail_reads": "Array[File]? (optional)",
        "affected": "Boolean",
        "sex": "String? (optional); ['MALE', 'FEMALE']",
        "father_id": "String? (optional)",
        "mother_id": "String? (optional)",
        "expected_edit": "File? (optional)"
      }
    ]
  }
}
```

There will be multiple samples in the array. `father_id` establishes sample child relationship to
another `sample_id`.  `expected_edit` refers to a JSON file describing a CRISPR edit design
expected in the sample.  `affected` can be ignored.  `hifi_reads` can be ignored.

e.g. "czML0910_WGSML0010" is a parent cell line of "czML1089"
```json
    "samples": [
      {
        "affected": false,
        "father_id": null,
        "hifi_reads": [
          "/hpc/scratch/group.data.science/y_temp/HiFi-human-WGS-editing-QC-WDL-mvp/input/m84251R1_250509_230053_s1.hifi_reads.unassigned.bam"
        ],
        "mother_id": null,
        "sample_id": "czML0910_WGSML0010",
        "sex": "MALE"
      },
      {
        "sample_id": "czML1089",
        "expected_edit": "/hpc/scratch/group.data.science/y_temp/HiFi-human-WGS-editing-QC-WDL-mvp-2/my_inputs/pml530_eea1-n-term_xten80-megfp-3xha.json",
        "hifi_reads": [
          "/hpc/scratch/group.data.science/y_temp/HiFi-human-WGS-editing-QC-WDL-mvp-2/wgs_backlog/inputs/czML1089_hifi_reads_merged.bam"
        ],
        "sex": "MALE",
        "affected": false,
        "father_id": "jax-kolf2.1j",
        "mother_id": null
      },
    ...
```
other input parameters meant for the WGS pipeline can be ignored for report generation.

### outputs.json
Map of analysis outputs produced by the pipeline.

important outputs
| NAME                                                         | DESCRIPTION                                                                    |
|--------------------------------------------------------------|--------------------------------------------------------------------------------|
| `humanwgs_family.stat_read_count`                            | total read count                                                               |
| `humanwgs_family.stat_depth_mean`                            | average read depth                                                             |
| `humanwgs_family.stat_mapped_read_percent`                   | percent of reads mapped to reference                                           |
| `humanwgs_family.stat_read_length_median`                    | median read length                                                             |
| `humanwgs_family.stat_read_length_mean`                      | mean read length                                                               |
| `humanwgs_family.stat_read_length_n50`                       | read length N50                                                                |
| `humanwgs_family.stat_read_quality_mean`                     | mean read quality                                                              |
| `humanwgs_family.stat_read_quality_median`                   | median read quality                                                            |
| `humanwgs_family.stat_sv_INS_count`                          | count of INS structural variants                                               |
| `humanwgs_family.stat_sv_DEL_count`                          | count of DEL structural variants                                               |
| `humanwgs_family.stat_sv_DUP_count`                          | count of DUP structural variants                                               |
| `humanwgs_family.stat_sv_INV_count`                          | count of INV structural variants                                               |
| `humanwgs_family.stat_sv_BND_count`                          | count of BND structural variants                                               |
| `humanwgs_family.stat_small_variant_SNV_count`               | count of small variant SNVs                                                    |
| `humanwgs_family.stat_small_variant_INDEL_count`             | count of small variant INDELs                                                  |
| `humanwgs_family.stat_small_variant_TSTV_ratio`              | SNV transition/transversion ratio                                              |
| `humanwgs_family.stat_small_variant_HETHOM_ratio`            | het/hom ratio for small variants                                               |
| `humanwgs_family.stat_small_variant_high_impact_rare_count`  | count of prioritized (high impact, rare) small variants                        |
| `humanwgs_family.stat_sv_acmg_class_4_5_count`               | count of prioritized SVs (AnnotSV ACMG class 4-5)                              |
| `humanwgs_family.stat_small_variant_parent_subtracted_count` | count of small variants remaining after parent subtraction                     |
| `humanwgs_family.stat_small_variant_annotated_count`         | count of annotated small variants (annotation only, no filtering)              |
| `humanwgs_family.stat_small_variant_high_quality_count`      | count of small variants passing the high-quality filter                        |
| `humanwgs_family.stat_sv_parent_subtracted_count`            | count of SVs remaining after parent subtraction                                |
| `humanwgs_family.stat_sv_annotated_count`                    | count of annotated SVs (annotation only, no filtering)                         |
| `humanwgs_family.stat_sv_high_quality_count`                 | count of SVs passing the high-quality filter                                   |
| `humanwgs_family.stat_phase_block_ng50`                      | phase block NG50                                                               |
| `humanwgs_family.stat_phased_basepairs`                      | total phased base pairs                                                        |
| `humanwgs_family.inferred_sex`                               | sex inferred from sequencing data                                              |
| `humanwgs_family.predicted_cut_site`                         | predicted CRISPR cut site position                                             |
| `humanwgs_family.predicted_cut_strand`                       | strand of predicted CRISPR cut site                                            |
| `humanwgs_family.mosdepth_region_bed`                        | read depth BED files for GRCh38                                                |
| `humanwgs_family.mosdepth_summary`                           | mosdepth coverage summary                                                      |
| `humanwgs_family.mosdepth_depth_distribution_plot`           | depth distribution plot                                                        |
| `humanwgs_family.read_length_plot`                           | PNG read length histogram                                                      |
| `humanwgs_family.read_quality_plot`                          | PNG read quality histogram                                                     |
| `humanwgs_family.snv_distribution_plot`                      | SNV type counts plot                                                           |
| `humanwgs_family.sv_acmg_class_4_5_tsv`                      | SVs prioritized to AnnotSV ACMG class 4-5                                      |
| `humanwgs_family.sv_annotated_ccg_ranked_tsv`                | SV annotated with Compendium of Cancer Genes information                       |
| `humanwgs_family.small_variant_high_impact_rare_tsv`         | small variants prioritized to VEP HIGH/MODERATE and rare                       |
| `humanwgs_family.small_variant_annotated_ranked_tsv`         | all small variants annotated and ranked                                        |
| `humanwgs_family.truvari_sv_consistency_tsv`                 | SV variant consistency (overlap) between samples                               |
| `humanwgs_family.truvari_small_variant_consistency_tsv`      | small variant consistency between samples                                      |
| `humanwgs_family.truvari_sv_consistency_report_txt`          | SV truvari consistency report text                                             |
| `humanwgs_family.truvari_small_variant_consistency_report_txt` | small variant truvari consistency report text                                |
| `humanwgs_family.cnvpytor_manhattan_plot`                    | Copy Number rainfall plot                                                      |
| `humanwgs_family.cnvpytor_calls_tsv`                         | CNVpytor CNV calls table                                                       |
| `humanwgs_family.sv_copynum_bedgraph`                        | Sawfish copy number calls by region (bedgraph)                                 |
| `humanwgs_family.cpg_combined_bed`                           | CpG frequency annotated bed regions (non-phased)                               |
| `humanwgs_family.edit_consensus_genbank`                     | CRISPR edit site consensus sequence annotation                                 |
| `humanwgs_family.parent_consensus_genbank`                   | CRISPR edit site consensus sequence annotation in parent                       |
| `humanwgs_family.edit_consensus_msa_clustal`                 | multiple sequence alignment of edit haplotype consensus (Clustal format)       |
| `humanwgs_family.edit_consensus_summary`                     | edit consensus summary                                                         |
| `humanwgs_family.parent_consensus_summary`                   | parent consensus summary                                                       |
| `humanwgs_family.edit_qc_wide_faithful_tsv`                  | read-level CRISPR part integration table (legacy/fallback)                     |
| `humanwgs_family.edit_qc_categories_tsv`                     | per-read CRISPR integration categorization: HDR/WT/misintegration/inconclusive |
| `humanwgs_family.parent_edit_qc_categories_tsv`              | per-read CRISPR integration categorization for parent sample                   |
| `humanwgs_family.knock_knock_outcome_counts_csv`             | knock-knock edit outcome counts per category                                   |
| `humanwgs_family.knock_knock_outcome_list_txt`               | knock-knock per-read outcome list                                              |
| `humanwgs_family.knock_knock_edit_lengths_png`               | knock-knock edit lengths distribution plot                                     |
| `humanwgs_family.knock_knock_outcome_png_tarball`            | tarball of per-category first-example read PNGs                                |
| `humanwgs_family.knock_knock_outcome_diagrams_html_tarball`  | tarball of per-category outcome diagram HTML files                             |
| `humanwgs_family.loh_summary`                                | Loss of Heterozygosity summary TSV                                             |
| `humanwgs_family.loh_chrom_bedgraph`                         | LOH per-chromosome bedgraph                                                    |
| `humanwgs_family.loh_het_intact_upstream_pct`                | percent heterozygous sites intact upstream of edit                             |
| `humanwgs_family.loh_het_intact_upstream_ratio`              | ratio of intact het sites upstream of edit (used for LOH pass/fail)            |
| `humanwgs_family.loh_het_intact_downstream_pct`              | percent heterozygous sites intact downstream of edit                           |
| `humanwgs_family.loh_het_intact_downstream_ratio`            | ratio of intact het sites downstream of edit (used for LOH pass/fail)          |
| `humanwgs_family.offtarget_bed`                              | Guidescan2-predicted CRISPR off-target regions +/- 20bp                        |
| `humanwgs_family.parent_subtracted_small_variant_vcf`        | normalized small variants after removing shared parent variants                |
| `humanwgs_family.high_quality_small_variant_vcf`             | parent-subtracted small variants passing FILTER=PASS, GQ and VAF thresholds    |
| `humanwgs_family.parent_subtracted_sv_vcf`                   | normalized structural variants after removing shared parent variants           |
| `humanwgs_family.high_quality_sv_vcf`                        | parent-subtracted SVs passing FILTER=PASS, GQ and VAF thresholds               |
| `humanwgs_family.annotated_sv_vcf`                           | all SVs, annotated (gene lists for CNV annotation)                             |
| `humanwgs_family.stats_file`                                 | post-upstream basic stats table                                                |

Use other outputs where needed to construct reports. This table lists keys the report generator
actually consumes as of this writing (grep `wgs_qc_report/*.py` for `humanwgs_family.` to confirm
current usage) — `outputs.json` contains many more keys unrelated to report generation.

Many outputs are VERY LARGE.  NEVER read an entire data file (TSV, VCF, XML, etc.).
Instead, agents must ask permission to use `head` or `samtools` to peek headers.

## Reports

Output a report directory per-sample, e.g. `<sample_id>_report/`

The `--sample-indexes` parameter allows generating reports for a subset of samples by specifying
0-based sample indexes (space-separated). If not specified, reports are generated for all samples.

Example usage:
```bash
# Generate reports for all samples
./generate_reports.py /path/to/pipeline_dir

# Generate reports only for samples at indexes 0, 2, and 5
./generate_reports.py /path/to/pipeline_dir --sample-indexes 0 2 5
```

Basic HTML files with minimal, standards-compliant HTML and light styling, designed to be portable,
human-readable, and printable, are used as templates for report output.


The report directory structure is as in the following example:
```
<sample_id>_report/
├── summary.html
├── edit-validation.html
├── read-qc.html
├── variant-report.html
├── cnv-report.html
├── lof.html
├── resources/
│   ├── plots/
│   │   ├── <sample_id>_read_length.png
│   │   ├── <sample_id>.read_quality.png
│   │   ├── <sample_id>.cnvpytor.manhattan.*.png
│   │   └── <sample_id>_loh_rainfall.svg  (if LOH data available)
│   └── knock_knock_outcomes/  (if knock-knock data available)
│       └── <category>/
│           ├── first_examples.png
│           └── diagrams.html
└── data/
    ├── cnv/
    │   └── <sample_id>.*.structural_variants.copynum.bedgraph
    ├── cpg/
    │   ├── <sample_id>.GRCh38.cpg_pileup.combined.bed.gz
    │   └── <sample_id>.GRCh38.cpg_pileup.combined.bed.gz.tbi
    ├── edit_qc/
    │   ├── <sample_id>_edit_annotations.gbk
    │   ├── <parent_id>_edit_annotations.gbk  (parent, if available)
    │   └── <sample_id>_edit_parts_summary_wide_faithful.tsv
    ├── depth/
    ├── offtarget/
    │   └── <sample_id>-offtarget-sites.bed
    └── variant/
        ├── <sample_id>.parent_subtracted.small_variant.high_impact_rare.tsv
        ├── <sample_id>.parent_subtracted.sv.annotsv_CCG.ranked.tsv
        ├── <sample_id>.parent_subtracted.sv.annotsv.ranked_acmg_class_4_5.tsv
        ├── small_variant/
        │   ├── <sample_id>.parent_subtracted.small_variant.vcf.gz
        │   └── <sample_id>.parent_subtracted.small_variant.vcf.gz.tbi
        └── sv/
            ├── <sample_id>.parent_subtracted.sv.vcf.gz
            └── <sample_id>.parent_subtracted.sv.vcf.gz.tbi
```


The following HTML reports are generated for each sample.

### summary.html

This report file serves as a summary page for the analysis.
Includes:
 - title ("{sample name} WGS Edit QC Report")
 - sample name
 - expected CRISPR edit ID
 - expected CRISPR edit length
 - sequencing depth
 - on-target QC "PASS"/"FAIL"
   - according to edit-validation.html report
 - off-target QC "NONE FOUND"/"POSSIBLE OFF-TARGET ACTIVITY"
   - according to edit-validation.html report
 - LOH status (upstream/downstream): "INTACT"/"POSSIBLE LOH"
   - from loh_het_intact_upstream_ratio and loh_het_intact_downstream_ratio
 - LoF status: "NO CONCERNS"/"CONCERNS FOUND"
   - from lof.html report
 - table of included report files (Description | Relative Path)

 This summary file will serve as the cover page for a compiled report PDF.


### read-qc.html

This report file summarizes sequencing read quality.
Fill in values in `templates/read-qc-template.html.jinja` using values from the stats file.

Some values, e.g. `READLEN`, have a desired range and a highlight color to
apply based on this range by applying a CSS class to the element.

| CLASS       | DEFINITION                                                                                                      |
|-------------|-----------------------------------------------------------------------------------------------------------------|
| val-good    | Used when parameter is within optimal range.  Highlighted green.                                                |
| val-caution | Used when parameter is slightly outside optimal range, but analysis is still largely valid. Highlighted yellow. |
| val-bad     | Used when parameter indicates problems or will interfere with QC validity/confidence.  Highlighted red.         |

#### section: read-count

Filled in with statistics from `outputs.json` stat_ keys.

#### section: read-length-plot

Copy the PNG plot from `outputs.json` to a resources subfolder and embed it here.

#### section: read-quality-plot

Copy the PNG plot from `outputs.json` to a resources subfolder and embed it here.

#### section: depth view (IGV)

IGV browser link opening the haplotagged BAM at the edit locus.  Includes a button for a
ROI-less "full depth" view (no region of interest restriction) for general coverage inspection.

### edit-validation.html

Reports on-target and off-target CRISPR edit validation.

#### On-Target Validation

Primary source: `edit_qc_categories_tsv` — pipeline-generated per-read categorization TSV.

Columns: `read_name`, `category`, `evidence`, `sub_haplotype`, `group_id`, `group_size`,
`read_length`, `left_flank_bp`, `right_flank_bp`

Categories: `HDR`, `WT`, `misintegration`, `inconclusive`

The report shows counts of HDR / WT / misintegration / inconclusive reads and the percentage of
informative reads that are faithful HDR integrations.

Fallback (when `edit_qc_categories_tsv` is unavailable): uses `edit_qc_wide_faithful_tsv` with
in-report logic:
1) have exactly <part>_num_hits == 1 or 0 for HDR_template, left_HA, payload, right_HA
2) if empty (0) <part>_num_hits, destination hit coordinates of other parts MUST be within
   <part>_len bases of the end of the read.
3) have >= 0.980 <part>_cov for any parts found.
4) if both left_HA and right_HA are present, payload MUST be present

**Knock-Knock Outcome Visualization**: If `knock_knock_outcome_list_txt` is present, displays
outcome category counts, edit lengths plot, and per-category example read diagrams extracted from
the knock-knock tarball outputs.

**MSA Visualization**: If `edit_consensus_msa_clustal` is present, renders the multiple sequence
alignment with highlighted mismatch columns in a scrollable `<pre>` block.

**Consensus Sequence Annotations**: Links to haplotype consensus sequence annotated genbank files.
A caution note reminds that consensus annotation requires consistent cell outcomes.

#### LOH Analysis

Uses `loh_summary` and `loh_chrom_bedgraph` to assess Loss of Heterozygosity near the edit site.

A rainfall/density plot of het-site retention is generated for the edit chromosome.
Pass/fail thresholds use `loh_het_intact_upstream_ratio` and `loh_het_intact_downstream_ratio`.

#### Off-Target Validation
Reports putative off-target mutations found in GuideScan2-predicted off-target sites.
See `core.py` off-target methods for current cut-site math and search windows if these drift.

**Detection Strategy**:
1. **Cut Site Identification**: For each off-target site, calculate the predicted cut site:
   - For + strand: 17bp forward from guide region start
   - For - strand: 17bp backward from guide region end
   - Handle legacy 60bp format: adjust start/end by 20bp towards midpoint to get guide region

2. **Variant Search**:
   - **Structural variants**: Search for SVs overlapping the guide region
   - **Small variants**: Search within ±20bp of the predicted cut site

3. **Results Display**:
   - Table includes "View" column with IGV browser links
   - "OT Distance" column shows distance from variant to nearest cut site
   - Adjusted guide region BED file included as IGV track for visualization

### lof.html

Loss of Function analysis report, tabbed by gene. Classification logic lives in
`tp53_criteria.py` and `lof_analysis.py` — see those for current thresholds/criteria counts.

#### TP53 tab
Checks TP53 against a precomputed database of known LoF mutations
(`tp53_flaggable.csv.gz`, generated by `prepare_tp53_db.py`). Matching variants above a VAF
floor are classified as experimentally-validated or computationally-predicted LoF; validated
polymorphisms are excluded.

Also contains the **p53 Pathway Gene Check**: tile summary and variant/CNV details for
TP53, MDM2, MDM4, ATM, CDKN2A, and CHEK2, drawn from parent-subtracted VCFs.

#### Additional gene tabs (e.g. BCOR)
Per-gene LoF classification using available VEP annotations from the annotated ranked TSV,
with a gnomAD AF rarity prefilter.  Missing annotation columns are noted.
Configured via `LOF_ADDITIONAL_GENES` in `wgs_qc_report/config.py`.

### cnv-report.html

Copy Number Variation report.

#### CNVpytor plot
Read depth per 100-kb bin from the `.pytor` file (`cnvpytor_plot.py`), scaled so 2 = diploid. Bins that are
genome-wide depth outliers (modified z-score > 3.5 on deviation from the expected level) and lie >= 50% in
satellite repeats, segmental duplications or assembly gaps, or >= 70% in RepeatMasker repeats, are not drawn
(`cnv_outliers.py`). A second plot with all bins is saved as `*.cnvpytor.manhattan.all_bins.png` and linked
from the caption. The reference tables come from `download_giab_segdup.sh`
(`CNV_PLOT_TRACKS` in `config.py`); without them nothing is hidden.

#### Expected copy number
`expected_cn.py` holds expected copy number by inferred sex (male chrX non-PAR 1, chrY 1 / PAR 0; female
chrX 2, chrY 0; autosomes 2). Sawfish segments are split at those boundaries (pieces < 1 kb are dropped) and
listed only where the copy number differs from expected. The male table is from the pipeline's
`expected_cn.hg38.XY.bed`; the female table has NOT been checked against `expected_cn.hg38.XX.bed`.

#### CNV calls table
One row per Sawfish copy-number segment (`sv_copynum_bedgraph`, column 4 = absolute copy number) on
chr1-22, X, Y. Columns: Chr, Start, End, Size, CN, Depth (CN), Status, Evidence, Genes, % of Chr, Parent CN.
- Evidence badges: DP (every row), BP (Sawfish breakpoint call overlapping >= 50% in the same direction),
  CNV (CNVpytor call overlapping >= 50% in the same direction).
- Depth (CN): median CNVpytor depth of the 100-kb bins whose midpoint is inside the segment, 2.0 = diploid;
  blank for segments shorter than one bin (`CNVpytorManhattanPlot.segment_depth`).
- Inherited: same-direction parental segments are unioned; inherited when they cover >= 50% of the segment.
  Parent choice prefers the same-sex parent.
- Rows hidden by default (filter chips): inherited, difficult-mapping (>= 50% in `LOWMAP_SEGDUP_BED`), and
  depth-only (no BP, no CNV) unless the chromosome has a flagged line.
- One line per chromosome and copy number above the table when the listed segments cover >= 15% of the
  chromosome (`verdicts.cnv_chromosome_lines`). Red when not inherited; "whole-chromosome" at >= 90%.
  Rows on a flagged chromosome are red, as is any row >= 15% of its chromosome. Yellow: not inherited and
  overlapping a gene.
- Summary page tile: segments not inherited, overlapping a gene, with BP evidence, outside difficult-mapping
  sequence (`verdicts.cnv_review_calls`), plus the red chromosome lines.

### variant-report.html

Reports rare and potentially concerning variants (both small variants and structural variants).

#### Summary Statistics
Table showing counts at each stage for both variant types (annotated, parent subtracted, high quality,
prioritized, shown in report), read from the `stats_file` rows.

#### Concerning Variants Tables
Displays entries from `humanwgs_family.sv_acmg_class_4_5_tsv` and
`humanwgs_family.small_variant_high_impact_rare_tsv`.

Includes variant annotations such as:
- Genomic location (chromosome, position)
- Variant type and size
- Affected genes and consequences
- Population frequency (gnomAD)
- Functional predictions (SIFT, PolyPhen)
- Clinical significance annotations (GenCC, OMIM, ACMG)

Links to relevant NCBI Variation Viewer for detailed variant visualization.

**Small variant stages**: DeepVariant+GLnexus caller; annotated (no filtering); parent subtracted
(truvari); high quality (FILTER=PASS, GQ≥20, alt allele fraction ≥0.12); prioritized (VEP IMPACT HIGH or
MODERATE, gnomAD MAX_AF<0.001 or absent).

**SV stages**: Sawfish+PAV caller; annotated (no filtering); parent subtracted (truvari); high quality
(FILTER=PASS, GQ≥20, alt allele fraction ≥0.12; PAV assembly SVs: COV_PROP>0.1, no GQ check);
prioritized (AnnotSV ACMG class 4 or 5).

(This mirrors the stages this pipeline applies upstream. Thresholds quoted in the report come from
`REPORT_DEFINITIONS` in `wgs_qc_report/config.py` and the table in `variant-report-template.html.jinja`;
if the pipeline changes them, update both together.)

The summary statistics table shows counts at each filter stage plus `report_count` (variants shown in
this report). Small variant table includes `parent_GT`, `parent_AD`, `parent_AC` columns loaded from
INFO fields of the parent-subtracted VCF.

**Parent Filtering**: Variants consistently present in parent samples are filtered out to focus on
potentially novel or de novo variants. Parent selection follows same logic as CNV report (prefers
same-sex parent).
