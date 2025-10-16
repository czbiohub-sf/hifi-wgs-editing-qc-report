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
| NAME                                                    | DESCRIPTION                                                          |
|---------------------------------------------------------|----------------------------------------------------------------------|
| `humanwgs_family.stat_num_reads`                        | total read count                                                     |
| `humanwgs_family.stat_mean_depth`                       | average read depth                                                   |
| `humanwgs_family.stat_mapped_percent`                   | percent of reads mapped to reference                                 |
| `humanwgs_family.stat_read_length_median`               | median read length                                                   |
| `humanwgs_family.stat_read_quality_mean`                | mean read quality                                                    |
| `humanwgs_family.stat_sv_INS_count`                     | count of INS structural variants                                     |
| `humanwgs_family.stat_sv_DEL_count`                     | count of DEL structural variants                                     |
| `humanwgs_family.mosdepth_region_bed`                   | read depth BED files for GRCh38                                      |
| `humanwgs_family.read_length_plot`                      | PNG read length histogram                                            |
| `humanwgs_family.read_quality_plot`                     | PNG read quality histogram                                           |
| `humanwgs_family.sv_annotated_concerning_tsv`           | high-impact possibly concerning novel SVs                            |
| `humanwgs_family.small_variant_annotated_filtered_tsv`  | high-impact possibly concerning small variants                       |
| `humanwgs_family.truvari_sv_consistency_tsv`            | SV variant consistency (overlap) between samples                     |
| `humanwgs_family.truvari_small_variant_consistency_tsv` | small variant consistency between samples                            |
| `humanwgs_family.cnvpytor_manhattan_plot`               | Copy Number rainfall plot                                            |
| `humanwgs_family.cpg_combined_bed`                      | CpG frequence annotated bed regions (non-phased)                     |
| `humanwgs_family.edit_consensus_genbank`                | CRISPR edit site consensus sequence annotation                       |
| `humanwgs_family.parent_consensus_genbank`              | CRISPR edit site consensus sequence annotation in parent             |
| `humanwgs_family.edit_qc_wide_faithful_tsv`             | Read-level CRISPR part integration table                             |
| `humanwgs_family.offtarget_bed`                         | Guidescan2-predicted CRISPR off-target regions +/- 20bp              |
| `humanwgs_family.parent_filtered_small_variant_vcf`     | normalized Small variants after removing shared parent variants      |
| `humanwgs_family.parent_filtered_sv_vcf`                | normalized structural variants after removing shared parent variants |
| `humanwgs_family.small_variant_annotated_filtered_tsv`  | small variants annotated and filtered to rare/concerning only        |
| `humanwgs_family.sv_annotated_concerning_tsv`           | SV annotated and filtered to rare/concerning only                    |
| `humanwgs_family.sv_annotated_ccg_ranked_tsv`           | SV annotated with Compendium of Cancer Genes information             |
| `humanwgs_family.snv_distribution_plot`                 | SNV type counts plot                                                 |
| `humanwgs_family.stats_file`                            | Post-upstream basic stats table                                      |
| `humanwgs_family.sv_copynum_bedgraph`                   | Sawfish copy number calls by region                                  |

Use other outputs where needed to construct reports.

Many outputs are VERY LARGE.  NEVER read an entire data file (TSV, VCF, XML, etc.).
Instead, agents must ask permission to use `head` or `samtools` to peek headers.

## Reports

Output a report directory per-sample, e.g. `<sample_id>_report/`

Basic HTML files with minimal, standards-compliant HTML and light styling, designed to be portable,
human-readable, and printable, are used as templates for report output.

The follow HTML reports are generated for each sample.

### read-qc.html

This report file summarizes sequencing read quality.
Fill in values in `templates/read-qc-template.html` using values from the stats file.

Some values, e.g. `READLEN`, have a desired range (check `template.sh`) and a highlight color to
apply based on this range by applying a CSS class to the element.

| CLASS       | DEFINITION                                                                                                      |
|-------------|-----------------------------------------------------------------------------------------------------------------|
| val-good    | Used when parameter is within optimal range.  Highlighted green.                                                |
| val-caution | Used when parameter is slightly outside optimal range, but analysis is still largely valid. Highlighted yellow. |
| val-bad     | Used when parameter indicates problems or will interfere with QC validity/confidence.  Highlighted red.         |

#### section: read-count

Filled in with statistics from `outputs.json`

#### section: read-length-plot

Copy the PNG plot from `outputs.json` to a resources subfolder and embed it here.

#### section: read-quality-plot

Copy the PNG plot from `outputs.json` to a resources subfolder and embed it here.

#### section: instrument-stats

If a `ccs_report` JSON path is present in `inputs.json`, filled in with relevant statistics,
otherwise omitted.

#### section: positional-coverage

The R script `plot-depth.R` (WIP) generates positional depth plots from mosdepth region BED files for
each chromosome.
These plots are embedded here.

### edit-validation.html
(SKIPPED FOR NOW)

### variant-report.html

insert entries into the SV and small variant concerning variants tables
from `humanwgs_family.sv_annotated_concerning_tsv` and
`humanwgs_family.small_variant_annotated_filtered_tsv`

as well as reporting the number of variants filtered from the parent (consistency with parent sample)

Link to relevant ENSEMBL or pubmed pages for annotated variants.
