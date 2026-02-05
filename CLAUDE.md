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
├── summary.html
├── edit-validation.html
├── read-qc.html
├── variant-report.html
├── resources
│   └── plots
│      ├── czML1096_read_length.png
│      ├── czML1096.read_quality.png
│      └──  czML1096.cnvpytor.manhattan.100000.global.0000.png
└── data
    ├── cnv
    │   └── czML1096.czb_kolf.joint.GRCh38.structural_variants.copynum.bedgraph
    ├── cpg
    │   ├── czML1096.GRCh38.cpg_pileup.combined.bed.gz
    │   └── czML1096.GRCh38.cpg_pileup.combined.bed.gz.tbi
    ├── edit_qc
    │   ├── czML1096_edit_annotations.gbk
    │   └── czML1096_edit_parts_summary_wide_faithful.tsv
    ├── offtarget
    │   └── czML1096-offtarget.bed
    └── variant
        ├── czML1096.parent_filtered.small_variant.concerning.tsv
        ├── czML1096.parent_filtered.sv.annotsv_CCG.ranked.tsv
        ├── czML1096.parent_filtered.sv.annotsv.ranked_concerning.tsv
        ├── small_variant
        │   ├── czML1096.parent_filtered.small_variant.vcf.gz
        │   └── czML1096.parent_filtered.small_variant.vcf.gz.tbi
        └── sv
            ├── czML1096.parent_filtered.sv.vcf.gz
            └── czML1096.parent_filtered.sv.vcf.gz.tbi
```


The follow HTML reports are generated for each sample.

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
 - table of included report files (Description | Relative Path)

 This summary file will serve as the cover page for a compiled report PDF.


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

(SKIPPED FOR NOW)
TODO: we would like to include chromosome ideogram with heatmap for read depth.
TODO: remove old depth plot code that used R/karyoploteR
TODO: add a note that calculated depth is dependent on reference mappability.

### edit-validation.html

Reports on-target and off-target CRISPR edit validation.

#### On-Target Validation
Uses `edit_qc_wide_faithful_tsv` tables to count number of reads suggesting good CRISPR edit integration.

**Read-Level Integration Analysis**: Faithful integration is assessed by checking single-copy insertion 
and the correct arrangement of the 5′/3′ homology arms flanking the payload.

Good integration requires a read:
1) have exactly <part>_num_hits == 1 or 0 for HDR_template, left_HA, payload, right_HA
2) if empty (0) <part>\_num_hits, destination hit coordinates of other parts MUST be within <part>_len bases of the end of the read.
  e.g. left_HA hit coordinates "0-750:12778-13528:+" with target_len "13598" means the left_HA starts at the end of the read, and we allow no hit for payload and right_HA. which have length > (13598-13528)
3) have >= 0.980 <part>_cov for any parts found.
4) if both left_HA and right_HA are present, payload MUST be present

Reads that violate any of the conditions are reads that suggest misintegration. A table reports the 
number of reads supporting successful integration vs number of reads that do not support successful integration.

**Consensus Sequence Annotations**: Links to haplotype consensus sequence annotated genbank files.
A caution note reminds that consensus annotation requires consistent cell outcomes, and that the 
annotation maps may not reflect cell outcomes if the read-level analysis indicates inconsistent 
integration or misintegration.

#### Off-Target Validation
Reports putative off-target mutations found in GuideScan2-predicted off-target sites.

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

### cnv-report.html

Copy Number Variation report with multiple sections:

#### CNV Summary Statistics
Table showing total CNV calls, deletions, duplications, and total base pairs affected.

#### CNVpytor Manhattan Plot
Normalized read depth analysis plot generated by CNVpytor. Shows genome-wide copy number with diploid 
baseline assumption (CN=2 except for sex chromosomes).

#### CNV Calls Table
Tabular display of all copy number variant calls from Sawfish, filtered to main chromosomes (chr1-22, 
chrX, chrY) and non-diploid regions only (CN ≠ 2).

Columns:
- Chromosome, Start, End, Size (bp), Copy Number, % of Chromosome, Parent Coverage

**Highlighting**:
- Red (val-bad): CNV calls affecting ≥15% of chromosome length (potential karyotypic abnormality)
- Yellow (val-caution): CNVs with <50% overlap with parent CNVs (potentially novel/de novo)

**Parent Selection**: When comparing to parent CNVs, the system prefers same-sex parent 
(father for males, mother for females) for more relevant comparison, especially for sex chromosomes.

**Parent Coverage**: Maximum overlap percentage with parent CNV calls on the same chromosome, indicating
whether the CNV is likely inherited or de novo.

### variant-report.html

Reports rare and potentially concerning variants (both small variants and structural variants).

#### Summary Statistics
Table showing counts for both variant types and the number of variants omitted by parent filtering 
(calculated by subtracting parent-filtered counts from truvari consensus summary input numbers).

#### Concerning Variants Tables
Displays entries from `humanwgs_family.sv_annotated_concerning_tsv` and 
`humanwgs_family.small_variant_annotated_filtered_tsv`.

Includes variant annotations such as:
- Genomic location (chromosome, position)
- Variant type and size
- Affected genes and consequences
- Population frequency (gnomAD)
- Functional predictions (SIFT, PolyPhen)
- Clinical significance annotations (GenCC, OMIM, ACMG)

Links to relevant NCBI Variation Viewer for detailed variant visualization.

**Parent Filtering**: Variants consistently present in parent samples are filtered out to focus on 
potentially novel or de novo variants. Parent selection follows same logic as CNV report (prefers 
same-sex parent).
