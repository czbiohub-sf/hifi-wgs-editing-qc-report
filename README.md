# WGS CRISPR Edit QC Report Generator

Generates per-sample HTML QC reports (read QC, edit validation, variants, CNVs, LoF) from
HiFi WGS CRISPR editing pipeline output.

Typically used as a git submodule of the [HiFi-human-WGS-editing-QC-WDL](https://github.com/czbiohub-sf/HiFi-human-WGS-editing-QC-WDL)
pipeline, which invokes it automatically after a run completes.

## Quick Start

```bash
python generate_reports.py /path/to/pipeline_dir -o output_reports/
```

### With Docker/Singularity/Apptainer

```bash
# Build container (Docker)
docker build -t hifi-wgs-qc-report .

# Build Singularity/Apptainer from the Docker image
singularity build hifi-wgs-qc-report.sif docker-daemon://hifi-wgs-qc-report:latest

# Or build directly from the Apptainer definition (no Docker daemon needed)
apptainer build hifi-wgs-qc-report.sif hifi-wgs-qc-report.def

# Run
singularity exec hifi-wgs-qc-report.sif python generate_reports.py /path/to/pipeline_dir
```

## Installation

```bash
python3 -m venv venv
source venv/bin/activate
pip install -e .
```

CLI tools used for VCF/BED handling (bcftools, bedtools, tabix/bgzip, truvari, cnvpytor) are
not pip-installable; see `environment.yml` for a conda environment, or use the container, which
installs them via bioconda.

## Project Structure

```
wgs-qc-report/
├── generate_reports.py          # CLI entry point
├── wgs_qc_report/                # main package
│   ├── __init__.py               # package version
│   ├── config.py                 # constants, thresholds, LOF_ADDITIONAL_GENES config
│   ├── utils.py                  # VCF utilities & helpers
│   ├── core.py                   # ReportGenerator orchestration
│   ├── cnv_analysis.py           # CNV report analysis
│   ├── cnv_outliers.py           # outlier-bin hiding for the CNVpytor plot
│   ├── cnvpytor_plot.py          # CNVpytor depth plot
│   ├── expected_cn.py            # expected copy number by sex, hemizygous regions
│   ├── verdicts.py               # one-line verdicts shared by summary and detail pages
│   ├── edit_integration_analysis.py  # on-target HDR/WT/misintegration classification
│   ├── igv_builder.py            # IGV browser link construction
│   ├── lof_analysis.py           # loss-of-function gene analysis
│   ├── tp53_criteria.py          # TP53 LoF classification criteria
│   └── profiler.py               # --profile support
├── templates/                    # Jinja2 HTML templates
├── prepare_tp53_db.py            # builds tp53_flaggable.csv.gz used by lof_analysis
├── Dockerfile
├── hifi-wgs-qc-report.def        # Apptainer/Singularity definition
├── pyproject.toml
├── requirements.txt
└── environment.yml               # conda environment for CLI tool dependencies
```

## Usage

```bash
python generate_reports.py <pipeline_dir> [OPTIONS]
```

### Options

- `-o, --output DIR`: output directory for reports (default: `reports`)
- `--rewrite-base-path PATH`: rewrite absolute paths with this base path (if pipeline outputs were copied elsewhere)
- `--force-regenerate-plots`: regenerate plots (CNV, depth, ...) even if cached
- `--sample-indexes N [N ...]`: only generate reports for these 0-based sample indexes, instead of all samples
- `--profile`: enable performance profiling (pyinstrument + per-phase timing)
- `-v, --verbose`: enable verbose logging
- `--version`: show version and exit

### Example

```bash
python generate_reports.py \
    /data/wgs_pipeline_output \
    -o /data/qc_reports \
    --rewrite-base-path /mnt/shared/data \
    --sample-indexes 0 2 \
    --verbose
```

## Input Requirements

The pipeline directory must contain `inputs.json` (sample/family definitions, expected edit)
and `outputs.json` (map of pipeline output file paths).

## Output Structure

Each sample generates a report directory:

```
<sample_id>_report/
├── summary.html              # overview and QC status, cover page for a compiled PDF
├── read-qc.html              # sequencing quality metrics
├── edit-validation.html      # on-target/off-target CRISPR edit validation, LOH, knock-knock
├── variant-report.html       # concerning small variants and SVs
├── cnv-report.html           # copy number analysis
├── lof.html                  # loss-of-function analysis (TP53, p53 pathway genes, configured genes)
├── resources/
│   ├── plots/                # embedded plots (PNG/SVG)
│   └── knock_knock_outcomes/ # knock-knock outcome diagrams (if available)
└── data/                     # supporting data files (variant/, cnv/, edit_qc/, offtarget/)
```

## Example Report License

The data in `example_report/` is released under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); see `example_report/LICENSE.md`.

## Versioning

Each generated report includes an HTML comment noting the generating version and timestamp.
To bump the version, update `__version__` in `wgs_qc_report/__init__.py`, `version` in
`pyproject.toml`, and `LABEL version` in `Dockerfile`, then rebuild the container.

## Troubleshooting

If report generation fails on a missing tool, confirm the CLI dependencies listed in
`environment.yml` (bcftools, bedtools, bgzip/tabix, truvari, cnvpytor) are on `PATH`, or run
inside the container, which bundles them.

## External Data Sources

This repo depends on the following externally-hosted reference datasets:

- **GIAB GRCh38 genome stratifications** (segmental duplications, low-mappability regions):
  downloaded via `download_giab_segdup.sh` from the
  [NCBI GIAB FTP release](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/),
  used for IGV tracks and difficult-mapping annotation.
- **Satellite repeats (GIAB), UCSC hg38 assembly gaps and RepeatMasker**: downloaded by the same script,
  used to hide depth-outlier bins in the CNVpytor plot.
- **TP53 mutation/polymorphism database**: downloaded via `prepare_tp53_db.py` from the
  [IARC TP53 Database](https://tp53.cancer.gov/), used to build `tp53_flaggable.csv.gz`
  for LoF classification in `lof.html`.

## Acknowledgements

This project embeds [igv.js](https://igv.org/doc/igvjs/) (via CDN) for an in-report genome browser:

> James T Robinson, Helga Thorvaldsdottir, Douglass Turner, Jill P Mesirov, igv.js: an embeddable
> JavaScript implementation of the Integrative Genomics Viewer (IGV), *Bioinformatics*, Volume 39,
> Issue 1, January 2023, btac830, https://doi.org/10.1093/bioinformatics/btac830

## Maintainers

This repository is maintained by the [Computational Biology team at the Biohub](https://biohub.org/comp-biology/).
