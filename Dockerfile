FROM mambaorg/micromamba:1.5.10

LABEL description="Container for CZB HiFi WGS CRISPR Edit QC Report Generation"
LABEL version="0.4.2"

# The report code shells out to bcftools, bedtools, bgzip, tabix, cnvpytor and
# truvari. bedtools/cnvpytor/truvari are only reliably available via bioconda, so
# the binary tools + interpreter come from conda (kept in sync with environment.yml)
# and the pinned Python libraries come from requirements.txt. htslib provides
# bgzip and tabix.
USER root

# Headless Chromium for --pdf (wgs_qc_report/pdf_export.py finds `chromium` on PATH).
# conda-forge has no chromium package, so use the Debian one; fonts are needed
# because the base image ships none and Chromium would otherwise render blank glyphs.
RUN export DEBIAN_FRONTEND=noninteractive \
    && apt-get update \
    && apt-get install -y --no-install-recommends chromium fonts-dejavu-core fonts-liberation \
    && rm -rf /var/lib/apt/lists/*

RUN micromamba install -y -n base -c conda-forge -c bioconda \
        python=3.11 \
        pip \
        ca-certificates \
        openssl \
        certifi \
        bioconda::bcftools \
        bioconda::bedtools \
        bioconda::htslib \
        bioconda::truvari \
        bioconda::cnvpytor \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH

WORKDIR /app

COPY requirements.txt .
# gnureadline is an unlisted runtime dependency of the conda-installed cnvpytor.
RUN pip install --no-cache-dir -r requirements.txt gnureadline

COPY wgs_qc_report/ ./wgs_qc_report/
COPY generate_reports.py .
COPY templates/ ./templates/
COPY pyproject.toml .
# Root-level files resolved at runtime via Path(__file__).parent.parent
COPY merge_adjacent_bed.sh human.hg38.genome ./
# GIAB difficult-mapping/segdup BEDs + Ensembl GFF3 + TP53 DBs (see config.py).
# Must exist here before build; GRCh38_{segdups,alllowmapandsegdupregions}.bed.gz
# come from download_giab_segdup.sh.
COPY reference_data/ ./reference_data/

# Install editable in "compat" mode so /app is added to sys.path as a plain path.
# The default (strict/lenient) editable finder in setuptools>=64 otherwise leaves
# wgs_qc_report resolvable only as an empty namespace package ("unknown location").
RUN pip install --no-cache-dir -e . --config-settings editable_mode=compat

# Verify installation
RUN python -c "from wgs_qc_report import __version__; print(f'Installed wgs-qc-report v{__version__}')"
RUN python generate_reports.py --version

USER mambauser

CMD ["python", "generate_reports.py", "--help"]
