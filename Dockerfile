FROM mambaorg/micromamba:1.5.10

LABEL description="Container for CZB HiFi WGS CRISPR Edit QC Report Generation"
LABEL version="0.2.1"

# The report code shells out to bcftools, bedtools, bgzip, tabix, cnvpytor and
# truvari. bedtools/cnvpytor/truvari are only reliably available via bioconda, so
# the binary tools + interpreter come from conda (kept in sync with environment.yml)
# and the pinned Python libraries come from requirements.txt. htslib provides
# bgzip and tabix.
USER root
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
RUN pip install --no-cache-dir -r requirements.txt

COPY wgs_qc_report/ ./wgs_qc_report/
COPY generate_reports.py .
COPY templates/ ./templates/
COPY pyproject.toml .

RUN pip install --no-cache-dir -e .

# Verify installation
RUN python -c "from wgs_qc_report import __version__; print(f'Installed wgs-qc-report v{__version__}')"
RUN python generate_reports.py --version

USER mambauser

CMD ["python", "generate_reports.py", "--help"]
