FROM python:3.11-slim
RUN groupadd -r myuser && useradd -r -g myuser myuser

LABEL description="Container for CZB HiFi WGS CRISPR Edit QC Report Generation"
LABEL version="0.1.0"

RUN apt-get update && apt-get install -y \
    bcftools \
    tabix \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY wgs_qc_report/ ./wgs_qc_report/
COPY generate_reports.py .
COPY templates/ ./templates/
COPY pyproject.toml .

RUN pip install -e .

# Verify installation
RUN python -c "from wgs_qc_report import __version__; print(f'Installed wgs-qc-report v{__version__}')"
RUN python generate_reports.py --version

USER myuser

CMD ["python", "generate_reports.py", "--help"]
