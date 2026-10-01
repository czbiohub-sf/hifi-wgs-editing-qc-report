"""Render generated HTML reports to PDF with headless Chrome/Chromium."""

import logging
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

logger = logging.getLogger(__name__)

CHROME_CANDIDATES = ("google-chrome", "chromium", "chromium-browser", "chrome")

# Order in the combined PDF; summary is the cover page.
REPORT_ORDER = (
    "summary.html",
    "read-qc.html",
    "edit-validation.html",
    "lof.html",
    "variant-report.html",
    "cnv-report.html",
)


def find_chrome() -> str:
    """Return the Chrome/Chromium executable, honoring the CHROME_BIN environment variable."""
    env_bin = os.environ.get("CHROME_BIN")
    if env_bin:
        return env_bin
    for name in CHROME_CANDIDATES:
        path = shutil.which(name)
        if path:
            return path
    raise FileNotFoundError("No Chrome/Chromium found on PATH; install one or set CHROME_BIN")


def html_to_pdf(html_path: Path, pdf_path: Path, chrome: str, timeout: int = 180) -> None:
    """Print one HTML file to PDF using its @page rules (letter, margin boxes)."""
    # --no-sandbox is required in most containers and unprivileged HPC nodes.
    # The virtual time budget bounds waits on scripts and unreachable CDN assets.
    with tempfile.TemporaryDirectory() as profile_dir:
        cmd = [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            f"--user-data-dir={profile_dir}",
            "--no-pdf-header-footer",
            "--virtual-time-budget=15000",
            f"--print-to-pdf={pdf_path}",
            html_path.resolve().as_uri(),
        ]
        subprocess.run(cmd, check=True, capture_output=True, timeout=timeout)
    if not pdf_path.exists():
        raise RuntimeError(f"Chrome produced no PDF for {html_path}")


def export_sample_pdf(sample_report_dir: Path, sample_id: str) -> Path:
    """Write <sample_id>_report/<sample_id>_report.pdf from the sample's HTML reports.

    Pages are printed separately, so the "Page X of Y" counter restarts for each
    report file. Merging into one file needs pypdf; without it the per-report
    PDFs are kept next to the HTML files.
    """
    chrome = find_chrome()
    html_files = [sample_report_dir / name for name in REPORT_ORDER if (sample_report_dir / name).exists()]
    if not html_files:
        raise FileNotFoundError(f"No HTML reports in {sample_report_dir}")

    pdfs = []
    for html in html_files:
        pdf = html.with_suffix(".pdf")
        logger.info(f"Printing {html.name} to PDF")
        html_to_pdf(html, pdf, chrome)
        pdfs.append(pdf)

    try:
        from pypdf import PdfWriter
    except ImportError:
        logger.warning("pypdf not installed; leaving per-report PDFs unmerged")
        return pdfs[0]

    combined = sample_report_dir / f"{sample_id}_report.pdf"
    writer = PdfWriter()
    for pdf in pdfs:
        writer.append(str(pdf), outline_item=pdf.stem)
    with open(combined, "wb") as fh:
        writer.write(fh)
    for pdf in pdfs:
        pdf.unlink()
    return combined
