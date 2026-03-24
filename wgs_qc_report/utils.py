"""Utility functions for VCF processing and file operations."""

import os
import subprocess
from contextlib import contextmanager
from pathlib import Path
from typing import Optional


def file_exists(path: Optional[str]) -> bool:
    """Check if a file path exists and is not None/empty."""
    return bool(path and os.path.exists(path))


def extract_tarball_strip_prefix(tarball_path: str, dest_dir: Path, strip_components: int = 1) -> bool:
    """Extract a tarball into dest_dir, stripping the given number of leading path components.

    Returns True on success, False on failure.
    """
    dest_dir.mkdir(parents=True, exist_ok=True)
    try:
        subprocess.run(
            ["tar", "xzf", tarball_path, f"--strip-components={strip_components}", "-C", str(dest_dir)],
            check=True,
            capture_output=True,
        )
        return True
    except subprocess.CalledProcessError as e:
        return False
    except Exception:
        return False


class BcftoolsHelper:
    """Utility class for bcftools operations."""

    @staticmethod
    def run_bcftools_view(vcf_file: str, extra_args: list[str] = None) -> str:
        """Run bcftools view with common arguments."""
        cmd = ["bcftools", "view", "-H"]
        if extra_args:
            cmd.extend(extra_args)
        cmd.append(vcf_file)

        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if result.returncode != 0:
            raise RuntimeError(f"bcftools failed: {result.stderr}")
        return result.stdout

    @staticmethod
    def count_variants(vcf_file: str) -> int:
        """Count variants in VCF file."""
        if not file_exists(vcf_file):
            return 0
        try:
            output = BcftoolsHelper.run_bcftools_view(vcf_file)
            return len([line for line in output.strip().split("\n") if line.strip()])
        except Exception:
            return 0

    @staticmethod
    def search_region(vcf_file: str, chrom: str, start: int, end: int,
                      _indexed_vcf: str = None) -> list[str]:
        """Search variants in genomic region.

        Args:
            vcf_file: Path to VCF file
            chrom: Chromosome name
            start: Start position
            end: End position
            _indexed_vcf: Pre-indexed VCF reference from indexed_vcf() context manager.
                          If provided, skips index creation for faster repeated queries.
        """
        region = f"{chrom}:{start}-{end}"
        if _indexed_vcf:
            output = BcftoolsHelper.run_bcftools_view(_indexed_vcf, ["-r", region])
            return [line for line in output.strip().split("\n") if line.strip()]
        with BcftoolsHelper._temp_index(vcf_file) as indexed:
            output = BcftoolsHelper.run_bcftools_view(indexed, ["-r", region])
            return [line for line in output.strip().split("\n") if line.strip()]

    @staticmethod
    def search_bed_regions(vcf_file: str, bed_file: str) -> list[str]:
        """Search variants in BED file regions."""
        with BcftoolsHelper._temp_index(vcf_file) as indexed_vcf:
            output = BcftoolsHelper.run_bcftools_view(indexed_vcf, ["-R", bed_file])
            return [line for line in output.strip().split("\n") if line.strip()]

    @staticmethod
    def search_bed_regions_overlap(vcf_file: str, bed_file: str) -> list[str]:
        """Search variants overlapping BED file regions using full record span (POS to END).

        Uses --regions-overlap 2 so large SVs whose POS precedes the region but whose
        END falls within it (or spans it entirely) are also returned.  Requires bcftools ≥ 1.14.
        """
        with BcftoolsHelper._temp_index(vcf_file) as indexed_vcf:
            output = BcftoolsHelper.run_bcftools_view(
                indexed_vcf, ["-R", bed_file, "--regions-overlap", "2"]
            )
            return [line for line in output.strip().split("\n") if line.strip()]

    @staticmethod
    @contextmanager
    def indexed_vcf(vcf_file: str):
        """Context manager that creates a temporary index for repeated queries.

        Usage:
            with BcftoolsHelper.indexed_vcf(vcf_path) as idx:
                lines1 = BcftoolsHelper.search_region(vcf_path, "chr1", 100, 200, _indexed_vcf=idx)
                lines2 = BcftoolsHelper.search_region(vcf_path, "chr2", 300, 400, _indexed_vcf=idx)
        """
        with BcftoolsHelper._temp_index(vcf_file) as indexed:
            yield indexed

    @staticmethod
    @contextmanager
    def _temp_index(vcf_file: str):
        """Context manager for temporary VCF index."""
        temp_index = f"/tmp/{os.path.basename(vcf_file)}.{os.getpid()}.csi"
        try:
            cmd = ["bcftools", "index", "-o", temp_index, vcf_file]
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            if result.returncode != 0:
                raise RuntimeError(f"Index creation failed: {result.stderr}")

            yield f"{vcf_file}##idx##/{temp_index}"
        finally:
            if os.path.exists(temp_index):
                try:
                    os.remove(temp_index)
                except Exception:
                    pass


class PlotCache:
    """Simple plot caching utility."""

    @staticmethod
    def should_regenerate(plot_file: Path, force_regenerate: bool) -> bool:
        """Check if plot should be regenerated."""
        return force_regenerate or not plot_file.exists()

    @staticmethod
    def get_existing_plots(plots_dir: Path, pattern: str, force_regenerate: bool) -> list[str]:
        """Get list of existing plots matching pattern."""
        if force_regenerate:
            return []

        existing = []
        for plot_file in plots_dir.glob(pattern):
            if plot_file.exists():
                existing.append(f"resources/plots/{plot_file.name}")
        return existing
