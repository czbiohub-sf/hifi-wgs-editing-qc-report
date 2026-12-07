"""IGV.js track generation and embedding for genomic visualization."""

import base64
import gzip
import logging
import shutil
import subprocess
from pathlib import Path
from typing import Any, Optional

from .config import IGV_CNV_EDGE_PADDING, IGV_DEPTH_LOWRES_WINDOW, IGV_GIAB_SEGDUP_FILE, IGV_LOWMAP_SEGDUP_URL, IGV_MAX_EMBEDDED_SIZE, IGV_PADDING
from .utils import file_exists


def merge_overlapping_regions(regions: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    """
    Merge overlapping genomic regions.

    Args:
        regions: List of (chrom, start, end) tuples

    Returns:
        List of merged (chrom, start, end) tuples
    """
    if not regions:
        return []

    sorted_regions = sorted(regions, key=lambda x: (x[0], x[1]))

    merged = []
    current_chrom, current_start, current_end = sorted_regions[0]

    for chrom, start, end in sorted_regions[1:]:
        if chrom == current_chrom and start <= current_end:
            current_end = max(current_end, end)
        else:
            merged.append((current_chrom, current_start, current_end))
            current_chrom, current_start, current_end = chrom, start, end

    merged.append((current_chrom, current_start, current_end))

    return merged


def build_notable_regions_bed(
    sample_data: dict[str, Any],
    output_path: Path,
    padding: int = IGV_PADDING,
    cnv_edge_padding: int = IGV_CNV_EDGE_PADDING,
    logger: Optional[logging.Logger] = None,
) -> Path:
    """
    Build BED file of notable regions from variants, CNVs, and edit sites.

    For CNVs, only includes breakpoints (start +/- padding and end +/- padding)
    to reduce data size while capturing relevant features.

    Args:
        sample_data: Sample data dict with variants, CNVs, off-target sites
        output_path: Path to write BED file
        padding: Padding in bases around variants (default: IGV_PADDING)
        cnv_edge_padding: Padding for CNV breakpoints only (default: IGV_CNV_EDGE_PADDING)
        logger: Optional logger instance

    Returns:
        Path to created BED file
    """
    if logger is None:
        logger = logging.getLogger(__name__)

    regions = []

    # Add small variants
    for variant in sample_data.get("small_variants", []):
        chrom = variant["CHROM"]
        pos = int(variant["POS"])
        regions.append((chrom, max(0, pos - padding), pos + padding))

    # Add structural variants
    for variant in sample_data.get("structural_variants", []):
        chrom = variant["SV_chrom"]
        # AnnotSV strips chr prefix - add it back if missing to match VCF format
        if not chrom.startswith("chr"):
            chrom = f"chr{chrom}"
        start = int(variant["SV_start"])
        length = int(variant.get("SV_length", 1))
        end = start + length
        if end < start:
            start, end = end, start # swap for bedtools
        regions.append((chrom, max(0, start - padding), end + padding))

    # Add CNV regions - ONLY BREAKPOINTS (start and end with smaller padding)
    for cnv in sample_data.get("cnv_calls", []):
        chrom = cnv["chrom"]
        start = int(cnv["start"])
        end = int(cnv["end"])

        # Add start breakpoint
        regions.append((chrom, max(0, start - cnv_edge_padding), start + cnv_edge_padding))

        # Add end breakpoint
        regions.append((chrom, max(0, end - cnv_edge_padding), end + cnv_edge_padding))

    # Add off-target sites
    for site in sample_data.get("offtarget_sites", []):
        chrom = site["chrom"]
        start = int(site["start"])
        end = int(site["end"])
        regions.append((chrom, max(0, start - padding), end + padding))

    # Add edit sites if present
    for edit_site in sample_data.get("edit_sites", []):
        chrom = edit_site["chrom"]
        start = int(edit_site["start"])
        end = int(edit_site["end"])
        regions.append((chrom, max(0, start - padding), end + padding))

    # Add p53 pathway variants (lowercase chrom/pos format from _parse_variant_lines)
    for variant in sample_data.get("p53_pathway_variants", []):
        chrom = variant["chrom"]
        try:
            pos = int(variant["pos"])
        except (ValueError, TypeError):
            continue
        regions.append((chrom, max(0, pos - padding), pos + padding))

    # Merge overlapping regions
    merged_regions = merge_overlapping_regions(regions)

    logger.info(f"Built notable regions BED: {len(regions)} raw regions -> {len(merged_regions)} merged")

    # Write BED file
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w") as f:
        for chrom, start, end in merged_regions:
            f.write(f"{chrom}\t{start}\t{end}\n")

    return output_path


class IGVTrackBuilder:
    """Builds filtered genomic tracks for igv.js embedding."""

    def __init__(self, sample_data: dict[str, Any], sample_report_dir: Path, logger: Optional[logging.Logger] = None):
        """
        Initialize track builder.

        Args:
            sample_data: Sample data dict with file paths
            sample_report_dir: Report directory for this sample
            logger: Optional logger instance
        """
        self.sample_data = sample_data
        self.sample_report_dir = sample_report_dir
        self.logger = logger or logging.getLogger(__name__)
        self.temp_dir = sample_report_dir / "temp_igv"
        self.temp_dir.mkdir(parents=True, exist_ok=True)
        self.total_size = 0  # Track total embedded data size

    def generate_tracks(self, notable_regions_bed: Path) -> dict[str, Any]:
        """
        Generate filtered tracks for notable regions.

        Args:
            notable_regions_bed: BED file with regions to include

        Returns:
            Dict mapping track names to data URLs and metadata
        """
        tracks = {}

        try:
            small_vcf = self.sample_data.get("small_variant_vcf")
            if small_vcf:
                self.logger.info(f"Processing small variant VCF: {small_vcf}")
                if file_exists(small_vcf):
                    size_before = self.total_size
                    vcf_url, index_url = self._filter_vcf(small_vcf, notable_regions_bed, "small_variants")
                    if vcf_url:
                        tracks["small_variant_vcf"] = vcf_url
                        tracks["small_variant_index"] = index_url
                        track_size_kb = (self.total_size - size_before) / 1024
                        self.logger.info(f"  Small variant VCF track: {track_size_kb:.2f} KB")
                else:
                    self.logger.warning(f"Small variant VCF file not found: {small_vcf}")

            sv_vcf = self.sample_data.get("sv_vcf")
            if sv_vcf:
                self.logger.info(f"Processing SV VCF: {sv_vcf}")
                if file_exists(sv_vcf):
                    size_before = self.total_size
                    vcf_url, index_url = self._filter_vcf(sv_vcf, notable_regions_bed, "sv")
                    if vcf_url:
                        tracks["sv_vcf"] = vcf_url
                        tracks["sv_index"] = index_url
                        track_size_kb = (self.total_size - size_before) / 1024
                        self.logger.info(f"  SV VCF track: {track_size_kb:.2f} KB")
                else:
                    self.logger.warning(f"SV VCF file not found: {sv_vcf}")

            depth_bed = self.sample_data.get("depth_bed")
            if depth_bed:
                self.logger.info(f"Processing depth BED: {depth_bed}")
                if file_exists(depth_bed):
                    size_before = self.total_size
                    bed_url = self._filter_bed(depth_bed, notable_regions_bed, "depth")
                    if bed_url:
                        tracks["depth_bed"] = bed_url
                        track_size_kb = (self.total_size - size_before) / 1024
                        self.logger.info(f"  Depth BED track: {track_size_kb:.2f} KB")
                else:
                    self.logger.warning(f"Depth BED file not found: {depth_bed}")

            cnv_bedgraph = self.sample_data.get("cnv_bedgraph")
            if cnv_bedgraph:
                self.logger.info(f"Processing CNV bedgraph: {cnv_bedgraph}")
                if file_exists(cnv_bedgraph):
                    size_before = self.total_size
                    bedgraph_url = self._filter_bedgraph(cnv_bedgraph, notable_regions_bed, "cnv")
                    if bedgraph_url:
                        tracks["cnv_bedgraph"] = bedgraph_url
                        track_size_kb = (self.total_size - size_before) / 1024
                        self.logger.info(f"  CNV bedgraph track: {track_size_kb:.2f} KB")
                else:
                    self.logger.warning(f"CNV bedgraph file not found: {cnv_bedgraph}")

            parent_cnv_bedgraph = self.sample_data.get("parent_cnv_bedgraph")
            if parent_cnv_bedgraph:
                self.logger.info(f"Processing parent CNV bedgraph: {parent_cnv_bedgraph}")
                if file_exists(parent_cnv_bedgraph):
                    size_before = self.total_size
                    parent_bedgraph_url = self._filter_bedgraph(parent_cnv_bedgraph, notable_regions_bed, "parent_cnv")
                    if parent_bedgraph_url:
                        tracks["parent_cnv_bedgraph"] = parent_bedgraph_url
                        track_size_kb = (self.total_size - size_before) / 1024
                        self.logger.info(f"  Parent CNV bedgraph track: {track_size_kb:.2f} KB")
                else:
                    self.logger.warning(f"Parent CNV bedgraph file not found: {parent_cnv_bedgraph}")

            # Add off-target guide regions BED file if available
            offtarget_sites_bed = self.sample_data.get("offtarget_sites_bed")
            if offtarget_sites_bed:
                # Convert relative path to absolute for file operations
                offtarget_sites_full_path = self.sample_report_dir / offtarget_sites_bed
                self.logger.info(f"Processing off-target regions: {offtarget_sites_full_path}")
                if file_exists(str(offtarget_sites_full_path)):
                    size_before = self.total_size
                    guides_url = self._encode_full_bed(str(offtarget_sites_full_path), "offtarget_sites")
                    if guides_url:
                        tracks["offtarget_sites_bed"] = guides_url
                        track_size_kb = (self.total_size - size_before) / 1024
                        self.logger.info(f"  Off-target site BED track: {track_size_kb:.2f} KB")
                else:
                    self.logger.warning(f"Off-target site BED file not found: {offtarget_sites_full_path}")

            if IGV_GIAB_SEGDUP_FILE and file_exists(IGV_GIAB_SEGDUP_FILE):
                self.logger.info(f"Processing GIAB segmental duplications: {IGV_GIAB_SEGDUP_FILE}")
                if self.total_size < IGV_MAX_EMBEDDED_SIZE * 0.8:  # Only if under 80% capacity
                    size_before = self.total_size
                    segdup_url = self._encode_full_bed(IGV_GIAB_SEGDUP_FILE, "giab_segdup")
                    if segdup_url:
                        tracks["giab_segdup_bed"] = segdup_url
                        track_size_kb = (self.total_size - size_before) / 1024
                        self.logger.info(f"  GIAB segdup track: {track_size_kb:.2f} KB")
                else:
                    self.logger.warning("Skipping GIAB segmental duplications track - size limit reached")

            # Use direct URL for lowmap+segdup to avoid size issues
            # Reference: GIAB genome stratifications v3.6
            tracks["lowmap_segdup_bed"] = IGV_LOWMAP_SEGDUP_URL
            self.logger.info(f"Using direct URL for Low Map + SegDup track: {IGV_LOWMAP_SEGDUP_URL}")

            total_size_mb = self.total_size / (1024 * 1024)
            limit_mb = IGV_MAX_EMBEDDED_SIZE / (1024 * 1024)
            self.logger.info(
                f"Generated {len(tracks)} IGV tracks, total size: {total_size_mb:.2f} MB / {limit_mb:.2f} MB limit"
            )

        except Exception as e:
            self.logger.error(f"Error generating IGV tracks: {e}", exc_info=True)
            tracks = {}

        return tracks

    def _run_cmd(self, cmd: list, output_file=None, timeout: int = 300) -> subprocess.CompletedProcess:
        """Run a subprocess command with standard error handling."""
        if output_file is not None:
            with open(output_file, "w") as f:
                result = subprocess.run(cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=timeout)
        else:
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if result.returncode != 0:
            raise RuntimeError(f"{cmd[0]} failed: {result.stderr.strip()}")
        return result

    def _filter_and_encode_genomic_file(
        self,
        input_file: str,
        regions_bed: Path,
        prefix: str,
        file_type: str,
        filter_cmd_builder: callable,
        needs_indexing: bool = False,
    ) -> tuple[Optional[str], Optional[str]]:
        """
        Generic method to filter, compress, and encode genomic files to data URLs.

        Args:
            input_file: Path to input file
            regions_bed: BED file with regions to include
            prefix: Prefix for output filename
            file_type: File type ('vcf', 'bed', 'bedgraph')
            filter_cmd_builder: Function that returns (command_list, output_file) for filtering
            needs_indexing: Whether file needs indexing before filtering (VCF only)

        Returns:
            Tuple of (data_url, index_url) - index_url is None for non-VCF files
        """
        try:
            input_to_use = input_file

            if needs_indexing and file_type == "vcf":
                vcf_index = Path(str(input_file) + ".tbi")
                if not vcf_index.exists():
                    self.logger.info(f"Input VCF not indexed, copying to temp directory: {input_file}")
                    temp_vcf = self.temp_dir / f"{prefix}_input.vcf.gz"
                    shutil.copy2(input_file, temp_vcf)

                    index_cmd = ["tabix", "-f", "-p", "vcf", str(temp_vcf)]
                    result = subprocess.run(index_cmd, capture_output=True, text=True, timeout=120)
                    if result.returncode != 0:
                        self.logger.warning(f"Failed to index {file_type.upper()} {prefix}: {result.stderr}")
                        return None, None

                    input_to_use = str(temp_vcf)

            filter_cmd, output_file = filter_cmd_builder(input_to_use, regions_bed, prefix)

            if file_type == "vcf":
                # we need to run multiple steps on VCF
                shell_mode = isinstance(filter_cmd, str)
                result = subprocess.run(filter_cmd, capture_output=True, text=True, timeout=300, shell=shell_mode)
            else:
                with open(output_file, "w") as outf:
                    result = subprocess.run(filter_cmd, stdout=outf, stderr=subprocess.PIPE, text=True, timeout=300)

            if result.returncode != 0:
                self.logger.warning(f"Filter command failed for {prefix} {file_type.upper()}: {result.stderr}")
                return None, None

            data_url = self._file_to_base64_url(output_file, "application/gzip", compress=True)

            actual_compressed_size = len(data_url)

            if self.total_size + actual_compressed_size > IGV_MAX_EMBEDDED_SIZE:
                self.logger.warning(f"Skipping {prefix} {file_type.upper()} - would exceed size limit")
                return None, None

            self.total_size += actual_compressed_size

            return data_url, None

        except Exception as e:
            self.logger.error(f"Error filtering {file_type.upper()} {prefix}: {e}")
            return None, None

    def _filter_vcf(self, vcf_file: str, regions_bed: Path, prefix: str) -> tuple[Optional[str], Optional[str]]:
        """
        Filter VCF file to notable regions and encode as data URL.

        Args:
            vcf_file: Path to input VCF file
            regions_bed: BED file with regions to include
            prefix: Prefix for output filename

        Returns:
            Tuple of (vcf_data_url, index_data_url) or (None, None) on failure
        """

        def vcf_filter_cmd_builder(input_file, regions_bed, prefix):
            temp_filtered = self.temp_dir / f"{prefix}_temp_filtered.vcf"
            output_file = self.temp_dir / f"{prefix}_filtered.vcf"
            cmd = (
                f"bcftools annotate -R {str(regions_bed)} -x INFO/FLAG,INFO/COUNT,INFO/ID "
                f"-o {str(temp_filtered)} {input_file} && "
                f"bcftools +fill-tags {str(temp_filtered)} -o {str(output_file)} -- -t END,TYPE"
            )
            return cmd, output_file

        return self._filter_and_encode_genomic_file(
            vcf_file, regions_bed, prefix, "vcf", vcf_filter_cmd_builder, needs_indexing=True
        )

    def _create_multires_depth_bed(
        self, depth_bed: str, regions_bed: Path, genome_file: str, window_size: int = 100000
    ) -> Optional[Path]:
        """
        Create multi-resolution depth BED file with high-res inside ROIs and low-res outside.

        Steps:
        1. Create genome-wide windows at specified size
        2. Resample depth to windows using mean
        3. Get low-res regions not covered by ROI
        4. Combine ROI with low-res regions
        5. Merge adjacent regions with same depth

        Args:
            depth_bed: Path to input depth BED file (high-resolution)
            regions_bed: BED file with ROIs (high-resolution regions)
            genome_file: Path to genome file for bedtools
            window_size: Window size for low-resolution regions (default: 100000)

        Returns:
            Path to multi-resolution depth BED file or None on failure
        """
        try:
            # Read genome file chromosome order (used for both tabix extraction and bedtools)
            genome_chroms = []
            with open(genome_file, "r") as f:
                for line in f:
                    chrom = line.split('\t')[0].strip()
                    if chrom:
                        genome_chroms.append(chrom)

            depth_sorted_bed = self.temp_dir / "depth_sorted.bed"

            # Step 0: Extract chromosomes in genome-file order using tabix.
            # This replaces filter (zcat|grep) + bedtools sort -faidx which together
            # took ~23s on a 6M-row depth BED. tabix uses the .csi index to jump
            # directly to each chromosome, emitting rows sorted by position, in the
            # order the chromosomes are requested — matching genome-file order exactly.
            index_file = depth_bed + ".csi"
            use_tabix = (
                depth_bed.endswith(".gz")
                and shutil.which("tabix") is not None
                and (Path(index_file).exists() or Path(depth_bed + ".tbi").exists())
            )

            if use_tabix:
                # only request contigs the index lists (contigs removed from the file are absent)
                listed = subprocess.run(["tabix", "-l", depth_bed], capture_output=True, text=True).stdout.split()
                if listed:
                    genome_chroms = [c for c in genome_chroms if c in set(listed)]
                tabix_cmd = ["tabix", depth_bed] + genome_chroms
                with open(depth_sorted_bed, "w") as f:
                    result = subprocess.run(tabix_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=300)
                if result.returncode != 0:
                    self.logger.warning(f"tabix failed ({result.stderr.strip()}), falling back to filter+sort")
                    use_tabix = False

            if not use_tabix:
                # Fallback: filter with grep then sort with bedtools
                depth_filtered_bed = self.temp_dir / "depth_filtered.bed"
                valid_chroms = set(genome_chroms)
                filter_cmd = ["zcat" if depth_bed.endswith(".gz") else "cat", depth_bed]
                grep_cmd = ["grep", "-E", f"^({'|'.join(valid_chroms)})\t"]
                with open(depth_filtered_bed, "w") as f:
                    p1 = subprocess.Popen(filter_cmd, stdout=subprocess.PIPE)
                    p2 = subprocess.Popen(grep_cmd, stdin=p1.stdout, stdout=f, stderr=subprocess.PIPE, text=True)
                    p1.stdout.close()
                    p2.communicate(timeout=300)
                if p2.returncode != 0:
                    depth_filtered_bed = depth_bed
                sort_cmd = ["bedtools", "sort", "-i", str(depth_filtered_bed), "-faidx", genome_file]
                with open(depth_sorted_bed, "w") as f:
                    result = subprocess.run(sort_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=300)
                if result.returncode != 0:
                    self.logger.warning(f"Failed to sort depth BED: {result.stderr}")
                    return None

            # Step 1: Create genome-wide windows
            windows_bed = self.temp_dir / f"windows{window_size}.bed"
            windows_cmd = ["bedtools", "makewindows", "-w", str(window_size), "-g", genome_file]
            with open(windows_bed, "w") as f:
                result = subprocess.run(windows_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=120)
            if result.returncode != 0:
                self.logger.warning(f"Failed to create windows: {result.stderr}")
                return None

            # Step 2: Resample depth to windows (mean)
            depth_lowres_bed = self.temp_dir / f"depth{window_size}.bed"
            map_cmd = ["bedtools", "map", "-a", str(windows_bed), "-b", str(depth_sorted_bed), "-c", "4", "-o", "mean", "-g", genome_file]
            with open(depth_lowres_bed, "w") as f:
                result = subprocess.run(map_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=300)
            if result.returncode != 0:
                self.logger.warning(f"Failed to resample depth: {result.stderr}")
                return None

            # Step 3: Get low-res regions not covered by ROI
            depth_lowres_noroi_bed = self.temp_dir / f"depth{window_size}.noroi.bed"
            subtract_cmd = ["bedtools", "subtract", "-a", str(depth_lowres_bed), "-b", str(regions_bed)]
            with open(depth_lowres_noroi_bed, "w") as f:
                result = subprocess.run(subtract_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=120)
            if result.returncode != 0:
                self.logger.warning(f"Failed to subtract ROI from low-res: {result.stderr}")
                return None

            # Step 4: Combine ROI (high-res) with low-res regions
            # First, filter the sorted depth bed to ROI regions
            depth_roi_bed = self.temp_dir / "depth_roi.bed"
            intersect_cmd = ["bedtools", "intersect", "-a", str(depth_sorted_bed), "-b", str(regions_bed), "-wa"]
            with open(depth_roi_bed, "w") as f:
                result = subprocess.run(intersect_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=300)
            if result.returncode != 0:
                self.logger.warning(f"Failed to filter depth to ROI: {result.stderr}")
                return None

            # Combine and sort
            depth_combined_bed = self.temp_dir / "depth_multires.bed"
            sort_cmd = ["sort", "-k1,1", "-k2,2n", str(depth_roi_bed), str(depth_lowres_noroi_bed)]
            with open(depth_combined_bed, "w") as f:
                result = subprocess.run(sort_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=120)
            if result.returncode != 0:
                self.logger.warning(f"Failed to combine and sort: {result.stderr}")
                return None

            # Step 5: Merge adjacent regions with same depth value
            depth_merged_bed = self.temp_dir / "depth_multires_merged.bed"
            merge_script = Path(__file__).parent.parent / "merge_adjacent_bed.sh"

            # First gzip the combined bed
            with open(depth_combined_bed, "rb") as f_in:
                with gzip.open(str(depth_combined_bed) + ".gz", "wb") as f_out:
                    f_out.write(f_in.read())

            merge_cmd = [str(merge_script), str(depth_combined_bed) + ".gz"]
            with open(depth_merged_bed, "w") as f:
                result = subprocess.run(merge_cmd, stdout=f, stderr=subprocess.PIPE, text=True, timeout=120)
            if result.returncode != 0:
                self.logger.warning(f"Failed to merge adjacent regions: {result.stderr}")
                # Still return the unmerged file as fallback
                return depth_combined_bed

            self.logger.info(
                f"Created multi-resolution depth BED: window_size={window_size}, "
                f"output={depth_merged_bed.name}"
            )
            return depth_merged_bed

        except subprocess.TimeoutExpired:
            self.logger.error("Timeout creating multi-resolution depth BED")
            return None
        except Exception as e:
            self.logger.error(f"Error creating multi-resolution depth BED: {e}")
            return None

    def _filter_bed(self, bed_file: str, regions_bed: Path, prefix: str) -> Optional[str]:
        """
        Filter BED file to notable regions and encode as data URL.

        For depth BED files, creates a multi-resolution version with high-res inside ROIs
        and low-res outside to avoid confusing empty regions when zooming out.

        Args:
            bed_file: Path to input BED file
            regions_bed: BED file with regions to include
            prefix: Prefix for output filename

        Returns:
            BED data URL or None on failure
        """
        # Special handling for depth bed files - create multi-resolution version
        if prefix == "depth":
            genome_file = Path(__file__).parent.parent / "human.hg38.genome"
            if not genome_file.exists():
                self.logger.warning(f"Genome file not found: {genome_file}, using standard filtering")
            else:
                multires_bed = self._create_multires_depth_bed(
                    bed_file, regions_bed, str(genome_file), window_size=IGV_DEPTH_LOWRES_WINDOW
                )
                if multires_bed:
                    # Encode the multi-resolution BED
                    try:
                        data_url = self._file_to_base64_url(multires_bed, "application/gzip", compress=True)

                        actual_compressed_size = len(data_url)

                        if self.total_size + actual_compressed_size > IGV_MAX_EMBEDDED_SIZE:
                            self.logger.warning(f"Skipping multi-res depth BED - would exceed size limit")
                        else:
                            self.total_size += actual_compressed_size
                            return data_url
                    except Exception as e:
                        self.logger.error(f"Error encoding multi-resolution depth BED: {e}")

        # Standard filtering for non-depth BED files or fallback
        def bed_filter_cmd_builder(input_file, regions_bed, prefix):
            output_file = self.temp_dir / f"{prefix}_filtered.bed"
            cmd = [
                "bedtools",
                "intersect",
                "-a",
                input_file,
                "-b",
                str(regions_bed),
                "-wa",  # Write original A entry
            ]
            return cmd, output_file

        data_url, _ = self._filter_and_encode_genomic_file(
            bed_file, regions_bed, prefix, "bed", bed_filter_cmd_builder, needs_indexing=False
        )
        return data_url

    def _filter_bedgraph(self, bedgraph_file: str, regions_bed: Path, prefix: str) -> Optional[str]:
        """
        Filter BEDGRAPH file to notable regions and encode as data URL.

        CNV bedgraphs (prefix="cnv" or "parent_cnv") are NOT filtered - full genome data
        is included to show CNV context outside ROI regions. This doesn't affect the
        notable_regions_bed used for filtering other tracks, which only includes CNV
        breakpoints from the report.

        Args:
            bedgraph_file: Path to input BEDGRAPH file
            regions_bed: BED file with regions to include (unused for CNV tracks)
            prefix: Prefix for output filename

        Returns:
            BEDGRAPH data URL or None on failure
        """
        # CNV tracks: encode full file without filtering
        if prefix in ("cnv", "parent_cnv"):
            try:
                bedgraph_path = Path(bedgraph_file)

                # Read and decompress if needed
                if bedgraph_file.endswith(".gz"):
                    with gzip.open(bedgraph_path, "rb") as f:
                        data = f.read()
                else:
                    with open(bedgraph_path, "rb") as f:
                        data = f.read()

                # Compress and encode
                compressed_data = gzip.compress(data)
                b64_data = base64.b64encode(compressed_data).decode("ascii")

                # Check size based on actual compressed size
                actual_compressed_size = len(b64_data)
                if self.total_size + actual_compressed_size > IGV_MAX_EMBEDDED_SIZE:
                    self.logger.warning(f"Skipping {prefix} bedgraph - would exceed size limit")
                    return None

                self.total_size += actual_compressed_size
                return f"data:application/gzip;base64,{b64_data}"

            except Exception as e:
                self.logger.error(f"Error encoding full bedgraph {prefix}: {e}")
                return None

        # Non-CNV tracks: filter to notable regions
        def bedgraph_filter_cmd_builder(input_file, regions_bed, prefix):
            output_file = self.temp_dir / f"{prefix}_filtered.bedgraph"
            cmd = ["bedtools", "intersect", "-a", input_file, "-b", str(regions_bed), "-wa"]
            return cmd, output_file

        data_url, _ = self._filter_and_encode_genomic_file(
            bedgraph_file, regions_bed, prefix, "bedgraph", bedgraph_filter_cmd_builder, needs_indexing=False
        )
        return data_url

    def _encode_full_bed(self, bed_file: str, prefix: str) -> Optional[str]:
        """
        Encode full BED file (no filtering) as data URL with gzip compression.

        Args:
            bed_file: Path to BED file (can be gzipped)
            prefix: Prefix for logging

        Returns:
            BED data URL or None on failure
        """
        try:
            bed_path = Path(bed_file)

            # Read and decompress if needed
            if bed_file.endswith(".gz"):
                with gzip.open(bed_path, "rb") as f:
                    data = f.read()
            else:
                with open(bed_path, "rb") as f:
                    data = f.read()

            # Compress with standard gzip and encode
            compressed_data = gzip.compress(data)
            b64_data = base64.b64encode(compressed_data).decode("ascii")

            # Check size based on actual compressed+encoded size
            actual_compressed_size = len(b64_data)
            if self.total_size + actual_compressed_size > IGV_MAX_EMBEDDED_SIZE:
                self.logger.warning(f"Skipping {prefix} BED - would exceed size limit")
                return None

            self.total_size += actual_compressed_size

            return f"data:application/gzip;base64,{b64_data}"

        except Exception as e:
            self.logger.error(f"Error encoding full BED {prefix}: {e}")
            return None

    def _file_to_base64_url(self, file_path: Path, mime_type: str, compress: bool = True) -> str:
        """
        Convert file to base64-encoded data URL with gzip compression.

        Args:
            file_path: Path to file
            mime_type: MIME type for data URL
            compress: Whether to gzip compress the data (default: True, required for igv.js)

        Returns:
            Base64-encoded data URL
        """
        with open(file_path, "rb") as f:
            data = f.read()

        # igv.js requires standard gzip compression for data URLs, not bgzip
        if compress:
            data = gzip.compress(data)

        b64_data = base64.b64encode(data).decode("ascii")
        return f"data:{mime_type};base64,{b64_data}"

    def cleanup(self):
        """Clean up temporary files."""
        try:
            if self.temp_dir.exists():
                shutil.rmtree(self.temp_dir)
        except Exception as e:
            self.logger.warning(f"Failed to clean up IGV temp directory: {e}")
