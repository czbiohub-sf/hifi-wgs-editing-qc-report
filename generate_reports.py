#!/usr/bin/env python3
"""
WGS QC Report Generation System

Generates HTML reports for WGS CRISPR editing QC pipeline results.
Supports multiple samples and flexible path rewriting.
"""

import argparse
import logging
import sys

from wgs_qc_report import ReportGenerator, __version__


def main():
    """Main entry point for report generation."""
    parser = argparse.ArgumentParser(
        description="Generate WGS CRISPR Edit QC HTML reports",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("pipeline_dir", help="Directory containing inputs.json and outputs.json")
    parser.add_argument(
        "-o",
        "--output",
        default="reports",
        help="Output directory for reports (default: reports)",
    )
    parser.add_argument("--rewrite-base-path", help="Rewrite absolute paths with this base path")
    parser.add_argument(
        "--force-regenerate-plots",
        action="store_true",
        help="Force regeneration of depth plots even if they exist",
    )
    parser.add_argument(
        "--sample-indexes",
        type=int,
        nargs="+",
        help="Generate reports only for specified sample indexes (0-based, space-separated)",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable verbose logging")
    parser.add_argument(
        "--version",
        action="version",
        version=f"wgs-qc-report {__version__}",
    )

    args = parser.parse_args()

    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    try:
        generator = ReportGenerator(
            pipeline_dir=args.pipeline_dir,
            output_dir=args.output,
            base_path_rewrite=args.rewrite_base_path,
            force_regenerate_plots=args.force_regenerate_plots,
            version=__version__,
        )

        reports = generator.generate_sample_reports(sample_indexes=args.sample_indexes)

        print(f"Generated {len(reports)} reports")
        for report in reports:
            print(f"  - {report}")

    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        if args.verbose:
            import traceback

            traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
