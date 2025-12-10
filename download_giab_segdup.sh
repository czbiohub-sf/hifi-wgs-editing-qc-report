#!/bin/bash
# Download and prepare GIAB GRCh38 segmental duplications for IGV

set -e

OUTPUT_DIR="reference_data"
OUTPUT_FILE="$OUTPUT_DIR/GRCh38_segdups.bed.gz"

mkdir -p "$OUTPUT_DIR"

echo "Downloading GIAB GRCh38 segmental duplications..."
curl -o "$OUTPUT_FILE" \
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz"

echo "Creating tabix index..."
tabix -p bed "$OUTPUT_FILE"

echo ""
echo "Done! File ready at: $OUTPUT_FILE"
echo ""
echo "To use this file, update config.py:"
echo "IGV_GIAB_SEGDUP_FILE = \"$(realpath $OUTPUT_FILE)\""
