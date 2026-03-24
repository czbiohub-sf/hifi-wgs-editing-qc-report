#!/bin/bash
# Download and prepare GIAB GRCh38 reference stratification files:
#   1. GRCh38_segdups.bed.gz                    - segmental duplications (for IGV track)
#   2. GRCh38_alllowmapandsegdupregions.bed.gz  - low-mappability + segdup union (for difficult-mapping annotation)

set -e

OUTPUT_DIR="reference_data"
SEGDUP_FILE="$OUTPUT_DIR/GRCh38_segdups.bed.gz"
LOWMAP_FILE="$OUTPUT_DIR/GRCh38_alllowmapandsegdupregions.bed.gz"

mkdir -p "$OUTPUT_DIR"

echo "Downloading GIAB GRCh38 segmental duplications (IGV track)..."
curl -o "$SEGDUP_FILE" \
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/SegmentalDuplications/GRCh38_segdups.bed.gz"
echo "Creating tabix index..."
tabix -p bed "$SEGDUP_FILE"
echo "Done! File ready at: $SEGDUP_FILE"

echo ""
echo "Downloading GIAB GRCh38 low-mappability + segdup union (difficult-mapping annotation)..."
curl -o "$LOWMAP_FILE" \
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/Union/GRCh38_alllowmapandsegdupregions.bed.gz"
echo "Creating tabix index..."
tabix -p bed "$LOWMAP_FILE"
echo "Done! File ready at: $LOWMAP_FILE"
