#!/bin/bash
# Download and prepare GIAB GRCh38 reference stratification files:
#   1. GRCh38_segdups.bed.gz                    - segmental duplications (for IGV track)
#   2. GRCh38_alllowmapandsegdupregions.bed.gz  - low-mappability + segdup union (for difficult-mapping annotation)
#   3. GRCh38_satellites.bed.gz                 - GIAB satellite repeats (CNVpytor plot outlier hiding)
#   4. UCSC_hg38_gap.bed.gz                     - UCSC assembly gaps (CNVpytor plot outlier hiding)
#   5. UCSC_hg38_rmsk.merged.bed.gz             - UCSC RepeatMasker, merged (CNVpytor plot outlier hiding)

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

# Sort and merge overlapping BED3 intervals read from stdin; gzip to $1.
merge_bed_gz() {
    sort -k1,1 -k2,2n | awk -v OFS='\t' '
        $1 == c && $2 <= e { if ($3 > e) e = $3; next }
        { if (c != "") print c, s, e; c = $1; s = $2; e = $3 }
        END { if (c != "") print c, s, e }' | gzip -c > "$1"
}

SAT_FILE="$OUTPUT_DIR/GRCh38_satellites.bed.gz"
GAP_FILE="$OUTPUT_DIR/UCSC_hg38_gap.bed.gz"
RMSK_FILE="$OUTPUT_DIR/UCSC_hg38_rmsk.merged.bed.gz"

echo ""
echo "Downloading GIAB GRCh38 satellite repeats (CNVpytor plot outlier hiding)..."
curl -o "$SAT_FILE" \
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/LowComplexity/GRCh38_satellites_slop5.bed.gz"
echo "Done! File ready at: $SAT_FILE"

echo ""
echo "Downloading UCSC hg38 assembly gaps (CNVpytor plot outlier hiding)..."
curl -s "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz" \
    | gunzip -c | awk -v OFS='\t' '{ print $2, $3, $4 }' | merge_bed_gz "$GAP_FILE"
echo "Done! File ready at: $GAP_FILE"

echo ""
echo "Downloading UCSC hg38 RepeatMasker (CNVpytor plot outlier hiding)..."
curl -s "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz" \
    | gunzip -c | awk -v OFS='\t' '{ print $6, $7, $8 }' | merge_bed_gz "$RMSK_FILE"
echo "Done! File ready at: $RMSK_FILE"
