#!/bin/bash

# Script to merge adjacent BED regions with identical values
# Usage: ./merge_adjacent_bed.sh input.bed.gz > output.bed

set -euo pipefail

if [ $# -lt 1 ]; then
    echo "Usage: $0 <input.bed.gz>" >&2
    exit 1
fi

input_file="$1"

# Check if input file exists
if [ ! -f "$input_file" ]; then
    echo "Error: Input file '$input_file' not found" >&2
    exit 1
fi

# Process the BED file
zcat "$input_file" | awk '
BEGIN {
    OFS = "\t"
    prev_chrom = ""
    prev_start = 0
    prev_end = 0
    prev_value = ""
}
{
    chrom = $1
    start = $2
    end = $3
    value = $4

    # First line or new chromosome/value
    if (NR == 1) {
        prev_chrom = chrom
        prev_start = start
        prev_end = end
        prev_value = value
        next
    }

    # Check if we can merge: same chromosome, adjacent/overlapping regions, same value
    if (chrom == prev_chrom && value == prev_value && (start - prev_end <= 1)) {
        # Merge by extending the end position
        prev_end = end
    } else {
        # Print the previous merged region
        print prev_chrom, prev_start, prev_end, prev_value

        # Start a new region
        prev_chrom = chrom
        prev_start = start
        prev_end = end
        prev_value = value
    }
}
END {
    # Print the last region
    if (NR > 0) {
        print prev_chrom, prev_start, prev_end, prev_value
    }
}
'
