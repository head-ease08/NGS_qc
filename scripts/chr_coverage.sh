#!/usr/bin/env bash
# Usage: chr_coverage.sh <bam_dir> <output_tsv>
BAM_DIR=${1:?Usage: chr_coverage.sh <bam_dir> <output_tsv>}
OUTPUT=${2:?Usage: chr_coverage.sh <bam_dir> <output_tsv>}

# samtools coverage columns: rname startpos endpos numreads covbases coverage meandepth meanbaseq meanmapq
# Keep only main chromosomes: chr1-22, chrX, chrY, chrM

echo -e "Sample\tChr\tNum_reads\tCov_bases\tCoverage_%\tMean_depth" > "$OUTPUT"

for bam in "${BAM_DIR}"/*.bam; do
    sample=$(basename "$bam" .bam)
    samtools coverage "$bam" | awk -v s="$sample" '
        /^#/ { next }
        $1 ~ /^chr([0-9]{1,2}|X|Y|M)$/ {
            printf "%s\t%s\t%s\t%s\t%.4f\t%.4f\n", s, $1, $4, $5, $6, $7
        }
    ' >> "$OUTPUT"
done
