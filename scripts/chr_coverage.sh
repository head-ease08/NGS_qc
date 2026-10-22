#!/usr/bin/env bash
# Usage: chr_coverage.sh <bam_dir> <output_tsv> [chrom_regex]
BAM_DIR=${1:?Usage: chr_coverage.sh <bam_dir> <output_tsv> [chrom_regex]}
OUTPUT=${2:?Usage: chr_coverage.sh <bam_dir> <output_tsv> [chrom_regex]}
# По умолчанию - основные человеческие хромосомы chr1-22, chrX, chrY, chrM.
# Для не-человеческих референсов (см. genomes.*.chrom_regex в config.yaml,
# напр. lambda: "^NC_001416\.1$") передавай свой regex 3-м аргументом.
CHROM_REGEX=${3:-'^chr([0-9]{1,2}|X|Y|M)$'}

# samtools coverage columns: rname startpos endpos numreads covbases coverage meandepth meanbaseq meanmapq

echo -e "Sample\tChr\tNum_reads\tCov_bases\tCoverage_%\tMean_depth" > "$OUTPUT"

for bam in "${BAM_DIR}"/*.bam; do
    sample=$(basename "$bam" .bam)
    samtools coverage "$bam" | awk -v s="$sample" -v re="$CHROM_REGEX" '
        /^#/ { next }
        $1 ~ re {
            printf "%s\t%s\t%s\t%s\t%.4f\t%.4f\n", s, $1, $4, $5, $6, $7
        }
    ' >> "$OUTPUT"
done
