#!/bin/bash
# insert_size_2.sh — per-sample Picard CollectInsertSizeMetrics.
# Вызывается из metrics.smk (rule insert_size) для ОДНОГО образца;
# параллелится Snakemake'ом по --cores.
#
# Раньше был blackbox-циклом по всем BAM с ДВОЙНЫМ чтением каждого файла
# (Picard + samtools view ради TLEN для самодельного PNG). Samtools-проход
# удалён: гистограмма уже есть в Picard-выходе (*_insert_metrics.txt) —
# её читают insert_size_summary.py и bulk_insert_size_plot.py.
# Per-sample PNG больше не строится: Picard пишет PDF-гистограмму,
# а сводный график всех образцов делает bulk_insert_size_plot.py.
#
# Usage: insert_size_2.sh <bam> <sample> <outdir> <picard_jar>
set -euo pipefail

BAM="${1:?Usage: insert_size_2.sh <bam> <sample> <outdir> <picard_jar>}"
SAMPLE="${2:?Usage: insert_size_2.sh <bam> <sample> <outdir> <picard_jar>}"
OUT_DIR="${3:?Usage: insert_size_2.sh <bam> <sample> <outdir> <picard_jar>}"
PICARD="${4:?Usage: insert_size_2.sh <bam> <sample> <outdir> <picard_jar>}"

mkdir -p "${OUT_DIR}"

java -jar "${PICARD}" CollectInsertSizeMetrics \
     I="${BAM}" \
     O="${OUT_DIR}/${SAMPLE}_insert_metrics.txt" \
     H="${OUT_DIR}/${SAMPLE}_insert_size_histogram.pdf" \
     M=0.5 \
     2> "${OUT_DIR}/${SAMPLE}_picard.log"

echo "Done: ${OUT_DIR}/${SAMPLE}_insert_metrics.txt"