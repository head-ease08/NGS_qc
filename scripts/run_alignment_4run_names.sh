#!/bin/bash
# Standard bwa-mem2 alignment for QC metrics (PE), called per-sample by
# align.smk (rule alignment). Fused pipe, no intermediate BAM on disk:
# bwa-mem2 mem -> fixmate -> coord sort -> markdup (dedup + index in one pass).
#
# Usage: run_alignment_4run_names.sh <reference> <r1.fq.gz> <r2.fq.gz> <output.bam> <sample> <threads> [markdup_stats.txt] [optical_distance] [sort_threads] [sort_mem]
#   markdup_stats.txt - статистика samtools markdup (-f); пусто = не писать.
#   optical_distance  - samtools markdup -d (0 = не выделять оптические).
#   sort_threads/sort_mem - samtools sort -@/-m; sort резервирует их произведение
#     сразу целиком, поэтому оба берутся из config (align_sort), а не хардкодятся.
set -euo pipefail

REFERENCE="$1"
R1="$2"
R2="$3"
OUTPUT_BAM="$4"
SAMPLE="$5"
THREADS="$6"
MARKDUP_STATS="${7:-}"
OPTICAL_DISTANCE="${8:-0}"
SORT_THREADS="${9:-4}"
SORT_MEM="${10:-2048M}"

MARKDUP_ARGS=()
if [[ -n "$MARKDUP_STATS" ]]; then
    MARKDUP_ARGS+=(-f "$MARKDUP_STATS")
fi
if [[ "$OPTICAL_DISTANCE" -gt 0 ]]; then
    MARKDUP_ARGS+=(-d "$OPTICAL_DISTANCE")
fi

TMP_PREFIX="$(dirname "$OUTPUT_BAM")/${SAMPLE}.tmpsort"
RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA"

bwa-mem2 mem -M -t "$THREADS" -R "$RG" "$REFERENCE" "$R1" "$R2" \
    | samtools fixmate -m -u -@ 2 - - \
    | samtools sort -u -@ "$SORT_THREADS" -m "$SORT_MEM" -T "$TMP_PREFIX" - \
    | samtools markdup -@ 4 ${MARKDUP_ARGS[@]+"${MARKDUP_ARGS[@]}"} --write-index - "${OUTPUT_BAM}##idx##${OUTPUT_BAM}.bai"
