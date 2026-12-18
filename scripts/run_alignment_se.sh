#!/bin/bash
# Standard bwa-mem2 alignment for QC metrics (SE), called per-sample by
# align.smk (rule alignment). Fused pipe, no intermediate BAM on disk:
# bwa-mem2 mem -> coord sort -> markdup (dedup + index in one pass).
# No fixmate here - SE reads have no mate to fix.
#
# Usage: run_alignment_se.sh <reference> <r1.fq.gz> <output.bam> <sample> <threads> [markdup_stats.txt] [optical_distance] [sort_threads] [sort_mem]
#   markdup_stats.txt - статистика samtools markdup (-f); пусто = не писать.
#   optical_distance  - samtools markdup -d (0 = не выделять оптические).
#   sort_threads/sort_mem - samtools sort -@/-m; sort резервирует их произведение
#     сразу целиком, поэтому оба берутся из config (align_sort), а не хардкодятся.
set -euo pipefail

REFERENCE="$1"
R1="$2"
OUTPUT_BAM="$3"
SAMPLE="$4"
THREADS="$5"
MARKDUP_STATS="${6:-}"
OPTICAL_DISTANCE="${7:-0}"
SORT_THREADS="${8:-4}"
SORT_MEM="${9:-2048M}"

MARKDUP_ARGS=()
if [[ -n "$MARKDUP_STATS" ]]; then
    MARKDUP_ARGS+=(-f "$MARKDUP_STATS")
fi
if [[ "$OPTICAL_DISTANCE" -gt 0 ]]; then
    MARKDUP_ARGS+=(-d "$OPTICAL_DISTANCE")
fi

TMP_PREFIX="$(dirname "$OUTPUT_BAM")/${SAMPLE}.tmpsort"
RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA"

bwa-mem2 mem -M -t "$THREADS" -R "$RG" "$REFERENCE" "$R1" \
    | samtools sort -u -@ "$SORT_THREADS" -m "$SORT_MEM" -T "$TMP_PREFIX" - \
    | samtools markdup -@ 4 ${MARKDUP_ARGS[@]+"${MARKDUP_ARGS[@]}"} --write-index - "${OUTPUT_BAM}##idx##${OUTPUT_BAM}.bai"
