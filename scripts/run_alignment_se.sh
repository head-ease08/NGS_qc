#!/bin/bash
# Standard bwa-mem2 alignment for QC metrics (SE), called per-sample by
# align.smk (rule alignment). Fused pipe, no intermediate BAM on disk:
# bwa-mem2 mem -> coord sort -> markdup (dedup + index in one pass).
# No fixmate here - SE reads have no mate to fix.
#
# Usage: run_alignment_se.sh <reference> <r1.fq.gz> <output.bam> <sample> <threads>
set -euo pipefail

REFERENCE="$1"
R1="$2"
OUTPUT_BAM="$3"
SAMPLE="$4"
THREADS="$5"

TMP_PREFIX="$(dirname "$OUTPUT_BAM")/${SAMPLE}.tmpsort"
RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA"

bwa-mem2 mem -M -t "$THREADS" -R "$RG" "$REFERENCE" "$R1" \
    | samtools sort -u -@ 4 -m 4G -T "$TMP_PREFIX" - \
    | samtools markdup -@ 4 --write-index - "${OUTPUT_BAM}##idx##${OUTPUT_BAM}.bai"
