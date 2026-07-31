#!/bin/bash
# Standard bwa-mem2 alignment for QC metrics (PE), called per-sample by
# align.smk (rule alignment). Fused pipe, no intermediate BAM on disk:
# bwa-mem2 mem -> fixmate -> coord sort -> markdup (dedup + index in one pass).
#
# Usage: run_alignment_4run_names.sh <reference> <r1.fq.gz> <r2.fq.gz> <output.bam> <sample> <threads>
set -euo pipefail

REFERENCE="$1"
R1="$2"
R2="$3"
OUTPUT_BAM="$4"
SAMPLE="$5"
THREADS="$6"

TMP_PREFIX="$(dirname "$OUTPUT_BAM")/${SAMPLE}.tmpsort"
RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA"

bwa-mem2 mem -M -t "$THREADS" -R "$RG" "$REFERENCE" "$R1" "$R2" \
    | samtools fixmate -m -u -@ 2 - - \
    | samtools sort -u -@ 4 -m 4G -T "$TMP_PREFIX" - \
    | samtools markdup -@ 4 --write-index - "${OUTPUT_BAM}##idx##${OUTPUT_BAM}.bai"
