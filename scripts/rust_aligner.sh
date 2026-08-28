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

bwa-mem4 mem -M -t "$THREADS" -R "$RG" "$REFERENCE" "$R1" "$R2" \
    | bamsormadup threads=$THREADS SO=coordinate \
        outputformat=bam indexfilename="${OUTPUT_BAM}.bai" \
        > "${OUTPUT_BAM}"
