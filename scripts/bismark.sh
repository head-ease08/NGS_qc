#!/bin/bash
set -euo pipefail

export PATH="/media/genomed/DATA_15Tb/pixi_project/.pixi/envs/default/bin:$PATH"

REFERENCE="$1"
R1="$2"
R2="$3"
OUT_DIR="$4/$5"
SAMPLE="$5"
THREADS="$6"


mkdir -p "$OUT_DIR"

bismark --genome "$REFERENCE" -1 "$R1" -2 "$R2" -o "$OUT_DIR" --parallel "$THREADS"

ALIGNED_BAM="$(ls "$OUT_DIR"/*_bismark_bt2_pe.bam 2>/dev/null | head -1)"

if [ -z "$ALIGNED_BAM" ] || [ ! -e "$ALIGNED_BAM" ]; then
    echo "ERROR: bismark did not produce a BAM in $OUT_DIR" >&2
    exit 1
fi

deduplicate_bismark --bam "$ALIGNED_BAM" -o "${SAMPLE}_dedup" -p \
    --output_dir "$OUT_DIR"

DEDUP_BAM="$(ls "$OUT_DIR"/${SAMPLE}_dedup*.bam 2>/dev/null | head -1)"
if [ -z "$DEDUP_BAM" ] || [ ! -e "$DEDUP_BAM" ]; then
    echo "ERROR: deduplicate_bismark did not produce a BAM in $OUT_DIR" >&2
    exit 1
fi

bismark_methylation_extractor --gzip --bedGraph --cytosine_report \
    --genome_folder "$REFERENCE" "$DEDUP_BAM" -o "$OUT_DIR" \
    --parallel "$THREADS"

# bismark2report: передаём отчёты явно, чтобы он не молча пропускал HTML
ALIGN_REPORT="$(ls "$OUT_DIR"/*_PE_report.txt 2>/dev/null | head -1)"
DEDUP_REPORT="$(ls "$OUT_DIR"/*_deduplication_report.txt 2>/dev/null | head -1)"
SPLITTING_REPORT="$(ls "$OUT_DIR"/*_splitting_report.txt 2>/dev/null | head -1)"
MBIAS_REPORT="$(ls "$OUT_DIR"/*_M-bias.txt 2>/dev/null | head -1)"

B2R_ARGS=(--dir "$OUT_DIR")
[ -n "$ALIGN_REPORT" ]    && B2R_ARGS+=(--alignment_report "$ALIGN_REPORT")
[ -n "$DEDUP_REPORT" ]    && B2R_ARGS+=(--dedup_report "$DEDUP_REPORT")
[ -n "$SPLITTING_REPORT" ] && B2R_ARGS+=(--splitting_report "$SPLITTING_REPORT")
[ -n "$MBIAS_REPORT" ]    && B2R_ARGS+=(--mbias_report "$MBIAS_REPORT")

bismark2report "${B2R_ARGS[@]}"

HTML="$OUT_DIR/bismark_summary_report.html"
if [ ! -f "$HTML" ]; then
    echo "ERROR: bismark2report did not produce $HTML" >&2
    echo "  Files in $OUT_DIR:" >&2
    ls -la "$OUT_DIR" >&2
    exit 1
fi
