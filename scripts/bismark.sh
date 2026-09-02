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

cd "$OUT_DIR" && bismark2report
