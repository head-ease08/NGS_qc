#!/bin/bash
set -euo pipefail

export PATH="/media/genomed/DATA_15Tb/pixi_project/.pixi/envs/default/bin:$PATH"

REFERENCE="$1"
R1="$2"
R2="$3"
OUT_DIR="$4/$5"
SAMPLE="$5"
THREADS="$6"

# Локальный tempdir для bismark-merge (на сетевом диске --parallel падает).
BISMARK_TMP="/media/genomed/DATA_15Tb/tmp_bismark/bismark_${SAMPLE}"
mkdir -p "$BISMARK_TMP"

mkdir -p "$OUT_DIR"

# --parallel 1: один чанк, merge не нужен (merge на сетевом диске падает с os error 2).
# -p передаёт потоки в сам bowtie2 (многопоточность сохраняется).
bismark --genome "$REFERENCE" -1 "$R1" -2 "$R2" -o "$OUT_DIR" \
    --parallel 1 -p "$THREADS" --temp_dir "$BISMARK_TMP"

ALIGNED_BAM="$(ls "$OUT_DIR"/*_bismark_bt2_pe.bam 2>/dev/null | head -1 || true)"

if [ -z "$ALIGNED_BAM" ] || [ ! -e "$ALIGNED_BAM" ]; then
    echo "ERROR: bismark did not produce a BAM in $OUT_DIR" >&2
    exit 1
fi

deduplicate_bismark --bam "$ALIGNED_BAM" -o "${SAMPLE}_dedup" -p \
    --output_dir "$OUT_DIR"

DEDUP_BAM="$(ls "$OUT_DIR"/${SAMPLE}_dedup*.bam 2>/dev/null | head -1 || true)"
if [ -z "$DEDUP_BAM" ] || [ ! -e "$DEDUP_BAM" ]; then
    echo "ERROR: deduplicate_bismark did not produce a BAM in $OUT_DIR" >&2
    exit 1
fi

bismark_methylation_extractor --gzip --bedGraph --cytosine_report \
    --genome_folder "$REFERENCE" "$DEDUP_BAM" -o "$OUT_DIR" \
    --parallel 1

# bismark2report: запускаем из OUT_DIR, чтобы он сам нашёл отчёты по glob.
# --output задаёт имя HTML, ожидаемое правилом bismark_align.
( cd "$OUT_DIR" && bismark2report --output "bismark_summary_report.html" )

HTML="$OUT_DIR/bismark_summary_report.html"
if [ ! -f "$HTML" ]; then
    echo "ERROR: bismark2report did not produce $HTML" >&2
    echo "  Files in $OUT_DIR:" >&2
    ls -la "$OUT_DIR" >&2
    exit 1
fi

# Подчищаем temp
rm -rf "$BISMARK_TMP"
