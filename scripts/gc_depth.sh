#!/usr/bin/env bash
# gc_depth.sh — per-sample глубина по GC-бинам.
# Вызывается из metrics.smk (rule gc_depth) для ОДНОГО образца; параллелится
# Snakemake'ом по --cores. Раньше был blackbox-циклом по всем BAM.
#
# ВАЖНО: mosdepth запускается по 3-колоночному windows BED (windows_${WIN}.bed),
# а не по gcbin-BED — при 4-й колонке mosdepth меняет формат regions-вывода.
# Логика агрегации 1-в-1 из старого gc_depth.sh.
# Оконный BED и GC-бины готовит gc_depth_windows.sh (rule gc_depth_windows).
# Сводную таблицу и график собирает gc_depth_plot.py (rule gc_depth_summary).
#
# Usage: gc_depth.sh <bam> <sample> <gcbin_bed> <outdir> <threads> <win_bp>
set -euo pipefail

BAM=${1:?Usage: gc_depth.sh <bam> <sample> <gcbin_bed> <outdir> <threads> <win_bp>}
SAMPLE=${2:?Usage: gc_depth.sh <bam> <sample> <gcbin_bed> <outdir> <threads> <win_bp>}
GCBINS=${3:?Usage: gc_depth.sh <bam> <sample> <gcbin_bed> <outdir> <threads> <win_bp>}
OUT=${4:?Usage: gc_depth.sh <bam> <sample> <gcbin_bed> <outdir> <threads> <win_bp>}
THREADS=${5:-4}
WIN=${6:-10000}

WINDOWS="$OUT/windows_${WIN}.bed"
[[ -f "$WINDOWS" ]] || { echo "ERROR: $WINDOWS not found (run gc_depth_windows.sh first)"; exit 1; }

mkdir -p "$OUT"
prefix="$OUT/${SAMPLE}"
TSV="$OUT/${SAMPLE}_gcdepth.tsv"

mosdepth --no-per-base --by "$WINDOWS" --thresholds 1 -t "$THREADS" "$prefix" "$BAM"

paste \
  <(zcat "${prefix}.regions.bed.gz") \
  <(zcat "${prefix}.thresholds.bed.gz" | awk 'NR>1 {print $5}') \
  | awk -v OFS="\t" -v win="$WIN" '{
      depth   = $4
      breadth = $5 / win
      print $1, $2, $3, depth, breadth
    }' > "$OUT/${SAMPLE}_cov.bed"

# Агрегация по GC-бинам (4-я колонка GCBINS = "40-50")
paste "$GCBINS" <(awk '{print $4"\t"$5}' "$OUT/${SAMPLE}_cov.bed") | \
  awk -v OFS="\t" '{print $4, $5, $6}' | \
  awk -v OFS="\t" '{
    bin=$1; d[bin]+=$2; b[bin]+=$3; n[bin]++
  } END {
    for (k in n) printf "%s\t%d\t%.3f\t%.4f\n", k, n[k], d[k]/n[k], b[k]/n[k]
  }' | sort | awk -v s="$SAMPLE" -v OFS="\t" \
    '{print s, $1, $2, $3, $4}' > "$TSV"

rm -f "$OUT/${SAMPLE}_cov.bed" "${prefix}.regions.bed.gz"* "${prefix}.thresholds.bed.gz"* "${prefix}.mosdepth."*

echo "DONE: $TSV"