#!/usr/bin/env bash
# gc_depth_windows.sh — подготовка окон и GC-бинов для gc-depth анализа.
# Вызывается из metrics.smk (rule gc_depth_windows) ОДИН раз на ран;
# Snakemake кэширует выход по sentinel-файлу (windows_gcbin.bed).
#
# Шаги (бывшие 1-3 из старого gc_depth.sh):
#   1. windows BED по {win} bp из .fai референса (только main chr)
#   2. GC% каждого окна (bedtools nuc)
#   3. разбиение окон на 10%-GC бины -> windows_gcbin.bed
#
# Usage: gc_depth_windows.sh <ref> <outdir> <win_bp> [chrom_regex]
# chrom_regex - какие контиги из .fai брать в окна (по умолчанию основные
# человеческие хромосомы). Для не-человеческих референсов (см. genomes.*.chrom_regex
# в config.yaml, напр. lambda: "^NC_001416\.1$") передавай свой.
set -euo pipefail

REF=${1:?Usage: gc_depth_windows.sh <ref> <outdir> <win_bp> [chrom_regex]}
OUT=${2:?Usage: gc_depth_windows.sh <ref> <outdir> <win_bp> [chrom_regex]}
WIN=${3:-10000}
CHROM_REGEX=${4:-'^chr([0-9]+|X|Y)$'}

mkdir -p "$OUT"

# ===== 1. WINDOWS BED =====
WINDOWS="$OUT/windows_${WIN}.bed"
if [[ ! -f "$WINDOWS" ]]; then
  echo "Creating ${WIN} bp windows (chrom_regex=${CHROM_REGEX})..."
  awk -v OFS="\t" -v re="$CHROM_REGEX" '$1 ~ re {print $1, $2}' "${REF}.fai" > "$OUT/chrom.sizes"
  bedtools makewindows -g "$OUT/chrom.sizes" -w "$WIN" > "$WINDOWS"
fi

# ===== 2. GC PER WINDOW =====
GCBED="$OUT/windows_gc.bed"
if [[ ! -f "$GCBED" ]]; then
  echo "Computing GC% per window..."
  bedtools nuc -fi "$REF" -bed "$WINDOWS" | awk -v OFS="\t" 'NR>1 {print $1,$2,$3,$5}' > "$GCBED"
fi

# ===== 3. ASSIGN WINDOWS TO GC BINS =====
GCBINS="$OUT/windows_gcbin.bed"
awk -v OFS="\t" '{
  gc = $4 * 100
  bin = int(gc/10) * 10
  if (bin >= 100) bin = 90
  printf "%s\t%s\t%s\t%d-%d\n", $1, $2, $3, bin, bin+10
}' "$GCBED" > "$GCBINS"

echo "DONE: $GCBINS"