#!/usr/bin/env bash
# regions.sh — per-sample покрытие по GIAB-стратификациям.
# Вызывается из metrics.smk (rule regions) для ОДНОГО образца; параллелится
# Snakemake'ом по --cores. Раньше был blackbox-циклом по всем BAM.
#
# Для каждого BED считает mean depth и breadth >=1x (mosdepth), пишет
# per-sample tsv. Сводную таблицу и хитмап собирает regions_plot.py
# (отдельное правило regions_summary).
#
# Env vars:
#   REGIONS_BEDS  — comma-separated список BED-файлов
#   REGIONS_ORDER — comma-separated короткие имена страт (для графика)
# Usage: regions.sh <bam> <sample> <beddir> <outdir> <threads>
set -euo pipefail

BAM=${1:?Usage: regions.sh <bam> <sample> <beddir> <outdir> <threads>}
SAMPLE=${2:?Usage: regions.sh <bam> <sample> <beddir> <outdir> <threads>}
BEDDIR=${3:?Usage: regions.sh <bam> <sample> <beddir> <outdir> <threads>}
OUT=${4:?Usage: regions.sh <bam> <sample> <beddir> <outdir> <threads>}
THREADS=${5:-4}

IFS=',' read -ra BEDS <<< "${REGIONS_BEDS:?REGIONS_BEDS env var required}"

mkdir -p "$OUT/mosdepth_tmp"
TSV="$OUT/${SAMPLE}_regions.tsv"
echo -e "sample\tstratification\tmean_depth\tbreadth_ge1" > "$TSV"

for bed in "${BEDS[@]}"; do
  name=${bed%.bed.gz}
  prefix="$OUT/mosdepth_tmp/${SAMPLE}_${name}"
  mosdepth --no-per-base --by "$BEDDIR/$bed" --thresholds 1 -t "$THREADS" "$prefix" "$BAM"
  mean=$(zcat "${prefix}.regions.bed.gz" | awk '{s+=$4*($3-$2); l+=$3-$2} END{if(l>0) printf "%.2f", s/l; else print "NA"}')
  breadth=$(zcat "${prefix}.thresholds.bed.gz" | awk 'NR>1 {covered+=$5; len+=$3-$2} END{if(len>0) printf "%.4f", covered/len; else print "NA"}')
  echo -e "${SAMPLE}\t${name}\t${mean}\t${breadth}" >> "$TSV"
  rm -f "${prefix}.regions.bed.gz"* "${prefix}.thresholds.bed.gz"* "${prefix}.mosdepth."*
done

rmdir "$OUT/mosdepth_tmp" 2>/dev/null || true
echo "DONE: $TSV"