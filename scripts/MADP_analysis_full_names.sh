#!/bin/bash
# MADP_analysis_full_names.sh — per-sample расчёт MAPD/MADP по 50kb-бинам.
# Вызывается из metrics.smk (rule madp) для ОДНОГО образца; параллелится
# Snakemake'ом по --cores. Раньше был blackbox-циклом по всем BAM.
#
# Шаги: bedtools coverage по бинам -> среднее -> log2-ratio -> MAPD/MADP.
# Сводную таблицу собирает отдельное правило (madp_summary) из per-sample tsv.
#
# Usage: MADP_analysis_full_names.sh <bam> <sample> <bed> <outdir>
set -euo pipefail

BAM="${1:?Usage: MADP_analysis_full_names.sh <bam> <sample> <bed> <outdir>}"
SAMPLE="${2:?Usage: MADP_analysis_full_names.sh <bam> <sample> <bed> <outdir>}"
BED="${3:?Usage: MADP_analysis_full_names.sh <bam> <sample> <bed> <outdir>}"
OUT_DIR="${4:?Usage: MADP_analysis_full_names.sh <bam> <sample> <bed> <outdir>}"

mkdir -p "${OUT_DIR}"

COUNTS_BED="${OUT_DIR}/${SAMPLE}_counts_50kb.bed"
LOG2R_BED="${OUT_DIR}/${SAMPLE}_log2r.bed"
TSV="${OUT_DIR}/${SAMPLE}_madp.tsv"

# 1. bedtools coverage по 50kb бинам (потоковый -sorted, ~20 MB RAM вместо 300+ GB)
GENOME_TXT="${OUT_DIR}/${SAMPLE}_genome.txt"
SORTED_BED="${OUT_DIR}/${SAMPLE}_bins.sorted.bed"
samtools view -H "${BAM}" | awk -F'\t' '$1=="@SQ"{sub(/^SN:/,"",$2); sub(/^LN:/,"",$3); print $2"\t"$3}' > "${GENOME_TXT}"
awk -F'\t' 'NR==FNR{seen[$1]=1; next} !($1 in seen){seen[$1]=1; print $1"\t999999999"}' "${GENOME_TXT}" "${BED}" >> "${GENOME_TXT}"
bedtools sort -faidx "${GENOME_TXT}" -i "${BED}" > "${SORTED_BED}"
bedtools coverage -sorted -g "${GENOME_TXT}" -a "${SORTED_BED}" -b "${BAM}" -counts > "${COUNTS_BED}"
rm -f "${GENOME_TXT}" "${SORTED_BED}"

# 2. Среднее покрытие по бинам
MEAN_COV=$(awk '{sum+=$4; count++} END{if(count>0) print sum/count; else print 0}' "${COUNTS_BED}")
echo "MEAN_COV: ${MEAN_COV}"

# 3. log2-ratio для каждого бина
awk -v m="${MEAN_COV}" 'BEGIN{OFS="\t"}
                        {cov=$4;
                         if(cov==0 || m==0) lr=0;
                         else lr=log(cov/m)/log(2);
                         print $1,$2,$3,cov,lr}' \
    "${COUNTS_BED}" > "${LOG2R_BED}"

# 4. MAPD/MADP -> per-sample tsv
python3 - "${SAMPLE}" "${MEAN_COV}" "${LOG2R_BED}" "${TSV}" <<'EOF'
import sys
import numpy as np

sample, mean_cov, log2r_bed, tsv = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
log2r = np.loadtxt(log2r_bed, usecols=4)

if len(log2r) < 2:
    print(f"Слишком мало бинов для {sample}")
    mapd, madp = "NA", "NA"
else:
    deltas = np.abs(np.diff(log2r))
    mapd = float(np.median(deltas))
    madp = mapd * 100
    print(f"MAPD = {mapd:.4f}, MADP = {madp:.2f}%")

with open(tsv, "w") as f:
    f.write("Sample\tMean_Coverage_50kb\tMAPD\tMADP_%\n")
    f.write(f"{sample}\t{mean_cov}\t{mapd}\t{madp}\n")
EOF

echo "Done: ${TSV}"