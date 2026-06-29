#!/bin/bash
# FULL_insert_size_plot.sh
# Графики insert size distribution для всех BAM-образцов

BAM_DIR="./bam_output"
OUT_DIR="./insert_size_output"
PICARD="/home/genomed/picard.jar"

mkdir -p "${OUT_DIR}"

# Сводная таблица
SUMMARY="${OUT_DIR}/insert_size_summary.tsv"
echo -e "Sample\tMedian_insert_size\tMean_insert_size\tStd_insert_size" > "${SUMMARY}"

for bam in ${BAM_DIR}/*.bam; do
    sample=$(basename "$bam" .bam)
    echo "=== Обработка ${sample} ==="
    
    # Skip уже посчитанных
    if [[ -f "${OUT_DIR}/${sample}_insert_size_dist.png" ]] && [[ -f "${OUT_DIR}/${sample}_insert_metrics.txt" ]]; then
        echo "  Уже посчитано, пропуск"
        continue
    fi
    
    # 1. Picard CollectInsertSizeMetrics
    java -jar "${PICARD}" CollectInsertSizeMetrics \
         I="${bam}" \
         O="${OUT_DIR}/${sample}_insert_metrics.txt" \
         H="${OUT_DIR}/${sample}_insert_size_histogram.pdf" \
         M=0.5 \
         2>> "${OUT_DIR}/${sample}_picard.log"
    
    # 2. Извлечение insert sizes для python-графика
    inserts_file="${OUT_DIR}/${sample}_inserts.txt"
    samtools view -f 2 -F 256 "${bam}" | \
        awk '$9 > 0 {print $9}' > "${inserts_file}"
    
    # 3. Python: гистограмма + дозапись в сводную таблицу
    python3 - <<EOF
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

df = pd.read_csv("${inserts_file}", header=None, names=['insert_size'])
df = df[(df['insert_size'] > 0) & (df['insert_size'] < 10000)]

median = df['insert_size'].median()
mean = df['insert_size'].mean()
std = df['insert_size'].std()

plt.figure(figsize=(9, 5))
plt.hist(df['insert_size'], bins=200, alpha=0.7, color='skyblue', edgecolor='black')
plt.axvline(median, color='red', linestyle='--', linewidth=2, label=f'Median: {median:.0f} bp')
plt.xlabel('Insert size (bp)')
plt.ylabel('Number of read pairs')
plt.title('Insert size distribution: ${sample}')
plt.legend()
plt.tight_layout()
plt.savefig("${OUT_DIR}/${sample}_insert_size_dist.png", dpi=200)
plt.close()

print(f"  Median: {median:.1f}, Mean: {mean:.1f}, Std: {std:.1f}")

with open("${SUMMARY}", "a") as f:
    f.write(f"${sample}\t{median:.1f}\t{mean:.1f}\t{std:.1f}\n")
EOF
    
    # Удаляем большой текстовый файл с инсертами (не нужен после графика)
    rm -f "${inserts_file}"
    
    echo "  Готово: ${OUT_DIR}/${sample}_insert_size_dist.png"
    echo ""
done

echo "=== Все образцы обработаны ==="
echo "Графики: ${OUT_DIR}/*.png и *.pdf"
echo "Сводная таблица: ${SUMMARY}"
cat "${SUMMARY}" | column -t
