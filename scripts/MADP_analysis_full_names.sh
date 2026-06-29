#!/bin/bash
# MADP_analysis_full.sh
# Расчёт MADP для всех BAM-образцов

BED="/media/genomed/DATA_15Tb/emarenina/SRLSY/7_RUN/genome_50kb.bed"
BAM_DIR="./bam_output"
OUT_DIR="./madp_output"
RESULTS_TSV="${OUT_DIR}/madp_summary.tsv"

mkdir -p "${OUT_DIR}"

# Заголовок сводной таблицы
echo -e "Sample\tMean_Coverage_50kb\tMAPD\tMADP_%" > "${RESULTS_TSV}"

for bam in ${BAM_DIR}/*.bam; do
    sample=$(basename "$bam" .bam)
    echo "=== Обработка ${sample} ==="
    
    counts_bed="${OUT_DIR}/${sample}_counts_50kb.bed"
    log2r_bed="${OUT_DIR}/${sample}_log2r.bed"
    
    # Skip if already done
    if [[ -f "${log2r_bed}" ]] && [[ -s "${log2r_bed}" ]]; then
        echo "Уже посчитано, пропуск"
        continue
    fi
    
    # 1. bedtools coverage по 50kb бинам
    bedtools coverage -a "${BED}" -b "${bam}" -counts > "${counts_bed}"
    
    # 2. Среднее покрытие по бинам
    MEAN_COV=$(awk '{sum+=$4; count++} END{if(count>0) print sum/count; else print 0}' "${counts_bed}")
    echo "  MEAN_COV: ${MEAN_COV}"
    
    # 3. log2-ratio для каждого бина
    awk -v m="${MEAN_COV}" 'BEGIN{OFS="\t"} 
                           {cov=$4; 
                            if(cov==0 || m==0) lr=0; 
                            else lr=log(cov/m)/log(2); 
                            print $1,$2,$3,cov,lr}' \
        "${counts_bed}" > "${log2r_bed}"
    
    # 4. MAPD/MADP на Python + дозапись в сводную таблицу
    python3 - <<EOF
import numpy as np
log2r = np.loadtxt("${log2r_bed}", usecols=4)
if len(log2r) < 2:
    print("Слишком мало бинов для ${sample}")
    with open("${RESULTS_TSV}", "a") as f:
        f.write("${sample}\t${MEAN_COV}\tNA\tNA\n")
else:
    deltas = np.abs(np.diff(log2r))
    mapd = np.median(deltas)
    madp = mapd * 100
    print(f"  MAPD = {mapd:.4f}, MADP = {madp:.2f}%")
    with open("${RESULTS_TSV}", "a") as f:
        f.write(f"${sample}\t${MEAN_COV}\t{mapd:.4f}\t{madp:.2f}\n")
EOF
    
    echo "  Готово: ${log2r_bed}"
    echo ""
done

echo "=== Все образцы обработаны ==="
echo "Сводная таблица: ${RESULTS_TSV}"
cat "${RESULTS_TSV}"
