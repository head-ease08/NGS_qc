#!/bin/bash

REFERENCE="/media/genomed/DATA_15Tb/SPET/REF/ucsc.hg38.fa"
OUTPUT_DIR="./bam_output"
THREADS_PER_SAMPLE=24
SAMTOOLS_OPTS="-m 1G -@ 6"

PARALLEL_JOBS=$(( ($(nproc) - 2) / THREADS_PER_SAMPLE ))
PARALLEL_JOBS=$((PARALLEL_JOBS > 25 ? 25 : PARALLEL_JOBS ))

echo "SE 75bp SRSLY: ${PARALLEL_JOBS}×${THREADS_PER_SAMPLE}t"
ulimit -n 4096 2>/dev/null

mkdir -p "${OUTPUT_DIR}" logs tmp
touch logs/success_75bp.log logs/errors_75bp.log

SE_FILES=()
while IFS= read -r -d $'\0' file; do SE_FILES+=("$file"); done < <(find . -maxdepth 1 -name "*_filt.fq.gz" -print0)

TOTAL_SAMPLES=${#SE_FILES[@]}
[[ $TOTAL_SAMPLES -eq 0 ]] && { echo "*_filt.fq.gz?"; exit 1; }
echo "$TOTAL_SAMPLES образцов"

process_75bp_se() {
    local INPUT="$1"
    local BASE=$(basename "$INPUT" .fq.gz)
    local SAMPLE="${BASE}_RnD_SRSLY"
    local BAM="${OUTPUT_DIR}/${SAMPLE}.bam"
    local BAI="${OUTPUT_DIR}/${SAMPLE}.bam.bai"
    local LOG="logs/${SAMPLE}_75bp.log"
    local TMP="tmp/${SAMPLE}"
    
    mkdir -p "$TMP"
    echo "=== 75bp ${SAMPLE} $(date) ===" > "$LOG"
    
    RG_STR="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:SRSLY_75bp"
    
    echo "[1/3] BWA 75bp..." | tee -a "$LOG"
    
    bwa mem -M -t "$THREADS_PER_SAMPLE" -k 15 -w 40 \
        -R "$RG_STR" "$REFERENCE" "$INPUT" > "${TMP}/temp.sam" 2>>"$LOG"
    
    if [[ $? -ne 0 || ! -s "${TMP}/temp.sam" ]]; then
        echo "BWA failed" | tee -a "$LOG"
        echo "$SAMPLE" >> logs/errors_75bp.log
        rm -f "${TMP}/temp.sam"
        return 1
    fi
    
    samtools sort $SAMTOOLS_OPTS -T "$TMP" -o "$BAM" "${TMP}/temp.sam" 2>>"$LOG"
    
    rm -f "${TMP}/temp.sam"
    
    if [[ $? -eq 0 && -s "$BAM" ]]; then
        samtools index "$BAM" 2>>"$LOG"
        
        if [[ -f "$BAI" ]]; then
            TOTAL=$(samtools view -c "$BAM" 2>/dev/null || echo 0)
            MAPPED=$(samtools view -c -F 4 "$BAM" 2>/dev/null || echo 0)
            echo "${SAMPLE} ${TOTAL} ${MAPPED}" >> logs/success_75bp.log
            echo "${SAMPLE}: ${MAPPED}/${TOTAL}" | tee -a "$LOG"
            rm -rf "$TMP"
            return 0
        fi
    fi
    
    echo "$SAMPLE" >> logs/errors_75bp.log
    rm -rf "$TMP"
}

export -f process_75bp_se
export REFERENCE OUTPUT_DIR THREADS_PER_SAMPLE SAMTOOLS_OPTS

printf '%s\n' "${SE_FILES[@]}" | parallel --progress --bar -j "$PARALLEL_JOBS" \
    --joblog logs/parallel_75bp.log process_75bp_se {}

echo "
75BP SRSLY ОТЧЕТ
===================="

SUCCESS=$(wc -l < logs/success_75bp.log 2>/dev/null | awk '{print $1}' || echo 0)
ERRORS=$(wc -l < logs/errors_75bp.log 2>/dev/null | awk '{print $1}' || echo 0)

echo "${SUCCESS}/${TOTAL_SAMPLES} | ${ERRORS}"

[[ -s logs/success_75bp.log ]] && sort -k3 -nr logs/success_75bp.log | head -3

BAM_COUNT=$(ls "${OUTPUT_DIR}"/*_RnD_SRSLY.bam 2>/dev/null | wc -l)
echo "BAM: ${BAM_COUNT}"
