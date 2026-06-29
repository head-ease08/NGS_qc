#!/bin/bash

# Скрипт для параллельного запуска bwa mem для WGS анализа
# Оптимизирован для большого количества образцов

# Конфигурация
REFERENCE="/media/genomed/DATA_15Tb/SPET/REF/ucsc.hg38.fa"      # Укажите путь к референсному геному
OUTPUT_DIR="./bam_output"              # Директория для выходных BAM файлов
THREADS_PER_SAMPLE=32                  # Количество потоков на образец (уменьшаем для больше параллелизма)
BWA_OPTS="-M -t ${THREADS_PER_SAMPLE}" # Дополнительные опции bwa mem

# Автоматическая настройка параллелизма на основе количества ядер
TOTAL_CORES=$(nproc)
echo "Общее количество ядер: ${TOTAL_CORES}"

# Рассчитываем оптимальное количество параллельных задач
# Оставляем 2 ядра на системные нужды
AVAILABLE_CORES=$((TOTAL_CORES - 2))

# Ограничиваем максимальное количество параллельных задач для избежания проблем с файловыми дескрипторами
MAX_PARALLEL_JOBS=20  # Безопасный лимит
CALCULATED_JOBS=$((AVAILABLE_CORES / THREADS_PER_SAMPLE))

if [[ ${CALCULATED_JOBS} -lt 1 ]]; then
    PARALLEL_JOBS=1
elif [[ ${CALCULATED_JOBS} -gt ${MAX_PARALLEL_JOBS} ]]; then
    PARALLEL_JOBS=${MAX_PARALLEL_JOBS}
    echo "Предупреждение: Ограничиваю параллельные задачи до ${MAX_PARALLEL_JOBS} из-за лимитов системы"
else
    PARALLEL_JOBS=${CALCULATED_JOBS}
fi

echo "Потоков на образец: ${THREADS_PER_SAMPLE}"
echo "Параллельных образцов: ${PARALLEL_JOBS}"
echo "Используется ядер: $((THREADS_PER_SAMPLE * PARALLEL_JOBS)) из ${TOTAL_CORES}"

# Увеличиваем лимиты файловых дескрипторов
echo "Установка лимитов файловых дескрипторов..."
ulimit -n 4096 2>/dev/null || echo "Не удалось увеличить ulimit, продолжаем с текущими настройками"

# Имя образца = имя папки, в которой лежит R1
extract_sample_name() {
    basename "$(dirname "${1}")"
}

# Получаем список файлов (заходим в подпапки на 2 уровня глубже)
echo "Поиск файлов R1..."
R1_FILES=()
while IFS= read -r -d $'\0' file; do
    R1_FILES+=("$file")
done < <(find . -maxdepth 3 -name "*_R1_filt.fq.gz" -print0)

if [[ ${#R1_FILES[@]} -eq 0 ]]; then
    echo "Ошибка: Не найдены файлы *_R1_filt.fq.gz"
    exit 1
fi

echo "Найдено файлов R1: ${#R1_FILES[@]}"

# Создаем директории
mkdir -p ${OUTPUT_DIR}
mkdir -p logs
mkdir -p tmp

# Файл для управления задачами
JOBLIST="joblist.txt"
> ${JOBLIST}

# Подготовка списка задач
echo "Подготовка списка задач..."
SKIPPED_DONE=0
for R1 in "${R1_FILES[@]}"; do
    # R2 строим заменой в полном пути - гарантированно парный, в той же подпапке
    R2="${R1/_R1_filt/_R2_filt}"
    SAMPLE=$(extract_sample_name "$R1")
    
    # Пропуск уже обработанных образцов
    if [[ -f "${OUTPUT_DIR}/${SAMPLE}.bam" ]] && [[ -f "${OUTPUT_DIR}/${SAMPLE}.bam.bai" ]]; then
        echo "  ⊙ Пропуск ${SAMPLE}: BAM уже существует"
        SKIPPED_DONE=$((SKIPPED_DONE + 1))
        continue
    fi
    
    if [[ -f "$R2" ]]; then
        echo "${SAMPLE}:${R1}:${R2}" >> ${JOBLIST}
        echo "  ✓ ${SAMPLE}"
    else
        echo "  ✗ Пропуск ${SAMPLE}: не найден ${R2}"
    fi
done

TOTAL_JOBS=$(wc -l < ${JOBLIST})
echo "========================================="
echo "Готово к обработке: ${TOTAL_JOBS} образцов"
echo "Пропущено (уже обработаны): ${SKIPPED_DONE}"
echo "========================================="

if [[ ${TOTAL_JOBS} -eq 0 ]]; then
    echo "Все образцы уже обработаны. Выход."
    exit 0
fi

# Функция обработки одного образца
process_sample_optimized() {
    local SAMPLE=$1
    local R1=$2
    local R2=$3
    local OUTPUT_BAM="${OUTPUT_DIR}/${SAMPLE}.bam"
    local LOG="logs/${SAMPLE}.log"
    local TMP_DIR="tmp/${SAMPLE}"
    
    mkdir -p ${TMP_DIR}
    
    echo "=== Начало обработки ${SAMPLE} ===" > ${LOG}
    echo "Время: $(date)" >> ${LOG}
    
    # 1. BWA MEM + сортировка за один проход
    echo "[1/3] BWA MEM и сортировка..." | tee -a ${LOG}
    bwa mem ${BWA_OPTS} ${REFERENCE} ${R1} ${R2} 2>> ${LOG} \
        | samtools sort -@ 4 -T ${TMP_DIR}/${SAMPLE} -m 2G -o ${OUTPUT_BAM} - 2>> ${LOG}
    
    if [[ $? -eq 0 ]] && [[ -f ${OUTPUT_BAM} ]]; then
        echo "[2/3] Индексация..." | tee -a ${LOG}
        samtools index -@ 4 ${OUTPUT_BAM} 2>> ${LOG}
        
        echo "[3/3] Статистика..." | tee -a ${LOG}
        echo "Статистика ${SAMPLE}:" >> ${LOG}
        samtools flagstat ${OUTPUT_BAM} 2>> ${LOG} | head -n 5 >> ${LOG}
        
        # Быстрая проверка
        TOTAL=$(samtools view -c ${OUTPUT_BAM} 2>/dev/null || echo "0")
        MAPPED=$(samtools view -c -F 4 ${OUTPUT_BAM} 2>/dev/null || echo "0")
        
        # Очистка
        rm -rf ${TMP_DIR}
        
        echo "Успех: ${SAMPLE} ${TOTAL} ${MAPPED}" >> logs/success.log
        echo "=== Успешно завершено: ${SAMPLE} ===" >> ${LOG}
        return 0
    else
        echo "Ошибка: ${SAMPLE}" >> logs/errors.log
        echo "=== Ошибка обработки: ${SAMPLE} ===" >> ${LOG}
        return 1
    fi
}

export -f process_sample_optimized
export REFERENCE OUTPUT_DIR THREADS_PER_SAMPLE BWA_OPTS

# Параллельный запуск без --halt, чтобы не останавливаться на ложных exit code
echo "Запуск параллельной обработки (${PARALLEL_JOBS} одновременно)..."
cat ${JOBLIST} | parallel --colsep ':' --progress --bar \
    -j ${PARALLEL_JOBS} \
    --joblog logs/parallel.log \
    --results logs/parallel_results \
    "process_sample_optimized {1} {2} {3}"

PARALLEL_EXIT=$?

# Генерация отчета
echo ""
echo "========================================="
echo "ОТЧЕТ О ВЫПОЛНЕНИИ"
echo "========================================="

if [[ -f "logs/success.log" ]]; then
    SUCCESS_COUNT=$(wc -l < logs/success.log)
    echo "Успешно обработано: ${SUCCESS_COUNT}/${TOTAL_JOBS}"
    
    if [[ ${SUCCESS_COUNT} -gt 0 ]]; then
        echo ""
        echo "Топ-11 образцов по количеству ридов:"
        cat logs/success.log | sort -k3 -nr | head -11 | while read line; do
            arr=($line)
            echo "  ${arr[1]}: ${arr[2]} ридов (${arr[3]} mapped)"
        done
    fi
fi

if [[ -f "logs/errors.log" ]]; then
    ERROR_COUNT=$(wc -l < logs/errors.log)
    if [[ ${ERROR_COUNT} -gt 0 ]]; then
        echo ""
        echo "Ошибки (${ERROR_COUNT}):"
        cat logs/errors.log | head -10
        if [[ ${ERROR_COUNT} -gt 10 ]]; then
            echo "  ... и еще $((ERROR_COUNT - 10)) ошибок"
        fi
    fi
fi

echo ""
echo "Логи: logs/*.log"
echo "BAM файлы: ${OUTPUT_DIR}/"
echo "Время: $(date)"