#!/usr/bin/env python3
"""
Скрипт для расчета метрик равномерности покрытия (Uniformity) после WGA.
Запуск: python calculate_wga_metrics.py <sample.bam> [<target_regions.bed>]
"""

import sys
import subprocess
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import gzip
import time

def run_mosdepth(bam_file, bed_file=None):
    """Запускает mosdepth для расчета покрытия с детальной диагностикой."""
    prefix = "mosdepth_out"
    print("Запуск mosdepth для расчета глубины покрытия...")
    
    # Очищаем предыдущие результаты
    for f in [f"{prefix}.regions.bed.gz", f"{prefix}.per-base.bed.gz", 
              f"{prefix}.mosdepth.global.dist.txt", f"{prefix}.summary.txt"]:
        if os.path.exists(f):
            os.remove(f)
    
    # Формируем команду
    cmd = ['mosdepth', '-t', '16', prefix]
    if bed_file and os.path.exists(bed_file):
        print(f"Используются целевые регионы из: {bed_file}")
        cmd.extend(['-b', bed_file])
    elif bed_file:
        print(f"Внимание: BED-файл {bed_file} не найден. Будет выполнен анализ всего генома.")
    cmd.append(bam_file)
    
    print(f"Выполняется команда: {' '.join(cmd)}")
    
    try:
        # Запускаем с таймаутом (10 минут)
        result = subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=600)
        print("Mosdepth успешно завершил работу.")
        print(f"STDOUT: {result.stdout[:200]}...")  # Первые 200 символов вывода
        
        # Ждем немного для завершения записи файлов
        time.sleep(2)
        
        # Проверяем созданные файлы
        created_files = []
        for ext in ['.regions.bed.gz', '.per-base.bed.gz', '.mosdepth.global.dist.txt', '.summary.txt']:
            filename = prefix + ext
            if os.path.exists(filename):
                file_size = os.path.getsize(filename)
                created_files.append((filename, file_size))
                print(f"Создан файл: {filename} ({file_size} bytes)")
        
        if not created_files:
            raise FileNotFoundError("Mosdepth не создал ни одного выходного файла")
            
        # Ищем подходящий файл для анализа
        for filename, size in created_files:
            if filename.endswith('.regions.bed.gz') and size > 100:
                return filename
            elif filename.endswith('.per-base.bed.gz') and size > 100:
                print("Используем per-base файл вместо regions файла")
                return filename
        
        # Если не нашли подходящий, используем первый
        return created_files[0][0]
        
    except subprocess.CalledProcessError as e:
        print(f"Ошибка в mosdepth (код {e.returncode}):")
        print(f"STDOUT: {e.stdout}")
        print(f"STDERR: {e.stderr}")
        return None
    except subprocess.TimeoutExpired:
        print("Mosdepth превысил время выполнения (10 минут)")
        return None
    except FileNotFoundError:
        print("Ошибка: mosdepth не установлен или не найден в PATH")
        return None

def try_alternative_coverage_calculation(bam_file, bed_file=None):
    """Пытается рассчитать покрытие альтернативными методами."""
    print("Попытка альтернативного расчета покрытия...")
    
    # Вариант 1: Используем samtools depth
    try:
        print("Пробуем samtools depth...")
        cmd = ['samtools', 'depth', '-a', bam_file]
        if bed_file and os.path.exists(bed_file):
            cmd.extend(['-b', bed_file])
        
        result = subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=300)
        coverage_data = result.stdout.split('\n')
        
        # Сохраняем во временный файл
        temp_file = 'samtools_depth_output.txt'
        with open(temp_file, 'w') as f:
            f.write(result.stdout)
        
        print(f"Создан файл покрытия: {temp_file}")
        return temp_file
        
    except Exception as e:
        print(f"Ошибка в samtools depth: {e}")
        return None

def load_coverage_data(coverage_file):
    """Загружает данные о покрытии из файла."""
    print(f"Загрузка данных из {coverage_file}...")
    
    if not os.path.exists(coverage_file):
        raise FileNotFoundError(f"Файл покрытия {coverage_file} не найден")
    
    try:
        if coverage_file.endswith('.gz'):
            # Для gzip-файлов
            with gzip.open(coverage_file, 'rt') as f:
                df = pd.read_csv(f, sep='\t', header=None, 
                               names=['chrom', 'start', 'end', 'coverage'])
        else:
            # Для текстовых файлов
            df = pd.read_csv(coverage_file, sep='\t', header=None, 
                           names=['chrom', 'start', 'end', 'coverage'])
        
        print(f"Успешно загружено {len(df)} записей")
        return df
        
    except Exception as e:
        print(f"Ошибка при чтении файла {coverage_file}: {e}")
        
        # Попробуем прочитать как файл samtools depth (3 колонки)
        try:
            df = pd.read_csv(coverage_file, sep='\t', header=None, 
                           names=['chrom', 'position', 'coverage'])
            print("Обнаружен формат samtools depth (3 колонки)")
            # Конвертируем в 4-колоночный формат
            df['end'] = df['position'] + 1
            df = df[['chrom', 'position', 'end', 'coverage']]
            df.columns = ['chrom', 'start', 'end', 'coverage']
            return df
        except Exception as e2:
            print(f"Также не удалось прочитать файл: {e2}")
            raise

def plot_coverage_distribution(cov_array, sample_name):
    """Строит график распределения покрытия."""
    try:
        print("Построение графиков...")
        
        plt.figure(figsize=(12, 5))
        
        # 1. Гистограмма
        plt.subplot(1, 2, 1)
        # Ограничиваем диапазон для лучшей визуализации
        max_val = min(np.percentile(cov_array, 95) * 2, 1000)
        plt.hist(cov_array, bins=50, range=(0, max_val), 
                 edgecolor='black', alpha=0.7)
        plt.title(f'Распределение глубины покрытия\n({sample_name})')
        plt.xlabel('Глубина покрытия')
        plt.ylabel('Количество баз')
        plt.axvline(x=np.mean(cov_array), color='r', linestyle='--', label=f'Среднее: {np.mean(cov_array):.1f}')
        plt.legend()
        plt.grid(True, alpha=0.3)
        
        # 2. Кумулятивная доля покрытия
        plt.subplot(1, 2, 2)
        sorted_cov = np.sort(cov_array)
        y_vals = np.arange(1, len(sorted_cov) + 1) / len(sorted_cov) * 100
        plt.plot(sorted_cov, y_vals)
        plt.title('Кумулятивная доля покрытия')
        plt.xlabel('Глубина покрытия')
        plt.ylabel('% баз покрыто ≤ X')
        plt.grid(True, alpha=0.3)
        plt.axhline(y=80, color='r', linestyle='--', alpha=0.5)
        plt.axvline(x=np.percentile(cov_array, 20), color='r', linestyle='--', alpha=0.5)
        
        plt.tight_layout()
        plt.savefig(f'{sample_name}_coverage_plot.png', dpi=150, bbox_inches='tight')
        plt.close()
        print("Графики успешно созданы")
        
    except Exception as e:
        print(f"Ошибка при построении графиков: {e}")

def calculate_metrics(coverage_file):
    """Загружает данные о покрытии и рассчитывает все метрики."""
    df = load_coverage_data(coverage_file)
    
    # Для WGS используем все регионы
    cov_array = df['coverage'].values
    
    print(f"Загружено {len(cov_array)} записей о покрытии")
    print("Производим расчеты...")
    
    # Базовые статистики
    mean_cov = np.mean(cov_array)
    median_cov = np.median(cov_array)
    std_cov = np.std(cov_array)
    cv = (std_cov / mean_cov) * 100 if mean_cov > 0 else 0
    
    # Процент покрытия на разных глубинах
    total_bases = len(cov_array)
    zero_bases = np.sum(cov_array == 0)
    percent_0x = (zero_bases / total_bases) * 100
    
    percent_1x = (np.sum(cov_array >= 1) / total_bases) * 100
    percent_10x = (np.sum(cov_array >= 10) / total_bases) * 100
    percent_20x = (np.sum(cov_array >= 20) / total_bases) * 100
    percent_50x = (np.sum(cov_array >= 50) / total_bases) * 100
    
    # Fold-80 Penalty (Ключевая метрика!)
    p20 = np.percentile(cov_array, 20)
    fold_80_penalty = mean_cov / (2 * p20) if p20 > 0 else float('inf')
    
    # Другие процентили
    percentiles = np.percentile(cov_array, [1, 5, 10, 20, 50, 80, 90, 95, 99])
    
    # Собираем все результаты в словарь
    metrics = {
        'Total_Bases': total_bases,
        'Bases_0x': zero_bases,
        'Mean_Coverage': round(mean_cov, 2),
        'Median_Coverage': round(median_cov, 2),
        'Std_Coverage': round(std_cov, 2),
        'CV_%': round(cv, 2),
        'Fold_80_Penalty': round(fold_80_penalty, 3),
        'P1_Coverage': round(percentiles[0], 2),
        'P5_Coverage': round(percentiles[1], 2),
        'P10_Coverage': round(percentiles[2], 2),
        'P20_Coverage': round(percentiles[3], 2),
        'P50_Coverage': round(percentiles[4], 2),
        'P80_Coverage': round(percentiles[5], 2),
        'P90_Coverage': round(percentiles[6], 2),
        'P95_Coverage': round(percentiles[7], 2),
        'P99_Coverage': round(percentiles[8], 2),
        '%_Bases_0x': round(percent_0x, 4),
        '%_Bases_1x': round(percent_1x, 2),
        '%_Bases_10x': round(percent_10x, 2),
        '%_Bases_20x': round(percent_20x, 2),
        '%_Bases_50x': round(percent_50x, 2),
    }
    
    return metrics, cov_array

def main():
    if len(sys.argv) < 2:
        print("Использование: python script.py <sample.bam> [<targets.bed>]")
        sys.exit(1)
        
    bam_file = sys.argv[1]
    bed_file = sys.argv[2] if len(sys.argv) > 2 else None
    
    # Проверяем существование BAM файла
    if not os.path.exists(bam_file):
        print(f"Ошибка: BAM файл {bam_file} не найден!")
        sys.exit(1)
    
    sample_name = os.path.basename(bam_file).split('.')[0]
    
    # Шаг 1: Запуск mosdepth
    coverage_file = run_mosdepth(bam_file, bed_file)
    
    # Если mosdepth не сработал, пробуем альтернативы
    if not coverage_file or not os.path.exists(coverage_file):
        print("Mosdepth не сработал, пробуем альтернативные методы...")
        coverage_file = try_alternative_coverage_calculation(bam_file, bed_file)
    
    if not coverage_file or not os.path.exists(coverage_file):
        print("Не удалось получить данные о покрытии. Проверьте:")
        print("1. Установлен ли mosdepth: conda install -c bioconda mosdepth")
        print("2. Установлен ли samtools: conda install -c bioconda samtools")
        print("3. Корректность BAM файла: samtools quickcheck your_sample.bam")
        sys.exit(1)
    
    # Шаг 2: Расчет метрик
    try:
        metrics_dict, coverage_array = calculate_metrics(coverage_file)
        
        # Шаг 3: Визуализация
        plot_coverage_distribution(coverage_array, sample_name)
        
        # Шаг 4: Вывод результатов
        print("\n" + "="*60)
        print(f"ОТЧЕТ ПО КАЧЕСТВУ WGA: {sample_name}")
        print("="*60)
        
        # Вывод результатов
        for key, value in metrics_dict.items():
            if isinstance(value, float):
                print(f"{key:<20} : {value:>10.4f}")
            else:
                print(f"{key:<20} : {value:>10}")
        
        # Сохранение в файл
        result_df = pd.DataFrame([metrics_dict])
        result_df.to_csv(f'{sample_name}_wga_metrics.tsv', sep='\t', index=False)
        print(f"\nРезультаты сохранены в {sample_name}_wga_metrics.tsv")
        
    except Exception as e:
        print(f"Ошибка при расчете метрик: {e}")
        print("Возможно, файл покрытия имеет неожиданный формат")

if __name__ == "__main__":
    main()
