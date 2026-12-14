#!/usr/bin/env python3
"""
Скрипт для расчета метрик равномерности покрытия (Uniformity) после WGA.
Запуск: python calculate_wga_metrics.py <sample.bam> <outdir> [--bed ...]

mosdepth отдаёт per-base.bed.gz в run-length виде (интервалы), поэтому все
метрики считаются с весом строки w = end - start (число оснований),
а не по числу строк.
"""

import sys
import argparse
import subprocess
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import gzip

def run_mosdepth(bam_file, bed_file=None, prefix="mosdepth_out", threads=8):
    """Запускает mosdepth для расчёта покрытия.
    prefix — уникальный на образец путь без расширения
    (mosdepth дописывает .summary.txt / .per-base.bed.gz / ...).
    """
    print(f"Запуск mosdepth (prefix={prefix}, threads={threads})...")

    cmd = ['mosdepth', '-t', str(threads), prefix]
    if bed_file and os.path.exists(bed_file):
        print(f"Используются целевые регионы из: {bed_file}")
        cmd.extend(['-b', bed_file])
    elif bed_file:
        print(f"Внимание: BED-файл {bed_file} не найден. Будет выполнен анализ всего генома.")
    cmd.append(bam_file)

    print(f"Выполняется команда: {' '.join(cmd)}")

    try:
        # per-base по WGS может идти долго; timeout поднят с 600 -> 3600
        result = subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=3600)
        print("Mosdepth успешно завершил работу.")
        print(f"STDOUT: {result.stdout[:200]}...")

        created_files = []
        for ext in ['.regions.bed.gz', '.per-base.bed.gz',
                    '.mosdepth.global.dist.txt', '.summary.txt']:
            filename = prefix + ext
            if os.path.exists(filename):
                file_size = os.path.getsize(filename)
                created_files.append((filename, file_size))
                print(f"Создан файл: {filename} ({file_size} bytes)")

        if not created_files:
            raise FileNotFoundError("Mosdepth не создал ни одного выходного файла")

        for filename, size in created_files:
            if filename.endswith('.regions.bed.gz') and size > 100:
                return filename
            elif filename.endswith('.per-base.bed.gz') and size > 100:
                print("Используем per-base файл вместо regions файла")
                return filename

        return created_files[0][0]

    except subprocess.CalledProcessError as e:
        print(f"Ошибка в mosdepth (код {e.returncode}):")
        print(f"STDOUT: {e.stdout}")
        print(f"STDERR: {e.stderr}")
        return None
    except subprocess.TimeoutExpired:
        print("Mosdepth превысил время выполнения (1 час)")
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

def weighted_percentile(values, weights, q):
    """Взвешенный процентиль: наименьшее значение, где накопленный вес >= q%."""
    order = np.argsort(values, kind='stable')
    v = values[order]
    cw = np.cumsum(weights[order])
    idx = int(np.searchsorted(cw, q / 100.0 * cw[-1], side='left'))
    return float(v[min(idx, len(v) - 1)])


def plot_coverage_distribution(cov_array, weight_array, sample_name, out_path):
    """Строит график распределения покрытия (гистограмма взвешена по основаниям)."""
    try:
        print("Построение графиков...")

        mean_cov = np.average(cov_array, weights=weight_array)

        plt.figure(figsize=(12, 5))

        # 1. Гистограмма
        plt.subplot(1, 2, 1)
        # Ограничиваем диапазон для лучшей визуализации
        max_val = min(weighted_percentile(cov_array, weight_array, 95) * 2, 1000)
        plt.hist(cov_array, bins=50, range=(0, max_val), weights=weight_array,
                 edgecolor='black', alpha=0.7)
        plt.title(f'Распределение глубины покрытия\n({sample_name})')
        plt.xlabel('Глубина покрытия')
        plt.ylabel('Количество баз')
        plt.axvline(x=mean_cov, color='r', linestyle='--', label=f'Среднее: {mean_cov:.1f}')
        plt.legend()
        plt.grid(True, alpha=0.3)

        # 2. Кумулятивная доля покрытия (взвешена по основаниям)
        plt.subplot(1, 2, 2)
        order = np.argsort(cov_array, kind='stable')
        sorted_cov = cov_array[order]
        y_vals = np.cumsum(weight_array[order]) / weight_array.sum() * 100
        plt.plot(sorted_cov, y_vals)
        plt.title('Кумулятивная доля покрытия')
        plt.xlabel('Глубина покрытия')
        plt.ylabel('% баз покрыто ≤ X')
        plt.grid(True, alpha=0.3)
        plt.axhline(y=80, color='r', linestyle='--', alpha=0.5)
        plt.axvline(x=weighted_percentile(cov_array, weight_array, 20),
                    color='r', linestyle='--', alpha=0.5)

        plt.tight_layout()
        plt.savefig(out_path, dpi=150, bbox_inches='tight')
        plt.close()
        print("Графики успешно созданы")

    except Exception as e:
        print(f"Ошибка при построении графиков: {e}")

def calculate_metrics(coverage_file):
    """Загружает данные о покрытии и рассчитывает все метрики.

    mosdepth пишет per-base.bed.gz в run-length виде (интервалы, а не
    по одному основанию), поэтому каждая строка взвешивается числом
    оснований в интервале: w = end - start. Для samtools depth (3 колонки)
    end = position + 1, т.е. w = 1 — результат совпадает с прежним.
    """
    df = load_coverage_data(coverage_file)

    cov_array = df['coverage'].values.astype(float)
    weight_array = (df['end'].values - df['start'].values).astype(float)

    total_bases = weight_array.sum()
    print(f"Загружено {len(cov_array)} записей о покрытии (интервалов)")
    print(f"Суммарная длина по интервалам: {total_bases:.0f} оснований")
    print("Производим расчеты...")

    # Базовые статистики (взвешенные по основаниям)
    mean_cov = np.average(cov_array, weights=weight_array)
    e2 = np.average(cov_array ** 2, weights=weight_array)
    std_cov = np.sqrt(max(e2 - mean_cov ** 2, 0.0))
    cv = (std_cov / mean_cov) * 100 if mean_cov > 0 else 0

    # Процент покрытия на разных глубинах
    zero_bases = weight_array[cov_array == 0].sum()
    percent_0x = (zero_bases / total_bases) * 100

    percent_1x = (weight_array[cov_array >= 1].sum() / total_bases) * 100
    percent_10x = (weight_array[cov_array >= 10].sum() / total_bases) * 100
    percent_20x = (weight_array[cov_array >= 20].sum() / total_bases) * 100
    percent_50x = (weight_array[cov_array >= 50].sum() / total_bases) * 100

    # Fold-80 Penalty (Ключевая метрика!)
    p20 = weighted_percentile(cov_array, weight_array, 20)
    fold_80_penalty = mean_cov / (2 * p20) if p20 > 0 else float('inf')

    # Другие процентили
    percentiles = [weighted_percentile(cov_array, weight_array, q)
                   for q in (1, 5, 10, 20, 50, 80, 90, 95, 99)]

    # Собираем все результаты в словарь
    metrics = {
        'Total_Bases': int(round(total_bases)),
        'Bases_0x': int(round(zero_bases)),
        'Mean_Coverage': round(mean_cov, 2),
        'Median_Coverage': round(percentiles[4], 2),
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

    return metrics, cov_array, weight_array

def main():
    parser = argparse.ArgumentParser(
        description="Расчёт метрик равномерности покрытия (WGA) через mosdepth."
    )
    parser.add_argument("bam", help="BAM файл")
    parser.add_argument("outdir", help="Каталог для выходных TSV/PNG и mosdepth-префикса")
    parser.add_argument("--bed", default=None, help="Целевые регионы (BED)")
    parser.add_argument("--threads", type=int, default=8, help="потоки mosdepth")
    args = parser.parse_args()

    if not os.path.exists(args.bam):
        print(f"Ошибка: BAM файл {args.bam} не найден!")
        sys.exit(1)

    os.makedirs(args.outdir, exist_ok=True)
    sample_name = os.path.basename(args.bam).split('.')[0]
    prefix = os.path.join(args.outdir, f"{sample_name}_mosdepth")

    # Шаг 1: Запуск mosdepth (префикс уникален на образец -> нет race на файлы)
    coverage_file = run_mosdepth(args.bam, args.bed, prefix, args.threads)

    if not coverage_file or not os.path.exists(coverage_file):
        print("Mosdepth не сработал, пробуем альтернативные методы...")
        coverage_file = try_alternative_coverage_calculation(args.bam, args.bed)

    if not coverage_file or not os.path.exists(coverage_file):
        print("Не удалось получить данные о покрытии. Проверьте:")
        print("1. Установлен ли mosdepth: conda install -c bioconda mosdepth")
        print("2. Установлен ли samtools: conda install -c bioconda samtools")
        print("3. Корректность BAM файла: samtools quickcheck your_sample.bam")
        sys.exit(1)

    # Шаг 2: Расчет метрик
    try:
        metrics_dict, coverage_array, weight_array = calculate_metrics(coverage_file)

        # Шаг 3: Визуализация
        plot_path = os.path.join(args.outdir, f"{sample_name}_coverage_plot.png")
        plot_coverage_distribution(coverage_array, weight_array, sample_name, plot_path)

        # Шаг 4: Вывод результатов
        print("\n" + "="*60)
        print(f"ОТЧЕТ ПО КАЧЕСТВУ WGA: {sample_name}")
        print("="*60)

        for key, value in metrics_dict.items():
            if isinstance(value, float):
                print(f"{key:<20} : {value:>10.4f}")
            else:
                print(f"{key:<20} : {value:>10}")

        result_df = pd.DataFrame([metrics_dict])
        tsv_path = os.path.join(args.outdir, f"{sample_name}_wga_metrics.tsv")
        result_df.to_csv(tsv_path, sep='\t', index=False)
        print(f"\nРезультаты сохранены в {tsv_path}")

    except Exception as e:
        print(f"Ошибка при расчете метрик: {e}")
        print("Возможно, файл покрытия имеет неожидаемый формат")


if __name__ == "__main__":
    main()
