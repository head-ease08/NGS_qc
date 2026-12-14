#!/usr/bin/env python3
"""
wga_metrics_from_dist.py

Пересчёт метрик покрытия ИЗ СУЩЕСТВУЮЩИХ выходов mosdepth:
  {sample}_mosdepth.per-base.bed.gz          (основной: точные счётчики)
  {sample}_mosdepth.mosdepth.summary.txt
  {sample}_mosdepth.mosdepth.global.dist.txt   (fallback, доли округлены)

Отличия от scripts/calculate_wga_metrics.py:
  * НЕ парсит per-base.bed.gz как «одна строка = одно основание».
    per-base у mosdepth — run-length (интервалы), поэтому старый расчёт
    считал доли и статистики по числу интервалов, а не по основаниям.
  * Доли/статистики берутся из per-base.bed.gz (run-length, вес = end-start).
    Это ТОЧНЫЕ счётчики оснований: global.dist округляет доли до 0.01,
    поэтому Total_Bases/%_Bases_* у образцов из одного бина совпадали
    до единицы. global.dist — только fallback, если per-base нет.
  * Знаменатель — ПОЛНАЯ длина референса по `samtools idxstats` (контиги
    без единого рида тоже входят в знаменатель как 0x).
  * Среднее — из summary.bases (точной суммы глубин) / полная длина.

Запуск (пример):
  python wga_metrics_from_dist.py <dist_dir> \
      --bam-template '/path/bam_output/{sample}.bam' \
      --out <dist_dir>/WGA_UPDATED.tsv

Если BAM недоступен — можно дать --reference-fai ref.fa.fai, иначе
знаменателем будет только «отчётная» длина mosdepth (с предупреждением).
"""

import argparse
import glob
import gzip
import math
import os
import subprocess
import sys

DIST_SUFFIX = "_mosdepth.mosdepth.global.dist.txt"
SUMM_SUFFIX = "_mosdepth.mosdepth.summary.txt"

OUT_COLS = [
    "Sample", "Total_Bases", "Bases_0x",
    "Mean_Coverage", "Median_Coverage", "Std_Coverage", "CV_%", "Fold_80_Penalty",
    "P1_Coverage", "P5_Coverage", "P10_Coverage", "P20_Coverage", "P50_Coverage",
    "P80_Coverage", "P90_Coverage", "P95_Coverage", "P99_Coverage",
    "%_Bases_0x", "%_Bases_1x", "%_Bases_10x", "%_Bases_20x", "%_Bases_50x",
    "Genome_Length", "Reported_Length",
]


def parse_summary_total(path):
    """ -> (length_reported, bases_sum_depth) из строки 'total'. """
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p and p[0] == "total":
                return int(p[1]), int(p[2])
    raise ValueError("нет строки 'total' в %s" % path)


def parse_dist_total(path):
    """ -> {depth: P(depth >= depth)} по строкам 'total'. """
    s = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p and p[0] == "total":
                s[int(p[1])] = float(p[2])
    return s


def hist_from_perbase(path):
    """ -> {depth: bases} по per-base.bed.gz (строки run-length, вес = end-start). """
    # shortcut: Python-обход per-base на WGS идёт минуты, при необходимости
    # заменить на awk '{h[$4]+=$3-$2}'.
    h = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4:
                continue
            d = int(p[3])
            h[d] = h.get(d, 0) + int(p[2]) - int(p[1])
    return h


def survival_from_hist(h):
    """ -> {k>=1: bases с покрытием >= k} по гистограмме глубин. """
    s = {}
    acc = 0
    for d in sorted(h, reverse=True):
        acc += h[d]
        if d >= 1:
            s[d] = acc
    return s


def genome_length_from_idxstats(bam):
    out = subprocess.run(["samtools", "idxstats", bam],
                         check=True, capture_output=True, text=True).stdout
    total = 0
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) >= 2 and f[0] != "*":
            total += int(f[1])
    return total


def genome_length_from_fai(fai):
    total = 0
    with open(fai) as f:
        for line in f:
            p = line.split("\t")
            if len(p) >= 2:
                total += int(p[1])
    return total


def pctl_from_full_survival(S_full, kmax, p):
    """Наименьшее d>=0, где F(d)=P(X<=d)=1-S_full(d+1) >= p/100."""
    for d in range(0, kmax + 1):
        if 1.0 - S_full.get(d + 1, 0.0) >= p / 100.0 - 1e-12:
            return d
    return kmax


def compute_metrics(sample, summar, Sbases, L_full):
    L_rep, bases_rep = summar           # bases_rep = точная Σdepth на отчётных контигах
    kmax = max(Sbases) if Sbases else 0

    # Полногеномная выживающая функция: bases с покрытием >= k / полная длина.
    # Неотчёченные контиги (нет ни одного рида) дают 0.
    S_full = {k: Sbases.get(k, 0.0) / L_full for k in range(1, kmax + 1)}

    # Среднее по полному геному: точная Σdepth / полная длина
    mean = bases_rep / L_full
    # Второй момент из гистограммы оснований — для std/cv
    e2 = sum((2 * k - 1) * S_full[k] for k in range(1, kmax + 1))
    var = e2 - mean * mean
    if var < 0:
        var = 0.0
    std = math.sqrt(var)
    cv = (std / mean * 100.0) if mean > 0 else 0.0

    p20 = pctl_from_full_survival(S_full, kmax, 20)
    fold80 = (mean / (2 * p20)) if p20 > 0 else float("inf")

    covered_bases = int(round(Sbases.get(1, 0.0)))  # >=1x, по отчётным контигам
    bases_0x = L_full - covered_bases

    return {
        "Sample": sample,
        "Total_Bases": covered_bases,
        "Bases_0x": bases_0x,
        "Mean_Coverage": round(mean, 2),
        "Median_Coverage": pctl_from_full_survival(S_full, kmax, 50),
        "Std_Coverage": round(std, 2),
        "CV_%": round(cv, 2),
        "Fold_80_Penalty": fold80 if math.isinf(fold80) else round(fold80, 3),
        "P1_Coverage": pctl_from_full_survival(S_full, kmax, 1),
        "P5_Coverage": pctl_from_full_survival(S_full, kmax, 5),
        "P10_Coverage": pctl_from_full_survival(S_full, kmax, 10),
        "P20_Coverage": p20,
        "P50_Coverage": pctl_from_full_survival(S_full, kmax, 50),
        "P80_Coverage": pctl_from_full_survival(S_full, kmax, 80),
        "P90_Coverage": pctl_from_full_survival(S_full, kmax, 90),
        "P95_Coverage": pctl_from_full_survival(S_full, kmax, 95),
        "P99_Coverage": pctl_from_full_survival(S_full, kmax, 99),
        "%_Bases_0x": round((1.0 - S_full[1]) * 100.0, 4),
        "%_Bases_1x": round(S_full[1] * 100.0, 2),
        "%_Bases_10x": round(S_full.get(10, 0.0) * 100.0, 2),
        "%_Bases_20x": round(S_full.get(20, 0.0) * 100.0, 2),
        "%_Bases_50x": round(S_full.get(50, 0.0) * 100.0, 2),
        "Genome_Length": L_full,
        "Reported_Length": L_rep,
    }


def fmt(value):
    if isinstance(value, float):
        if math.isinf(value):
            return "inf"
        return ("%.4f" % value) if value == int(value) and abs(value) < 1e6 else str(value)
    return str(value)


def main():
    ap = argparse.ArgumentParser(description="Пересчёт WGA-метрик из mosdepth summary+global.dist")
    ap.add_argument("dist_dir", help="каталог с *_mosdepth.mosdepth.global.dist.txt и *.summary.txt")
    ap.add_argument("--dist-suffix", default=DIST_SUFFIX)
    ap.add_argument("--summ-suffix", default=SUMM_SUFFIX)
    ap.add_argument("--perbase-suffix", default="_mosdepth.per-base.bed.gz",
                    help="per-base mosdepth: точные счётчики оснований (основной источник). "
                         "mosdepth пишет {prefix}.per-base.bed.gz, без .mosdepth в имени")
    ap.add_argument("--bam-template", default=None,
                    help="шаблон пути к BAM с {sample}, для samtools idxstats")
    ap.add_argument("--bam-dir", default=None,
                    help="альтернатива: каталог BAM, путь = {bam_dir}/{sample}.bam")
    ap.add_argument("--reference-fai", default=None,
                    help="fallback-длина, если BAM недоступен (.fai)")
    ap.add_argument("--out", default=None,
                    help="выходной TSV (по умолчанию <dist_dir>/WGA_UPDATED.tsv)")
    args = ap.parse_args()

    if args.bam_dir and not args.bam_template:
        args.bam_template = os.path.join(args.bam_dir, "{sample}.bam")

    dist_files = sorted(glob.glob(os.path.join(args.dist_dir, "*" + args.dist_suffix)))
    if not dist_files:
        sys.exit("Не найдено ни одного файла *%s в %s" % (args.dist_suffix, args.dist_dir))

    out_path = args.out or os.path.join(args.dist_dir, "WGA_UPDATED.tsv")
    rows = []
    for dist_path in dist_files:
        base = os.path.basename(dist_path)
        sample = base[:-len(args.dist_suffix)] if base.endswith(args.dist_suffix) else base
        summ_path = os.path.join(args.dist_dir, sample + args.summ_suffix)
        if not os.path.exists(summ_path):
            print("WARN: нет summary для %s — пропуск" % sample, file=sys.stderr)
            continue

        summar = parse_summary_total(summ_path)
        L_rep = summar[0]

        # Точные счётчики оснований — из per-base.bed.gz (вес строки = end-start).
        # global.dist даёт только доли, округлённые до 0.01: это ±0.5% генома
        # (~15 млн оснований на человеческом), из-за чего Total_Bases/%_Bases_*
        # у разных образцов из одного бина совпадали до единицы.
        perbase = os.path.join(args.dist_dir, sample + args.perbase_suffix)
        if os.path.exists(perbase):
            hist = hist_from_perbase(perbase)
            Sbases = survival_from_hist(hist)
            depth_sum = sum(k * v for k, v in hist.items())
            if depth_sum != summar[1]:
                print("WARN: %s — Σdepth per-base (%d) != summary (%d)"
                      % (sample, depth_sum, summar[1]), file=sys.stderr)
        else:
            print("WARN: %s — нет per-base, доли из global.dist округлены до 0.01"
                  % sample, file=sys.stderr)
            Sbases = {k: v * L_rep for k, v in parse_dist_total(dist_path).items() if k >= 1}

        L_full = None
        if args.bam_template:
            bam = args.bam_template.format(sample=sample)
            if os.path.exists(bam):
                try:
                    L_full = genome_length_from_idxstats(bam)
                except subprocess.CalledProcessError as e:
                    print("WARN: idxstats упал для %s: %s" % (bam, e), file=sys.stderr)
            else:
                print("WARN: BAM не найден: %s" % bam, file=sys.stderr)
        if L_full is None and args.reference_fai:
            L_full = genome_length_from_fai(args.reference_fai)
        if L_full is None:
            print("WARN: %s — нет BAM/fai, знаменатель = отчётная длина %d" % (sample, L_rep),
                  file=sys.stderr)
            L_full = L_rep
        if L_full < L_rep:
            print("WARN: %s — Genome_Length(%d) < Reported(%d), беру Reported"
                  % (sample, L_full, L_rep), file=sys.stderr)
            L_full = L_rep

        rows.append(compute_metrics(sample, summar, Sbases, L_full))

    with open(out_path, "w") as f:
        f.write("\t".join(OUT_COLS) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r[c]) for c in OUT_COLS) + "\n")

    print("Записано %d образцов -> %s" % (len(rows), out_path), file=sys.stderr)


if __name__ == "__main__":
    main()
