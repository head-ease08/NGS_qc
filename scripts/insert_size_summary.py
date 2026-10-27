#!/usr/bin/env python3
"""Сводная таблица insert size + per-sample PNG-графики.

Читает Picard CollectInsertSizeMetrics-файлы (*_insert_metrics.txt) из
insert_size_output/ и делает две вещи:

  1. insert_size_summary.tsv — Sample / Median / Mean / Std; значения берутся
     из секции METRICS CLASS Picard-отчёта (пересчёта нет);
  2. {sample}_insert_size_dist.png — гистограмма распределения insert size,
     построенная из секции ## HISTOGRAM того же файла (200 бинов, линия
     медианы).

Второго прохода по BAM (samtools view ради TLEN) нет: Picard уже посчитал
гистограмму. Геометрия картинки — высота 5", dpi 150, bbox_inches="tight" —
совпадает с графиками wga_metrics_output (см. calculate_wga_metrics.py),
чтобы в отчётах изображения были одного роста.
"""

import argparse
import csv
import glob
import os

# Геометрия как у графиков wga_metrics_output (calculate_wga_metrics.py).
FIG_WIDTH_IN = 9.0
FIG_HEIGHT_IN = 5.0
FIG_DPI = 150
N_BINS = 200
MAX_INSERT = 10000


def parse_picard_metrics(path):
    """Возвращает dict с метриками первой data-строки секции METRICS CLASS."""
    with open(path) as f:
        lines = f.read().splitlines()

    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            header = lines[i + 1].split("\t")
            # первая data-строка (может быть пустой, если пар не нашлось)
            if i + 2 < len(lines) and lines[i + 2].strip():
                values = lines[i + 2].split("\t")
                return dict(zip(header, values))
            return {}
    return {}


def parse_picard_histogram(path):
    """Возвращает (sizes, counts) из секции ## HISTOGRAM Picard-отчёта.

    Колонки: insert_size и счётчик пар (All_Reads.fr_count / count —
    имя второй колонки в разных версиях Picard отличается, берём по позиции).
    """
    sizes, counts = [], []
    in_hist = False
    with open(path) as fh:
        for line in fh:
            if line.startswith("## HISTOGRAM"):
                in_hist = True
                next(fh, None)  # заголовок колонок
                continue
            if not in_hist:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                break
            try:
                sizes.append(int(parts[0]))
                counts.append(float(parts[1]))
            except ValueError:
                break
    return sizes, counts


def _plot_placeholder(plt, sample, out_path, dpi):
    """Пустая картинка-заглушка: у образца нет пар для insert size."""
    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    ax.text(0.5, 0.5, "no insert size data",
            ha="center", va="center", transform=ax.transAxes)
    ax.set_title(f"Insert size distribution: {sample}")
    ax.set_xticks([])
    ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def plot_insert_size(sample, metrics_path, median, out_path, max_insert, dpi):
    """Строит PNG-гистограмму insert size по секции ## HISTOGRAM."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    sizes, counts = parse_picard_histogram(metrics_path)

    if sizes:
        sizes = np.asarray(sizes, dtype=float)
        counts = np.asarray(counts, dtype=float)
        keep = (sizes > 0) & (sizes < max_insert) & (counts > 0)
        sizes, counts = sizes[keep], counts[keep]

    if not sizes.size:
        print(f"  {sample}: нет данных гистограммы — PNG-заглушка")
        _plot_placeholder(plt, sample, out_path, dpi)
        return out_path

    # Picard даёт 1-bp счётчики -> перебиваем в ~200 бинов, как в старом графике.
    edges = np.linspace(0.0, float(sizes.max()), N_BINS + 1)
    hist, _ = np.histogram(sizes, bins=edges, weights=counts)
    centers = (edges[:-1] + edges[1:]) / 2.0
    width = (edges[1] - edges[0]) * 0.95

    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
    ax.bar(centers, hist, width=width, color="skyblue",
           edgecolor="black", linewidth=0.4, alpha=0.7, label="read pairs")
    if median is not None:
        ax.axvline(median, color="r", linestyle="--", linewidth=1.5,
                   label=f"Median: {median:.0f} bp")
    ax.set_title(f"Insert size distribution: {sample}")
    ax.set_xlabel("Insert size (bp)")
    ax.set_ylabel("Number of read pairs")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return out_path


def main():
    ap = argparse.ArgumentParser(
        description="Picard insert size -> summary.tsv + per-sample PNG")
    ap.add_argument("--indir", required=True,
                    help="insert_size_output dir with *_insert_metrics.txt")
    ap.add_argument("--out", required=True, help="output tsv")
    ap.add_argument("--plot-dir", default=None,
                    help="куда писать PNG (по умолчанию = --indir)")
    ap.add_argument("--no-plot", action="store_true",
                    help="только TSV, без PNG-графиков")
    ap.add_argument("--max-insert", type=int, default=MAX_INSERT,
                    help=f"обрезать хвост гистограммы, bp (default: {MAX_INSERT})")
    ap.add_argument("--dpi", type=int, default=FIG_DPI,
                    help=f"dpi PNG (default: {FIG_DPI}, как в wga_metrics)")
    args = ap.parse_args()

    plot_dir = args.plot_dir or args.indir

    files = sorted(glob.glob(os.path.join(args.indir, "*_insert_metrics.txt")))
    if not files:
        raise SystemExit(f"No *_insert_metrics.txt found in {args.indir}")

    n_png = 0
    with open(args.out, "w", newline="") as out_f:
        writer = csv.writer(out_f, delimiter="\t")
        writer.writerow(["Sample", "Median_insert_size",
                         "Mean_insert_size", "Std_insert_size"])
        for f in files:
            sample = os.path.basename(f).replace("_insert_metrics.txt", "")
            m = parse_picard_metrics(f)
            writer.writerow([
                sample,
                m.get("MEDIAN_INSERT_SIZE", "NA"),
                m.get("MEAN_INSERT_SIZE", "NA"),
                m.get("STANDARD_DEVIATION", "NA"),
            ])

            if not args.no_plot:
                os.makedirs(plot_dir, exist_ok=True)
                try:
                    median = float(m.get("MEDIAN_INSERT_SIZE"))
                except (TypeError, ValueError):
                    median = None
                plot_insert_size(
                    sample, f, median,
                    os.path.join(plot_dir, f"{sample}_insert_size_dist.png"),
                    args.max_insert, args.dpi,
                )
                n_png += 1

    print(f"Done: {args.out} ({len(files)} samples, {n_png} PNG)")


if __name__ == "__main__":
    main()
