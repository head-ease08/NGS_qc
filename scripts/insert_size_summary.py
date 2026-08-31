#!/usr/bin/env python3
"""Сводная таблица insert size по всем образцам из Picard metrics-файлов.

Читает *_insert_metrics.txt (CollectInsertSizeMetrics) из insert_size_output/
и пишет insert_size_summary.tsv: Sample / Median / Mean / Std.
Значения берутся из секции METRICS CLASS Picard-отчёта (пересчёта нет).
"""

import argparse
import csv
import glob
import os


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True,
                    help="insert_size_output dir with *_insert_metrics.txt")
    ap.add_argument("--out", required=True, help="output tsv")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.indir, "*_insert_metrics.txt")))
    if not files:
        raise SystemExit(f"No *_insert_metrics.txt found in {args.indir}")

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

    print(f"Done: {args.out} ({len(files)} samples)")


if __name__ == "__main__":
    main()