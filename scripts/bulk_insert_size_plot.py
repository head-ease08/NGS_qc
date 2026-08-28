#!/usr/bin/env python3
"""Insert size distribution — все образцы на одном графике.

Читает Picard CollectInsertSizeMetrics-файлы (*_insert_metrics.txt) из
insert_size_output/ и рисует нормированные кривые распределения insert size
всех образцов на одной картинке.
"""

import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True,
                    help="insert_size_output dir with *_insert_metrics.txt")
    ap.add_argument("--out", required=True, help="output png")
    ap.add_argument("--xlim", type=int, default=800,
                    help="x-axis limit in bp (default: 800)")
    args = ap.parse_args()

    plt.figure(figsize=(14, 6))

    for f in sorted(glob.glob(os.path.join(args.indir, "*_insert_metrics.txt"))):
        sample = os.path.basename(f).replace("_insert_metrics.txt", "")

        # Picard формат: гистограмма начинается после строки "## HISTOGRAM"
        sizes, counts = [], []
        in_hist = False
        with open(f) as fh:
            for line in fh:
                if line.startswith("## HISTOGRAM"):
                    in_hist = True
                    next(fh)  # пропустить заголовок колонок
                    continue
                if in_hist:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        try:
                            sizes.append(int(parts[0]))
                            counts.append(float(parts[1]))
                        except ValueError:
                            break

        if not sizes:
            continue

        sizes = np.array(sizes)
        counts = np.array(counts)

        # Нормализуем для наложения (0-1)
        total = counts.sum()
        if total > 0:
            counts_norm = counts / total
        else:
            continue

        plt.plot(sizes, counts_norm, linewidth=0.8, alpha=0.7, label=sample)

    plt.xlabel('Insert size (bp)')
    plt.ylabel('Fraction of read pairs (normalized)')
    plt.title('Insert size distribution — all samples')
    plt.xlim(0, args.xlim)
    plt.legend(fontsize=5, ncol=3)
    plt.tight_layout()
    plt.savefig(args.out, dpi=200)
    plt.close()
    print(f"Done: {args.out}")


if __name__ == "__main__":
    main()