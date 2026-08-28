#!/usr/bin/env python3
"""Strip-plot по QC-метрикам (final_metrics.tsv) - медиана + IQR по каждому образцу."""

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

METRICS = [
    ("Mean_Coverage", "Mean Coverage (x)"),
    ("MADP_%", "MADP (%)"),
    ("Reads duplicated_%", "Duplication (%)"),
    ("%_Bases_0x", "% Bases 0x"),
    ("Adapter dimers_%", "Adapter dimers (%)"),
    ("%_Bases_1x", "% Bases ≥1x"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", required=True, help="final_metrics.tsv")
    ap.add_argument("--out", required=True, help="output png")
    args = ap.parse_args()

    df = pd.read_csv(args.tsv, sep="\t")

    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    axes = axes.flatten()

    for ax, (col, label) in zip(axes, METRICS):
        if col not in df.columns:
            ax.set_title(f"{label}\n(no data)")
            continue

        vals = pd.to_numeric(df[col], errors="coerce").dropna()

        # strip plot
        x = np.random.normal(0, 0.05, size=len(vals))
        ax.scatter(x, vals, alpha=0.6, s=20, color="steelblue")

        # медиана + IQR
        median = vals.median()
        q1 = vals.quantile(0.25)
        q3 = vals.quantile(0.75)
        ax.axhline(median, color="red", linewidth=1.5, linestyle="--", label=f"Median: {median:.2f}")
        ax.axhspan(q1, q3, alpha=0.15, color="red", label=f"IQR: {q1:.2f}-{q3:.2f}")

        ax.set_title(label)
        ax.set_xticks([])
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3, axis="y")

    plt.suptitle("QC metrics overview — all samples", fontsize=14, y=1.02)
    plt.tight_layout()
    plt.savefig(args.out, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Done: {args.out}")


if __name__ == "__main__":
    main()
