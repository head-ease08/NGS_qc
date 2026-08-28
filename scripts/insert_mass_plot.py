#!/usr/bin/env python3
"""Stacked bar: доля баз по диапазонам глубины покрытия, по всем образцам (all_wga_metrics.tsv)."""

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

BINS = ["0x", "1-9x", "10-19x", "20-49x", "50x+"]
COLORS = ["#d73027", "#fc8d59", "#fee090", "#91bfdb", "#4575b4"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", required=True, help="all_wga_metrics.tsv")
    ap.add_argument("--out", required=True, help="output png")
    args = ap.parse_args()

    df = pd.read_csv(args.tsv, sep="\t")

    df["0x"] = df["%_Bases_0x"]
    df["1-9x"] = df["%_Bases_1x"] - df["%_Bases_10x"]
    df["10-19x"] = df["%_Bases_10x"] - df["%_Bases_20x"]
    df["20-49x"] = df["%_Bases_20x"] - df["%_Bases_50x"]
    df["50x+"] = df["%_Bases_50x"]

    fig, ax = plt.subplots(figsize=(max(14, len(df) * 0.3), 6))

    bottom = np.zeros(len(df))
    for col, color in zip(BINS, COLORS):
        ax.bar(df["Sample"], df[col], bottom=bottom, color=color, label=col, width=0.8)
        bottom += df[col].values

    ax.set_xlabel("Sample")
    ax.set_ylabel("% of bases")
    ax.set_title("Coverage distribution by depth range")
    ax.legend(loc="upper right")
    plt.xticks(rotation=90, fontsize=6)
    plt.tight_layout()
    plt.savefig(args.out, dpi=200)
    plt.close()
    print(f"Done: {args.out}")


if __name__ == "__main__":
    main()
