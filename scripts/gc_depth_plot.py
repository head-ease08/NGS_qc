#!/usr/bin/env python3
"""Сводная таблица + график GC-bias по всем образцам.

Читает per-sample tsv ({sample}_gcdepth.tsv из gc_depth.sh), пишет
gc_coverage_summary.tsv и gc_coverage.png (нормированные кривые
depth/breadth по GC-бинам, bin norm_bin = 1.0).
"""

import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True,
                    help="dir with {sample}_gcdepth.tsv files")
    ap.add_argument("--summary", required=True,
                    help="output gc_coverage_summary.tsv")
    ap.add_argument("--png", required=True, help="output gc_coverage.png")
    ap.add_argument("--norm-bin", default="40-50",
                    help="GC bin to normalize to (default: 40-50)")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.indir, "*_gcdepth.tsv")))
    if not files:
        raise SystemExit(f"No *_gcdepth.tsv found in {args.indir}")

    df = pd.concat([pd.read_csv(f, sep="\t",
                                names=["sample", "gc_bin", "n_windows",
                                       "mean_depth", "mean_breadth"])
                    for f in files], ignore_index=True)
    df.to_csv(args.summary, sep="\t", index=False)

    bin_order = [f"{i}-{i+10}" for i in range(0, 100, 10)]
    df["gc_bin"] = pd.Categorical(df["gc_bin"], categories=bin_order, ordered=True)
    df = df.sort_values(["sample", "gc_bin"])

    norm = df[df["gc_bin"] == args.norm_bin].set_index("sample")
    df["depth_norm"] = df.apply(
        lambda r: r["mean_depth"] / norm.loc[r["sample"], "mean_depth"]
        if r["sample"] in norm.index else None, axis=1)
    df["breadth_norm"] = df.apply(
        lambda r: r["mean_breadth"] / norm.loc[r["sample"], "mean_breadth"]
        if r["sample"] in norm.index else None, axis=1)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    for sample, sub in df.groupby("sample"):
        axes[0].plot(sub["gc_bin"].astype(str), sub["depth_norm"],
                     marker="o", alpha=0.5, label=sample)
        axes[1].plot(sub["gc_bin"].astype(str), sub["breadth_norm"],
                     marker="o", alpha=0.5, label=sample)

    for ax, title in zip(axes, [f"Normalized depth (bin {args.norm_bin} = 1.0)",
                                f"Normalized breadth (bin {args.norm_bin} = 1.0)"]):
        ax.axhline(1.0, color="black", linestyle="--", lw=0.7)
        ax.set_xlabel("GC content (%)")
        ax.set_ylabel("normalized value")
        ax.set_title(title)
        ax.tick_params(axis="x", rotation=45)

    n_samples = df["sample"].nunique()
    if n_samples <= 10:
        axes[0].legend(fontsize=7, loc="best")
    else:
        print(f"{n_samples} samples — skipping legend")

    plt.tight_layout()
    plt.savefig(args.png, dpi=150)
    plt.close()
    print(f"saved: {args.summary} + {args.png}")


if __name__ == "__main__":
    main()