#!/usr/bin/env python3
"""Сводная таблица + хитмапы по GIAB-стратификациям.

Читает per-sample tsv ({sample}_regions.tsv из regions.sh), пишет
coverage_summary.tsv и strat_heatmap.png (mean depth + breadth >=1x).
"""

import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True,
                    help="dir with {sample}_regions.tsv files")
    ap.add_argument("--summary", required=True, help="output coverage_summary.tsv")
    ap.add_argument("--png", required=True, help="output strat_heatmap.png")
    ap.add_argument("--order", default="",
                    help="comma-separated strat short-names (plot order)")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.indir, "*_regions.tsv")))
    if not files:
        raise SystemExit(f"No *_regions.tsv found in {args.indir}")

    df = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
    df.to_csv(args.summary, sep="\t", index=False)

    df["strat_short"] = (df["stratification"]
                         .str.replace("GRCh38_", "", regex=False)
                         .str.replace(".bed.gz", "", regex=False))

    order = [x for x in args.order.split(",") if x in df["strat_short"].values]
    if not order:
        order = sorted(df["strat_short"].unique())
    samples = sorted(df["sample"].unique())

    depth_pivot = df.pivot_table(index="sample", columns="strat_short",
                                 values="mean_depth", aggfunc="first")
    breadth_pivot = df.pivot_table(index="sample", columns="strat_short",
                                   values="breadth_ge1", aggfunc="first")

    depth_pivot = depth_pivot.reindex(index=samples, columns=order)
    breadth_pivot = breadth_pivot.reindex(index=samples, columns=order) * 100

    n_s = len(samples)
    n_t = len(order)

    fig_h = max(3.5, n_s * 0.32 + 1.2)
    fig_w = n_t * 1.3 + 5

    fig, axes = plt.subplots(1, 2, figsize=(fig_w, fig_h),
                             gridspec_kw={"wspace": 0.45})

    def draw_heatmap(ax, pivot, title, cmap, fmt, unit):
        data = pivot.values.astype(float)
        vmin, vmax = np.nanpercentile(data, 2), np.nanpercentile(data, 98)
        im = ax.imshow(data, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax,
                       interpolation="nearest")

        cb = plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
        cb.ax.tick_params(labelsize=7)
        cb.set_label(unit, fontsize=7)

        ax.set_xticks(range(n_t))
        ax.set_xticklabels(order, rotation=40, ha="right", fontsize=7.5)
        ax.set_yticks(range(n_s))
        ax.set_yticklabels(samples, fontsize=7)
        ax.set_title(title, fontsize=10, pad=6, fontweight="bold")

        # thin grid between cells
        ax.set_xticks(np.arange(-0.5, n_t, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n_s, 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.5)
        ax.tick_params(which="minor", bottom=False, left=False)

        # annotate if grid is not too dense
        if n_s * n_t <= 200:
            span = vmax - vmin if vmax > vmin else 1
            for i in range(n_s):
                for j in range(n_t):
                    v = data[i, j]
                    if np.isnan(v):
                        continue
                    txt = fmt.format(v)
                    brightness = (v - vmin) / span
                    color = "white" if brightness > 0.6 else "#1a1a1a"
                    ax.text(j, i, txt, ha="center", va="center",
                            fontsize=5.5, color=color, fontweight="bold")

    draw_heatmap(axes[0], depth_pivot, "Mean depth", "YlOrRd", "{:.1f}", "×")
    draw_heatmap(axes[1], breadth_pivot, "Breadth ≥1×", "YlGnBu", "{:.1f}", "%")

    fig.suptitle("Stratification coverage per sample", fontsize=12,
                 y=1.01, fontweight="bold")
    plt.savefig(args.png, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"saved: {args.summary} + {args.png}")


if __name__ == "__main__":
    main()