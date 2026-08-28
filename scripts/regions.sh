#!/usr/bin/env bash
# Usage: regions.sh <bamdir> <beddir> <outdir> <threads>
#   REGIONS_BEDS  — env var, comma-separated list of BED filenames
#   REGIONS_ORDER — env var, comma-separated list of strat short-names for plot order
set -e

BAMDIR=${1:?Usage: regions.sh <bamdir> <beddir> <outdir> <threads>}
BEDDIR=${2:?}
OUT=${3:?}
THREADS=${4:-4}

IFS=',' read -ra BEDS  <<< "${REGIONS_BEDS:?REGIONS_BEDS env var required}"
IFS=',' read -ra ORDER <<< "${REGIONS_ORDER:?REGIONS_ORDER env var required}"

mkdir -p "$OUT/mosdepth_tmp"
SUMMARY="$OUT/coverage_summary.tsv"
echo -e "sample\tstratification\tmean_depth\tbreadth_ge1" > "$SUMMARY"

mapfile -t ALL_BAMS < <(ls "$BAMDIR"/*.bam 2>/dev/null)
if [[ ${#ALL_BAMS[@]} -eq 0 ]]; then
  echo "No BAMs found in $BAMDIR"
  exit 1
fi

for bam in "${ALL_BAMS[@]}"; do
  bname=$(basename "$bam" .bam)
  echo "=== $bname ==="

  for bed in "${BEDS[@]}"; do
    name=${bed%.bed.gz}
    prefix="$OUT/mosdepth_tmp/${bname}_${name}"
    mosdepth --no-per-base --by "$BEDDIR/$bed" --thresholds 1 -t "$THREADS" "$prefix" "$bam" 2>/dev/null
    mean=$(zcat "${prefix}.regions.bed.gz" | awk '{s+=$4*($3-$2); l+=$3-$2} END{if(l>0) printf "%.2f", s/l; else print "NA"}')
    breadth=$(zcat "${prefix}.thresholds.bed.gz" | awk 'NR>1 {covered+=$5; len+=$3-$2} END{if(len>0) printf "%.4f", covered/len; else print "NA"}')
    echo -e "${bname}\t${name}\t${mean}\t${breadth}" >> "$SUMMARY"
    rm -f "${prefix}.regions.bed.gz"* "${prefix}.thresholds.bed.gz"* "${prefix}.mosdepth."*
  done
done

rmdir "$OUT/mosdepth_tmp" 2>/dev/null || true

ORDER_STR=$(IFS=,; echo "${ORDER[*]}")

python3 - <<PYEOF
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

df = pd.read_csv("$SUMMARY", sep="\t")
df["strat_short"] = (df["stratification"]
                     .str.replace("GRCh38_", "", regex=False)
                     .str.replace(".bed.gz", "", regex=False))

order = [x for x in "$ORDER_STR".split(",") if x in df["strat_short"].values]
samples = sorted(df["sample"].unique())

depth_pivot   = df.pivot_table(index="sample", columns="strat_short",
                               values="mean_depth",  aggfunc="first")
breadth_pivot = df.pivot_table(index="sample", columns="strat_short",
                               values="breadth_ge1", aggfunc="first")

depth_pivot   = depth_pivot.reindex(index=samples, columns=order)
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

draw_heatmap(axes[0], depth_pivot,   "Mean depth",    "YlOrRd",  "{:.1f}", "×")
draw_heatmap(axes[1], breadth_pivot, "Breadth ≥1×",   "YlGnBu",  "{:.1f}", "%")

fig.suptitle("Stratification coverage per sample", fontsize=12,
             y=1.01, fontweight="bold")
plt.savefig("$OUT/strat_heatmap.png", dpi=150, bbox_inches="tight")
print("saved: $OUT/strat_heatmap.png")
PYEOF

echo "DONE: $SUMMARY"
