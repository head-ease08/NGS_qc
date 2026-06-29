#!/usr/bin/env bash
# Usage: gc_depth.sh <bamdir> <ref> <outdir> <threads> <win_bp> <norm_bin>
set -e

BAMDIR=${1:?Usage: gc_depth.sh <bamdir> <ref> <outdir> <threads> <win_bp> <norm_bin>}
REF=${2:?}
OUT=${3:?}
THREADS=${4:-4}
WIN=${5:-10000}
NORM_BIN=${6:-40-50}

mkdir -p "$OUT"

# ===== 1. WINDOWS BED =====
WINDOWS="$OUT/windows_${WIN}.bed"
if [[ ! -f "$WINDOWS" ]]; then
  echo "Creating ${WIN} bp windows..."
  awk -v OFS="\t" '$1 ~ /^chr([0-9]+|X|Y)$/ {print $1, $2}' "${REF}.fai" > "$OUT/chrom.sizes"
  bedtools makewindows -g "$OUT/chrom.sizes" -w "$WIN" > "$WINDOWS"
fi

# ===== 2. GC PER WINDOW =====
GCBED="$OUT/windows_gc.bed"
if [[ ! -f "$GCBED" ]]; then
  echo "Computing GC% per window..."
  bedtools nuc -fi "$REF" -bed "$WINDOWS" | awk -v OFS="\t" 'NR>1 {print $1,$2,$3,$5}' > "$GCBED"
fi

# ===== 3. ASSIGN WINDOWS TO GC BINS =====
GCBINS="$OUT/windows_gcbin.bed"
awk -v OFS="\t" '{
  gc = $4 * 100
  bin = int(gc/10) * 10
  if (bin >= 100) bin = 90
  printf "%s\t%s\t%s\t%d-%d\n", $1, $2, $3, bin, bin+10
}' "$GCBED" > "$GCBINS"

# ===== 4. MOSDEPTH PER BAM =====
SUMMARY="$OUT/gc_coverage_summary.tsv"
echo -e "sample\tgc_bin\tn_windows\tmean_depth\tmean_breadth" > "$SUMMARY"

for bam in "$BAMDIR"/*.bam; do
  sample=$(basename "$bam" .bam)
  prefix="$OUT/${sample}"
  echo "=== $sample ==="

  mosdepth --no-per-base --by "$WINDOWS" --thresholds 1 -t "$THREADS" "$prefix" "$bam" 2>/dev/null

  paste \
    <(zcat "${prefix}.regions.bed.gz") \
    <(zcat "${prefix}.thresholds.bed.gz" | awk 'NR>1 {print $5}') \
    | awk -v OFS="\t" -v win="$WIN" '{
        depth   = $4
        breadth = $5 / win
        print $1, $2, $3, depth, breadth
      }' > "$OUT/${sample}_cov.bed"

  paste "$GCBINS" <(awk '{print $4"\t"$5}' "$OUT/${sample}_cov.bed") | \
    awk -v OFS="\t" '{print $4, $5, $6}' | \
    awk -v OFS="\t" '{
      bin=$1; d[bin]+=$2; b[bin]+=$3; n[bin]++
    } END {
      for (k in n) printf "%s\t%d\t%.3f\t%.4f\n", k, n[k], d[k]/n[k], b[k]/n[k]
    }' | sort | while read line; do
      echo -e "${sample}\t${line}" >> "$SUMMARY"
    done

  rm -f "$OUT/${sample}_cov.bed" "${prefix}.regions.bed.gz"* "${prefix}.thresholds.bed.gz"* "${prefix}.mosdepth."*
done

# ===== 5. PLOT =====
python3 - <<PYEOF
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("$SUMMARY", sep="\t")

bin_order = [f"{i}-{i+10}" for i in range(0, 100, 10)]
df["gc_bin"] = pd.Categorical(df["gc_bin"], categories=bin_order, ordered=True)
df = df.sort_values(["sample", "gc_bin"])

norm_bin = "$NORM_BIN"
norm = df[df["gc_bin"] == norm_bin].set_index("sample")
df["depth_norm"]   = df.apply(lambda r: r["mean_depth"]   / norm.loc[r["sample"], "mean_depth"]   if r["sample"] in norm.index else None, axis=1)
df["breadth_norm"] = df.apply(lambda r: r["mean_breadth"] / norm.loc[r["sample"], "mean_breadth"] if r["sample"] in norm.index else None, axis=1)

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

for sample, sub in df.groupby("sample"):
    axes[0].plot(sub["gc_bin"].astype(str), sub["depth_norm"],   marker="o", alpha=0.5, label=sample)
    axes[1].plot(sub["gc_bin"].astype(str), sub["breadth_norm"], marker="o", alpha=0.5, label=sample)

for ax, title in zip(axes, [f"Normalized depth (bin {norm_bin} = 1.0)",
                             f"Normalized breadth (bin {norm_bin} = 1.0)"]):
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
plt.savefig("$OUT/gc_coverage.png", dpi=150)
print("saved: $OUT/gc_coverage.png")
PYEOF

echo "DONE: $SUMMARY"
