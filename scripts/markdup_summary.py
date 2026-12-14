#!/usr/bin/env python3
"""
markdup_summary.py

Сводка дубликатов по выравниванию (samtools markdup -f stats) по всем
образцам рана -> markdup_summary.tsv.

Колонки:
  Sample
  Examined_reads         EXAMINED из markdup (primary mapped риды)
  Dup_markdup_%          DUPLICATE PRIMARY TOTAL / EXAMINED * 100
  Optical_dup_%          (DUPLICATE PAIR OPTICAL + DUPLICATE SINGLE OPTICAL)
                         / EXAMINED * 100 (0, если markdup запущен без -d)
  Genome_size            сумма LN по @SQ из заголовка BAM
  Expected_random_dup_%  только SE: ожидаемая доля "дубликатов" от случайных
                         совпадений 5'-позиции+цепи при равномерном покрытии
                         (Пуассон, lambda = Examined_reads / (2 * Genome_size)):
                           100 * (1 - (1 - exp(-lambda)) / lambda)
                         Для PE - NA (совпасть должны оба конца фрагмента,
                         случайные совпадения пренебрежимо редки).
  Excess_dup_%           только SE: Dup_markdup_% - Expected_random_dup_%
                         (дубликаты сверх случайных = ПЦР/оптика/артефакты).

Оценка Expected_random_dup_% грубая: размер генома берётся по всем
контигам (включая N-блоки, decoy/alt), неравномерность покрытия
(GC-bias, WGA) увеличивает реальные совпадения. Для PCR-free SE это
"пол", ниже которого доля дубликатов не опустится при данной глубине.

Usage:
  markdup_summary.py --layout PE|SE --out markdup_summary.tsv \
      --stats a.markdup_stats.txt b.markdup_stats.txt ... \
      --bams a.bam b.bam ...
"""

import argparse
import math
import os
import subprocess


def parse_markdup_stats(path):
    """'KEY: value' строки samtools markdup -f -> dict."""
    out = {}
    with open(path) as f:
        for line in f:
            if ":" not in line:
                continue
            key, val = line.split(":", 1)
            key = key.strip()
            val = val.strip()
            if key == "COMMAND":
                continue
            try:
                out[key] = int(val)
            except ValueError:
                out[key] = val
    return out


def genome_size_from_bam(bam):
    hdr = subprocess.run(
        ["samtools", "view", "-H", bam], check=True, capture_output=True, text=True
    ).stdout
    total = 0
    for line in hdr.splitlines():
        if not line.startswith("@SQ"):
            continue
        for field in line.split("\t"):
            if field.startswith("LN:"):
                total += int(field[3:])
    return total


def expected_random_dup_pct(n_reads, genome_size):
    """Ожидаемая доля дубликатов (%) от случайных совпадений 5'-позиции и цепи."""
    if not n_reads or not genome_size:
        return None
    lam = n_reads / (2.0 * genome_size)
    if lam < 1e-9:
        return 0.0
    return 100.0 * (1.0 - (1.0 - math.exp(-lam)) / lam)


def fmt(v):
    return "NA" if v is None else f"{v:.2f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--layout", choices=["PE", "SE"], required=True)
    ap.add_argument("--stats", nargs="+", required=True)
    ap.add_argument("--bams", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    bam_by_sample = {
        os.path.basename(b)[: -len(".bam")]: b for b in args.bams if b.endswith(".bam")
    }

    cols = [
        "Sample",
        "Examined_reads",
        "Dup_markdup_%",
        "Optical_dup_%",
        "Genome_size",
        "Expected_random_dup_%",
        "Excess_dup_%",
    ]
    with open(args.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for path in sorted(args.stats):
            sample = os.path.basename(path).replace(".markdup_stats.txt", "")
            st = parse_markdup_stats(path)
            examined = st.get("EXAMINED")
            dup_total = st.get("DUPLICATE PRIMARY TOTAL")
            if dup_total is None:
                dup_total = st.get("DUPLICATE PAIR", 0) + st.get("DUPLICATE SINGLE", 0)
            optical = st.get("DUPLICATE PAIR OPTICAL", 0) + st.get("DUPLICATE SINGLE OPTICAL", 0)

            dup_pct = 100.0 * dup_total / examined if examined else None
            opt_pct = 100.0 * optical / examined if examined else None

            gsize = None
            bam = bam_by_sample.get(sample)
            if bam:
                try:
                    gsize = genome_size_from_bam(bam)
                except Exception as e:  # noqa: BLE001
                    print(f"WARN: cannot read header of {bam}: {e}")

            expected = excess = None
            if args.layout == "SE":
                expected = expected_random_dup_pct(examined, gsize)
                if expected is not None and dup_pct is not None:
                    excess = dup_pct - expected

            out.write(
                "\t".join(
                    [
                        sample,
                        str(examined) if examined is not None else "NA",
                        fmt(dup_pct),
                        fmt(opt_pct),
                        str(gsize) if gsize else "NA",
                        fmt(expected),
                        fmt(excess),
                    ]
                )
                + "\n"
            )


if __name__ == "__main__":
    main()
