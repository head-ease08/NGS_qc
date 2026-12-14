#!/usr/bin/env python3
"""
build_final_table.py

Собирает финальную таблицу метрик из:
  - alignment_summary.tsv (samtools flagstat)
  - markdup_summary.tsv (samtools markdup stats, опционально; см. markdup_summary.py)
  - all_wga_metrics.tsv (calculate_wga_metrics.py)
  - madp_summary.tsv (MADP analysis)
  - insert_size_summary.tsv (insert size analysis)
  - adapter_dimers_summary.tsv (cutadapt)
  - fastp_*.json (per-sample, для total_reads / passed / insert_peak / dup_rate)
  - ffpe_post_summary.tsv (опционально, только при biomaterial=FFPE)

Финальная структура колонок (в том же порядке как Новая_таблица.xlsx):
  Sample
  Result (OK, либо список нарушенных порогов через AND)
  Raw total sequences
  Reads passed filters
  Reads mapped
  Alignment reads_%
  Average read length (after filtering)
  Insert size peak
  Reads duplicated_%      (fastp, по последовательности, сырые риды)
  Dup_markdup_%           (samtools markdup, по выравниванию)
  Optical_dup_%           (из них оптические, markdup -d)
  Expected_random_dup_%   (SE: ожидаемые случайные совпадения при данной глубине)
  Excess_dup_%            (SE: Dup_markdup_% - Expected_random_dup_%)
  Adapter dimers_%
  Primer dimers_% (индексные праймер-димеры, см. adapter_dimers_summary.tsv;
                    пока без QC-порога в evaluate_result)
  Total_Bases
  Bases_0x
  Mean_Coverage
  Median_Coverage
  Std_Coverage
  CV_%
  Fold_80_Penalty
  P1_Coverage P5_Coverage P10_Coverage P20_Coverage P50_Coverage P80_Coverage P90_Coverage P95_Coverage P99_Coverage
  %_Bases_0x %_Bases_1x %_Bases_10x %_Bases_20x %_Bases_50x
  MADP_%
  Overlap_%          (доля пар R1/R2 с перекрывающимися выравниваниями; PE only)
  Mean_Overlap_Length (средняя длина перекрытия R1/R2, bp; PE only)
  FFPE_QC            (агрегированный статус FFPE-постпроцессинга; NA если не FFPE)
  FFPE_PassFail      (PASS/FAIL/NA)
"""

import argparse
import json
import os
import glob
import csv
from collections import OrderedDict


FINAL_COLS = [
    "Sample",
    "Result",
    "Raw total sequences",
    "Reads passed filters",
    "Reads mapped",
    "Alignment reads_%",
    "Average read length (after filtering)",
    "Insert size peak",
    "Reads duplicated_%",
    "Dup_markdup_%",
    "Optical_dup_%",
    "Expected_random_dup_%",
    "Excess_dup_%",
    "Adapter dimers_%",
    "Primer dimers_%",
    "GC_R1_%",
    "GC_R2_%",
    "GC_Mean_%",
    "Total_Bases",
    "Bases_0x",
    "Mean_Coverage",
    "Median_Coverage",
    "Std_Coverage",
    "CV_%",
    "Fold_80_Penalty",
    "P1_Coverage",
    "P5_Coverage",
    "P10_Coverage",
    "P20_Coverage",
    "P50_Coverage",
    "P80_Coverage",
    "P90_Coverage",
    "P95_Coverage",
    "P99_Coverage",
    "%_Bases_0x",
    "%_Bases_1x",
    "%_Bases_10x",
    "%_Bases_20x",
    "%_Bases_50x",
    "MADP_%",
    "Overlap_%",
    "Mean_Overlap_Length",
    "FFPE_QC",
    "FFPE_PassFail",
]


def load_tsv(path):
    """Return dict: sample -> {col: val}."""
    out = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sample = row.get("Sample") or row.get("sample") or list(row.values())[0]
            out[sample] = row
    return out


def load_fastp(run_dir):
    """Find all *_fastp.json in subdirs, return dict sample -> json contents."""
    out = {}
    for f in glob.glob(os.path.join(run_dir, "*", "*_fastp.json")):
        sample = os.path.basename(f).replace("_fastp.json", "")
        try:
            with open(f) as fh:
                out[sample] = json.load(fh)
        except Exception as e:
            print(f"WARN: cannot parse {f}: {e}")
    return out


def fastp_value(j, *path, default="NA"):
    """Safe nested dict access."""
    cur = j
    for k in path:
        if isinstance(cur, dict) and k in cur:
            cur = cur[k]
        else:
            return default
    return cur


def _to_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def evaluate_result(row, pcr_free_se=False, pcr_free_excess_dup_max=10.0):
    """Check QC thresholds and return 'OK' or 'AND'-joined violation string.

    pcr_free_se: PCR-free протокол в SE-режиме. Доля дубликатов fastp там
    растёт с глубиной из-за случайных совпадений начал ридов и не отражает
    качество библиотеки, поэтому вместо "Reads duplicated_% < 30" проверяется
    Excess_dup_% (дубликаты сверх ожидаемых случайных) < pcr_free_excess_dup_max.
    """
    violations = []

    # column -> (comparison, threshold)
    # comparison "gt": OK if value > threshold, else report "<"
    # comparison "lt": OK if value < threshold, else report ">"
    simple_checks = [
        ("Alignment reads_%", "gt", 95),
        ("Reads duplicated_%", "lt", 30),
        ("Adapter dimers_%", "lt", 5),
        ("CV_%", "lt", 30),
    ]
    if pcr_free_se:
        simple_checks = [c for c in simple_checks if c[0] != "Reads duplicated_%"]
        simple_checks.append(("Excess_dup_%", "lt", pcr_free_excess_dup_max))
    for col, op, threshold in simple_checks:
        v = _to_float(row.get(col))
        if v is None:
            continue
        if op == "gt" and not (v > threshold):
            violations.append(f"{col} < {threshold}")
        elif op == "lt" and not (v < threshold):
            violations.append(f"{col} > {threshold}")

    # range checks: (column, low, high)
    range_checks = [
        ("GC_Mean_%", 40, 50),
        ("MADP_%", 5, 15),
    ]
    for col, low, high in range_checks:
        v = _to_float(row.get(col))
        if v is None:
            continue
        if v < low:
            violations.append(f"{col} < {low}")
        elif v > high:
            violations.append(f"{col} > {high}")

    # Fold_80_Penalty must not be inf
    raw = row.get("Fold_80_Penalty")
    if raw not in (None, "NA", ""):
        s = str(raw).strip().lower()
        is_inf = s in ("inf", "+inf", "infinity")
        if not is_inf:
            v = _to_float(raw)
            is_inf = v is not None and v == float("inf")
        if is_inf:
            violations.append("Fold_80_Penalty = inf")

    return " AND ".join(violations) if violations else "OK"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--flagstat", required=True)
    ap.add_argument("--markdup", required=False, default=None)
    ap.add_argument("--layout", choices=["PE", "SE"], default="PE")
    ap.add_argument("--pcr_free", action="store_true",
                    help="PCR-free протокол (protocols.*.pcr_free в config.yaml)")
    ap.add_argument("--pcr_free_excess_dup_max", type=float, default=10.0)
    ap.add_argument("--wga", required=True)
    ap.add_argument("--madp", required=True)
    ap.add_argument("--insert_size", required=False, default=None)
    ap.add_argument("--overlap", required=False, default=None)
    ap.add_argument("--dimers", required=True)
    ap.add_argument("--gc", required=True)
    ap.add_argument("--ffpe", required=False, default=None)
    ap.add_argument("--run_dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    flagstat = load_tsv(args.flagstat)
    markdup = load_tsv(args.markdup) if args.markdup else {}
    pcr_free_se = args.pcr_free and args.layout == "SE"
    wga = load_tsv(args.wga)
    madp = load_tsv(args.madp)
    insert_size = load_tsv(args.insert_size) if args.insert_size else {}
    overlap = load_tsv(args.overlap) if args.overlap else {}
    dimers = load_tsv(args.dimers)
    gc = load_tsv(args.gc)
    ffpe = load_tsv(args.ffpe) if args.ffpe else {}
    fastp = load_fastp(args.run_dir)

    # Union всех образцов
    all_samples = set()
    for d in (flagstat, markdup, wga, madp, insert_size, overlap, dimers, gc, ffpe, fastp):
        all_samples.update(d.keys())
    all_samples = sorted(all_samples)

    with open(args.out, "w", newline="") as out_f:
        writer = csv.writer(out_f, delimiter="\t")
        writer.writerow(FINAL_COLS)

        for s in all_samples:
            j = fastp.get(s, {})

            row = OrderedDict.fromkeys(FINAL_COLS, "NA")
            row["Sample"] = s

            # --- fastp JSON ---
            row["Raw total sequences"] = fastp_value(j, "summary", "before_filtering", "total_reads")
            row["Reads passed filters"] = fastp_value(j, "filtering_result", "passed_filter_reads")
            row["Average read length (after filtering)"] = fastp_value(
                j, "summary", "after_filtering", "read1_mean_length"
            )
            row["Insert size peak"] = fastp_value(j, "insert_size", "peak")
            dup = fastp_value(j, "duplication", "rate", default=None)
            if dup is not None and dup != "NA":
                try:
                    row["Reads duplicated_%"] = f"{float(dup) * 100:.2f}"
                except Exception:
                    row["Reads duplicated_%"] = dup

            # --- markdup (дубликаты по выравниванию) ---
            md = markdup.get(s, {})
            for col in ("Dup_markdup_%", "Optical_dup_%",
                        "Expected_random_dup_%", "Excess_dup_%"):
                row[col] = md.get(col, "NA")

            # --- flagstat ---
            fs = flagstat.get(s, {})
            row["Reads mapped"] = fs.get("Reads_mapped", "NA")
            row["Alignment reads_%"] = fs.get("Alignment_reads_%", "NA")

            # --- adapter dimers / primer dimers ---
            dm = dimers.get(s, {})
            row["Adapter dimers_%"] = dm.get("Adapter_dimers_%", "NA")
            row["Primer dimers_%"] = dm.get("Primer_dimers_%", "NA")

            # --- GC content ---
            g = gc.get(s, {})
            row["GC_R1_%"] = g.get("GC_R1_%", "NA")
            row["GC_R2_%"] = g.get("GC_R2_%", "NA")
            row["GC_Mean_%"] = g.get("GC_Mean_%", "NA")

            # --- WGA metrics ---
            w = wga.get(s, {})
            mapping = {
                "Total_Bases": "Total_Bases",
                "Bases_0x": "Bases_0x",
                "Mean_Coverage": "Mean_Coverage",
                "Median_Coverage": "Median_Coverage",
                "Std_Coverage": "Std_Coverage",
                "CV_%": "CV_%",
                "Fold_80_Penalty": "Fold_80_Penalty",
                "P1_Coverage": "P1_Coverage",
                "P5_Coverage": "P5_Coverage",
                "P10_Coverage": "P10_Coverage",
                "P20_Coverage": "P20_Coverage",
                "P50_Coverage": "P50_Coverage",
                "P80_Coverage": "P80_Coverage",
                "P90_Coverage": "P90_Coverage",
                "P95_Coverage": "P95_Coverage",
                "P99_Coverage": "P99_Coverage",
                "%_Bases_0x": "%_Bases_0x",
                "%_Bases_1x": "%_Bases_1x",
                "%_Bases_10x": "%_Bases_10x",
                "%_Bases_20x": "%_Bases_20x",
                "%_Bases_50x": "%_Bases_50x",
            }
            for k_out, k_in in mapping.items():
                if k_in in w:
                    row[k_out] = w[k_in]

            # --- MADP ---
            m = madp.get(s, {})
            row["MADP_%"] = m.get("MADP_%", m.get("MADP", "NA"))

            # --- Overlap (PE only) ---
            ov = overlap.get(s, {})
            row["Overlap_%"] = ov.get("Overlap_%", "NA")
            row["Mean_Overlap_Length"] = ov.get("Mean_Overlap_Length", "NA")

            # --- FFPE post-processing ---
            fp = ffpe.get(s, {})
            row["FFPE_QC"] = fp.get("FFPE_QC", "NA")
            row["FFPE_PassFail"] = fp.get("FFPE_PassFail", "NA")

            row["Result"] = evaluate_result(row, pcr_free_se, args.pcr_free_excess_dup_max)

            writer.writerow([row[c] for c in FINAL_COLS])

    print(f"=== Done. Output: {args.out} ===")
    print(f"=== {len(all_samples)} samples written ===")


if __name__ == "__main__":
    main()
