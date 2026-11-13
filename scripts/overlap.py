#!/usr/bin/env python3
"""overlap.py — per-sample: доля пар ридов с перекрывающимися
выравниваниями R1/R2 + средняя длина перекрытия, по одному BAM.

Вызывается из metrics.smk (rule overlap) для ОДНОГО образца; параллелится
Snakemake'ом по --cores. Раньше был standalone-скриптом по папке BAM'ов
с ProcessPoolExecutor — переписан под per-sample-конвенцию пайплайна
(см. AGENTS.md: «Скрипт не должен сам ходить по всем образцам, если
правило per-sample»). Сводную таблицу собирает отдельное правило
overlap_summary из per-sample tsv.

Перекрытие: R1 и R2 легли в одну хромосому; старт R2 попадает внутрь
выравнивания R1 (R2.next_reference_start < R1.reference_end). Пару
учитываем один раз (по R1), чтобы не задвоить. Конец выравнивания мейта
берём из MC-тега (точный CIGAR мейта), иначе приблизительно через
template_length.

Usage: overlap.py <bam> <sample> <outdir>
"""
import sys
import os
import re
import math
import pysam

N = 1_000_000  # кап числа просмотренных ридов (выборка для скорости)
REF_OPS = re.compile(r"(\d+)[MDN=X]")  # CIGAR-операции, потребляющие референс


def mate_end(r):
    """Конец выравнивания мейта: из MC-тега, либо приближённо из template_length."""
    if r.has_tag("MC"):
        return r.next_reference_start + sum(int(x) for x in REF_OPS.findall(r.get_tag("MC")))
    return r.reference_start + abs(r.template_length)  # приближение


def overlap_stats(path, n=N):
    """Доля перекрывающихся пар + средняя длина перекрытия по одному BAM."""
    total = paired = overlap = 0
    ov_len_sum = 0
    with pysam.AlignmentFile(path, "rb", check_sq=False, threads=2) as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            total += 1
            if (r.is_paired and not r.is_unmapped and not r.mate_is_unmapped
                    and r.reference_id == r.next_reference_id):
                s, m = r.reference_start, r.next_reference_start
                # считаем пару один раз — по R1 (или по R2 при равных стартах)
                if s < m or (s == m and r.is_read1):
                    paired += 1
                    e = r.reference_end
                    if m < e:
                        overlap += 1
                        ov_len_sum += min(e, mate_end(r)) - m
            if total >= n:
                break
    return total, paired, overlap, ov_len_sum


def main():
    bam = sys.argv[1] if len(sys.argv) > 1 else ""
    sample = sys.argv[2] if len(sys.argv) > 2 else ""
    outdir = sys.argv[3] if len(sys.argv) > 3 else ""
    if not (bam and sample and outdir):
        sys.exit("Usage: overlap.py <bam> <sample> <outdir>")

    os.makedirs(outdir, exist_ok=True)
    total, paired, ov, ov_sum = overlap_stats(bam)
    pct = f"{100 * ov / paired:.2f}" if paired else "NA"
    mean_len = str(math.ceil(ov_sum / ov)) if ov else "NA"

    tsv = os.path.join(outdir, f"{sample}_overlap.tsv")
    with open(tsv, "w") as f:
        f.write("Sample\treads_examined\tpairs_evaluated\t"
                "pairs_overlapping\tOverlap_%\tMean_Overlap_Length\n")
        f.write(f"{sample}\t{total}\t{paired}\t{ov}\t{pct}\t{mean_len}\n")
    print(f"=== overlap: {sample} -> {tsv} "
          f"(reads={total}, pairs={paired}, overlap={ov}) ===")


if __name__ == "__main__":
    main()