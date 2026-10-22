# =====================================================
# FFPE post-processing (run_ffpe_post.py)
# Запускается только при biomaterial=FFPE + variant_calling.somatic=True.
# Правило не определяется, если хотя бы одно условие не выполнено
# (см. Snakefile — там же warning при FFPE без somatic).
# =====================================================
# Вход:  BAM из bam_output/ + somatic VCF от Mutect2.
# Выход: ffpe_post_output/{sample}/ffpe_post_report.tsv
#        ffpe_post_output/ffpe_post_summary.tsv  (сводка по всем образцам)
# Все параметры (read_length, adapters, organism, panel_name,
# ffpolish_bin, panel_bed) берутся из config["ffpe_post"] и передаются через CLI —
# дефолты в CONFIG внутри run_ffpe_post.py не используются (кроме порогов).

import csv
from collections import Counter

FFPE_DIR = os.path.join(RUN_DIR, "ffpe_post_output")

_FFPE_CFG = config.get("ffpe_post", {})

# BAM/BAI для FFPE-постпроцессинга. В fastq-режиме — из bam_output/;
# в BAM-режиме (sample_source=bam) — из источника (SAMPLES_DICT).
# (определения _vc_bam/_vc_bai лежат в variant_calling.smk, который
# подключается раньше этого файла.)
if FFPE_ENABLED and VC_SOMATIC_ENABLED:

    rule ffpe_post:
        input:
            bam=_vc_bam,
            bai=_vc_bai,
            vcf=os.path.join(VC_DIR, "{sample}", "mutect2", "somatic.vcf.gz"),
            ref=config["reference"],
        output:
            tsv=os.path.join(FFPE_DIR, "{sample}", "ffpe_post_report.tsv"),
        params:
            script=os.path.join(workflow.basedir, "scripts", "run_ffpe_post.py"),
            outdir=lambda wc: os.path.join(FFPE_DIR, wc.sample),
            panel_bed=_FFPE_CFG.get("panel_bed", ""),
            ffpolish_bin=_FFPE_CFG.get("ffpolish_bin", "ffpolish"),
            read_length=_FFPE_CFG.get("read_length", 150),
            adapter_r1=_FFPE_CFG.get("adapter_r1", ""),
            adapter_r2=_FFPE_CFG.get("adapter_r2", ""),
            organism=_FFPE_CFG.get("organism", "hg38"),
            panel_name=_FFPE_CFG.get("panel_name", ""),
            conda_env=_FFPE_CFG.get("conda_env", ""),
        threads: config["threads"].get("ffpe_post", 4)
        shell:
            """
            mkdir -p {params.outdir}
            CMD="python {params.script} \
                --tumor-bam {input.bam} \
                --input-vcf {input.vcf} \
                --reference {input.ref} \
                --outdir {params.outdir} \
                --sample-name {wildcards.sample} \
                --ffpolish-bin {params.ffpolish_bin} \
                --read-length {params.read_length} \
                --organism {params.organism} \
                --panel-name {params.panel_name}"
            if [ -n "{params.panel_bed}" ]; then
                CMD="$CMD --panel-bed {params.panel_bed}"
            fi
            if [ -n "{params.adapter_r1}" ]; then
                CMD="$CMD --adapter-r1 {params.adapter_r1}"
            fi
            if [ -n "{params.adapter_r2}" ]; then
                CMD="$CMD --adapter-r2 {params.adapter_r2}"
            fi
            if [ -n "{params.conda_env}" ]; then
                CMD="conda run -n {params.conda_env} $CMD"
            fi
            eval $CMD
            """


    rule ffpe_post_summary:
        """Сводка по всем образцам: агрегированный статус + счётчики."""
        input:
            reports=expand(os.path.join(FFPE_DIR, "{sample}", "ffpe_post_report.tsv"),
                            sample=SAMPLES),
        output:
            tsv=os.path.join(FFPE_DIR, "ffpe_post_summary.tsv"),
        run:
            # Приоритет "худшего" статуса (для агрегации per-sample)
            _PRIORITY = ["HARD_ARTIFACT", "PROBABLE_FFPE_ARTIFACT", "REVIEW",
                         "QC_FAIL", "PASS"]
            with open(output.tsv, "w", newline="") as out_f:
                writer = csv.writer(out_f, delimiter="\t")
                writer.writerow([
                    "Sample", "FFPE_QC", "FFPE_PassFail",
                    "Total_variants", "PASS", "REVIEW",
                    "PROBABLE_FFPE_ARTIFACT", "HARD_ARTIFACT", "QC_FAIL",
                ])
                for f in input.reports:
                    sample = os.path.basename(os.path.dirname(f))
                    counts = Counter()
                    total = 0
                    with open(f) as fh:
                        reader = csv.DictReader(fh, delimiter="\t")
                        for row in reader:
                            total += 1
                            counts[row["FINAL_STATUS"]] += 1
                    # Агрегированный статус = худший по приоритету
                    agg = "NA" if total == 0 else "PASS"
                    for s in _PRIORITY:
                        if counts.get(s, 0) > 0:
                            agg = s
                            break
                    pf = "NA" if agg == "NA" else ("PASS" if agg == "PASS" else "FAIL")
                    writer.writerow([
                        sample, agg, pf, total,
                        counts.get("PASS", 0),
                        counts.get("REVIEW", 0),
                        counts.get("PROBABLE_FFPE_ARTIFACT", 0),
                        counts.get("HARD_ARTIFACT", 0),
                        counts.get("QC_FAIL", 0),
                    ])