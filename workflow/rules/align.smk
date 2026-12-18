# =====================================================
# Align rules:
#   bwa_mem2_index — one-time bwa-mem2 index build next to config["reference"].
#     Snakemake only rebuilds if the sentinel file is missing.
#   alignment — bwa-mem2 mem (PE/SE-ветка по LAYOUT), fused pipe
#     (fixmate -u | sort -u | markdup --write-index, zero intermediate BAMs)
#     -> bam_output/. По одному образцу на job — Snakemake сам параллелит
#     через --cores. Раньше вызывался blackbox run_alignment_4run_names.sh
#     (хардкодил REFERENCE/THREADS внутри себя, игнорировал переданные
#     params) — теперь bwa-mem2 запускается инлайн.
#     ВНИМАНИЕ: раньше bam_output/ уходил в metrics БЕЗ dedup вообще —
#     markdup добавляет его впервые, WGA/coverage числа сдвинутся.
#     markdup пишет статистику в bam_output/{sample}.markdup_stats.txt
#     (-f) и выделяет оптические дубликаты (-d markdup.optical_distance) -
#     из неё metrics.smk/markdup_summary собирает Dup_markdup_% и др.
#     Требует samtools >= 1.10 (-f, -d).
#     Память sort (-@/-m) и resources.mem_mb - из config align_sort.
# =====================================================


REFERENCE = config["reference"]
BWA_MEM2_IDX = REFERENCE + ".bwt.2bit.64"  # sentinel: bwa-mem2 index пишет несколько *.{0123,amb,ann,bwt.2bit.64,pac} файлов рядом


rule bwa_mem2_index:
    """
    Once per reference. Пишет новые файлы РЯДОМ с REFERENCE (вне run_dir,
    общий путь) — существующий classic-bwa индекс не трогает/не удаляет.
    """
    input:
        ref=REFERENCE,
    output:
        idx=BWA_MEM2_IDX,
    shell:
        "bwa-mem2 index {input.ref}"


if LAYOUT == "PE":
    rule alignment:
        """
        bwa-mem2 mem (PE) -> fixmate -> coord sort -> markdup, для QC-метрик.
        Логика в scripts/run_alignment_4run_names.sh (тот же файл, что и
        раньше, переписан под single-sample вызов вместо GNU parallel по
        всем сразу).
        """
        input:
            r1=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R1_filt.fq.gz"),
            r2=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R2_filt.fq.gz"),
            idx=BWA_MEM2_IDX,
        output:
            bam=os.path.join(BAM_DIR, "{sample}.bam"),
            bai=os.path.join(BAM_DIR, "{sample}.bam.bai"),
            markdup_stats=os.path.join(BAM_DIR, "{sample}.markdup_stats.txt"),
        params:
            script=os.path.join(workflow.basedir, config["align_script"]),
            reference=REFERENCE,
        threads: config["threads"]["align"]
        resources:
            mem_mb=ALIGN_MEM_MB,  # лимитируется только при --resources mem_mb=N
        shell:
            """
            mkdir -p {BAM_DIR}
            bash {params.script} {params.reference} {input.r1} {input.r2} {output.bam} {wildcards.sample} {threads} \
                {output.markdup_stats} {MARKDUP_OPTICAL_DISTANCE} \
                {ALIGN_SORT_THREADS} {ALIGN_SORT_MEM_MB}M
            """
else:
    rule alignment:
        """
        bwa-mem2 mem (SE) -> coord sort -> markdup, для QC-метрик.
        Логика в scripts/run_alignment_se.sh (fixmate пропущен внутри -
        для SE нет мейта, чинить нечего).
        """
        input:
            r1=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R1_filt.fq.gz"),
            idx=BWA_MEM2_IDX,
        output:
            bam=os.path.join(BAM_DIR, "{sample}.bam"),
            bai=os.path.join(BAM_DIR, "{sample}.bam.bai"),
            markdup_stats=os.path.join(BAM_DIR, "{sample}.markdup_stats.txt"),
        params:
            script=os.path.join(workflow.basedir, config["align_script_se"]),
            reference=REFERENCE,
        threads: config["threads"]["align"]
        resources:
            mem_mb=ALIGN_MEM_MB,  # лимитируется только при --resources mem_mb=N
        shell:
            """
            mkdir -p {BAM_DIR}
            bash {params.script} {params.reference} {input.r1} {output.bam} {wildcards.sample} {threads} \
                {output.markdup_stats} {MARKDUP_OPTICAL_DISTANCE} \
                {ALIGN_SORT_THREADS} {ALIGN_SORT_MEM_MB}M
            """
