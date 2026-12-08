# =====================================================
# UMI-модуль: дедупликация по UMI + mosdepth до/после + агрегатный отчёт
# =====================================================
# UMI уже в имени исходного рида либо fastp добавляет его в read name
# (umi.extract_with_fastp=true) -> bwa-mem2 mem сохраняет имя в BAM ->
# umi_tools dedup читает UMI через --umi-separator -> per-sample
# mosdepth до и после дедупликации -> aggregate HTML-отчёт по когорте.
#
# PE/SE: флаг --paired для umi_tools dedup подставляется только при
# LAYOUT=='PE' (для SE — без флага). При извлечении fastp из SE-данных
# UMI в read2 невозможен; убедитесь, что umi.loc=read1.
#
# Все per-sample артефакты пишутся в UMI_DIR/{sample}/ (colocate): это
# нужно скрипту aggregate-отчёта, который ищет все входы внутри одного
# каталога образца. flagstat копируется туда из FLAGSTAT_DIR отдельным
# правилом (MarkIlluminaAdapters-метрики пайплайн не производит — блок
# в umi_report.py закомментирован).
#
# Модуль выключен по умолчанию (umi.enabled: false в config.yaml).
# Включение: --config umi='{"enabled": true}'. В BAM-режиме (sample_source=bam)
# upstream не запускается, поэтому UMI-модуль тоже не подключается
# (include внутри `if not BAM_MODE:` в Snakefile).
# =====================================================


rule umi_dedup:
    """
    Дедупликация reads по UMI для одного образца (umi_tools dedup).
    Читает UMI из read name BAM с заданным разделителем, пишет
    dedup-BAM в UMI_DIR/{sample}/, индексирует его (нужно для
    umi_mosdepth_after) и сохраняет per-UMI статистику через
    --output-stats (per_umi / per_umi_per_position / umi_tools_stat).
    UMI с N/n в последовательности убираются из per_umi/per_umi_per_position
    (неоднозначные UMI искажают статистику).
    """
    input:
        bam=os.path.join(BAM_DIR, "{sample}.bam"),
        bai=os.path.join(BAM_DIR, "{sample}.bam.bai"),
    output:
        bam=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam"),
        bai=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam.bai"),
        per_umi=os.path.join(UMI_DIR, "{sample}", "{sample}_per_umi.tsv"),
        per_pos=os.path.join(UMI_DIR, "{sample}", "{sample}_per_umi_per_position.tsv"),
        stat=os.path.join(UMI_DIR, "{sample}", "{sample}_umi_tools_stat.txt"),
    log:
        os.path.join(UMI_DIR, "{sample}", "{sample}_umi_dedup.log"),
    params:
        method=config["umi"]["method"],
        separator=config["umi"]["separator"],
        paired=("--paired" if LAYOUT == "PE" else ""),
        prefix=os.path.join(UMI_DIR, "{sample}", "{sample}"),
    threads: config["threads"]["umi_dedup"]
    shell:
        """
        mkdir -p $(dirname {output.bam})
        umi_tools dedup \
            -I {input.bam} \
            --method={params.method} \
            --umi-separator={params.separator} \
            {params.paired} \
            --output-stats={params.prefix} \
            -S {output.bam} \
            --log={output.stat}
        # shortcut: фильтруем только per_umi/per_umi_per_position (статы); сам dedup-BAM не пересчитываем
        for f in {output.per_umi} {output.per_pos}; do
            awk -F'\t' 'NR==1 || $1 !~ /[Nn]/' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
        done
        samtools index -@ {threads} {output.bam}
        """


rule umi_flagstat_copy:
    """
    Копирует per-sample flagstat из FLAGSTAT_DIR в UMI_DIR/{sample}/,
    чтобы скрипт aggregate-отчёта нашёл все входы в одном каталоге
    образца (flagstat входит в KEY_FILES_FOR_VALID отчёта).
    """
    input:
        src=os.path.join(FLAGSTAT_DIR, "{sample}.flagstat.txt"),
    output:
        dst=os.path.join(UMI_DIR, "{sample}", "{sample}.flagstat.txt"),
    shell:
        """
        mkdir -p $(dirname {output.dst})
        cp {input.src} {output.dst}
        """


rule umi_mosdepth_before:
    """
    per-sample mosdepth по BAM ДО дедупликации (из BAM_DIR). Выход:
    {sample}.before.umidedup.mosdepth.summary.txt — нужен aggregate-отчёту.
    """
    input:
        bam=os.path.join(BAM_DIR, "{sample}.bam"),
    output:
        summary=os.path.join(UMI_DIR, "{sample}", "{sample}.before.umidedup.mosdepth.summary.txt"),
    params:
        prefix=os.path.join(UMI_DIR, "{sample}", "{sample}.before.umidedup"),
    threads: config["threads"]["umi_mosdepth"]
    shell:
        """
        mkdir -p $(dirname {output.summary})
        mosdepth -t {threads} {params.prefix} {input.bam}
        """


rule umi_mosdepth_after:
    """
    per-sample mosdepth по dedup-BAM ПОСЛЕ дедупликации (из UMI_DIR).
    Выход: {sample}.after.umidedup.mosdepth.summary.txt — нужен
    aggregate-отчёту.
    """
    input:
        bam=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam"),
        bai=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam.bai"),
    output:
        summary=os.path.join(UMI_DIR, "{sample}", "{sample}.after.umidedup.mosdepth.summary.txt"),
    params:
        prefix=os.path.join(UMI_DIR, "{sample}", "{sample}.after.umidedup"),
    threads: config["threads"]["umi_mosdepth"]
    shell:
        """
        mkdir -p $(dirname {output.summary})
        mosdepth -t {threads} {params.prefix} {input.bam}
        """


rule umi_aggregate_report:
    """
    Сводный HTML-отчёт по всем образцам когорты (umi_report.py aggregate).
    Скрипт ищет per-sample артефакты в подкаталогах UMI_DIR (по glob '*/'),
    читает per_umi / per_umi_per_position / umi_tools_stat / mosdepth
    before-after / flagstat и пишет {prefix}_aggregate_report_v3_3.html
    плюс побочные CSV (summary / interpretation / manifest / errors).
    Запускается один раз на когорту (после всех per-sample рулов).
    """
    input:
        per_umi=expand(os.path.join(UMI_DIR, "{sample}", "{sample}_per_umi.tsv"), sample=SAMPLES),
        stat=expand(os.path.join(UMI_DIR, "{sample}", "{sample}_umi_tools_stat.txt"), sample=SAMPLES),
        mos_before=expand(os.path.join(UMI_DIR, "{sample}", "{sample}.before.umidedup.mosdepth.summary.txt"), sample=SAMPLES),
        mos_after=expand(os.path.join(UMI_DIR, "{sample}", "{sample}.after.umidedup.mosdepth.summary.txt"), sample=SAMPLES),
        flagstat=expand(os.path.join(UMI_DIR, "{sample}", "{sample}.flagstat.txt"), sample=SAMPLES),
    output:
        html=UMI_REPORT,
    params:
        script=os.path.join(workflow.basedir, config["umi"]["report_script"]),
        root=UMI_DIR,
        prefix=UMI_PREFIX,
        outdir=UMI_DIR,
    shell:
        """
        mkdir -p {params.outdir}
        python {params.script} aggregate \
            --root {params.root} \
            --glob '*/' \
            --prefix {params.prefix} \
            --out {params.outdir}
        """
