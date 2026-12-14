# =====================================================
# Metrics rules: flagstat, WGA, MADP, insert size, dimers
# =====================================================
# Все рулы читают BAM из bam_output/. Тяжёлые шаги (MADP, insert size,
# regions, gc_depth) — per-sample: каждый образец отдельный job, Snakemake
# параллелит по --cores. Сводные таблицы собирают *_summary правила
# из per-sample выходов.


# -----------------------------------------------------
# flagstat (per-sample) + сводная
# -----------------------------------------------------
rule flagstat:
    input:
        bam=os.path.join(BAM_DIR, "{sample}.bam"),
    output:
        txt=os.path.join(FLAGSTAT_DIR, "{sample}.flagstat.txt"),
    threads: 4
    shell:
        """
        mkdir -p $(dirname {output.txt})
        samtools flagstat -@ {threads} {input.bam} > {output.txt}
        """


rule flagstat_summary:
    input:
        expand(os.path.join(FLAGSTAT_DIR, "{sample}.flagstat.txt"), sample=SAMPLES),
    output:
        tsv=os.path.join(FLAGSTAT_DIR, "alignment_summary.tsv"),
    run:
        with open(output.tsv, "w") as out:
            out.write("Sample\tTotal_reads\tReads_mapped\tAlignment_reads_%\n")
            for f in input:
                sample = os.path.basename(f).replace(".flagstat.txt", "")
                with open(f) as fh:
                    text = fh.read()
                total = mapped = pct = "NA"
                for line in text.splitlines():
                    if line.endswith("in total (QC-passed reads + QC-failed reads)") or " in total " in line:
                        total = line.split()[0]
                    if " mapped (" in line and "primary" not in line and "mate" not in line:
                        parts = line.split()
                        mapped = parts[0]
                        # формат: "X + Y mapped (Z%, ...)"
                        for p in parts:
                            if "%" in p:
                                pct = p.replace("(", "").replace("%", "")
                                break
                out.write(f"{sample}\t{total}\t{mapped}\t{pct}\n")


# -----------------------------------------------------
# Дубликаты по выравниванию (samtools markdup -f stats) - сводная
# -----------------------------------------------------
# Статистику пишет markdup внутри align-скриптов
# (bam_output/{sample}.markdup_stats.txt). Здесь только сводка + для SE
# ожидаемая доля случайных совпадений (важно для PCR-free, см.
# protocols.*.pcr_free и scripts/markdup_summary.py).
rule markdup_summary:
    input:
        stats=expand(os.path.join(BAM_DIR, "{sample}.markdup_stats.txt"), sample=SAMPLES),
        bams=expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
    output:
        tsv=os.path.join(FLAGSTAT_DIR, "markdup_summary.tsv"),
    params:
        script=os.path.join(workflow.basedir, config["markdup_summary_script"]),
    shell:
        """
        mkdir -p $(dirname {output.tsv})
        python {params.script} \
            --layout {LAYOUT} \
            --stats {input.stats} \
            --bams {input.bams} \
            --out {output.tsv}
        """


# -----------------------------------------------------
# WGA metrics (через calculate_wga_metrics.py)
# -----------------------------------------------------
# ВНИМАНИЕ: скрипт использует ХАРДКОДНЫЙ префикс "mosdepth_out".
# Поэтому параллелить нельзя - запускаем sequentially через ресурс mosdepth_lock.

# -----------------------------------------------------
# WGA metrics (через calculate_wga_metrics.py)
# -----------------------------------------------------
# Префикс mosdepth уникален на образец ({sample}_mosdepth), выходы пишутся
# по абсолютным путям в WGA_DIR — параллельные джобы не конфликтуют,
# mosdepth_lock не нужен (см. аналогично gc_depth / regions ниже).

rule wga_metrics:
    input:
        bam=os.path.join(BAM_DIR, "{sample}.bam"),
        bai=os.path.join(BAM_DIR, "{sample}.bam.bai"),
    output:
        tsv=os.path.join(WGA_DIR, "{sample}_wga_metrics.tsv"),
        png=os.path.join(WGA_DIR, "{sample}_coverage_plot.png"),
    params:
        script=lambda wc: os.path.join(workflow.basedir, config["wga_script"]),
        outdir=WGA_DIR,
    threads: 8
    shell:
        """
        mkdir -p {params.outdir}
        python {params.script} {input.bam} {params.outdir} --threads {threads}
        """


rule wga_summary:
    input:
        expand(os.path.join(WGA_DIR, "{sample}_wga_metrics.tsv"), sample=SAMPLES),
    output:
        tsv=os.path.join(WGA_DIR, "all_wga_metrics.tsv"),
    shell:
        """
        # Заголовок берём из первого файла, добавляя колонку Sample
        head -1 {input[0]} | sed 's/^/Sample\\t/' > {output.tsv}
        for f in {input}; do
            sample=$(basename "$f" _wga_metrics.tsv)
            tail -1 "$f" | sed "s/^/${{sample}}\\t/" >> {output.tsv}
        done
        """


# -----------------------------------------------------
# MADP (per-sample, через MADP_analysis_full_names.sh)
# -----------------------------------------------------
# Каждый образец — отдельный job, параллелится по --cores.
# bedtools coverage по 50kb-бинам -> log2-ratio -> MAPD/MADP.
rule madp:
    input:
        bam=os.path.join(BAM_DIR, "{sample}.bam"),
    output:
        tsv=os.path.join(MADP_DIR, "{sample}_madp.tsv"),
        log2r=os.path.join(MADP_DIR, "{sample}_log2r.bed"),
    params:
        script=os.path.join(workflow.basedir, config["madp_script"]),
        bins_bed=config["genome_bins_bed"],
        outdir=MADP_DIR,
    threads: 4
    shell:
        """
        bash {params.script} {input.bam} {wildcards.sample} {params.bins_bed} {params.outdir}
        """


rule madp_summary:
    input:
        expand(os.path.join(MADP_DIR, "{sample}_madp.tsv"), sample=SAMPLES),
    output:
        tsv=os.path.join(MADP_DIR, "madp_summary.tsv"),
    shell:
        """
        head -1 {input[0]} > {output.tsv}
        for f in {input}; do tail -n +2 "$f" >> {output.tsv}; done
        """


# -----------------------------------------------------
# Overlap (per-sample) — только PE
# -----------------------------------------------------
# Доля пар ридов с перекрывающимися выравниваниями R1/R2 + средняя длина
# перекрытия (scripts/overlap.py). PE-специфичная метрика: для одиночных
# ридов перекрытия пары нет. Каждый образец — отдельный job, параллелится
# по --cores; сводную таблицу собирает overlap_summary из per-sample tsv.
if LAYOUT == "PE":
    rule overlap:
        input:
            bam=os.path.join(BAM_DIR, "{sample}.bam"),
        output:
            tsv=os.path.join(OVERLAP_DIR, "{sample}_overlap.tsv"),
        params:
            script=os.path.join(workflow.basedir, config["overlap_script"]),
            outdir=OVERLAP_DIR,
        threads: config["threads"].get("overlap", 4)
        shell:
            """
            mkdir -p {params.outdir}
            python {params.script} {input.bam} {wildcards.sample} {params.outdir}
            """


    rule overlap_summary:
        input:
            expand(os.path.join(OVERLAP_DIR, "{sample}_overlap.tsv"), sample=SAMPLES),
        output:
            tsv=os.path.join(OVERLAP_DIR, "overlap_summary.tsv"),
        shell:
            """
            head -1 {input[0]} > {output.tsv}
            for f in {input}; do tail -n +2 "$f" >> {output.tsv}; done
            """


# -----------------------------------------------------
# Insert size (per-sample Picard) — только PE
# -----------------------------------------------------
# Каждый образец — отдельный job (JVM Picard тяжёлый, раньше был
# последовательный цикл по всем BAM). Samtools-проход удалён: гистограмма
# уже есть в Picard-выходе, её читают insert_size_summary.py и
# bulk_insert_size_plot.py (plots.smk).
if LAYOUT == "PE":
    rule insert_size:
        input:
            bam=os.path.join(BAM_DIR, "{sample}.bam"),
        output:
            metrics=os.path.join(INSERT_DIR, "{sample}_insert_metrics.txt"),
            pdf=os.path.join(INSERT_DIR, "{sample}_insert_size_histogram.pdf"),
        params:
            script=os.path.join(workflow.basedir, config["insert_size_script"]),
            outdir=INSERT_DIR,
            picard=config["picard_jar"],
        threads: 4
        shell:
            """
            bash {params.script} {input.bam} {wildcards.sample} {params.outdir} {params.picard}
            """


    rule insert_size_summary:
        """Сводная TSV + per-sample PNG из Picard *_insert_metrics.txt.

        PNG строятся из секции ## HISTOGRAM (второго прохода по BAM нет).
        Высота/dpi картинки согласованы с графиками wga_metrics_output."""
        input:
            metrics=expand(os.path.join(INSERT_DIR, "{sample}_insert_metrics.txt"), sample=SAMPLES),
        output:
            tsv=os.path.join(INSERT_DIR, "insert_size_summary.tsv"),
            pngs=expand(os.path.join(INSERT_DIR, "{sample}_insert_size_dist.png"), sample=SAMPLES),
        params:
            script=os.path.join(workflow.basedir, config["insert_size_summary_script"]),
            outdir=INSERT_DIR,
        shell:
            """
            python {params.script} --indir {params.outdir} --out {output.tsv} \
                --plot-dir {params.outdir}
            """


# -----------------------------------------------------
# Adapter dimers (awk-скрипт: adapter в первых 5bp R1) +
# доп. метрика индексных праймер-димеров (см. protocols.*.index_primer_seq;
# пусто у протокола - колонки Primer_dimers/Primer_dimers_% будут нулевыми).
# -----------------------------------------------------
rule adapter_dimers:
    input:
        r1=lambda wc: SAMPLES_DICT[wc.sample]["R1"],
    output:
        tsv=os.path.join(DIMERS_DIR, "{sample}_dimers.tsv"),
    params:
        script=os.path.join(workflow.basedir, config["dimers_script"]),
        adapter=DIMER_ADAPTER_SEQ,
        primer=INDEX_PRIMER_SEQ,
        window=PRIMER_DIMER_WINDOW_BP,
    shell:
        """
        mkdir -p {DIMERS_DIR}
        bash {params.script} {input.r1} {wildcards.sample} "{params.adapter}" "{params.primer}" "{params.window}" > {output.tsv}
        """


rule adapter_dimers_summary:
    input:
        expand(os.path.join(DIMERS_DIR, "{sample}_dimers.tsv"), sample=SAMPLES),
    output:
        tsv=os.path.join(DIMERS_DIR, "adapter_dimers_summary.tsv"),
    shell:
        """
        echo -e "Sample\\tTotal_reads\\tAdapter_dimers\\tAdapter_dimers_%\\tPrimer_dimers\\tPrimer_dimers_%" > {output.tsv}
        cat {input} >> {output.tsv}
        """


# -----------------------------------------------------
# GC content (из BAM через samtools, R1 + R2 + Mean)
# -----------------------------------------------------
rule gc_content:
    input:
        expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
    output:
        tsv=os.path.join(GC_DIR, "gc_content.tsv"),
    params:
        script=os.path.join(workflow.basedir, config["gc_script"]),
        bam_dir=BAM_DIR,
    threads: 8
    shell:
        """
        mkdir -p $(dirname {output.tsv})
        bash {params.script} {params.bam_dir} {output.tsv}
        """


# -----------------------------------------------------
# GC-depth bias analysis (--config regions=True)
# -----------------------------------------------------
# Три правила: gc_depth_windows (окна + GC-бины, один раз на ран),
# gc_depth (per-sample mosdepth по окнам), gc_depth_summary (сводка + график).
# Префиксы mosdepth уникальны per-sample -> mosdepth_lock не нужен.
if REGIONS_ENABLED:
    rule gc_depth_windows:
        input:
            ref=config["reference"],
        output:
            gcbin=os.path.join(GC_DEPTH_DIR, "windows_gcbin.bed"),
        params:
            script=os.path.join(workflow.basedir, config["gc_depth_windows_script"]),
            outdir=GC_DEPTH_DIR,
            win=config.get("gc_depth_win", 10000),
            chrom_regex=lambda wildcards: config.get("chrom_regex", "^chr([0-9]+|X|Y)$"),
        shell:
            """
            bash {params.script} {input.ref} {params.outdir} {params.win} "{params.chrom_regex}"
            """


    rule gc_depth:
        input:
            bam=os.path.join(BAM_DIR, "{sample}.bam"),
            gcbin=os.path.join(GC_DEPTH_DIR, "windows_gcbin.bed"),
        output:
            tsv=os.path.join(GC_DEPTH_DIR, "{sample}_gcdepth.tsv"),
        params:
            script=os.path.join(workflow.basedir, config["gc_depth_script"]),
            outdir=GC_DEPTH_DIR,
            win=config.get("gc_depth_win", 10000),
        threads: config["threads"].get("gc_depth", 4)
        shell:
            """
            bash {params.script} {input.bam} {wildcards.sample} {input.gcbin} \
                {params.outdir} {threads} {params.win}
            """


    rule gc_depth_summary:
        input:
            tsvs=expand(os.path.join(GC_DEPTH_DIR, "{sample}_gcdepth.tsv"), sample=SAMPLES),
        output:
            tsv=os.path.join(GC_DEPTH_DIR, "gc_coverage_summary.tsv"),
            png=os.path.join(GC_DEPTH_DIR, "gc_coverage.png"),
        params:
            script=os.path.join(workflow.basedir, config["gc_depth_plot_script"]),
            outdir=GC_DEPTH_DIR,
            norm_bin=config.get("gc_depth_norm_bin", "40-50"),
        shell:
            """
            python {params.script} --indir {params.outdir} --summary {output.tsv} \
                --png {output.png} --norm-bin {params.norm_bin}
            """


# -----------------------------------------------------
# GIAB Stratification regions analysis (--config regions=True)
# -----------------------------------------------------
# Per-sample mosdepth по всем BED-стратам + отдельное правило сводки/хитмапа.
# Префиксы mosdepth уникальны per-sample -> mosdepth_lock не нужен.
if REGIONS_ENABLED:
    rule regions:
        input:
            bam=os.path.join(BAM_DIR, "{sample}.bam"),
        output:
            tsv=os.path.join(REGIONS_DIR, "{sample}_regions.tsv"),
        params:
            script=os.path.join(workflow.basedir, config["regions_script"]),
            bed_dir=config["giab_strats_dir"],
            out_dir=REGIONS_DIR,
            beds=",".join(config.get("regions_beds", [])),
        threads: config["threads"].get("regions", 4)
        shell:
            """
            REGIONS_BEDS="{params.beds}" \
            bash {params.script} {input.bam} {wildcards.sample} \
                {params.bed_dir} {params.out_dir} {threads}
            """


    rule regions_summary:
        input:
            tsvs=expand(os.path.join(REGIONS_DIR, "{sample}_regions.tsv"), sample=SAMPLES),
        output:
            tsv=os.path.join(REGIONS_DIR, "coverage_summary.tsv"),
            png=os.path.join(REGIONS_DIR, "strat_heatmap.png"),
        params:
            script=os.path.join(workflow.basedir, config["regions_plot_script"]),
            out_dir=REGIONS_DIR,
            order=",".join(config.get("regions_order", [])),
        shell:
            """
            python {params.script} --indir {params.out_dir} --summary {output.tsv} \
                --png {output.png} --order {params.order}
            """


# -----------------------------------------------------
# Chr coverage (per-chromosome depth/width table, samtools coverage)
# Включается по флагу  --config chr_coverage=True
# По умолчанию 'auto' — включается только для протокола TN5
# (см. CHR_COV_ENABLED в Snakefile).
# -----------------------------------------------------
if CHR_COV_ENABLED:
    rule chr_coverage:
        input:
            expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
        output:
            tsv=os.path.join(CHR_COV_DIR, "chr_coverage.tsv"),
        params:
            script=os.path.join(workflow.basedir, config["chr_coverage_script"]),
            bam_dir=BAM_DIR,
            chrom_regex=lambda wildcards: config.get("chrom_regex", "^chr([0-9]{1,2}|X|Y|M)$"),
        shell:
            """
            mkdir -p $(dirname {output.tsv})
            bash {params.script} {params.bam_dir} {output.tsv} "{params.chrom_regex}"
            """
