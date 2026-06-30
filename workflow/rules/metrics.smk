# =====================================================
# Metrics rules: flagstat, WGA, MADP, insert size, dimers
# =====================================================
# Все рулы читают BAM из bam_output/. Параллельны между собой.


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
# WGA metrics (через calculate_wga_metrics.py)
# -----------------------------------------------------
# ВНИМАНИЕ: скрипт использует ХАРДКОДНЫЙ префикс "mosdepth_out".
# Поэтому параллелить нельзя - запускаем sequentially через ресурс mosdepth_lock.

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
    resources:
        mosdepth_lock=1,  # max 1 параллельный запуск (см. --resources в snakemake call)
    threads: 8
    shell:
        """
        mkdir -p {params.outdir}
        cd {params.outdir}
        python {params.script} {input.bam}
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
# MADP (через MADP_analysis_full_names.sh)
# -----------------------------------------------------
# Скрипт идёт по всем BAM в bam_output/ сам. Запускаем как blackbox.
rule madp:
    input:
        expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
    output:
        tsv=os.path.join(MADP_DIR, "madp_summary.tsv"),
    params:
        script=os.path.join(workflow.basedir, config["madp_script"]),
        run_dir=RUN_DIR,
        bins_bed=config["genome_bins_bed"],
    shell:
        """
        cd {params.run_dir}
        bash {params.script}
        """


# -----------------------------------------------------
# Insert size (через FULL_insert_size_plot.sh) — только PE
# -----------------------------------------------------
if LAYOUT == "PE":
    rule insert_size:
        input:
            expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
        output:
            tsv=os.path.join(INSERT_DIR, "insert_size_summary.tsv"),
        params:
            script=os.path.join(workflow.basedir, config["insert_size_script"]),
            run_dir=RUN_DIR,
        shell:
            """
            cd {params.run_dir}
            bash {params.script}
            """


# -----------------------------------------------------
# Adapter dimers (cutadapt linked adapter)
# -----------------------------------------------------
rule adapter_dimers:
    input:
        r1=lambda wc: SAMPLES_DICT[wc.sample]["R1"],
    output:
        log=os.path.join(DIMERS_DIR, "{sample}.log"),
        json=os.path.join(DIMERS_DIR, "{sample}.json"),
    params:
        linked=CUTADAPT_LINKED,
        outdir=DIMERS_DIR,
    threads: config["threads"]["cutadapt"]
    shell:
        """
        mkdir -p {params.outdir}
        cutadapt \
            -g "{params.linked}" \
            --discard-untrimmed \
            --minimum-length 20 \
            -o /dev/null \
            --json {output.json} \
            -j {threads} \
            {input.r1} \
            > {output.log} 2>&1
        """


rule adapter_dimers_summary:
    input:
        expand(os.path.join(DIMERS_DIR, "{sample}.log"), sample=SAMPLES),
    output:
        tsv=os.path.join(DIMERS_DIR, "adapter_dimers_summary.tsv"),
    shell:
        """
        echo -e "Sample\\tTotal_reads\\tReads_with_both_adapters\\tAdapter_dimers\\tAdapter_dimers_%" > {output.tsv}
        for log in {input}; do
            sample=$(basename "$log" .log)
            total=$(grep "Total reads processed:" "$log" | awk '{{gsub(",","",$NF); print $NF}}')
            with_adapters=$(grep "Reads with adapters:" "$log" | awk '{{gsub(",","",$4); print $4}}')
            dimers=$(grep "Reads that were too short:" "$log" | awk '{{gsub(",","",$NF); print $NF}}')
            pct=$(awk -v d="$dimers" -v t="$total" 'BEGIN {{if(t>0) printf "%.4f", d/t*100; else print "NA"}}')
            echo -e "${{sample}}\\t${{total}}\\t${{with_adapters}}\\t${{dimers}}\\t${{pct}}" >> {output.tsv}
        done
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
if REGIONS_ENABLED:
    rule gc_depth:
        input:
            bams=expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
            bais=expand(os.path.join(BAM_DIR, "{sample}.bam.bai"), sample=SAMPLES),
        output:
            tsv=os.path.join(GC_DEPTH_DIR, "gc_coverage_summary.tsv"),
            png=os.path.join(GC_DEPTH_DIR, "gc_coverage.png"),
        params:
            script=os.path.join(workflow.basedir, config["gc_depth_script"]),
            bam_dir=BAM_DIR,
            ref=config["reference"],
            out_dir=GC_DEPTH_DIR,
            threads=config["threads"].get("gc_depth", 4),
            win=config.get("gc_depth_win", 10000),
            norm_bin=config.get("gc_depth_norm_bin", "40-50"),
        resources:
            mosdepth_lock=1,
        shell:
            """
            bash {params.script} \
                {params.bam_dir} \
                {params.ref} \
                {params.out_dir} \
                {params.threads} \
                {params.win} \
                {params.norm_bin}
            """


# -----------------------------------------------------
# GIAB Stratification regions analysis (--config regions=True)
# -----------------------------------------------------
if REGIONS_ENABLED:
    rule regions:
        input:
            bams=expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
            bais=expand(os.path.join(BAM_DIR, "{sample}.bam.bai"), sample=SAMPLES),
        output:
            tsv=os.path.join(REGIONS_DIR, "coverage_summary.tsv"),
            png=os.path.join(REGIONS_DIR, "strat_heatmap.png"),
        params:
            script=os.path.join(workflow.basedir, config["regions_script"]),
            bam_dir=BAM_DIR,
            bed_dir=config["giab_strats_dir"],
            out_dir=REGIONS_DIR,
            threads=config["threads"].get("regions", 4),
            beds=",".join(config.get("regions_beds", [])),
            order=",".join(config.get("regions_order", [])),
        resources:
            mosdepth_lock=1,
        shell:
            """
            mkdir -p {params.out_dir}
            REGIONS_BEDS="{params.beds}" \
            REGIONS_ORDER="{params.order}" \
            bash {params.script} \
                {params.bam_dir} \
                {params.bed_dir} \
                {params.out_dir} \
                {params.threads}
            """


# -----------------------------------------------------
# Chr coverage (только для TN5, samtools coverage)
# -----------------------------------------------------
if PROTOCOL == "TN5":
    rule chr_coverage:
        input:
            expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
        output:
            tsv=os.path.join(CHR_COV_DIR, "chr_coverage.tsv"),
        params:
            script=os.path.join(workflow.basedir, config["chr_coverage_script"]),
            bam_dir=BAM_DIR,
        shell:
            """
            mkdir -p $(dirname {output.tsv})
            bash {params.script} {params.bam_dir} {output.tsv}
            """
