# =====================================================
# Plot rules: сводные графики по всему рану
# =====================================================
# Оба скрипта раньше были standalone heredoc с захардкоженными путями -
# теперь обычные python-скрипты с argparse, выход кладём в final/.


rule qc_scatter_plots:
    """Strip-plot по 6 QC-метрикам (Mean_Coverage, MADP_%, дубликаты, dimers и т.п.)."""
    input:
        tsv=os.path.join(FINAL_DIR, "final_metrics.tsv"),
    output:
        png=os.path.join(FINAL_DIR, "qc_strip_plots.png"),
    params:
        script=os.path.join(workflow.basedir, config["scatter_plots_script"]),
    shell:
        "python3 {params.script} --tsv {input.tsv} --out {output.png}"


rule coverage_stacked_bar:
    """Stacked bar: доля баз по диапазонам глубины покрытия, по всем образцам."""
    input:
        tsv=os.path.join(WGA_DIR, "all_wga_metrics.tsv"),
    output:
        png=os.path.join(FINAL_DIR, "coverage_stacked_bar.png"),
    params:
        script=os.path.join(workflow.basedir, config["mass_plot_script"]),
    shell:
        """
        mkdir -p {FINAL_DIR}
        python3 {params.script} --tsv {input.tsv} --out {output.png}
        """


if LAYOUT == "PE":
    rule bulk_insert_size_plot:
        """Insert size distribution: кривые ВСЕХ образцов на одном графике.
        Читает Picard *_insert_metrics.txt (выход rule insert_size).
        Выход кладём в final/ (сводный график по рану)."""
        input:
            metrics=expand(os.path.join(INSERT_DIR, "{sample}_insert_metrics.txt"), sample=SAMPLES),
        output:
            png=os.path.join(FINAL_DIR, "insert_size_all_samples.png"),
        params:
            script=os.path.join(workflow.basedir, config["bulk_insert_size_script"]),
            outdir=INSERT_DIR,
            xlim=config.get("insert_size_xlim", 800),
        shell:
            """
            mkdir -p $(dirname {output.png})
            python3 {params.script} --indir {params.outdir} --out {output.png} \
                --xlim {params.xlim}
            """
