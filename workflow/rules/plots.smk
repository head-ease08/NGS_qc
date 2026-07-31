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
