

rule bismark_align:
    input:
        r1=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R1_filt.fq.gz"),
        r2=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R2_filt.fq.gz"),

    output:
        report=os.path.join(BISMARK_DIR, "{sample}", "bismark_summary_report.html")

    params:
        script=os.path.join(workflow.basedir, config["bismark_script"]),
        outdir=BISMARK_DIR,
        reference=config["bismark_reference"],
    threads: config["threads"].get("bismark")
    shell:
        """
        bash {params.script} {params.reference} {input.r1} {input.r2} {params.outdir} {wildcards.sample} {threads}
        """
