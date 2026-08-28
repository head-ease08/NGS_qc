# workflow/rules/lorenz.smk

LORENZ_DIR = os.path.join(RUN_DIR, "lorenz_output")

ALL_BAMS = expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES)

rule lorenz:
    input:
        bams = ALL_BAMS,
        bais = expand(os.path.join(BAM_DIR, "{sample}.bam.bai"), sample=SAMPLES),
    output:
        csv  = os.path.join(LORENZ_DIR, "roc_summary.csv"),
        flag = touch(os.path.join(LORENZ_DIR, ".done")),
    params:
        control = config["lorenz_control_bam"],
        outdir  = LORENZ_DIR,
        script  = config["lorenz_script"],
    threads: 4
    shell:
        """
        python {params.script} \
            --samples {input.bams} \
            --control {params.control} \
            --output {params.outdir}
        """