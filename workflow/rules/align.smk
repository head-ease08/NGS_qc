# =====================================================
# Align rule: вызов alignment-скрипта как blackbox
# =====================================================
# PE: run_alignment_4run_names.sh — ищет *_R1_filt.fq.gz в подпапках
# SE: run_alignment_se.sh        — ищет *_filt.fq.gz в run_dir
#
# Оба скрипта вызываются из run_dir с аргументами: REFERENCE THREADS
# Ожидаемый результат в обоих случаях: bam_output/{sample}.bam[.bai]


if LAYOUT == "SE":
    rule alignment:
        """
        SE blackbox-выравнивание всех образцов через run_alignment_se.sh.
        """
        input:
            r1=[os.path.join(SAMPLES_DICT[s]["dir"], f"{s}_R1_filt.fq.gz") for s in SAMPLES],
        output:
            bams=expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
            bais=expand(os.path.join(BAM_DIR, "{sample}.bam.bai"), sample=SAMPLES),
        params:
            script=os.path.join(workflow.basedir, config.get("align_script_se", "scripts/run_alignment_se.sh")),
            run_dir=RUN_DIR,
            reference=config["reference"],
        threads: config["threads"]["align"]
        shell:
            """
            cd {params.run_dir}
            bash {params.script} {params.reference} {threads}
            """

else:
    rule alignment:
        """
        PE blackbox-выравнивание всех образцов через run_alignment_4run_names.sh.
        """
        input:
            r1=[os.path.join(SAMPLES_DICT[s]["dir"], f"{s}_R1_filt.fq.gz") for s in SAMPLES],
            r2=[os.path.join(SAMPLES_DICT[s]["dir"], f"{s}_R2_filt.fq.gz") for s in SAMPLES],
        output:
            bams=expand(os.path.join(BAM_DIR, "{sample}.bam"), sample=SAMPLES),
            bais=expand(os.path.join(BAM_DIR, "{sample}.bam.bai"), sample=SAMPLES),
        params:
            script=os.path.join(workflow.basedir, config["align_script"]),
            run_dir=RUN_DIR,
            reference=config["reference"],
        threads: config["threads"]["align"]
        shell:
            """
            cd {params.run_dir}
            bash {params.script} {params.reference} {threads}
            """


# Альтернативное правило: индексация по одной BAM, если align_script не индексирует сам.
# (раскомментируй и используй вместо `bais` в alignment, если нужно).
rule samtools_index:
    input:
        bam=os.path.join(BAM_DIR, "{sample}.bam"),
    output:
        bai=os.path.join(BAM_DIR, "{sample}.bam.bai"),
    threads: 4
    shell:
        "samtools index -@ {threads} {input.bam}"
