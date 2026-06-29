# =====================================================
# Align rule: вызов run_alignment_4run_names.sh как blackbox
# =====================================================
# Скрипт сам:
#  - находит *_filt.fq.gz во всех подпапках,
#  - выравнивает через bwa mem,
#  - складывает BAM в bam_output/ внутри run_dir,
#  - индексирует.
#
# Snakemake вызывает его один раз для всех образцов, и проверяет,
# что в bam_output/ появились все ожидаемые BAM.


rule alignment:
    """
    Blackbox-выравнивание всех образцов одним скриптом.
    """
    input:
        # все filt.fq.gz должны быть готовы
        r1=[os.path.join(SAMPLES_DICT[s]["dir"], f"{s}_R1_filt.fq.gz") for s in SAMPLES],
        r2=[os.path.join(SAMPLES_DICT[s]["dir"], f"{s}_R2_filt.fq.gz") for s in SAMPLES],
    output:
        # ожидаемые BAM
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
