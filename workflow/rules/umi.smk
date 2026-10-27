#
rule umi_extract:
    input:
        r1="fastq/{sample}_R1.fastq.gz",
        r2="fastq/{sample}_R2.fastq.gz",
    output:
        r1="work/{sample}/{sample}_R1.umi.fastq.gz",
        r2="work/{sample}/{sample}_R2.umi.fastq.gz",
    log:
        "work/{sample}/{sample}_umi_extract.log"
    params:
        pattern="NNNNNNNN",   # ПРОВЕРЬТЕ: длина и в каком риде лежит UMI в вашем протоколе
    shell:
        """
        umi_tools extract --bc-pattern={params.pattern} \
          --stdin={input.r1} --read2-in={input.r2} \
          --stdout={output.r1} --read2-out={output.r2} \
          --log={log}
        """

rule umi_dedup:
    input:
        bam={RUN_DIR}/bam_output/{sample}.bam",
        bai="{RUN_DIR}/bam_output/{sample}.bam.bai",
    output:
        bam="{UMI_DIR}/{sample}/{sample}.dedup.bam",
        per_umi="results/{sample}/{sample}_per_umi.tsv",
        per_pos="results/{sample}/{sample}_per_umi_per_position.tsv",
    log:
        "results/{sample}/{sample}_umi_tools_stat.txt"
    params:
        prefix="results/{sample}/{sample}"
    shell:
        """
        umi_tools dedup -I {input.bam} --paired \
          --method=directional \
          --output-stats={params.prefix} \
          --umi-separator=: \
          -S {output.bam} --log={log}
        """

rule mosdepth_before:
    input: bam="work/{sample}/{sample}.sorted.bam"
    output: "results/{sample}/{sample}.before.umidedup.mosdepth.summary.txt"
    params: prefix="results/{sample}/{sample}.before.umidedup"
    shell: "mosdepth {params.prefix} {input.bam}"

rule mosdepth_after:
    input: bam="work/{sample}/{sample}.dedup.bam"
    output: "results/{sample}/{sample}.after.umidedup.mosdepth.summary.txt"
    params: prefix="results/{sample}/{sample}.after.umidedup"
    shell: "mosdepth {params.prefix} {input.bam}"


rule report:
    input:
        expand("results/{sample}/{sample}_per_umi.tsv", sample=SAMPLES),
        expand("results/{sample}/{sample}.after.umidedup.mosdepth.summary.txt", sample=SAMPLES),
    output: "reports/COHORT.html"   # проверьте, какое имя реально пишет скрипт
    shell:
        "python umi_report.py aggregate --root results --glob '*/' --prefix COHORT --out reports"
