# =====================================================
# QC rules: FastQC + MultiQC (до и после fastp)
# =====================================================
# SE-режим: fastqc_raw и fastqc_filt_v2 обрабатывают только R1.
# fastqc вызывается с --outdir, а не -o: в FastQC 0.13 (новый python-лаунчер)
# короткого -o больше нет, --outdir понимают и старые, и новые версии.
# MultiQC-правила закомментированы (отключены) в конце файла.


if LAYOUT == "SE":
    rule fastqc_raw:
        """FastQC на сыром R1 (SE)."""
        input:
            r1=lambda wc: SAMPLES_DICT[wc.sample]["R1"],
        output:
            r1_html=os.path.join(FASTQC_RAW_DIR, "{sample}_R1_fastqc.html"),
        params:
            outdir=FASTQC_RAW_DIR,
        threads: config["threads"]["fastqc"]
        shell:
            """
            mkdir -p {params.outdir}
            fastqc -t {threads} --outdir {params.outdir} {input.r1}
            cd {params.outdir}
            r1base=$(basename {input.r1} .fq.gz)_fastqc
            [ -e ${{r1base}}.html ] && ln -sf ${{r1base}}.html {wildcards.sample}_R1_fastqc.html || true
            [ -e ${{r1base}}.zip ] && ln -sf ${{r1base}}.zip {wildcards.sample}_R1_fastqc.zip || true
            """

else:
    rule fastqc_raw:
        """FastQC на сырых R1+R2 (PE)."""
        input:
            r1=lambda wc: SAMPLES_DICT[wc.sample]["R1"],
            r2=lambda wc: SAMPLES_DICT[wc.sample]["R2"],
        output:
            r1_html=os.path.join(FASTQC_RAW_DIR, "{sample}_R1_fastqc.html"),
            r2_html=os.path.join(FASTQC_RAW_DIR, "{sample}_R2_fastqc.html"),
        params:
            outdir=FASTQC_RAW_DIR,
        threads: config["threads"]["fastqc"]
        shell:
            """
            mkdir -p {params.outdir}
            fastqc -t {threads} --outdir {params.outdir} {input.r1} {input.r2}

            # FastQC берёт имя из basename файла, поэтому делаем симлинки.
            cd {params.outdir}
            r1base=$(basename {input.r1} .fq.gz)_fastqc
            r2base=$(basename {input.r2} .fq.gz)_fastqc
            [ -e ${{r1base}}.html ] && ln -sf ${{r1base}}.html {wildcards.sample}_R1_fastqc.html || true
            [ -e ${{r2base}}.html ] && ln -sf ${{r2base}}.html {wildcards.sample}_R2_fastqc.html || true
            [ -e ${{r1base}}.zip ] && ln -sf ${{r1base}}.zip {wildcards.sample}_R1_fastqc.zip || true
            [ -e ${{r2base}}.zip ] && ln -sf ${{r2base}}.zip {wildcards.sample}_R2_fastqc.zip || true
            """


rule fastqc_filt:
    """FastQC на отфильтрованных R1+R2 (PE, не используется напрямую — см. fastqc_filt_v2)."""
    input:
        r1=os.path.join("{sampledir}", "{sample}_R1_filt.fq.gz"),
        r2=os.path.join("{sampledir}", "{sample}_R2_filt.fq.gz"),
    output:
        r1_html=os.path.join(FASTQC_FILT_DIR, "{sample}_R1_filt_fastqc.html"),
        r2_html=os.path.join(FASTQC_FILT_DIR, "{sample}_R2_filt_fastqc.html"),
    params:
        outdir=FASTQC_FILT_DIR,
    threads: config["threads"]["fastqc"]
    shell:
        """
        mkdir -p {params.outdir}
        fastqc -t {threads} --outdir {params.outdir} {input.r1} {input.r2}
        """


if LAYOUT == "SE":
    rule fastqc_filt_v2:
        """FastQC на отфильтрованном R1 (SE)."""
        input:
            r1=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R1_filt.fq.gz"),
        output:
            flag=touch(os.path.join(FASTQC_FILT_DIR, ".{sample}.done")),
        params:
            outdir=FASTQC_FILT_DIR,
        threads: config["threads"]["fastqc"]
        shell:
            """
            mkdir -p {params.outdir}
            fastqc -t {threads} --outdir {params.outdir} {input.r1}
            """

else:
    rule fastqc_filt_v2:
        """FastQC на отфильтрованных R1+R2 (PE)."""
        input:
            r1=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R1_filt.fq.gz"),
            r2=lambda wc: os.path.join(SAMPLES_DICT[wc.sample]["dir"], f"{wc.sample}_R2_filt.fq.gz"),
        output:
            flag=touch(os.path.join(FASTQC_FILT_DIR, ".{sample}.done")),
        params:
            outdir=FASTQC_FILT_DIR,
        threads: config["threads"]["fastqc"]
        shell:
            """
            mkdir -p {params.outdir}
            fastqc -t {threads} --outdir {params.outdir} {input.r1} {input.r2}
            """


# -----------------------------------------------------
# MultiQC — ОТКЛЮЧЁН (правила закомментированы по запросу).
# Цели multiqc_*.html убраны из rule all в Snakefile.
# Чтобы вернуть — раскомментировать оба правила ниже и цели в rule all.
# -----------------------------------------------------

# if LAYOUT == "SE":
#     rule multiqc_raw:
#         """MultiQC на сырых FastQC (SE — только R1)."""
#         input:
#             expand(os.path.join(FASTQC_RAW_DIR, "{sample}_R1_fastqc.html"), sample=SAMPLES),
#         output:
#             html=os.path.join(MULTIQC_DIR, "multiqc_raw.html"),
#         params:
#             indir=FASTQC_RAW_DIR,
#             outdir=MULTIQC_DIR,
#         shell:
#             """
#             mkdir -p {params.outdir}
#             multiqc -n multiqc_raw -o {params.outdir} {params.indir}
#             """
#
# else:
#     rule multiqc_raw:
#         """MultiQC на сырых FastQC (PE — R1 + R2)."""
#         input:
#             expand(os.path.join(FASTQC_RAW_DIR, "{sample}_R1_fastqc.html"), sample=SAMPLES),
#             expand(os.path.join(FASTQC_RAW_DIR, "{sample}_R2_fastqc.html"), sample=SAMPLES),
#         output:
#             html=os.path.join(MULTIQC_DIR, "multiqc_raw.html"),
#         params:
#             indir=FASTQC_RAW_DIR,
#             outdir=MULTIQC_DIR,
#         shell:
#             """
#             mkdir -p {params.outdir}
#             multiqc -n multiqc_raw -o {params.outdir} {params.indir}
#             """
#
#
# rule multiqc_filt:
#     """MultiQC на отфильтрованных FastQC + fastp JSON (PE и SE)."""
#     input:
#         # FastQC на filt
#         expand(os.path.join(FASTQC_FILT_DIR, ".{sample}.done"), sample=SAMPLES),
#         # fastp JSON-ы тоже подхватятся multiqc'ом
#         [os.path.join(SAMPLES_DICT[s]["dir"], f"{s}_fastp.json") for s in SAMPLES],
#     output:
#         html=os.path.join(MULTIQC_DIR, "multiqc_filt.html"),
#     params:
#         indir1=FASTQC_FILT_DIR,
#         indir2=RUN_DIR,  # для fastp.json (они в подпапках образцов)
#         outdir=MULTIQC_DIR,
#     shell:
#         """
#         mkdir -p {params.outdir}
#         multiqc -n multiqc_filt -o {params.outdir} \
#             {params.indir1} {params.indir2}
#         """

