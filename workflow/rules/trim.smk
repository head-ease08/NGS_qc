# =====================================================
# Trim rule: fastp с протокол-зависимыми адаптерами
# =====================================================
# Параметры fastp подставляются из config.yaml.protocols[PROTOCOL].fastp_extra
# Для SRSLY:  --adapter_sequence X --adapter_sequence_r2 Y
# Для остальных: --detect_adapter_for_pe
# SE-режим: --config layout=SE (нет R2, нет -I/-O)


if LAYOUT == "SE":
    rule fastp:
        """
        fastp на одном SE-образце.
        Выход:
          - {sample}/{sample}_R1_filt.fq.gz
          - {sample}/{sample}_fastp.json / .html / .log
        """
        input:
            r1=lambda wc: SAMPLES_DICT[wc.sample]["R1"],
        output:
            r1=os.path.join(RUN_DIR, "{sample}", "{sample}_R1_filt.fq.gz"),
            json=os.path.join(RUN_DIR, "{sample}", "{sample}_fastp.json"),
            html=os.path.join(RUN_DIR, "{sample}", "{sample}_fastp.html"),
        log:
            os.path.join(RUN_DIR, "{sample}", "{sample}_fastp.log"),
        params:
            extra=FASTP_EXTRA,
        threads: config["threads"]["fastp"]
        shell:
            """
            fastp \
                -i {input.r1} \
                -o {output.r1} \
                {params.extra} \
                --thread {threads} \
                --html {output.html} \
                --json {output.json} \
                2> {log}
            """

else:
    rule fastp:
        """
        fastp на одном PE-образце.
        Выход:
          - {sampledir}/{sample}_R1_filt.fq.gz
          - {sampledir}/{sample}_R2_filt.fq.gz
          - {sampledir}/{sample}_fastp.json / .html / .log
        """
        input:
            r1=lambda wc: SAMPLES_DICT[wc.sample]["R1"],
            r2=lambda wc: SAMPLES_DICT[wc.sample]["R2"],
        output:
            r1=os.path.join(RUN_DIR, "{sample}", "{sample}_R1_filt.fq.gz"),
            r2=os.path.join(RUN_DIR, "{sample}", "{sample}_R2_filt.fq.gz"),
            json=os.path.join(RUN_DIR, "{sample}", "{sample}_fastp.json"),
            html=os.path.join(RUN_DIR, "{sample}", "{sample}_fastp.html"),
        log:
            os.path.join(RUN_DIR, "{sample}", "{sample}_fastp.log"),
        params:
            extra=FASTP_EXTRA,
        threads: config["threads"]["fastp"]
        shell:
            """
            fastp \
                -i {input.r1} \
                -I {input.r2} \
                -o {output.r1} \
                -O {output.r2} \
                {params.extra} \
                --thread {threads} \
                --html {output.html} \
                --json {output.json} \
                2> {log}
            """
