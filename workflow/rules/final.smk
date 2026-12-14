# =====================================================
# Финальная таблица: сборка всех метрик в одну
# =====================================================
# SE-режим: insert_size пропускается (PE-специфичная метрика).
# Дубликаты: Reads duplicated_% (fastp, по последовательности) +
# Dup_markdup_% / Optical_dup_% / Expected_random_dup_% / Excess_dup_%
# (markdup_summary.tsv). Для PCR-free + SE порог дубликатов считается по
# Excess_dup_%, а не по fastp (см. build_final_table.evaluate_result).


rule final_table:
    input:
        flagstat=os.path.join(FLAGSTAT_DIR, "alignment_summary.tsv"),
        markdup=os.path.join(FLAGSTAT_DIR, "markdup_summary.tsv"),
        wga=os.path.join(WGA_DIR, "all_wga_metrics.tsv"),
        madp=os.path.join(MADP_DIR, "madp_summary.tsv"),
        insert_size=(
            [os.path.join(INSERT_DIR, "insert_size_summary.tsv")] if LAYOUT == "PE" else []
        ),
        overlap=(
            [os.path.join(OVERLAP_DIR, "overlap_summary.tsv")] if LAYOUT == "PE" else []
        ),
        dimers=os.path.join(DIMERS_DIR, "adapter_dimers_summary.tsv"),
        gc=os.path.join(GC_DIR, "gc_content.tsv"),
        # FFPE post summary (опционально, только при biomaterial=FFPE + somatic)
        ffpe=(
            [os.path.join(FFPE_DIR, "ffpe_post_summary.tsv")]
            if (FFPE_ENABLED and VC_SOMATIC_ENABLED) else []
        ),
        # fastp JSON для каждого образца
        fastp_json=[os.path.join(SAMPLES_DICT[s]["dir"], f"{s}_fastp.json") for s in SAMPLES],
    output:
        tsv=os.path.join(FINAL_DIR, "final_metrics.tsv"),
    params:
        script=os.path.join(workflow.basedir, config["final_table_script"]),
        run_dir=RUN_DIR,
        insert_size_arg=(
            f'--insert_size {os.path.join(INSERT_DIR, "insert_size_summary.tsv")}'
            if LAYOUT == "PE" else ""
        ),
        overlap_arg=(
            f'--overlap {os.path.join(OVERLAP_DIR, "overlap_summary.tsv")}'
            if LAYOUT == "PE" else ""
        ),
        ffpe_arg=(
            f'--ffpe {os.path.join(FFPE_DIR, "ffpe_post_summary.tsv")}'
            if (FFPE_ENABLED and VC_SOMATIC_ENABLED) else ""
        ),
        pcr_free_arg=("--pcr_free" if PCR_FREE else ""),
    shell:
        """
        mkdir -p $(dirname {output.tsv})
        python {params.script} \
            --flagstat {input.flagstat} \
            --markdup {input.markdup} \
            --layout {LAYOUT} \
            {params.pcr_free_arg} \
            --pcr_free_excess_dup_max {PCR_FREE_EXCESS_DUP_MAX} \
            --wga {input.wga} \
            --madp {input.madp} \
            {params.insert_size_arg} \
            {params.overlap_arg} \
            --dimers {input.dimers} \
            --gc {input.gc} \
            {params.ffpe_arg} \
            --run_dir {params.run_dir} \
            --out {output.tsv}
        """
