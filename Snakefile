# =====================================================
# Snakemake pipeline: QC -> fastp -> align -> metrics -> table
# =====================================================
# Запуск:
#   snakemake --cores 64 --use-conda     (если есть env-ы)
#   snakemake --cores 64                  (если всё установлено глобально)
#   snakemake -n                          (dry-run - покажет план)
#   snakemake --rulegraph | dot -Tpng > graph.png   (визуализация)

import os
import glob

configfile: "config.yaml"

# На сервере с сетевым диском файлы могут появляться с задержкой.
# Используй флаг командной строки:  snakemake --latency-wait 60 ...
# (in-Snakefile директива 'latency-wait:' поддерживается не во всех версиях Snakemake)

# -----------------------------------------------------
# Sample discovery
# -----------------------------------------------------
RUN_DIR = config["run_dir"]
SAMPLE_GLOB = config["sample_dir_glob"]
R1_GLOB = config["r1_glob"]
R2_GLOB = config["r2_glob"]
EXCLUDE = config.get("exclude_patterns", ["_filt", "_trimmo", "_unpaired"])
LAYOUT = config.get("layout", "PE")

# Источник образцов: "fastq" (по умолчанию) или "bam".
# При sample_source=bam образцы обнаруживаются по готовым BAM-файлам
# (без upstream QC/align-шагов) — для запуска только вариантколлинга
# (+ опционально FFPE-постпроцессинг) из существующих BAMов.
SAMPLE_SOURCE = str(config.get("sample_source", "fastq")).lower()
if SAMPLE_SOURCE not in ("fastq", "bam"):
    raise ValueError(
        f"Неизвестный sample_source='{SAMPLE_SOURCE}'. Допустимо: 'fastq' | 'bam'."
    )


def _is_raw(filename):
    """True if filename is a raw fq (none of exclude patterns)."""
    base = os.path.basename(filename)
    return not any(p in base for p in EXCLUDE)


def discover_samples():
    """
    Returns dict: sample_name -> entry.
    При sample_source='fastq' (по умолчанию): entry = {"dir", "R1", "R2"}.
    При sample_source='bam': entry = {"bam": <path to source BAM>}.
    """
    if SAMPLE_SOURCE == "bam":
        bam_dir = config.get("bam_input_dir", "") or os.path.join(RUN_DIR, "bam_output")
        bam_glob = config.get("bam_glob", "*.bam")
        samples = {}
        for bam in sorted(glob.glob(os.path.join(bam_dir, bam_glob))):
            if not os.path.isfile(bam):
                continue
            name = os.path.basename(bam)
            if not name.endswith(".bam"):
                continue
            name = name[:-4]
            entry = {"bam": bam}
            # BAI рядом с BAMом (любое из стандартных имён).
            for bai in (bam + ".bai", bam[:-4] + ".bai"):
                if os.path.exists(bai):
                    entry["bai"] = bai
                    break
            samples[name] = entry
        return samples

    # --- fastq-режим (оригинальная логика) ---
    samples = {}
    sample_dirs = sorted(glob.glob(os.path.join(RUN_DIR, SAMPLE_GLOB)))
    for d in sample_dirs:
        if not os.path.isdir(d):
            continue
        name = os.path.basename(d)
        r1_candidates = [f for f in glob.glob(os.path.join(d, R1_GLOB)) if _is_raw(f)]
        if not r1_candidates:
            print(f"WARNING: {name} - no raw R1, skipping")
            continue
        entry = {"dir": d, "R1": r1_candidates[0]}
        if LAYOUT == "PE":
            r2_candidates = [f for f in glob.glob(os.path.join(d, R2_GLOB)) if _is_raw(f)]
            if not r2_candidates:
                print(f"WARNING: {name} - no raw R2, skipping")
                continue
            entry["R2"] = r2_candidates[0]
        samples[name] = entry
    return samples


SAMPLES_DICT = discover_samples()
SAMPLES = list(SAMPLES_DICT.keys())

if not SAMPLES:
    if SAMPLE_SOURCE == "bam":
        bam_dir = config.get("bam_input_dir", "") or os.path.join(RUN_DIR, "bam_output")
        raise ValueError(
            f"No BAM samples found in {bam_dir} "
            f"(bam_glob={config.get('bam_glob', '*.bam')})"
        )
    raise ValueError(f"No samples found in {RUN_DIR} matching {SAMPLE_GLOB}")

print(f"=== Discovered {len(SAMPLES)} samples ===")
for s in SAMPLES:
    print(f"  {s}")

# -----------------------------------------------------
# Protocol config
# -----------------------------------------------------
PROTOCOL = config["protocol"]
PROTOCOL_CFG = config["protocols"][PROTOCOL]
FASTP_EXTRA = PROTOCOL_CFG["fastp_extra"]
DIMER_ADAPTER_SEQ = PROTOCOL_CFG["dimer_adapter_seq"]
# Доп. метрика: индексные праймер-димеры. Пусто, если протокол её не задаёт
# (см. protocols.*.index_primer_seq в config.yaml). Праймер-димер = праймер
# на позиции 1 + dimer_adapter_seq в окне PRIMER_DIMER_WINDOW_BP после него
# (см. calc_adapters_new.sh) - иначе это просто нормальный праймированный
# геномный рид, а не димер.
INDEX_PRIMER_SEQ = PROTOCOL_CFG.get("index_primer_seq", "")
PRIMER_DIMER_WINDOW_BP = PROTOCOL_CFG.get("primer_dimer_window_bp", 60)
# PCR-free протокол (см. protocols.*.pcr_free): меняет QC-порог дубликатов
# в final_metrics.tsv для SE (ожидаемые случайные совпадения вместо fastp 30%).
PCR_FREE = str(PROTOCOL_CFG.get("pcr_free", False)).strip().lower() in ("true", "1", "yes")
_MARKDUP_CFG = config.get("markdup", {}) or {}
MARKDUP_OPTICAL_DISTANCE = int(_MARKDUP_CFG.get("optical_distance", 0))
PCR_FREE_EXCESS_DUP_MAX = float(_MARKDUP_CFG.get("pcr_free_excess_dup_max", 10))
# samtools sort внутри align-скриптов (см. align_sort в config.yaml)
_ALIGN_SORT_CFG = config.get("align_sort", {}) or {}
ALIGN_SORT_THREADS = int(_ALIGN_SORT_CFG.get("threads", 4))
ALIGN_SORT_MEM_MB = int(_ALIGN_SORT_CFG.get("mem_per_thread_mb", 2048))
# Пиковая память одного alignment: sort (резервируется целиком) + bwa-mem2
ALIGN_MEM_MB = ALIGN_SORT_THREADS * ALIGN_SORT_MEM_MB + int(config.get("align_bwa_mem_mb", 16000))

# -----------------------------------------------------
# Genome preset (аналогично protocol выше - выбор референса/бинов/regex)
# -----------------------------------------------------
# Переопределить без правки файла: snakemake --config genome=lambda
GENOME = config.get("genome", "human")
GENOMES_CFG = config.get("genomes", {})
if GENOME not in GENOMES_CFG:
    raise ValueError(
        f"Неизвестный пресет genome='{GENOME}'. "
        f"Доступные пресеты в config['genomes']: {list(GENOMES_CFG)}"
    )
_genome_cfg = GENOMES_CFG[GENOME]
# os.path.join с абсолютным вторым аргументом просто возвращает его как есть -
# безопасно и для абсолютных путей (human: /media/...), и для путей рядом
# с пайплайном (lambda: "resources/lambda/...").
config["reference"] = os.path.join(workflow.basedir, _genome_cfg["reference"])
config["genome_bins_bed"] = os.path.join(workflow.basedir, _genome_cfg["genome_bins_bed"])
config["chrom_regex"] = _genome_cfg.get("chrom_regex", "^chr([0-9]{1,2}|X|Y|M)$")

print(f"=== Genome preset: {GENOME} ===")
print(f"  reference: {config['reference']}")
print(f"  genome_bins_bed: {config['genome_bins_bed']}")

# bismark / lorenz / regions (GIAB-стратификации) заточены под человеческий
# геном (hg38) - предупреждаем, если их явно включили не для genome=human.
if GENOME != "human":
    _human_only_flags = {
        "bismark": "bismark (метилирование, SPET/hg38)",
        "lorenz": "lorenz (контрольный BAM/BED заточены под hg38 exome)",
        "regions": "regions (GIAB-стратификации GRCh38)",
    }
    for _flag, _label in _human_only_flags.items():
        if str(config.get(_flag, "false")).lower() in ("true", "1", "yes"):
            print(
                f"WARNING: --config {_flag}=True вместе с genome={GENOME} - "
                f"модуль '{_label}' рассчитан на человеческий геном, результат, "
                f"скорее всего, будет бессмысленным или упадёт с ошибкой."
            )

# -----------------------------------------------------
# Output directories (внутри RUN_DIR)
# -----------------------------------------------------
FASTQC_RAW_DIR = os.path.join(RUN_DIR, "fastqc_raw")
FASTQC_FILT_DIR = os.path.join(RUN_DIR, "fastqc_filt")
MULTIQC_DIR = os.path.join(RUN_DIR, "multiqc")
BAM_DIR = os.path.join(RUN_DIR, "bam_output")
FLAGSTAT_DIR = os.path.join(RUN_DIR, "flagstat_output")
WGA_DIR = os.path.join(RUN_DIR, "wga_metrics_output")
MADP_DIR = os.path.join(RUN_DIR, "madp_output")
INSERT_DIR = os.path.join(RUN_DIR, "insert_size_output")
DIMERS_DIR = os.path.join(RUN_DIR, "adapter_dimers_output")
GC_DIR = os.path.join(RUN_DIR, "gc_output")
# Overlap (R1/R2 overlap) — PE-специфичная метрика, только при layout=PE
OVERLAP_DIR = os.path.join(RUN_DIR, "overlap_output")
CHR_COV_DIR = os.path.join(RUN_DIR, "chr_coverage_output")
FINAL_DIR = os.path.join(RUN_DIR, "final")
REGIONS_DIR = os.path.join(RUN_DIR, "strat_analysis")
LORENZ_DIR = os.path.join(RUN_DIR, "lorenz_output")
BISMARK_DIR = os.path.join(RUN_DIR, "bismark_output")
VC_DIR = os.path.join(RUN_DIR, "variant_calling_output")
FFPE_DIR = os.path.join(RUN_DIR, "ffpe_post_output")
UMI_DIR = os.path.join(RUN_DIR, "umi_output")

# Conditional targets — chr coverage (per-chromosome depth/width table).
# По умолчанию 'auto': включается только для TN5.
# Переопределить:  --config chr_coverage=True  (любой протокол)
#                  --config chr_coverage=False (выключить даже для TN5)
_CHR_COV_CFG = str(config.get("chr_coverage", "auto")).lower()
if _CHR_COV_CFG in ("true", "1", "yes"):
    CHR_COV_ENABLED = True
elif _CHR_COV_CFG in ("false", "0", "no"):
    CHR_COV_ENABLED = False
else:  # 'auto' или любое другое значение
    CHR_COV_ENABLED = (PROTOCOL == "TN5")

CHR_COV_TARGETS = (
    [os.path.join(CHR_COV_DIR, "chr_coverage.tsv")] if CHR_COV_ENABLED else []
)

# Insert size is a PE-only metric (requires read pairs)
INSERT_SIZE_TARGETS = (
    [os.path.join(INSERT_DIR, "insert_size_summary.tsv")] if LAYOUT == "PE" else []
)

# Bulk insert size plot: кривые всех образцов на одном графике (PE only)
BULK_INSERT_TARGETS = (
    [os.path.join(FINAL_DIR, "insert_size_all_samples.png")] if LAYOUT == "PE" else []
)

# Overlap (R1/R2 overlap) — сводная таблица, PE only
OVERLAP_TARGETS = (
    [os.path.join(OVERLAP_DIR, "overlap_summary.tsv")] if LAYOUT == "PE" else []
)

# Оба дополнительных анализа включаются одним флагом: --config regions=True
REGIONS_ENABLED = str(config.get("regions", "false")).lower() in ("true", "1", "yes")

GC_DEPTH_DIR = os.path.join(RUN_DIR, "gc_coverage_analysis")
GC_DEPTH_TARGETS = (
    [
        os.path.join(GC_DEPTH_DIR, "gc_coverage_summary.tsv"),
        os.path.join(GC_DEPTH_DIR, "gc_coverage.png"),
    ]
    if REGIONS_ENABLED
    else []
)

REGIONS_TARGETS = (
    [
        os.path.join(REGIONS_DIR, "coverage_summary.tsv"),
        os.path.join(REGIONS_DIR, "strat_heatmap.png"),
    ]
    if REGIONS_ENABLED
    else []
)

# Lorenz calculations
LORENZ_ENABLED = str(config.get("lorenz", "false")).lower() in ("true", "1", "yes")
LORENZ_TARGETS = (
    [os.path.join(LORENZ_DIR, "roc_summary.csv")]
    if LORENZ_ENABLED else []
)

# Bismark methylation analysis
# Bismark methylation analysis
BISMARK_ENABLED = str(config.get("bismark", "false")).lower() in ("true","1","yes")
BISMARK_TARGETS = (
    expand(os.path.join(BISMARK_DIR, "{sample}", "bismark_summary_report.html"),
    sample=SAMPLES
    )
    if BISMARK_ENABLED else []
)

# ========================================
# UMI analysis
# ========================================
_UMI_CFG = config.get("umi", {})
UMI_ENABLED = str(_UMI_CFG.get("enabled", False)).lower() in ("true", "1", "yes")
_umi_extract = str(_UMI_CFG.get("extract_with_fastp", True)).strip().lower()
if _umi_extract not in ("true", "false", "1", "0", "yes", "no"):
    raise ValueError("umi.extract_with_fastp должен быть true или false")
UMI_EXTRACT_WITH_FASTP = _umi_extract in ("true", "1", "yes")
UMI_PREFIX = _UMI_CFG.get("prefix", "COHORT")
UMI_REPORT = os.path.join(UMI_DIR, f"{UMI_PREFIX}_aggregate_report_v3_3.html")
UMI_TARGETS = [UMI_REPORT] if UMI_ENABLED else []

if UMI_ENABLED and UMI_EXTRACT_WITH_FASTP:
    # fastp вырежет UMI из рида и допишет его в имя рида
    FASTP_EXTRA = FASTP_EXTRA + (
        f" --umi --umi_loc={_UMI_CFG.get('loc', 'read1')}"
        f" --umi_len={_UMI_CFG.get('len', 9)}"
    )
# -----------------------------------------------------
# Variant calling + FFPE post-processing
# -----------------------------------------------------
BIOMATERIAL = str(config.get("biomaterial", "gDNA")).lower()
FFPE_ENABLED = (BIOMATERIAL == "ffpe")

_VC_CFG = config.get("variant_calling", {})
VC_SOMATIC_ENABLED = str(_VC_CFG.get("somatic", False)).lower() in ("true", "1", "yes")
VC_GERMLINE_ENABLED = str(_VC_CFG.get("germline", False)).lower() in ("true", "1", "yes")

# FFPE post требует somatic VCF от Mutect2
if FFPE_ENABLED and not VC_SOMATIC_ENABLED:
    print("WARNING: biomaterial=FFPE но variant_calling.somatic=False — "
          "FFPE-постпроцессинг не запустится (нужен somatic VCF от Mutect2). "
          "Добавь --config variant_calling.somatic=True")

VC_SOMATIC_TARGETS = (
    expand(os.path.join(VC_DIR, "{sample}", "mutect2", "somatic.vcf.gz"),
           sample=SAMPLES)
    if VC_SOMATIC_ENABLED else []
)

VC_GERMLINE_TARGETS = (
    expand(os.path.join(VC_DIR, "{sample}", "freebayes.vcf"), sample=SAMPLES)
    if VC_GERMLINE_ENABLED else []
)

FFPE_TARGETS = (
    [os.path.join(FFPE_DIR, "ffpe_post_summary.tsv")]
    if (FFPE_ENABLED and VC_SOMATIC_ENABLED) else []
)

# -----------------------------------------------------
# BAM-mode: вариантколлинг из готовых BAMов (sample_source=bam)
# -----------------------------------------------------
# В этом режиме upstream-шаги (QC/fastp/align/metrics/final/plots)
# пропускаются — rule all требует только VCF (+ FFPE-выходы).
BAM_MODE = (SAMPLE_SOURCE == "bam")

# Каталог-источник BAMов при sample_source=bam (для правила import_bam).
BAM_INPUT_DIR = config.get("bam_input_dir", "") or os.path.join(RUN_DIR, "bam_output")

# В BAM-режиме без вариантколлинга делать нечего — предупредим.
if BAM_MODE and not (VC_SOMATIC_ENABLED or VC_GERMLINE_ENABLED):
    print(
        "WARNING: sample_source=bam но variant_calling.somatic=False и "
        "variant_calling.germline=False — запускать нечего. Добавь "
        "--config variant_calling.somatic=True (или germline=True)."
    )

# -----------------------------------------------------
# Include rules
# -----------------------------------------------------
# В BAM-режиме (sample_source=bam) upstream-модули (QC/fastp/align/
# metrics/final/plots/bismark/lorenz) не подключаются — они требуют
# FASTQ-derived артефактов (SAMPLES_DICT[s]["dir"], _filt.fq.gz, fastp.json)
# и упали бы при парсинге. Подключаются только вариантколлинг + FFPE.
if not BAM_MODE:
    include: "workflow/rules/qc.smk"
    include: "workflow/rules/trim.smk"
    include: "workflow/rules/align.smk"
    include: "workflow/rules/metrics.smk"
    include: "workflow/rules/final.smk"
    include: "workflow/rules/plots.smk"
    include: "workflow/rules/lorenz.smk"
    include: "workflow/rules/bismark.smk"
    if UMI_ENABLED:
        include: "workflow/rules/umi.smk"
include: "workflow/rules/variant_calling.smk"
include: "workflow/rules/ffpe_post.smk"


# -----------------------------------------------------
# Target rule (что должно быть в итоге)
# -----------------------------------------------------
rule all:
    input:
        # --- BAM-mode: только вариантколлинг (+ FFPE) из готовых BAMов ---
        *VC_SOMATIC_TARGETS,
        *VC_GERMLINE_TARGETS,
        *FFPE_TARGETS,
        # --- полный пайплайн (fastq-режим): QC + align + metrics + final ---
        *([] if BAM_MODE else [
            # FastQC: сырые риды + отфильтрованные (MultiQC отключён)
            expand(os.path.join(FASTQC_FILT_DIR, ".{sample}.done"), sample=SAMPLES),
            # Было: MultiQC-отчёты (правила закомментированы в qc.smk)
            # os.path.join(MULTIQC_DIR, "multiqc_raw.html"),
            # os.path.join(MULTIQC_DIR, "multiqc_filt.html"),
            # Aligned + indexed BAMs
            expand(os.path.join(BAM_DIR, "{sample}.bam.bai"), sample=SAMPLES),
            # Per-sample metrics
            os.path.join(FLAGSTAT_DIR, "alignment_summary.tsv"),
            os.path.join(WGA_DIR, "all_wga_metrics.tsv"),
            os.path.join(MADP_DIR, "madp_summary.tsv"),
            *INSERT_SIZE_TARGETS,
            *OVERLAP_TARGETS,
            os.path.join(DIMERS_DIR, "adapter_dimers_summary.tsv"),
            os.path.join(GC_DIR, "gc_content.tsv"),
            *CHR_COV_TARGETS,
            *GC_DEPTH_TARGETS,
            *REGIONS_TARGETS,
            # Final assembled table
            os.path.join(FINAL_DIR, "final_metrics.tsv"),
            # QC-графики
            os.path.join(FINAL_DIR, "qc_strip_plots.png"),
            os.path.join(FINAL_DIR, "coverage_stacked_bar.png"),
            *BULK_INSERT_TARGETS,
            *LORENZ_TARGETS,
            *BISMARK_TARGETS,
            *UMI_TARGETS
        ]),
