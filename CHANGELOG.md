# Changelog

Все заметные изменения пайплайна NGS_QC документируются в этом файле.

Формат основан на [Keep a Changelog](https://keepachangelog.com/ru/1.1.0/),
версионирование — [SemVer](https://semver.org/lang/ru/).

## [1.2.1]

### Добавлено

- Per-sample PNG-гистограммы insert size (`insert_size_output/{sample}_insert_size_dist.png`).
  Строятся в `insert_size_summary.py` из секции `## HISTOGRAM` Picard-отчёта
  (без второго прохода по BAM), высота/dpi согласованы с графиками
  `wga_metrics_output` (5", 150 dpi, `bbox_inches="tight"`).

### Изменено

- Somatic variant calling: **strelka2 → GATK Mutect2**.
  Strelka2 2.9.10 падает в tumor-only режиме (баг: "Requested indel
  error rates for sample index 1 when only 1 samples are defined"), а
  bioconda-пакет strelka2 требует python 2.7 — несовместим с pixi.
  Mutect2 работает в tumor-only из коробки и входит в `gatk4` (bioconda).
  - Новое правило `mutect2_somatic` (вместо `strelka2_somatic`);
  - Выход: `variant_calling_output/{sample}/mutect2/somatic.vcf.gz`
    (вместо `.../strelka2/results/variants/somatic.snvs.vcf.gz`);
  - Новое правило `gatk_reference_dict` — создаёт `.dict` рядом с
    референсом (требуется GATK, один раз);
  - `threads.strelka2` → `threads.mutect2` в config.yaml;
  - FFPE-постпроцессинг (`run_ffpe_post.py`) не изменился — он читает VCF
    через pysam (стандартные поля DP/AD/FILTER), формат Mutect2 совместим.

## [1.2.0]

### Добавлено

- Режим `sample_source=bam` — вариантколлинг из готовых BAM-файлов без
  upstream-шагов (QC / fastp / align / metrics / final / plots).
  - Образцы обнаруживаются по BAM-файлам в `bam_input_dir` (по умолчанию
    `run_dir/bam_output/`), имя образца = имя BAM без `.bam`;
  - BAI ищется рядом как `{sample}.bam.bai` или `{sample}.bai`;
  - upstream-модули не подключаются в Snakefile в этом режиме;
  - `rule all` требует только VCF (+ FFPE-выходы);
  - новые ключи конфига: `sample_source`, `bam_input_dir`, `bam_glob`;
  - правила `strelka2_somatic` / `freebayes_germline` / `ffpe_post` берут
    BAM/BAI из `SAMPLES_DICT` (BAM-режим) с fallback на `bam_output/`
    (fastq-режим, обратная совместимость).
- Warning в Snakefile при `sample_source=bam` без включённого вариантколлинга.
- Секция в README с примерами запуска вариантколлинга с FFPE-постпроцессингом
  и без.

## [1.1.0]

### Добавлено

- Флаг `biomaterial` в `config.yaml` (по умолчанию `gDNA`).
  При `biomaterial=FFPE` запускается постпроцессинг BAM-файлов.
- Variant calling (по умолчанию выключен):
  - `variant_calling.somatic` — strelka2 somatic workflow (tumor-only или
    tumor+normal через `variant_calling.normal_bam`);
  - `variant_calling.germline` — freebayes;
  - `variant_calling.panel_bed` — таргет-регионы для обоих коллеров.
- FFPE-постпроцессинг (`run_ffpe_post.py`) — правило `ffpe_post`:
  - FFPolish + MicroSEC + собственные pysam-метрики + композитный FINAL_STATUS;
  - все параметры MicroSEC sample info (read_length, adapters, organism,
    panel_name) и пути к тулзам (microsec_script, ffpolish_bin) берутся из
    `config["ffpe_post"]`;
  - пороги композитного скорера остаются дефолтными в скрипте;
  - выходы: `ffpe_post_output/{sample}/ffpe_post_report.tsv` +
    сводный `ffpe_post_output/ffpe_post_summary.tsv`;
  - поддержка conda env (`ffpe_post.conda_env`) для pysam/numpy/pandas/scipy;
  - поддержка отдельного R conda env (`ffpe_post.r_env`) для MicroSEC.R.
- Conda env YAML-файлы:
  - `workflow/envs/ffpe_post.yaml` — Python + pysam/numpy/pandas/scipy + samtools/htslib;
  - `workflow/envs/microsec.yaml` — R + Bioconductor (GenomicRanges, BSgenome.Hsapiens.UCSC.hg38).
- CLI-аргументы в `run_ffpe_post.py`: `--read-length`, `--adapter-r1/r2`,
  `--organism`, `--panel-name`, `--microsec-script`, `--ffpolish-bin`, `--r-env`.
- Колонки `FFPE_QC` и `FFPE_PassFail` в `final_metrics.tsv`
  (NA, если биоматериал не FFPE).
- Потоки `strelka2`, `freebayes`, `ffpe_post` в блок `threads:` конфига.
- Warning в Snakefile при `biomaterial=FFPE` без `variant_calling.somatic=True`.

## [1.0.0] — базовая версия

### Добавлено

- Базовый QC-пайплайн: FASTQ → fastp → BAM → метрики → сводная таблица.
- Обнаружение образцов по `sample_dir_glob` внутри `run_dir`.
- Поддержка PE/SE-режимов выравнивания (`layout: PE|SE`).
- Пресеты протоколов: `SRSLY`, `PGTNG`, `SG`, `PTA`, `MALBAC`, `TN5`
  (адаптеры fastp, подсчёт adapter dimers, индексные праймер-димеры).
- Пресеты генома: `human` (hg38) и `lambda` (контрольный фаг).
- Метрики:
  - FastQC + MultiQC (raw / filt);
  - samtools flagstat → `alignment_summary.tsv`;
  - WGA metrics (mosdepth) → `all_wga_metrics.tsv`;
  - MADP → `madp_summary.tsv`;
  - Insert size (Picard, PE only) → `insert_size_summary.tsv`
    + bulk-кривые `insert_size_all_samples.png`;
  - Adapter dimers (cutadapt) → `adapter_dimers_summary.tsv`;
  - GC content → `gc_content.tsv`;
  - Chr coverage (TN5 по умолчанию или `--config chr_coverage=True`)
    → `chr_coverage.tsv`.
- Опциональные анализы (`--config regions=True`):
  - покрытие по GIAB-стратификациям → `strat_analysis/`;
  - GC-bias покрытия → `gc_coverage_analysis/`.
- Lorenz-кривые (`--config lorenz=True`) → `lorenz_output/`.
- Bismark-метилирование (`--config bismark=True`) → `bismark_output/`.
- Сборка финальной таблицы `final/final_metrics.tsv`.
- QC-графики: `qc_strip_plots.png`, `coverage_stacked_bar.png`.
- Переопределение любого ключа конфига через `--config key=value`.