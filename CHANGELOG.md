# Changelog

Все заметные изменения пайплайна NGS_QC документируются в этом файле.

Формат основан на [Keep a Changelog](https://keepachangelog.com/ru/1.1.0/),
версионирование — [SemVer](https://semver.org/lang/ru/).

## [Unreleased]

### Добавлено

- В README добавлено подробное описание всех колонок `final_metrics.tsv`,
  включая источники, единицы измерения, условия применимости и пороги QC.
- Дубликаты по выравниванию и PCR-free (протокол `SG`):
  - `samtools markdup` в align-скриптах пишет статистику
    (`bam_output/{sample}.markdup_stats.txt`, `-f`) и выделяет оптические
    дубликаты (`-d markdup.optical_distance`, по умолчанию 2500 для
    patterned flow cell). Требует samtools >= 1.10. Существующие раны
    перевыравниваются (новый выход правила `alignment`).
  - Правило `markdup_summary` + `scripts/markdup_summary.py` ->
    `flagstat_output/markdup_summary.tsv`.
  - Новые колонки `final_metrics.tsv`: `Dup_markdup_%`, `Optical_dup_%`,
    `Expected_random_dup_%`, `Excess_dup_%` (последние две - только SE).
  - `protocols.SG.pcr_free: true`. Для PCR-free + SE порог
    `Reads duplicated_% < 30` (fastp) заменён на
    `Excess_dup_% < markdup.pcr_free_excess_dup_max` (по умолчанию 10,
    предварительный). Для PE и остальных протоколов пороги прежние.
- `scripts/webui.py` — минимальный веб-интерфейс (stdlib, без новых
  зависимостей) для запуска пайплайна на сервере: опциональное копирование
  исходной папки из `/mnt/RnD` (`cp -r`) в указанный путь, форма с основными
  флагами/пресетами + поле доп. `--config`, запуск `snakemake` в фоне с
  живым логом, скачивание `final/` (zip) и UMI HTML-отчёта
  (`umi_output/*_aggregate_report_v3_3.html`). Опциональное e-mail
  уведомление по завершении (SMTP через env `WEBUI_SMTP_*`).
- `umi.extract_with_fastp: false` позволяет дедуплицировать UMI, уже
  присутствующие в именах исходных ридов, без добавления флагов извлечения
  UMI в fastp. По умолчанию `true`: прежнее поведение сохранено.
- Метрика overlap (доля пар R1/R2 с перекрывающимися выравниваниями +
  средняя длина перекрытия, `scripts/overlap.py`), только PE. Per-sample
  правило `overlap` + сводное `overlap_summary` (`workflow/rules/metrics.smk`);
  выходы в `overlap_output/`. В `final_metrics.tsv` добавлены колонки
  `Overlap_%` и `Mean_Overlap_Length` справа от `MADP_%` (через
  `--overlap` в `build_final_table.py`). При `layout=SE` метрика выключена.
- `scripts/wga_metrics_from_dist.py` — пересчёт WGA-метрик из уже
  существующих `mosdepth` `*.summary.txt` + `*.global.dist.txt` (доли и
  статистики взвешены по основаниям, знаменатель — полная длина референса
  по `samtools idxstats`/`.fai`). Нужен, т.к. `calculate_wga_metrics.py`
  парсит `per-base.bed.gz` как «строка = основание», хотя mosdepth пишет
  его в run-length, из-за чего `Total_Bases`/`%_Bases_*`/`Mean`/`Std`/
  `Fold_80` считались по числу интервалов, а не по основаниям.

### Изменено

- `alignment`: память `samtools sort` вынесена в config (`align_sort.threads`,
  `align_sort.mem_per_thread_mb`) вместо захардкоженных `-@ 4 -m 4G`. sort
  резервирует `threads * mem` одним блоком при старте (было 16 ГБ на образец),
  при нехватке падал с `couldn't allocate memory for bam_mem`. По умолчанию
  4 x 2048 МБ. Правило получило `resources.mem_mb` (sort + `align_bwa_mem_mb`),
  ограничивается через `--resources mem_mb=N`.
- FastQC вызывается с `--outdir` вместо `-o` (`workflow/rules/qc.smk`): в
  FastQC 0.13 (в pixi.lock) короткий `-o` убран, правила падали с
  `unrecognized arguments: -o`.
- Мок-ран `resources/lambda/mock_run/` (2 образца, 2000 пар ридов на lambda)
  для быстрой проверки (PE; для SE добавить `layout=SE`):
  `pixi run snakemake --cores 8 --config run_dir=resources/lambda/mock_run genome=lambda picard_jar=.pixi/envs/default/share/picard-2.20.4-0/picard.jar`
  (`picard_jar` по умолчанию - серверный путь, локально берём jar из pixi).

- Сводный график insert size (`insert_size_all_samples.png`, PE) теперь
  сохраняется в `final/` (вместо `insert_size_output/`); правило
  `bulk_insert_size_plot` и цель `BULK_INSERT_TARGETS` обновлены.
- `scripts/wga_metrics_from_dist.py`: счётчики оснований берутся из
  `per-base.bed.gz` (вес строки `end - start`), а не из `global.dist`.
  mosdepth пишет доли в `global.dist` с двумя знаками, т.е. с шагом ~1 %
  генома (~30 млн оснований): у разных образцов одного протокола
  `Total_Bases`, `Bases_0x`, `%_Bases_*` и `Reported_Length` совпадали
  до единицы, хотя метрики разные. `global.dist` остался fallback'ом
  с предупреждением. `Σdepth` из per-base сверяется с `summary`;
  `Total_Bases` берётся напрямую из точного счётчика ≥1x.
- MultiQC отключён: правила `multiqc_raw` / `multiqc_filt`
  (`workflow/rules/qc.smk`) закомментированы, цели `multiqc_*.html` убраны
  из `rule all`. FastQC (raw + filt) сохранён — `fastqc_filt_v2` теперь
  входит в `rule all` напрямую. Вернуть: раскомментировать правила и цели.
- `scripts/calculate_wga_metrics.py`: метрики считаются с весом строки
  `w = end - start` (mosdepth per-base — run-length, а не «строка =
  основание»): среднее, std, CV, процентили, Fold-80, `Total_Bases`,
  `Bases_0x`, `%_Bases_*` и графики взвешены по основаниям. Знаменатель —
  сумма интервалов, отчёченных mosdepth; контиги без ридов в него не
  входят (для полной длины референса — `scripts/wga_metrics_from_dist.py`).
  Для `samtools depth` (3 колонки) вес строки = 1, результат прежний.

## [1.2.2]

### Исправлено

- UMI-модуль (`workflow/rules/umi.smk`) приведён в рабочее состояние:
  - удалён мёртвый `rule umi_extract` (извлечение UMI делает fastp через
    `FASTP_EXTRA += --umi --umi_loc --umi_len`, дублирования больше нет);
  - `rule umi_dedup` — исправлена синтаксическая ошибка
    (`bam={RUN_DIR}/bam_output/...` без кавычки), пути/метод/сепаратор/
    `--paired` взяты из `config["umi"]` и `LAYOUT` вместо хардкодов,
    добавлены `mkdir -p` и индексация dedup-BAM (`samtools index`),
    per-sample артефакты пишутся в `UMI_DIR/{sample}/`;
  - `mosdepth_before`/`mosdepth_after` переименованы в
    `umi_mosdepth_before`/`umi_mosdepth_after`, ссылаются на реальные BAM
    (`BAM_DIR` и `UMI_DIR/{sample}.dedup.bam`), пути через константы;
  - `rule report` → `umi_aggregate_report`: путь к скрипту/корню/префиксу/
    outdir через `params`+`config`, выход `UMI_REPORT` (соответствует
    `{prefix}_aggregate_report_v3_3.html`, который пишет скрипт);
  - добавлена шапка-комментарий в рамке по конвенциям AGENTS.md.
- `scripts/umi_report.py`: закомментирован блок `mark_adapters`
  (MarkIlluminaAdapters — пайплайн такие метрики не производит:
  `EXPECTED_FILES`, `parse_mark_adapters_hist`, HTML-блок в
  `single_report`); `delim_whitespace=True` (deprecated) → `sep=r"\s+"`.

### Добавлено

- `rule umi_flagstat_copy`: копирует per-sample flagstat из
  `FLAGSTAT_DIR` в `UMI_DIR/{sample}/` (colocate), чтобы aggregate-отчёт
  нашёл все входы в одном каталоге образца (flagstat входит в
  `KEY_FILES_FOR_VALID`).
- `pixi.toml`: `plotly` для `scripts/umi_report.py` (интерактивные
  HTML-графики; ранее скрипт падал на `import plotly`).
- `config.yaml` (секция `threads:`): `umi_dedup: 8`, `umi_mosdepth: 4`.
- `README.md`: секция про UMI-модуль.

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
