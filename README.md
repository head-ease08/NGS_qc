# QC Pipeline

Snakemake-пайплайн для QC и метрик секвенирования: от сырых FASTQ до сводной таблицы.

**Версия:** 1.1.0 (см. [CHANGELOG.md](CHANGELOG.md))

---

## Зависимости

| Инструмент | Назначение |
|---|---|
| Snakemake | оркестрация |
| FastQC / MultiQC | QC ридов |
| fastp | триминг адаптеров |
| cutadapt | подсчёт адаптерных димеров |
| bwa mem | выравнивание |
| samtools | индексация, flagstat, coverage |
| mosdepth | покрытие (WGA, regions, gc_depth) |
| bedtools | GC-окна (только `--config regions=True`) |
| Python ≥ 3.9 | pandas, numpy, matplotlib |

---

## Структура директорий

```
QC_pipe/
├── Snakefile
├── config.yaml
├── resources/
│   └── lambda/             # пресет genome=lambda (референс + bwa-mem2 индекс + bins)
│       ├── lambda.fasta
│       ├── lambda.fasta.fai
│       ├── lambda.fasta.{0123,amb,ann,bwt.2bit.64,pac}
│       └── lambda_bins_500bp.bed
├── workflow/rules/
│   ├── qc.smk          # FastQC + MultiQC
│   ├── trim.smk        # fastp
│   ├── align.smk       # bwa mem (через blackbox-скрипт)
│   ├── metrics.smk     # все метрики
│   └── final.smk       # сборка финальной таблицы
└── scripts/
    ├── run_alignment_4run_names.sh  # PE выравнивание
    ├── run_alignment_se.sh          # SE выравнивание (--config layout=SE)
    ├── fastp_filter_se.sh           # вспомогательный SE fastp (standalone)
    ├── calculate_wga_metrics.py
    ├── MADP_analysis_full_names.sh  # per-sample MAPD/MADP
    ├── insert_size_2.sh             # per-sample Picard (PE only)
    ├── insert_size_summary.py       # сводка insert size из Picard-отчётов
    ├── bulk_insert_size_plot.py     # кривые всех образцов на одном графике
    ├── coverage_mass_plot.py        # stacked bar по диапазонам глубины
    ├── metrics_scatter_plots.py     # strip-plot QC-метрик
    ├── gc_content.sh
    ├── chr_coverage.sh              # TN5 only
    ├── regions.sh                   # per-sample, --config regions=True
    ├── regions_plot.py              # сводка + хитмап (--config regions=True)
    ├── gc_depth_windows.sh          # окна + GC-бины (1 раз на ран)
    ├── gc_depth.sh                  # per-sample, --config regions=True
    ├── gc_depth_plot.py             # сводка + график (--config regions=True)
    └── build_final_table.py
```

Дополнительные файлы (v1.1.0):
```
├── scripts/run_ffpe_post.py      # FFPE-постпроцессинг (FFPolish + pysam-метрики)
├── workflow/rules/
│   ├── variant_calling.smk       # Mutect2 (somatic) + freebayes (germline)
│   └── ffpe_post.smk              # правило ffpe_post + сводка
└── workflow/envs/
    └── ffpe_post.yaml             # conda env: pysam/numpy/pandas/scipy
```

---

## Конфигурация (`config.yaml`)

Перед запуском отредактируй обязательные поля:

```yaml
run_dir: "/path/to/RUN_DIR"         # корневая папка рана
sample_dir_glob: "GNIPT_*"          # паттерн папок образцов
r1_glob: "*_R1.fq.gz"
r2_glob: "*_R2.fq.gz"               # не используется в SE-режиме

reference: "/path/to/ucsc.hg38.fa"
genome_bins_bed: "/path/to/genome_50kb.bed"

protocol: "SRSLY"   # SRSLY | PGTNG | SG | PTA | TN5
layout: "PE"        # PE (по умолчанию) | SE
```

Поддерживаемые протоколы и их особенности:

| Протокол | Адаптеры | Chr coverage |
|---|---|---|
| SRSLY | задаются явно | — |
| PGTNG | auto-detect | — |
| MALBAC | auto-detect | — |
| SG | auto-detect | — |
| PTA | auto-detect | — |
| TN5 | задаются явно | ✓ (по хромосомам, по умолчанию) |

Per-хромосомная таблица (`chr_coverage_output/chr_coverage.tsv`) включается
по умолчанию для TN5 и может быть включена для любого протокола флагом
`--config chr_coverage=True` (или выключена `=False`).

---

## Биоматериал и вариантколлинг

По умолчанию пайплайн работает с `gDNA` и не запускает вариантколлинг.
Для FFPE-образцов включается постпроцессинг BAM-файлов.

```yaml
biomaterial: "gDNA"   # gDNA (по умолчанию) | FFPE

variant_calling:
  somatic: false    # GATK Mutect2 (tumor-only или tumor+normal)
  germline: false   # freebayes germline
  normal_bam: ""    # matched normal BAM (опционально)
  panel_bed: ""     # таргет-регионы (опционально)

ffpe_post:
  ffpolish_bin: "ffpolish"
  conda_env: ""         # conda env для pysam/numpy/pandas/scipy
  panel_bed: ""
  read_length: 150
  adapter_r1: "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
  adapter_r2: "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
  organism: "hg38"
  panel_name: ""
```

### FFPE-постпроцессинг

При `biomaterial=FFPE` + `variant_calling.somatic=True`:
1. GATK Mutect2 somatic → `variant_calling_output/{sample}/mutect2/somatic.vcf.gz`
2. `run_ffpe_post.py` (FFPolish + pysam-метрики + композитный статус)
3. `ffpe_post_output/{sample}/ffpe_post_report.tsv`
3. Сводный `ffpe_post_output/ffpe_post_summary.tsv`
4. Колонки `FFPE_QC` и `FFPE_PassFail` в `final_metrics.tsv`

Conda env (создаётся один раз):
```bash
conda env create -f workflow/envs/ffpe_post.yaml   # Python + pysam
```

Запуск FFPE-рана:
```bash
snakemake --cores 64 --latency-wait 60 \
  --config biomaterial=FFPE \
           variant_calling.somatic=True \
           ffpe_post.conda_env=ffpe_post
```

---

## Вариантколлинг из готовых BAMов (`sample_source=bam`)

Если BAM-файлы уже есть (например, выровнены другим пайплайном), можно
запустить **только вариантколлинг** (+ опционально FFPE-постпроцессинг),
без upstream-шагов (QC / fastp / align / metrics / final / plots).

В этом режиме образцы обнаруживаются по BAM-файлам, а не по FASTQ.
Upstream-модули вообще не подключаются в Snakefile — `rule all`
требует только VCF (+ FFPE-выходы).

### Настройки (`config.yaml`)

```yaml
sample_source: "bam"        # fastq (по умолчанию) | bam
bam_input_dir: ""           # каталог с BAMами; пусто = run_dir/bam_output/
bam_glob: "*.bam"           # glob для BAMов внутри bam_input_dir
```

Имя образца = имя BAM без расширения `.bam`. BAI ищется рядом как
`{sample}.bam.bai` или `{sample}.bai`.

### Запуск: только вариантколлинг (без FFPE-постпроцессинга)

```bash
# BAMы лежат в /path/to/bams/ (внешний каталог)
snakemake --cores 64 --latency-wait 60 \
  --config sample_source=bam \
           bam_input_dir="/path/to/bams" \
           run_dir="/media/genomed/DATA_15Tb/mmirny/VC_run" \
           genome=human \
           variant_calling.somatic=True

# BAMы уже лежат в run_dir/bam_output/ (bam_input_dir можно не указывать)
snakemake --cores 64 --latency-wait 60 \
  --config sample_source=bam \
           run_dir="/media/genomed/DATA_15Tb/mmirny/VC_run" \
           genome=human \
           variant_calling.somatic=True
```

Выход: `variant_calling_output/{sample}/mutect2/somatic.vcf.gz`

Germline (freebayes) включается отдельно:
```bash
snakemake --cores 64 --latency-wait 60 \
  --config sample_source=bam \
           bam_input_dir="/path/to/bams" \
           run_dir="..." genome=human \
           variant_calling.germline=True
```

### Запуск: вариантколлинг + FFPE-постпроцессинг

FFPE-постпроцессинг требует `biomaterial=FFPE` + `variant_calling.somatic=True`
(нужен somatic VCF от Mutect2).

```bash
snakemake --cores 64 --latency-wait 60 \
  --config sample_source=bam \
           bam_input_dir="/path/to/bams" \
           run_dir="/media/genomed/DATA_15Tb/mmirny/FFPE_run" \
           genome=human \
           biomaterial=FFPE \
           variant_calling.somatic=True \
           ffpe_post.conda_env=ffpe_post
```

Выходы:
- `variant_calling_output/{sample}/mutect2/somatic.vcf.gz`
- `ffpe_post_output/{sample}/ffpe_post_report.tsv`
- `ffpe_post_output/ffpe_post_summary.tsv`

> В BAM-режиме `final_metrics.tsv` **не собирается** — он требует
> upstream-метрик (flagstat, WGA, MADP, fastp JSON и т.п.), которых нет.
> FFPE-сводка лежит отдельно в `ffpe_post_output/ffpe_post_summary.tsv`.

---

## Выбор генома (`genome`)

Референс для выравнивания и bins для MADP выбираются пресетом в
`config.yaml` (ключ `genomes:`), так же, как протокол выше - отдельная
"ветка" на выбор, а не правка путей руками.

```yaml
genome: "human"   # human (по умолчанию) | lambda
```

| Пресет | Референс | Назначение |
|---|---|---|
| `human` | hg38 (`ucsc.hg38.fa`), путь в `config.yaml` | обычный ран |
| `lambda` | фаг лямбда (`NC_001416.1`, 48502 bp), `resources/lambda/` | контроль равномерности покрытия после WGA на маленьком эталонном геноме, без шума человеческого генома (перенесено из старой версии пайплайна) |

Переопределить без правки файла:

```bash
snakemake --cores 64 --latency-wait 60 --resources mosdepth_lock=1 \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/lambda_ctrl260610" \
           sample_dir_glob="LAMBDA_*" \
           genome=lambda
```

Референс, `genome_bins_bed` и regex главных контигов (`chrom_regex`,
использует `chr_coverage` и `gc_depth` при `regions=True`) переключаются
вместе одним ключом `genome`. bwa-mem2 индекс и `.fai` для `lambda` уже
лежат в `resources/lambda/` - пересобирать не нужно, `rule bwa_mem2_index`
их не тронет (сентинел-файл уже на месте).

Свой пресет (другой контрольный геном и т.п.) добавляется новой записью в
`genomes:` - не нужно ничего менять в `Snakefile` или скриптах.

> `bismark=True`, `lorenz=True` и `regions=True` (GIAB-стратификации)
> заточены под человеческий геном (hg38/SPET). При `genome=lambda` со
> включённым любым из этих флагов Snakemake выведет предупреждение в
> консоль (результат для лямбды по ним, скорее всего, будет бессмысленным
> или шаг упадёт с ошибкой) - сама WGA/MADP/GC-метрика по лямбде это не
> затрагивает и работает как обычно.

---

## Запуск

`run_dir` и `sample_dir_glob` можно задать прямо в командной строке через `--config`,
не редактируя `config.yaml`. Это удобно, когда нужно запустить несколько ранов подряд.

```bash
# dry-run с указанием рана и паттерна образцов
snakemake -n --latency-wait 60 \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/PTA260610" \
           sample_dir_glob="PGTNG_260610_*"

# полный запуск для конкретного рана (PE — по умолчанию)
snakemake --cores 64 --latency-wait 60 --resources mosdepth_lock=1 \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/PTA260610" \
           sample_dir_glob="PGTNG_260610_*" \
           protocol="PTA"

# с опциональными анализами
snakemake --cores 64 --latency-wait 60 --resources mosdepth_lock=1 \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/PTA260610" \
           sample_dir_glob="PGTNG_260610_*" \
           protocol="PTA" \
           regions=True
```

`--latency-wait 60` — ждать до 60 секунд появления выходных файлов на сетевом диске.

Любой ключ из `config.yaml` можно переопределить через `--config key=value`.
Значения из командной строки имеют приоритет над файлом конфига.

```bash
# визуализация графа зависимостей
snakemake --rulegraph | dot -Tpng > graph.png
```

> `mosdepth_lock=1` ограничивает параллельные запуски mosdepth до одного —
> нужно, потому что `calculate_wga_metrics.py` использует фиксированный префикс.

---

## SE-режим (single-end)

Добавь `--config layout=SE` для запуска с одноконцевыми данными.

```bash
# dry-run
snakemake -n \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/SRSLY_SE_260610" \
           sample_dir_glob="VNIPT_*" \
           layout=SE

# полный запуск
snakemake --cores 64 --resources mosdepth_lock=1 \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/SRSLY_SE_260610" \
           sample_dir_glob="VNIPT_*" \
           protocol="SRSLY" \
           layout=SE
```

**Что меняется в SE-режиме:**

| Шаг | PE | SE |
|---|---|---|
| fastp | `-i R1 -I R2 -o R1_filt -O R2_filt` | `-i R1 -o R1_filt` (без R2) |
| FastQC raw | R1 + R2 | только R1 |
| FastQC filt | R1_filt + R2_filt | только R1_filt |
| Выравнивание | `run_alignment_4run_names.sh` | `run_alignment_se.sh` |
| Insert size | ✓ | — (пропускается) |
| Все остальные метрики | ✓ | ✓ |

**Настройка SE alignment-скрипта (`r1_glob`):**

Для SE данные часто именуются иначе (например, без суффикса `_R1`).
Укажи паттерн исходных файлов через `r1_glob`:

```bash
snakemake --cores 64 \
  --config run_dir="..." sample_dir_glob="VNIPT_*" \
           r1_glob="*_L00.fq.gz" layout=SE
```

**Скрипт выравнивания (`scripts/run_alignment_se.sh`):**

Скрипт вызывается из `run_dir` как `bash run_alignment_se.sh REFERENCE THREADS`.
Он должен найти `*_filt.fq.gz`-файлы и создать `bam_output/{sample}.bam[.bai]`.
При необходимости замени скрипт на свой и укажи путь в `config.yaml`:
```yaml
align_script_se: "scripts/my_se_aligner.sh"
```

---

## Шаги пайплайна

```
FastQC (raw)
    │
fastp (trimming)
    │
FastQC (filt) + MultiQC
    │
bwa mem → BAM + BAI
    │
    ├── samtools flagstat → alignment_summary.tsv
    ├── WGA metrics (mosdepth) → all_wga_metrics.tsv
    ├── MADP → madp_summary.tsv
    ├── Insert size → insert_size_summary.tsv
    ├── Adapter dimers (cutadapt) → adapter_dimers_summary.tsv
    ├── GC content → gc_content.tsv
    ├── Chr coverage [TN5 по умолчанию или --config chr_coverage=True] → chr_coverage.tsv
    │
    └── final_metrics.tsv   ← всё выше объединяется сюда
```

При `biomaterial=FFPE` + `variant_calling.somatic=True` добавляется:

```
BAMs
    ├── Mutect2 somatic → variant_calling_output/{sample}/mutect2/somatic.vcf.gz
    └── run_ffpe_post.py → ffpe_post_output/{sample}/ffpe_post_report.tsv
                           ffpe_post_output/ffpe_post_summary.tsv
```

Колонки `FFPE_QC` и `FFPE_PassFail` добавляются в `final_metrics.tsv`.

При `--config regions=True` добавляются два независимых анализа:

```
BAMs
    ├── regions.sh  → strat_analysis/coverage_summary.tsv
    │                              strat_heatmap.png
    └── gc_depth.sh → gc_coverage_analysis/gc_coverage_summary.tsv
                                           gc_coverage.png
```

---

## Выходные файлы

```
{run_dir}/
├── {sample}/
│   ├── {sample}_R1_filt.fq.gz
│   ├── {sample}_fastp.json / .html / .log
├── fastqc_raw/
├── fastqc_filt/
├── multiqc/
│   ├── multiqc_raw.html
│   └── multiqc_filt.html
├── bam_output/
│   ├── {sample}.bam
│   └── {sample}.bam.bai
├── flagstat_output/
│   └── alignment_summary.tsv
├── wga_metrics_output/
│   ├── {sample}_wga_metrics.tsv
│   ├── {sample}_coverage_plot.png
│   └── all_wga_metrics.tsv
├── madp_output/
│   ├── {sample}_madp.tsv
│   ├── {sample}_log2r.bed
│   └── madp_summary.tsv
├── insert_size_output/
│   ├── {sample}_insert_metrics.txt      # Picard CollectInsertSizeMetrics
│   ├── {sample}_insert_size_histogram.pdf
│   ├── {sample}_insert_size_dist.png    # per-sample гистограмма (PNG)
│   ├── insert_size_summary.tsv
│   └── insert_size_all_samples.png      # кривые всех образцов
├── adapter_dimers_output/
│   └── adapter_dimers_summary.tsv
├── gc_output/
│   └── gc_content.tsv
├── chr_coverage_output/       # TN5 по умолчанию или --config chr_coverage=True
│   └── chr_coverage.tsv
├── strat_analysis/            # --config regions=True
│   ├── {sample}_regions.tsv
│   ├── coverage_summary.tsv
│   └── strat_heatmap.png
├── gc_coverage_analysis/      # --config regions=True
│   ├── windows_10000.bed / windows_gc.bed / windows_gcbin.bed
│   ├── {sample}_gcdepth.tsv
│   ├── gc_coverage_summary.tsv
│   └── gc_coverage.png
├── variant_calling_output/    # --config variant_calling.somatic=True
│   └── {sample}/
│       ├── mutect2/somatic.vcf.gz                        # somatic
│       └── freebayes.vcf                                 # germline
├── ffpe_post_output/          # biomaterial=FFPE + somatic
│   ├── {sample}/ffpe_post_report.tsv
│   └── ffpe_post_summary.tsv
└── final/
    └── final_metrics.tsv
```

### Колонки `final_metrics.tsv`

| Колонка | Источник |
|---|---|
| Raw total sequences | fastp JSON |
| Reads passed filters | fastp JSON |
| Reads mapped / Alignment reads_% | flagstat |
| Average read length (after filtering) | fastp JSON |
| Insert size peak | fastp JSON |
| Reads duplicated_% | fastp JSON |
| Adapter dimers_% | cutadapt |
| GC_R1_% / GC_R2_% / GC_Mean_% | gc_content.sh |
| Total_Bases, Bases_0x, Mean/Median/Std_Coverage, CV_%, Fold_80_Penalty | WGA metrics |
| P1…P99_Coverage, %_Bases_0x…50x | WGA metrics |
| MADP_% | MADP |
| FFPE_QC | FFPE-постпроцессинг (агрегированный статус; NA если не FFPE) |
| FFPE_PassFail | PASS/FAIL/NA |

---

## Опциональные анализы (`--config regions=True`)

### `strat_analysis/` — покрытие по GIAB-стратификациям

Запускает mosdepth для каждого образца по каждому BED из `regions_beds`.
Строит хитмап: образцы × страты, цвет = глубина (и breadth ≥1×).

Настройки в `config.yaml`:
```yaml
giab_strats_dir: "/path/to/giab_strats"
regions_beds:
  - "GRCh38_alldifficultregions.bed.gz"
  - ...
regions_order:
  - "notinalldifficultregions"
  - ...
```

### `gc_coverage_analysis/` — GC-bias покрытия

Делит геном на окна (`gc_depth_win` bp), считает GC% каждого окна,
группирует по 10%-бинам, нормирует на `gc_depth_norm_bin`.
Строит кривые нормированной глубины и breadth по GC для всех образцов.

```yaml
gc_depth_win: 10000
gc_depth_norm_bin: "40-50"
```
