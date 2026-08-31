# QC Pipeline

Snakemake-пайплайн для QC и метрик секвенирования: от сырых FASTQ до сводной таблицы.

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
| SG | auto-detect | — |
| PTA | auto-detect | — |
| TN5 | задаются явно | ✓ (по хромосомам) |

---

## Запуск

`run_dir` и `sample_dir_glob` можно задать прямо в командной строке через `--config`,
не редактируя `config.yaml`. Это удобно, когда нужно запустить несколько ранов подряд.

```bash
# dry-run с указанием рана и паттерна образцов
snakemake -n \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/PTA260610" \
           sample_dir_glob="PGTNG_260610_*"

# полный запуск для конкретного рана (PE — по умолчанию)
snakemake --cores 64 --resources mosdepth_lock=1 \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/PTA260610" \
           sample_dir_glob="PGTNG_260610_*" \
           protocol="PTA"

# с опциональными анализами
snakemake --cores 64 --resources mosdepth_lock=1 \
  --config run_dir="/media/genomed/DATA_15Tb/mmirny/PTA260610" \
           sample_dir_glob="PGTNG_260610_*" \
           protocol="PTA" \
           regions=True
```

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
    ├── Chr coverage [TN5 only] → chr_coverage.tsv
    │
    └── final_metrics.tsv   ← всё выше объединяется сюда
```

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
│   ├── insert_size_summary.tsv
│   └── insert_size_all_samples.png      # кривые всех образцов
├── adapter_dimers_output/
│   └── adapter_dimers_summary.tsv
├── gc_output/
│   └── gc_content.tsv
├── chr_coverage_output/       # TN5 only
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
