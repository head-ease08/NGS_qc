# AGENTS.md

Инструкции для агентов (и людей), работающих с этим репозиторием.

---

## Что это

**NGS_QC** — Snakemake-пайплайн QC и метрик секвенирования: сырые FASTQ → fastp → bwa-mem2 → метрики → `final_metrics.tsv`. Опционально: вариантколлинг (Mutect2 / freebayes), FFPE-постпроцессинг, bismark, lorenz, UMI, GIAB-страты, GC-bias.

**Версия:** 1.2.x (см. `CHANGELOG.md`, `version` в `config.yaml`).

---

## Стек

| Слой | Инструмент |
|---|---|
| Оркестрация | Snakemake ≥ 7 |
| Окружение | pixi (`pixi.toml`, каналы conda-forge + bioconda, **только linux-64**) |
| Языки | Python ≥ 3.11 (pandas, numpy, matplotlib, pysam, scipy), Bash/awk |
| Aligner | bwa-mem2 |
| BAM | samtools, mosdepth, bedtools, bcftools, picard |
| QC / trim | FastQC, MultiQC, fastp, cutadapt |
| Варианты | gatk4 (Mutect2), freebayes |
| Метилирование | bismark + bowtie2 |
| Графики | matplotlib / seaborn |

Запуск — на Linux-сервере с сетевым диском (`--latency-wait 60`). Локальная машина разработки — Windows; здесь только правим код, не гоняем пайплайн.

---

## Структура проекта

```
NGS_QC_1.3/
├── Snakefile                  # discovery образцов, пресеты, rule all, include
├── config.yaml                # основной конфиг (пути, протоколы, геномы, флаги)
├── config_bam_vc.yaml         # профиль: только VC из готовых BAM
├── config_bam_ffpe.yaml       # профиль: VC + FFPE-пост из готовых BAM
├── pixi.toml                  # окружение (НЕ добавлять пакеты без спроса)
├── README.md / CHANGELOG.md
├── workflow/
│   ├── rules/*.smk            # qc, trim, align, metrics, final, plots,
│   │                          # lorenz, bismark, umi, variant_calling, ffpe_post
│   └── envs/ffpe_post.yaml    # conda env для pysam
├── scripts/                   # blackbox-скрипты, вызываемые из правил
├── resources/lambda/          # референс + bwa-mem2 индекс + bins (пресет genome=lambda)
└── NGS_QC/                    # СТАРАЯ копия пайплайна (legacy). НЕ трогать.
```

**`NGS_QC/` — устаревшая копия.** Живой код — в корне репозитория. Не редактировать, не удалять, не «синхронизировать» с текущей версией без явной просьбы.

Выходы пайплайна пишутся в `run_dir` (вне репозитория): `bam_output/`, `wga_metrics_output/`, `final/` и т.д. — см. README.

---

## Стиль и конвенции Snakemake-шагов

### Файлы правил

- Один модуль — один файл `workflow/rules/<тема>.smk`; подключается в `Snakefile` через `include:`.
- В начале файла — шапка-комментарий в рамке `# ====...`, кратко: что делает модуль, особенности PE/SE, подводные камни.
- Комментарии и docstring правил — **на русском**. Ясно, без воды.
- Docstring правила (`"""..."""`) — назначение шага, не путать с shell-командой.

### Правила

- Именованные `input`/`output` (`bam=`, `tsv=`), не позиционные.
- Пути через константы из `Snakefile` (`BAM_DIR`, `WGA_DIR`, ...) или `config[...]`; **никаких хардкодов** `/media/...` в правилах.
- Скрипты: `params: script=os.path.join(workflow.basedir, config["ключ"])`.
- Потоки: `threads: config["threads"]["имя"]` или литерал, если шаг лёгкий.
- `shell:` в тройных кавычках; перед записью — `mkdir -p $(dirname {output...})`.
- Тяжёлые шаги — **per-sample** (wildcard `{sample}`), параллелит Snakemake через `--cores`. Сводные таблицы — отдельные `*_summary` правила, которые склеивают per-sample выходы. Не писать многопоточные циклы по образцам внутри одного правила.
- Условные модули (insert size, chr_coverage, regions, lorenz, bismark, UMI, VC, FFPE) включаются флагами из `config` / `--config key=value`; в `rule all` попадают через списки вида `*_TARGETS` (пустой список = выключено).
- PE/SE ветвление — `if LAYOUT == "PE":` / `else:` вокруг правила `alignment` (и QC).
- BAM-режим (`sample_source=bam`): upstream-модули **не включаются** вообще (`if not BAM_MODE:` вокруг include). Не «чинить» это — так задумано.

### Конфиг

- Новые параметры — в `config.yaml` с русским комментарием-блоком.
- Пути пользователя не хардкодить: переопределяются `--config` или пресетами `genomes:` / `protocols:`.
- Новые пресеты (геном, протокол) — новой записью в `genomes:` / `protocols:`, без правки `Snakefile` и скриптов.
- Ключи протокола/генома не переименовывать (обратная совместимость).

### Скрипты (`scripts/`)

- Python: pandas/numpy/matplotlib, без экзотики; plotting — 5", 150 dpi, `bbox_inches="tight"` (как в существующих).
- Bash: `set -euo pipefail` по необходимости; pigz вместо gzip, если уже так в соседних скриптах.
- Скрипт не должен сам «ходить» по всем образцам, если правило per-sample.

### Прочее

- Правки сопровождаются записью в `CHANGELOG.md` (Keep a Changelog + SemVer).
- README обновлять, если меняются флаги, выходы или запуск.

---

## Строгие запреты

1. **Не удалять файлы и директории.** Особенно: `NGS_QC/` (legacy), `resources/lambda/` (индекс и референс), `scripts/`, `workflow/`, конфиги, `CHANGELOG.md`. «Временные» и «мусорные» на вид файлы — тоже не трогать без явной просьбы.
2. **Не устанавливать сторонние пакеты без спроса** — ни `pip install`, ни `pixi add`, ни `conda install`. Нужна зависимость — спросить и дождаться согласия. `ffpolish` в conda нет — его ставят вручную, не пытаться «починить» через pip.
3. Не переписывать историю git, не делать force-push, не создавать ветки/PR без просьбы.
4. Не менять пути в `config.yaml` под конкретный ран «чтобы заработало» — ран задаётся `--config run_dir=...`.
5. Не править `NGS_QC/` — это архив.
6. Не добавлять `__pycache__/`, логи, результаты ранов в git.
7. Не включать по умолчанию опциональные модули (`regions`, `lorenz`, `bismark`, `umi`, `variant_calling`, `biomaterial=FFPE`) — они выключены не случайно.

---

## Проверка синтаксиса — после каждой сессии

Обязательно в конце работы (и после любых правок `.smk`, `Snakefile`, `.py`, `.sh`, `config*.yaml`):

```bash
# Python-скрипты
python -m py_compile scripts/<file>.py

# Shell-скрипты
bash -n scripts/<file>.sh

# YAML-конфиги
python -c "import yaml; yaml.safe_load(open('config.yaml', encoding='utf-8'))"
```

Пайплайн целевой платформы — linux-64; не «адаптировать» его под Windows (пути, `bash`, `samtools` и т.п.).

---

## Полезное

- Любой ключ конфига можно переопределить: `snakemake --config key=value` (приоритет выше `config.yaml`).
- Граф зависимостей: `snakemake --rulegraph | dot -Tpng > graph.png`.
- `mosdepth_lock=1` больше не нужен для WGA (префикс mosdepth per-sample), но в примерах README ещё встречается — не удалять из документации молча.
- Подробности запуска, режимы SE/BAM/FFPE, выходы — в `README.md`.
