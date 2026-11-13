# План: приведение UMI-модуля в рабочее состояние (NGS_QC 1.3)

## Контекст и конвенции

Все правки — по `AGENTS.md`: пути через константы (`BAM_DIR`, `UMI_DIR`, `FLAGSTAT_DIR`), `config[...]`;
русские комментарии/docstring; шапка-комментарий в рамке `# ====...`; `mkdir -p` перед записью;
per-sample рулы с wildcard `{sample}`; именованные input/output;
`params: script=os.path.join(workflow.basedir, config["..."])`; PE/SE-ветвление по `LAYOUT`;
тяжёлые шаги per-sample. Не включать модуль по умолчанию (`umi.enabled: false`).

## Текущее состояние (что сломано)

- `workflow/rules/umi.smk`: нет шапки; мёртвый `rule umi_extract` (дублирует fastp, хардкод
  `fastq/...`, `NNNNNNNN`); `rule umi_dedup` — **синтаксическая ошибка**
  (`bam={RUN_DIR}/bam_output/{sample}.bam",` без открывающей кавычки), хардкоды `results/...`,
  `--method=directional`, `--umi-separator=:`, `--paired`, нет `mkdir -p`, нет индексации dedup-BAM;
  `mosdepth_before`/`mosdepth_after` ссылаются на несуществующие `work/{sample}/{sample}.sorted.bam`
  и `work/{sample}/{sample}.dedup.bam`; `rule report` — хардкод `python umi_report.py`,
  `--root results --glob '*/' --prefix COHORT --out reports`, выход `reports/COHORT.html`
  (несоответствует `{prefix}_aggregate_report_v3_3.html`).
- `scripts/umi_report.py`: импорт `plotly` (нет в окружении); блок `mark_adapters`
  (MarkIlluminaAdapters) — пайплайн такие метрики не производит;
  `delim_whitespace=True` (deprecated).
- `pixi.toml`: нет `plotly`.
- `config.yaml`: секция `threads:` без `umi_dedup`/`umi_mosdepth`.
- `scripts/umi_report.py:Zone.Identifier` — Windows-мусор.
- `README.md`: UMI не описан.

## Решения (согласовано с пользователем)

1. Извлечение UMI — через fastp; `rule umi_extract` удалить.
2. PE и SE — параметризовать `--paired` по `LAYOUT`.
3. `plotly` добавить в `pixi.toml`; `umi_report.py` оставить как есть (интерактивные графики).
4. `threads.umi_dedup: 8`, `threads.umi_mosdepth: 4`.
5. `umi_report.py:Zone.Identifier` удалить.
6. Per-sample каталог — colocate: UMI-артефакты в `UMI_DIR/{sample}/`, flagstat копировать туда же.
7. Только aggregate-отчёт.
8. Блок `mark_adapters` в `umi_report.py` — закомментировать (не вырезать).

## Задачи

### 1. `workflow/rules/umi.smk` — полная переработка

**1.1. Шапка-комментарий** в рамке `# ====...`: назначение модуля
(dedup → mosdepth before/after → aggregate report), особенности PE/SE (`--paired` по `LAYOUT`),
цепочка «fastp извлекает UMI в read name → bwa-mem2 сохраняет → umi_tools dedup читает через
`--umi-separator=:`», per-sample артефакты в `UMI_DIR/{sample}/`, flagstat копируется из
`FLAGSTAT_DIR`, выключен по умолчанию (`umi.enabled: false`).

**1.2. Удалить `rule umi_extract`** целиком (извлечение делает fastp через `FASTP_EXTRA` в Snakefile).

**1.3. `rule umi_dedup`** — переписать:
- `input:` `bam=os.path.join(BAM_DIR, "{sample}.bam")`, `bai=os.path.join(BAM_DIR, "{sample}.bam.bai")`
- `output:` `bam=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam")`,
  `bai=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam.bai")`,
  `per_umi=os.path.join(UMI_DIR, "{sample}", "{sample}_per_umi.tsv")`,
  `per_pos=os.path.join(UMI_DIR, "{sample}", "{sample}_per_umi_per_position.tsv")`,
  `stat=os.path.join(UMI_DIR, "{sample}", "{sample}_umi_tools_stat.txt")`
- `log:` `os.path.join(UMI_DIR, "{sample}", "{sample}_umi_dedup.log")`
- `params:` `method=config["umi"]["method"]`, `separator=config["umi"]["separator"]`,
  `paired=("--paired" if LAYOUT == "PE" else "")`,
  `prefix=os.path.join(UMI_DIR, "{sample}", "{sample}")`
- `threads: config["threads"]["umi_dedup"]`
- `shell:` `mkdir -p $(dirname {output.bam})`;
  `umi_tools dedup -I {input.bam} --method={params.method} --umi-separator={params.separator}
  {params.paired} --output-stats={params.prefix} -S {output.bam} --log={log}`;
  затем `samtools index -@ {threads} {output.bam}` (для `umi_mosdepth_after`).
- Docstring на русском: назначение шага (дедупликация по UMI, индексация dedup-BAM, статистика).

**1.4. `rule umi_flagstat_copy`** (новое) — colocate flagstat в `UMI_DIR/{sample}/`:
- `input:` `src=os.path.join(FLAGSTAT_DIR, "{sample}.flagstat.txt")`
- `output:` `dst=os.path.join(UMI_DIR, "{sample}", "{sample}.flagstat.txt")`
- `shell:` `mkdir -p $(dirname {output.dst}) && cp {input.src} {output.dst}`
- `threads: 1`

**1.5. `rule umi_mosdepth_before`** (переименовать из `mosdepth_before`):
- `input:` `bam=os.path.join(BAM_DIR, "{sample}.bam")`
- `output:` `summary=os.path.join(UMI_DIR, "{sample}", "{sample}.before.umidedup.mosdepth.summary.txt")`
- `params:` `prefix=os.path.join(UMI_DIR, "{sample}", "{sample}.before.umidedup")`
- `threads: config["threads"]["umi_mosdepth"]`
- `shell:` `mkdir -p $(dirname {output.summary})` → `mosdepth -t {threads} {params.prefix} {input.bam}`

**1.6. `rule umi_mosdepth_after`** (переименовать из `mosdepth_after`):
- `input:` `bam=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam")`,
  `bai=os.path.join(UMI_DIR, "{sample}", "{sample}.dedup.bam.bai")`
- `output:` `summary=os.path.join(UMI_DIR, "{sample}", "{sample}.after.umidedup.mosdepth.summary.txt")`
- `params:` `prefix=os.path.join(UMI_DIR, "{sample}", "{sample}.after.umidedup")`
- `threads: config["threads"]["umi_mosdepth"]`

**1.7. `rule umi_aggregate_report`** (переименовать из `report`):
- `input:` через `expand(..., sample=SAMPLES)` — `per_umi`, `stat`, `mos_before`, `mos_after`, `flagstat`
- `output:` `html=UMI_REPORT` (`os.path.join(UMI_DIR, f"{UMI_PREFIX}_aggregate_report_v3_3.html")`)
- `params:` `script=os.path.join(workflow.basedir, config["umi"]["report_script"])`,
  `root=UMI_DIR`, `prefix=UMI_PREFIX`, `outdir=UMI_DIR`
- `shell:` `mkdir -p {params.outdir}` →
  `python {params.script} aggregate --root {params.root} --glob '*/' --prefix {params.prefix}
  --out {params.outdir}`

### 2. `Snakefile` — без правок логики

Проверить (не менять без необходимости): `UMI_DIR`, `UMI_ENABLED`, `UMI_PREFIX`, `UMI_REPORT`,
`UMI_TARGETS`, guard `if UMI_ENABLED: include` (внутри `if not BAM_MODE:`),
`FASTP_EXTRA += --umi --umi_loc --umi_len`.

### 3. `config.yaml`

Добавить в секцию `threads:`:
```yaml
  umi_dedup: 8
  umi_mosdepth: 4
```

### 4. `pixi.toml`

Добавить `plotly = "*"` в `[dependencies]` рядом с `numpy`/`pandas` (conda-forge, linux-64).

### 5. `scripts/umi_report.py` — точечные правки

Закомментировать (не удалять) блок `mark_adapters`:
- запись `"mark_adapters"` в `EXPECTED_FILES`
- функцию `parse_mark_adapters_hist`
- в `single_report`: `df_adapters = ...` и HTML-блок «Клиппинг адаптеров»
Опционально: `delim_whitespace=True` → `sep=r"\s+"`.

### 6. Удалить `scripts/umi_report.py:Zone.Identifier`

### 7. `CHANGELOG.md`

Запись под новую версию (`1.2.2`): `### Исправлено` (UMI-модуль приведён в рабочее состояние),
`### Добавлено` (plotly в окружение, threads-ключи).

### 8. `README.md`

Секция про UMI-модуль: флаг `umi.enabled`, ключи `umi.*`, запуск `--config umi.enabled=true`,
выходы в `umi_output/`, зависимость от PE/SE.

### 9. Проверки после правок

```bash
python -m py_compile scripts/umi_report.py
python -c "import yaml; yaml.safe_load(open('config.yaml', encoding='utf-8'))"
pixi install --dry-run
snakemake -n --config umi.enabled=true
snakemake --list | grep umi
```

## Риски / открытые точки

- `umi_tools dedup` требует coordinate-sorted + indexed BAM — `align.smk` обеспечивает.
- `mosdepth` требует indexed BAM: `before` — `.bai` из `align.smk`; `after` — индексируем в `umi_dedup`.
- Имя скопированного flagstat (`{sample}.flagstat.txt`) подпадает под autodiscover-паттерн `*flagstat*.txt`.
- `--glob '*/'` выберет все подкаталоги `UMI_DIR/` — это `{sample}/`.
- Aggregate-скрипт пишет доп. CSV-файлы в `outdir=UMI_DIR` — не декларируем в `output:` (побочные).
