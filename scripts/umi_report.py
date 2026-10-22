#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
atomseq_report_v3_3.py
Полнофункциональные HTML-репорты (single & aggregate) для ATOM/UMI-пайплайнов
с человеческими интерпретациями и устойчивым парсингом входов.


Поддерживаемые входы (автоопределение в каталоге образца):
  - *_per_umi.tsv(.gz)
  - *_per_umi_per_position.tsv(.gz)
  - *_umi_tools_stat.txt (или понятные логи umi-tools)
  - *.before.umidedup.mosdepth.summary.txt
  - *.after.umidedup.mosdepth.summary.txt
  - *.markilluminaadapters_metrics.txt
  - *.samtoolsflagstat.report (или *flagstat*.txt|.log)

Режимы:
  single    -> один образец (полный HTML + CSV + графики + топ-пики)
  aggregate -> папка с образцами (когорта, светофор, рейтинги, корреляции)

Пример:
  python atomseq_report_v3_3.py aggregate \
    --root ./cluster_results --glob "ATOMSEQ*/" \
    --prefix COHORT --out reports --skip-bad-samples
"""

import argparse
import os
import re
import glob
import sys
import platform
from typing import Dict, List, Optional, Tuple, Any

import numpy as np
import pandas as pd
import plotly
import plotly.graph_objects as go

# -------------------- utils --------------------

def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)

def read_table(path: Optional[str]) -> Optional[pd.DataFrame]:
    """
    Устойчивый парсинг TSV/whitespace/пустых файлов.
    Возвращает пустой DataFrame при неудаче (чтобы не падать) и None, если пути нет.
    """
    if not path or not os.path.exists(path):
        return None
    try:
        if os.path.getsize(path) == 0:
            return pd.DataFrame()
    except Exception:
        pass

    try:
        return pd.read_csv(path, sep="\t", comment="#", skip_blank_lines=True)
    except Exception:
        pass

    try:
        return pd.read_csv(path, sep=None, engine="python", comment="#", skip_blank_lines=True)
    except Exception:
        pass

    try:
        return pd.read_csv(path, delim_whitespace=True, engine="python", comment="#", skip_blank_lines=True)
    except Exception:
        return pd.DataFrame()

def to_float(x: Any) -> float:
    try:
        return float(str(x).replace("%", "").replace(",", ""))
    except Exception:
        return float("nan")

def quantiles(s: pd.Series, qs=(0.05, 0.25, 0.5, 0.75, 0.95)) -> Dict[str, float]:
    s = pd.to_numeric(pd.Series(s), errors="coerce").dropna()
    return {f"q{int(q * 100)}": float(s.quantile(q)) if len(s) else np.nan for q in qs}

def fmt_num(x: Any) -> str:
    if x is None:
        return "NA"
    if isinstance(x, float) and (np.isnan(x) or np.isinf(x)):
        return "NA"
    if isinstance(x, float):
        if abs(x) >= 1000:
            return f"{x:,.0f}".replace(",", " ")
        elif abs(x) >= 10:
            return f"{x:,.2f}"
        else:
            return f"{x:.3f}"
    if isinstance(x, (int, np.integer)):
        return f"{int(x):,}".replace(",", " ")
    return str(x)

def safe_relpath(p: str) -> str:
    try:
        return os.path.relpath(p)
    except Exception:
        return p

# -------------------- deterministic autodetect --------------------

EXPECTED_FILES = {
    "per_umi": [
        "*_per_umi.tsv",
        "*_per_umi.tsv.gz",
    ],
    "per_umi_pos": [
        "*_per_umi_per_position.tsv",
        "*_per_umi_per_position.tsv.gz",
    ],
    "umi_tools": [
        "*_umi_tools_stat.txt",
        "*umi_tools*stat*.txt",
        "*umi_tools*.log",
        "*umitools*.log",
        "*dedup*umi*stat*.txt",
        "*dedup*umi*.log",
    ],
    "mos_before": [
        "*.before.umidedup.mosdepth.summary.txt",
        "*before*umidedup*mosdepth*summary*.txt",
        "*before*mosdepth*summary*.txt",
    ],
    "mos_after": [
        "*.after.umidedup.mosdepth.summary.txt",
        "*after*umidedup*mosdepth*summary*.txt",
        "*after*mosdepth*summary*.txt",
    ],
    "mark_adapters": [
        "*.markilluminaadapters_metrics.txt",
        "*mark*illumina*adapters*metrics*.txt",
    ],
    "flagstat": [
        "*.samtoolsflagstat.report",
        "*flagstat*.txt",
        "*flagstat*.log",
    ],
}

KEY_FILES_FOR_VALID = {"per_umi", "umi_tools", "flagstat"}

def _glob_sorted(sample_dir: str, pattern: str) -> List[str]:

    return sorted(glob.glob(os.path.join(sample_dir, pattern)))

def find_candidates(sample_dir: str, patterns: List[str]) -> List[str]:
    cands: List[str] = []
    for pat in patterns:
        cands.extend(_glob_sorted(sample_dir, pat))

    cands = sorted(set([p for p in cands if os.path.isfile(p)]))
    return cands

def pick_first_by_priority(sample_dir: str, patterns: List[str]) -> Tuple[Optional[str], Dict[str, List[str]]]:
    """
    Возвращает выбранный файл по приоритету паттернов:
      - идём по patterns сверху вниз
      - на первом паттерне, где есть совпадения, выбираем ЛЕКСИКОГРАФИЧЕСКИ ПЕРВЫЙ файл
    Также возвращает dict с кандидатами по каждому паттерну для manifest/debug.
    """
    per_pat: Dict[str, List[str]] = {}
    for pat in patterns:
        hits = _glob_sorted(sample_dir, pat)
        hits = [p for p in hits if os.path.isfile(p)]
        hits = sorted(hits)
        per_pat[pat] = hits
        if hits:
            return hits[0], per_pat
    return None, per_pat

def autodiscover(sample_dir: str, strict_conflicts: bool = False) -> Tuple[Dict[str, Optional[str]], pd.DataFrame]:
    """
    Возвращает:
      - paths: выбранные файлы по ключам
      - manifest_df: таблица с выбранным файлом и всеми кандидатами (для HTML/CSV)
    """
    records: List[Dict[str, Any]] = []
    paths: Dict[str, Optional[str]] = {}

    for key, patterns in EXPECTED_FILES.items():
        chosen, per_pat = pick_first_by_priority(sample_dir, patterns)
        paths[key] = chosen

        all_cands = find_candidates(sample_dir, patterns)

        conflict = (len(all_cands) > 1)
        if conflict:
            msg = (
                f"[WARN] autodiscover conflict for '{key}' in {sample_dir}: "
                f"{len(all_cands)} candidates; chosen={chosen}"
            )
            print(msg, file=sys.stderr)
            if strict_conflicts:
                raise RuntimeError(msg)

        if not all_cands:
            records.append({
                "sample_dir": sample_dir,
                "kind": key,
                "chosen": "",
                "n_candidates": 0,
                "candidates": "",
            })
        else:
            records.append({
                "sample_dir": sample_dir,
                "kind": key,
                "chosen": chosen or "",
                "n_candidates": len(all_cands),
                "candidates": "\n".join(all_cands),
            })

            for pat, hits in per_pat.items():
                records.append({
                    "sample_dir": sample_dir,
                    "kind": f"{key} :: pattern={pat}",
                    "chosen": (hits[0] if hits else ""),
                    "n_candidates": len(hits),
                    "candidates": "\n".join(hits),
                })

    manifest_df = pd.DataFrame(records)
    return paths, manifest_df

# -------------------- parsers --------------------

def parse_umi_tools_log(path: Optional[str]) -> Dict[str, float]:
    out: Dict[str, float] = {}
    if not path or not os.path.exists(path):
        return out
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        text = f.read()

    def grab(rx: str) -> float:
        m = re.search(rx, text, flags=re.MULTILINE)
        return float(m.group(1)) if m else np.nan

    out["total_umis"]         = grab(r"total_umis\s+(\d+)")
    out["n_umis"]             = grab(r"#umis\s+(\d+)")
    out["input_reads"]        = grab(r"Reads:\s*Input Reads:\s*(\d+)")
    out["output_reads"]       = grab(r"Number of reads out:\s*(\d+)")
    out["positions_deduped"]  = grab(r"Total number of positions deduplicated:\s*(\d+)")
    out["mean_umis_per_pos"]  = grab(r"Mean number of unique UMIs per position:\s*([\d\.]+)")
    out["max_umis_per_pos"]   = grab(r"Max\. number of unique UMIs per position:\s*([\d\.]+)")
    out["chimeric_pairs"]     = grab(r"Chimeric read pair:\s*(\d+)")
    out["read1_unmapped"]     = grab(r"Read 1 unmapped:\s*(\d+)")
    out["read2_unmapped"]     = grab(r"Read 2 unmapped:\s*(\d+)")
    return out

def parse_flagstat(path: Optional[str]) -> Dict[str, float]:
    out: Dict[str, float] = {}
    if not path or not os.path.exists(path):
        return out
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = [l.strip() for l in f if l.strip()]

    total = None
    for ln in lines:
        if "in total" in ln:
            m = re.match(r"(\d+)\s+\+\s+\d+\s+in total", ln)
            if m:
                total = float(m.group(1))
                out["flagstat_total"] = total

        if "secondary" in ln:
            m = re.match(r"(\d+)\s+\+\s+\d+\s+secondary", ln)
            if m:
                out["flagstat_secondary"] = float(m.group(1))

        if "duplicates" in ln:
            m = re.match(r"(\d+)\s+\+\s+\d+\s+duplicates", ln)
            if m:
                out["flagstat_duplicates"] = float(m.group(1))
                if total and total > 0:
                    out["duplication_rate_flagstat"] = 100.0 * out["flagstat_duplicates"] / max(total, 1.0)

        if "mapped (" in ln and "%" in ln:
            m = re.search(r"\(([\d\.]+)%", ln)
            if m:
                out["mapped_percent"] = float(m.group(1))

        if "properly paired (" in ln and "%" in ln:
            m = re.search(r"properly paired \(([\d\.]+)%", ln)
            if m:
                out["properly_paired_percent"] = float(m.group(1))
    return out

def parse_mark_adapters_hist(path: Optional[str]) -> Optional[pd.DataFrame]:
    if not path or not os.path.exists(path):
        return None
    rows, in_hist = [], False
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for ln in f:
            if ln.strip().startswith("## HISTOGRAM"):
                in_hist = True
                continue
            if in_hist:
                ln = ln.strip()
                if not ln or ln.startswith("#") or ln.startswith("##"):
                    continue
                if ln.startswith("clipped_bases") or ln.startswith("java."):
                    continue
                parts = re.split(r"\s+", ln)
                if len(parts) == 2 and re.match(r"^-?\d+$", parts[0]):
                    rows.append({"clipped_bases": int(parts[0]), "read_count": to_float(parts[1])})
    if not rows:
        return None
    return pd.DataFrame(rows).sort_values("clipped_bases")

def parse_mosdepth_summary(path: Optional[str]) -> Optional[pd.DataFrame]:
    df = read_table(path)
    if df is None or df.empty:
        return None
    d = df.copy()
    d.columns = [str(c).lower() for c in d.columns]
    return d

# -------------------- figures --------------------

def fig_bar(title: str, x, y, xlab: str = "", ylab: str = "") -> go.Figure:
    fig = go.Figure([go.Bar(x=list(x), y=list(y))])
    fig.update_layout(title=title, xaxis_title=xlab, yaxis_title=ylab)
    return fig

def fig_line(title: str, x, y, xlab: str = "", ylab: str = "") -> go.Figure:
    fig = go.Figure([go.Scatter(x=list(x), y=list(y), mode="lines")])
    fig.update_layout(title=title, xaxis_title=xlab, yaxis_title=ylab)
    return fig

def fig_hist(title: str, x, xlab: str = "", ylab: str = "Count", log10: bool = False) -> go.Figure:
    vals = np.asarray(list(x), dtype=float)
    if log10:
        vals = np.log10(np.clip(vals, 1, None))
        xlab = ("log10 " + xlab).strip()
    fig = go.Figure([go.Histogram(x=vals)])
    fig.update_layout(title=title, xaxis_title=xlab, yaxis_title=ylab)
    return fig

def fig_scatter(title: str, x, y, xlab: str = "", ylab: str = "") -> go.Figure:
    fig = go.Figure([go.Scatter(x=list(x), y=list(y), mode="markers")])
    fig.update_layout(title=title, xaxis_title=xlab, yaxis_title=ylab)
    return fig

def fig_heatmap(title: str, z, x, y, zmin=None, zmax=None, ztitle: str = "") -> go.Figure:
    fig = go.Figure(data=go.Heatmap(z=z, x=list(x), y=list(y), zmin=zmin, zmax=zmax, colorbar=dict(title=ztitle)))
    fig.update_layout(title=title)
    return fig

# -------------------- HTML skeleton --------------------

BASE_CSS = """
body { font-family: -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Helvetica Neue",Arial,"Noto Sans",sans-serif; margin:24px; color:#222; }
.container { max-width:1300px; margin:0 auto; }
.card { border:1px solid #e5e7eb; border-radius:12px; padding:16px; margin:18px 0; box-shadow:0 1px 2px rgba(0,0,0,0.04); }
.table-wrap { overflow:auto; max-height:520px; }
table { border-collapse:collapse; width:100%; }
th, td { border:1px solid #e5e7eb; padding:6px 8px; font-size:13px; vertical-align:top; }
th { background:#f3f4f6; position:sticky; top:0; z-index:1; }
.badge { display:inline-block; padding:2px 8px; border-radius:999px; background:#eef2ff; border:1px solid #c7d2fe; font-size:12px; }
.badge.OK { background:#ecfdf5; border-color:#6ee7b7; }
.badge.MINOR { background:#fffbeb; border-color:#fcd34d; }
.badge.ISSUE { background:#fef2f2; border-color:#fca5a5; }
.footer { color:#666; font-size:12px; margin-top:24px; }
.mono { font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", "Courier New", monospace; }
ul { margin:0.3rem 0 0.3rem 1.25rem; }
li { margin:0.15rem 0; }
.muted { color:#666; font-size:13px; }
pre { white-space:pre-wrap; word-break:break-word; background:#f8fafc; border:1px solid #e5e7eb; padding:10px; border-radius:10px; }
"""

def html_header(title: str) -> str:
    return f"""<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8"/><meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>{title}</title>
<style>{BASE_CSS}</style>
<script type="text/javascript">window.PlotlyConfig = {{MathJaxConfig: 'local'}};</script>
<script src="https://cdn.plot.ly/plotly-2.32.0.min.js" charset="utf-8"></script>
</head>
<body><div class="container">
<h1>{title}</h1>
"""

def html_footer() -> str:
    return """
<div class="footer">Сформировано atomseq_report_v3_3.py · Plotly · pandas/numpy</div>
</div></body></html>
"""

def table_from_dict(d: Dict[str, object], k: str = "Параметр", v: str = "Значение") -> str:
    rows = "\n".join([f"<tr><td>{key}</td><td>{fmt_num(d[key])}</td></tr>" for key in d])
    return f"<div class='table-wrap'><table><thead><tr><th>{k}</th><th>{v}</th></tr></thead><tbody>{rows}</tbody></table></div>"

def table_from_df(df: Optional[pd.DataFrame], max_rows: int = 1500) -> str:
    if df is None or df.empty:
        return "<div class='muted'>нет данных</div>"
    show = df if len(df) <= max_rows else df.head(max_rows)
    return f"<div class='table-wrap'>{show.to_html(index=False, escape=False)}</div>"

def div_plot(fig: go.Figure) -> str:
    return plotly.io.to_html(fig, include_plotlyjs=False, full_html=False, config={"responsive": True})

def env_info() -> Dict[str, str]:
    return {
        "python": sys.version.replace("\n", " "),
        "platform": platform.platform(),
        "numpy": getattr(np, "__version__", "NA"),
        "pandas": getattr(pd, "__version__", "NA"),
        "plotly": getattr(plotly, "__version__", "NA"),
    }

# -------------------- helpers for metrics --------------------

def detect_per_umi_count_col(df: pd.DataFrame) -> str:
    candidates = ["reads", "read_count", "n_reads", "umi_reads", "count", "umi_count"]
    # 1) точное совпадение по lower()
    lower_map = {str(c).lower(): c for c in df.columns}
    for want in candidates:
        if want in lower_map:
            return lower_map[want]

    # 2) иначе — числовая колонка с максимальным размахом
    num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    if num:
        ranges = []
        for c in num:
            try:
                v = pd.to_numeric(df[c], errors="coerce")
                ranges.append((c, float(v.max() - v.min())))
            except Exception:
                continue
        if ranges:
            return sorted(ranges, key=lambda x: x[1], reverse=True)[0][0]

    raise ValueError("Не удалось определить колонку с подсчётами UMI (reads/count).")

def per_chrom_weighted_mean(df: Optional[pd.DataFrame]) -> float:
    if df is None or df.empty:
        return np.nan
    need = {"chrom", "length", "mean"}
    if not need.issubset(set(df.columns)):
        return np.nan
    wt = pd.to_numeric(df["length"], errors="coerce")
    mu = pd.to_numeric(df["mean"], errors="coerce")
    mask = wt.notna() & mu.notna()
    if not mask.any():
        return np.nan
    denom = float(wt[mask].sum())
    if denom <= 0:
        return np.nan
    return float((mu[mask] * wt[mask]).sum() / denom)

# -------------------- interpretation --------------------

DEFAULT_THRESH = {
    "mapped_percent_min": 95.0,
    "properly_paired_min": 95.0,
    "duplication_rate_max": 70.0,       # %
    "mean_umis_per_pos_max": 2.0,
    "max_umis_per_pos_max": 500.0,
    "eff_dedup_min": 60.0,              # %
    "singletons_min": 50.0,             # %
}

def status_from_issues(n_major: int, n_minor: int) -> str:
    if n_major >= 1:
        return "ISSUE"
    if n_minor >= 1:
        return "MINOR"
    return "OK"

def interpret_sample(row: Dict[str, float], thresh: Dict[str, float]) -> Tuple[str, List[str]]:
    bullets: List[str] = []
    major = minor = 0

    mp = row.get("mapped_percent", np.nan)
    if not np.isnan(mp):
        if mp < thresh["mapped_percent_min"]:
            bullets.append(f"Низкий mapping: {fmt_num(mp)}% (< {thresh['mapped_percent_min']}%).")
            major += 1
        else:
            bullets.append(f"Сопоставление с референсом на уровне {fmt_num(mp)}% — норма.")

    pp = row.get("properly_paired_percent", np.nan)
    if not np.isnan(pp):
        if pp < thresh["properly_paired_min"]:
            bullets.append(f"Проблемы со спариванием: properly paired {fmt_num(pp)}% (< {thresh['properly_paired_min']}%).")
            major += 1
        else:
            bullets.append(f"Парность чтений отличная: properly paired {fmt_num(pp)}%.")

    dr = row.get("duplication_rate_flagstat", np.nan)
    if not np.isnan(dr):
        if dr > thresh["duplication_rate_max"]:
            bullets.append(f"Высокие дубликаты по flagstat: {fmt_num(dr)}% (> {thresh['duplication_rate_max']}%).")
            minor += 1
        else:
            bullets.append(f"Дубликаты по flagstat в пределах нормы: {fmt_num(dr)}%.")

    eff = row.get("eff_dedup_pct", np.nan)
    if not np.isnan(eff):
        if eff < thresh["eff_dedup_min"]:
            bullets.append(f"Низкая эффективность дедупликации: {fmt_num(eff)}% (< {thresh['eff_dedup_min']}%). Возможна переамплификация или ошибки в UMI-парсинге.")
            minor += 1
        else:
            bullets.append(f"Эффективность дедупликации {fmt_num(eff)}% — ожидаемо.")

    mean_pp = row.get("mean_umis_per_pos", np.nan)
    if not np.isnan(mean_pp):
        if mean_pp > thresh["mean_umis_per_pos_max"]:
            bullets.append(f"Пиковость покрытия (mean_umis_per_pos={fmt_num(mean_pp)} > {thresh['mean_umis_per_pos_max']}). Проверьте «горячие точки».")
            minor += 1
        else:
            bullets.append(f"Среднее UMI/позицию = {fmt_num(mean_pp)} — без явной пиковости.")

    max_pp = row.get("max_umis_per_pos", np.nan)
    if not np.isnan(max_pp):
        if max_pp > thresh["max_umis_per_pos_max"]:
            bullets.append(f"Экстремальные пики: max_umis_per_pos={fmt_num(max_pp)} (> {thresh['max_umis_per_pos_max']}). Рекомендация: маска/фильтр проблемных регионов.")
            minor += 1
        else:
            bullets.append(f"Максимум UMI на позицию = {fmt_num(max_pp)} — экстремумов нет.")

    sing = row.get("singletons_pct", np.nan)
    if not np.isnan(sing):
        if sing < thresh["singletons_min"]:
            bullets.append(f"Низкая доля синглетонов {fmt_num(sing)}% (< {thresh['singletons_min']}%). Возможна низкая комплексность.")
            minor += 1
        else:
            bullets.append(f"Высокая комплексность: синглетоны {fmt_num(sing)}%.")

    before = row.get("coverage_mean_before", np.nan)
    after  = row.get("coverage_mean_after", np.nan)
    if not np.isnan(before) and not np.isnan(after):
        bullets.append(f"Среднее покрытие (взвеш.) до/после: {fmt_num(before)} → {fmt_num(after)} (ожидаемое снижение после дедупликации).")

    status = status_from_issues(major, minor)
    return status, bullets

def render_interpretation(status: str, bullets: List[str]) -> str:
    lis = "".join([f"<li>{b}</li>" for b in bullets]) if bullets else "<li>Данные неполные, формальные проверки пропущены.</li>"
    return f"<div><span class='badge {status}'>{status}</span><ul>{lis}</ul></div>"

def build_glossary() -> Dict[str, str]:
    return {
        "input_reads": "Входные чтения до дедупликации (UMI-tools). Отражают объём сырья.",
        "output_reads": "Чтения после дедупликации (UMI-tools). Эффективный выход после UMI-группировки.",
        "eff_dedup_%": "Эффективность дедупликации: output_reads / input_reads × 100%.",
        "n_umis": "Число уникальных UMI. Оценка разнообразия библиотеки.",
        "reads/UMI median": "Медианное число чтений на UMI-кластер. Высокие значения намекают на PCR-джекпоты.",
        "singletons_%": "Доля UMI с ровно 1 чтением. Высокая доля говорит о высокой комплексности.",
        "mean_umis_per_pos": "Среднее число UMI на позицию. Близость к 1 — равномерность; рост — пиковость.",
        "max_umis_per_pos": "Максимум UMI на позицию. Экстремумы = «горячие точки».",
        "mapped_percent": "Процент чтений, сопоставленных с референсом (flagstat).",
        "properly_paired_percent": "Доля «правильно спаренных» чтений (flagstat).",
        "duplication_rate_flagstat": "Оценка дубликатов по flagstat (%).",
        "coverage_mean_before": "Среднее взвешенное покрытие (mosdepth) до дедупликации.",
        "coverage_mean_after": "Среднее взвешенное покрытие после дедупликации.",
    }

# -------------------- Single report --------------------

def single_report(
    sample_dir: str,
    prefix: str,
    outdir: str,
    thresh: Dict[str, float],
    top_positions: int = 50,
    strict_conflicts: bool = False
) -> str:
    ensure_dir(outdir)

    paths, manifest = autodiscover(sample_dir, strict_conflicts=strict_conflicts)

    # Load
    df_per_umi      = read_table(paths["per_umi"])
    df_per_umi_pos  = read_table(paths["per_umi_pos"])
    umi_log         = parse_umi_tools_log(paths["umi_tools"])
    df_mos_before   = parse_mosdepth_summary(paths["mos_before"])
    df_mos_after    = parse_mosdepth_summary(paths["mos_after"])
    df_adapters     = parse_mark_adapters_hist(paths["mark_adapters"])
    flagstat        = parse_flagstat(paths["flagstat"])

    # UMI stats
    umi_stats = {}
    singletons_pct = np.nan
    reads_median = np.nan
    reads_sum = np.nan
    umi_n = np.nan
    umihist_figs: List[go.Figure] = []
    top_umi_df = None
    per_umi_cnt_col = None

    if df_per_umi is not None and not df_per_umi.empty:
        cnt_col = detect_per_umi_count_col(df_per_umi)
        per_umi_cnt_col = cnt_col
        cnt = pd.to_numeric(df_per_umi[cnt_col], errors="coerce").dropna()
        umi_n = float(len(df_per_umi))
        reads_sum = float(cnt.sum()) if len(cnt) else np.nan
        reads_median = float(cnt.median()) if len(cnt) else np.nan
        singletons_pct = 100.0 * float((cnt == 1).sum()) / max(len(cnt), 1)
        qs = quantiles(cnt)
        umi_stats = {
            "UMI (n)": umi_n,
            "Reads total (sum)": reads_sum,
            "Reads/UMI (median)": reads_median,
            "Reads/UMI q05": qs["q5"],
            "Reads/UMI q25": qs["q25"],
            "Reads/UMI q50": qs["q50"],
            "Reads/UMI q75": qs["q75"],
            "Reads/UMI q95": qs["q95"],
            "Singletons (%)": singletons_pct,
            "Detected count column": str(cnt_col),
        }
        # plots
        umihist_figs.append(fig_hist(f"{prefix}: распределение reads/UMI (log10)", cnt, "reads/UMI", log10=True))
        cnt_sorted = np.sort(cnt)[::-1]
        top_frac = np.arange(1, len(cnt_sorted) + 1) / len(cnt_sorted)
        cum_reads = np.cumsum(cnt_sorted) / max(cnt_sorted.sum(), 1.0)
        umihist_figs.append(fig_line(f"{prefix}: cumulative reads vs top-UMI fraction", top_frac, cum_reads, "Top fraction of UMI", "Fraction of total reads"))
        top_umi_df = df_per_umi.sort_values(by=cnt_col, ascending=False).head(50)

    # per-position coverage
    pos_plot_html = ""
    pos_table_html = ""
    if df_per_umi_pos is not None and not df_per_umi_pos.empty:
        cols = {str(c).lower(): c for c in df_per_umi_pos.columns}
        pos_col = cols.get("position") or cols.get("pos") or list(df_per_umi_pos.columns)[0]
        cov_col = cols.get("coverage") or cols.get("reads") or list(df_per_umi_pos.columns)[-1]
        srt = df_per_umi_pos[[pos_col, cov_col]].dropna().sort_values(by=pos_col)
        srt.columns = ["position", "coverage"]
        pos_plot_html = div_plot(fig_line(f"{prefix}: coverage per position (per-UMI per-position table)", srt["position"], srt["coverage"], "position", "coverage"))
        top_pos = srt.sort_values("coverage", ascending=False).head(top_positions)
        pos_table_html = "<h3>ТОП-пики по позициям</h3>" + table_from_df(top_pos)

    cov_before = per_chrom_weighted_mean(df_mos_before)
    cov_after  = per_chrom_weighted_mean(df_mos_after)
    chrom_join = None
    if df_mos_before is not None and df_mos_after is not None:
        b = df_mos_before
        a = df_mos_after
        if set(["chrom", "mean"]).issubset(set(b.columns)) and set(["chrom", "mean"]).issubset(set(a.columns)):
            chrom_join = b[["chrom", "mean"]].merge(a[["chrom", "mean"]], on="chrom", suffixes=("_before", "_after"))
            chrom_join["delta_after_minus_before"] = pd.to_numeric(chrom_join["mean_after"], errors="coerce") - pd.to_numeric(chrom_join["mean_before"], errors="coerce")

    row = {
        "sample": os.path.basename(sample_dir.rstrip("/")),
        "dir": sample_dir,
        "umi_n": umi_n,
        "reads_sum": reads_sum,
        "reads_median": reads_median,
        "singletons_pct": singletons_pct,
        "input_reads": umi_log.get("input_reads", np.nan),
        "output_reads": umi_log.get("output_reads", np.nan),
        "mean_umis_per_pos": umi_log.get("mean_umis_per_pos", np.nan),
        "max_umis_per_pos": umi_log.get("max_umis_per_pos", np.nan),
        "mapped_percent": flagstat.get("mapped_percent", np.nan),
        "properly_paired_percent": flagstat.get("properly_paired_percent", np.nan),
        "duplication_rate_flagstat": flagstat.get("duplication_rate_flagstat", np.nan),
        "coverage_mean_before": cov_before,
        "coverage_mean_after": cov_after,
    }
    if not np.isnan(row.get("input_reads", np.nan)) and row["input_reads"] > 0 and not np.isnan(row.get("output_reads", np.nan)):
        row["eff_dedup_pct"] = 100.0 * row["output_reads"] / row["input_reads"]
    else:
        row["eff_dedup_pct"] = np.nan

    status, bullets = interpret_sample(row, thresh)

    # HTML
    title = f"{prefix}: подробный отчёт"
    html: List[str] = [html_header(title)]

    html.append("<div class='card'><b>Окружение</b>" + table_from_dict(env_info(), "Компонент", "Версия") + "</div>")

    # manifest + paths
    html.append("<div class='card'><b>Autodiscover: выбранные файлы</b>")
    html.append(table_from_dict({k: (paths[k] or "(none)") for k in paths}, "Тип", "Путь"))
    html.append("<div class='muted'>Ниже — manifest: выбранные файлы + все кандидаты по паттернам (для воспроизводимости).</div>")
    html.append(table_from_df(manifest, max_rows=3000))
    html.append("</div>")

    summary_dict = {
        "Sample": row["sample"],
        "UMI (n)": row["umi_n"],
        "Reads total (sum)": row["reads_sum"],
        "Reads/UMI (median)": row["reads_median"],
        "Singletons (%)": row["singletons_pct"],
        "UMI-tools: input_reads": row["input_reads"],
        "UMI-tools: output_reads": row["output_reads"],
        "Eff. dedup (%)": row["eff_dedup_pct"],
        "mean_umis_per_pos": row["mean_umis_per_pos"],
        "max_umis_per_pos": row["max_umis_per_pos"],
        "flagstat: mapped %": row["mapped_percent"],
        "flagstat: properly paired %": row["properly_paired_percent"],
        "flagstat: duplication rate %": row["duplication_rate_flagstat"],
        "coverage mean (before)": row["coverage_mean_before"],
        "coverage mean (after)": row["coverage_mean_after"],
    }
    html.append("<div class='card'><b>Краткая сводка</b>" + table_from_dict(summary_dict) + render_interpretation(status, bullets) + "</div>")

    # UMI block
    html.append("<div class='card'><b>UMI распределения</b>")
    if umi_stats:
        html.append(table_from_dict(umi_stats, "Показатель", "Значение"))
        for f in umihist_figs:
            html.append(div_plot(f))
        if top_umi_df is not None:
            html.append("<h3>ТОП-50 UMI по числу чтений</h3>" + table_from_df(top_umi_df))
    else:
        html.append("<div class='muted'>нет данных по UMI (per_umi отсутствует или пуст)</div>")
    html.append("</div>")

    if pos_plot_html:
        html.append("<div class='card'><b>Пер-UMI покрытие по позициям</b>" + pos_plot_html + pos_table_html + "</div>")

    umi_log_view = {}
    if umi_log:
        keep = ["total_umis", "n_umis", "input_reads", "output_reads", "positions_deduped",
                "mean_umis_per_pos", "max_umis_per_pos", "chimeric_pairs", "read1_unmapped", "read2_unmapped"]
        umi_log_view = {k: umi_log.get(k, np.nan) for k in keep}
        html.append("<div class='card'><b>UMI-tools статистика</b>" + table_from_dict(umi_log_view) + "</div>")
    else:
        html.append("<div class='card'><b>UMI-tools статистика</b><div class='muted'>umi_tools файл не найден или не распарсился</div></div>")

    if flagstat:
        html.append("<div class='card'><b>samtools flagstat</b>" + table_from_dict(flagstat) + "</div>")
    else:
        html.append("<div class='card'><b>samtools flagstat</b><div class='muted'>flagstat файл не найден или пуст</div></div>")

    if df_mos_before is not None or df_mos_after is not None:
        html.append("<div class='card'><b>Покрытие (mosdepth)</b>")
        if df_mos_before is not None:
            html.append("<h3>До дедупликации (фрагмент)</h3>" + table_from_df(df_mos_before.head(200)))
        if df_mos_after is not None:
            html.append("<h3>После дедупликации (фрагмент)</h3>" + table_from_df(df_mos_after.head(200)))
        if chrom_join is not None and not chrom_join.empty:
            html.append(div_plot(fig_scatter("Mean coverage: before vs after (per chrom)", chrom_join["mean_before"], chrom_join["mean_after"], "before", "after")))
            html.append(div_plot(fig_bar("Δ after-before (per chrom)", chrom_join["chrom"], chrom_join["delta_after_minus_before"], "chrom", "Δ mean")))
        html.append("</div>")

    if df_adapters is not None and not df_adapters.empty:
        adapter_summary = {
            "adapter_clipped_reads": float(pd.to_numeric(df_adapters["read_count"], errors="coerce").fillna(0).sum()),
            "adapter_max_clip": int(pd.to_numeric(df_adapters["clipped_bases"], errors="coerce").fillna(0).max()),
        }
        html.append("<div class='card'><b>Клиппинг адаптеров (MarkIlluminaAdapters)</b>")
        html.append(table_from_dict(adapter_summary))
        html.append(div_plot(fig_bar("Histogram of clipped_bases", df_adapters["clipped_bases"], df_adapters["read_count"], "clipped_bases", "read_count")))
        html.append("</div>")

    html.append("<div class='card'><b>Глоссарий метрик</b>" + table_from_dict(build_glossary(), "Метрика", "Пояснение") + "</div>")

    out_html = os.path.join(outdir, f"{prefix}_report_v3_3.html")
    with open(out_html, "w", encoding="utf-8") as f:
        f.write("".join(html + [html_footer()]))

    # CSV summary
    row_csv = {k: (v if not (isinstance(v, float) and (np.isnan(v) or np.isinf(v))) else "") for k, v in row.items()}
    pd.DataFrame([row_csv]).to_csv(os.path.join(outdir, f"{prefix}_summary_v3_3.csv"), index=False)

    # manifest
    manifest.to_csv(os.path.join(outdir, f"{prefix}_autodiscover_manifest_v3_3.csv"), index=False)

    if umi_log_view:
        pd.DataFrame([umi_log_view]).to_csv(os.path.join(outdir, f"{prefix}_umi_tools_summary_v3_3.csv"), index=False)
    if chrom_join is not None and not chrom_join.empty:
        chrom_join.to_csv(os.path.join(outdir, f"{prefix}_mosdepth_before_after_delta_v3_3.csv"), index=False)

    return out_html

# -------------------- Aggregate report --------------------

def walk_dirs(root: str, pattern: str) -> List[str]:
    paths = glob.glob(os.path.join(root, pattern))
    return sorted([p for p in paths if os.path.isdir(p)])

def extract_single_row(sample_dir: str, strict_conflicts: bool = False) -> Tuple[Dict[str, float], pd.DataFrame]:
    P, manifest = autodiscover(sample_dir, strict_conflicts=strict_conflicts)

    umi_log = parse_umi_tools_log(P["umi_tools"])
    flag = parse_flagstat(P["flagstat"])
    df_per_umi = read_table(P["per_umi"])

    umi_n = reads_sum = reads_median = singletons_pct = np.nan
    if df_per_umi is not None and not df_per_umi.empty:
        try:
            col = detect_per_umi_count_col(df_per_umi)
            vals = pd.to_numeric(df_per_umi[col], errors="coerce").dropna()
            umi_n = float(len(df_per_umi))
            reads_sum = float(vals.sum()) if len(vals) else np.nan
            reads_median = float(vals.median()) if len(vals) else np.nan
            singletons_pct = 100.0 * float((vals == 1).sum()) / max(len(vals), 1)
        except Exception:
            pass

    df_mos_before = parse_mosdepth_summary(P["mos_before"])
    df_mos_after  = parse_mosdepth_summary(P["mos_after"])
    cov_before = per_chrom_weighted_mean(df_mos_before)
    cov_after  = per_chrom_weighted_mean(df_mos_after)

    input_reads = umi_log.get("input_reads", np.nan)
    output_reads = umi_log.get("output_reads", np.nan)
    eff = 100.0 * output_reads / input_reads if (not np.isnan(input_reads) and input_reads > 0 and not np.isnan(output_reads)) else np.nan

    row = {
        "sample": os.path.basename(sample_dir.rstrip("/")),
        "dir": sample_dir,
        "umi_n": umi_n,
        "reads_sum": reads_sum,
        "reads_median": reads_median,
        "singletons_pct": singletons_pct,
        "input_reads": input_reads,
        "output_reads": output_reads,
        "eff_dedup_pct": eff,
        "mean_umis_per_pos": umi_log.get("mean_umis_per_pos", np.nan),
        "max_umis_per_pos": umi_log.get("max_umis_per_pos", np.nan),
        "mapped_percent": flag.get("mapped_percent", np.nan),
        "properly_paired_percent": flag.get("properly_paired_percent", np.nan),
        "duplication_rate_flagstat": flag.get("duplication_rate_flagstat", np.nan),
        "coverage_mean_before": cov_before,
        "coverage_mean_after": cov_after,
        "per_umi_path": P.get("per_umi") or "",
        "per_umi_pos_path": P.get("per_umi_pos") or "",
        "umi_tools_path": P.get("umi_tools") or "",
        "flagstat_path": P.get("flagstat") or "",
    }
    return row, manifest

def aggregate_report(
    root: str,
    pattern: str,
    outdir: str,
    prefix: str,
    thresh: Dict[str, float],
    skip_bad: bool,
    strict_conflicts: bool = False
) -> str:
    ensure_dir(outdir)
    dirs = walk_dirs(root, pattern)
    if not dirs:
        raise SystemExit(f"Не найдено подкаталогов по шаблону {pattern} в {root}")

    rows: List[Dict[str, float]] = []
    errors: List[Tuple[str, str]] = []
    manifests: List[pd.DataFrame] = []

    for d in dirs:
        try:
            r, man = extract_single_row(d, strict_conflicts=strict_conflicts)
            rows.append(r)
            manifests.append(man)
        except Exception as e:
            rows.append({"sample": os.path.basename(d.rstrip("/")), "dir": d, "error": str(e)})
            errors.append((d, str(e)))

    df = pd.DataFrame(rows)

    df_for_stats = df.copy()
    if skip_bad:
        keep_mask = (
            (~df_for_stats.get("umi_n", pd.Series(dtype=float)).isna()) |
            (~df_for_stats.get("input_reads", pd.Series(dtype=float)).isna()) |
            (~df_for_stats.get("mapped_percent", pd.Series(dtype=float)).isna())
        )
        df_for_stats = df_for_stats[keep_mask].copy()

    interp_rows = []
    base = df_for_stats if len(df_for_stats) else df
    for _, r in base.fillna(np.nan).iterrows():
        status, bullets = interpret_sample(r.to_dict(), thresh)
        interp_rows.append({"sample": r.get("sample", ""), "status": status, "comment": " ".join(bullets)})
    df_interp = pd.DataFrame(interp_rows)

    status_counts = df_interp["status"].value_counts().to_dict() if not df_interp.empty else {}
    pass_rate = 100.0 * status_counts.get("OK", 0) / max(len(df_interp), 1) if len(df_interp) else np.nan

    title = f"{prefix}: агрегированный отчёт по {len(df)} образцам"
    html: List[str] = [html_header(title)]

    html.append("<div class='card'><b>Окружение</b>" + table_from_dict(env_info(), "Компонент", "Версия") + "</div>")
    html.append("<div class='card'><b>Параметры запуска</b>" + table_from_dict({
        "root": root,
        "glob": pattern,
        "n_samples_total": len(df),
        "n_samples_used_for_stats": int(len(base)),
        "skip_bad_samples": bool(skip_bad),
        "strict_conflicts": bool(strict_conflicts),
    }) + "</div>")

    cohort_kpis = {
        "Samples (n)": int(len(base)),
        "OK / MINOR / ISSUE": f"{status_counts.get('OK',0)} / {status_counts.get('MINOR',0)} / {status_counts.get('ISSUE',0)}",
        "Pass rate (OK, %)": pass_rate,
        "UMI (median)": float(np.nanmedian(pd.to_numeric(base["umi_n"], errors="coerce"))) if "umi_n" in base and len(base) else np.nan,
        "Reads sum (median)": float(np.nanmedian(pd.to_numeric(base["reads_sum"], errors="coerce"))) if "reads_sum" in base and len(base) else np.nan,
        "Eff. dedup (median, %)": float(np.nanmedian(pd.to_numeric(base["eff_dedup_pct"], errors="coerce"))) if "eff_dedup_pct" in base and len(base) else np.nan,
    }
    html.append("<div class='card'><b>Итоги по когорте</b>" + table_from_dict(cohort_kpis) + "</div>")

    html.append("<div class='card'><b>Сводная таблица по образцам</b>" + table_from_df(df) + "</div>")
    html.append("<div class='card'><b>Пояснения по каждому образцу</b>" + table_from_df(df_interp) + "</div>")

    for col, ylab in [
        ("reads_sum", "Reads sum"),
        ("umi_n", "UMI count"),
        ("eff_dedup_pct", "Eff. dedup (%)"),
        ("mapped_percent", "Mapped %"),
        ("properly_paired_percent", "Properly paired %"),
        ("duplication_rate_flagstat", "Duplication rate %"),
        ("mean_umis_per_pos", "Mean UMI/pos"),
        ("max_umis_per_pos", "Max UMI/pos"),
    ]:
        if col in base.columns:
            vals = pd.to_numeric(base[col], errors="coerce")
            if vals.notna().any():
                order = np.argsort(vals.fillna(-np.inf).to_numpy())[::-1]
                html.append(div_plot(fig_bar(f"Рейтинг: {col}", base["sample"].iloc[order], vals.iloc[order], "sample", ylab)))

    num = base.select_dtypes(include=[np.number]).copy()
    if num.shape[1] >= 2:
        corr = num.corr(numeric_only=True)
        html.append(div_plot(fig_heatmap("Корреляции метрик", corr.values, corr.columns, corr.index, -1, 1, "r")))

    html.append("<div class='card'><b>Глоссарий метрик</b>" + table_from_dict(build_glossary(), "Метрика", "Пояснение") + "</div>")

    out_html = os.path.join(outdir, f"{prefix}_aggregate_report_v3_3.html")
    with open(out_html, "w", encoding="utf-8") as f:
        f.write("".join(html + [html_footer()]))

    df.to_csv(os.path.join(outdir, f"{prefix}_aggregate_summary_v3_3.csv"), index=False)
    df_interp.to_csv(os.path.join(outdir, f"{prefix}_aggregate_interpretation_v3_3.csv"), index=False)

    if manifests:
        pd.concat(manifests, ignore_index=True).to_csv(os.path.join(outdir, f"{prefix}_aggregate_autodiscover_manifest_v3_3.csv"), index=False)

    if errors:
        with open(os.path.join(outdir, f"{prefix}_aggregate_errors_v3_3.txt"), "w", encoding="utf-8") as ef:
            for d, e in errors:
                ef.write(f"{d}\t{e}\n")

    return out_html

# -------------------- CLI --------------------

def build_parser():
    ap = argparse.ArgumentParser(
        description="Human-readable HTML reports for ATOM/UMI — v3_3 (fixed autodiscover + manifest)."
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add_thresh_args(p):
        p.add_argument("--mapped-min", type=float, default=DEFAULT_THRESH["mapped_percent_min"])
        p.add_argument("--paired-min", type=float, default=DEFAULT_THRESH["properly_paired_min"])
        p.add_argument("--dups-max", type=float, default=DEFAULT_THRESH["duplication_rate_max"])
        p.add_argument("--mean-pp-max", type=float, default=DEFAULT_THRESH["mean_umis_per_pos_max"])
        p.add_argument("--max-pp-max", type=float, default=DEFAULT_THRESH["max_umis_per_pos_max"])
        p.add_argument("--eff-min", type=float, default=DEFAULT_THRESH["eff_dedup_min"])
        p.add_argument("--singletons-min", type=float, default=DEFAULT_THRESH["singletons_min"])

    p1 = sub.add_parser("single", help="Отчёт по одному образцу")
    p1.add_argument("--input-dir", required=True, type=str, help="Каталог образца")
    p1.add_argument("--prefix", required=True, type=str, help="Префикс имени отчёта")
    p1.add_argument("--out", default="reports", type=str, help="Куда сохранять")
    p1.add_argument("--top-positions", default=50, type=int, help="Сколько позиций выводить в ТОП-пиках")
    p1.add_argument("--strict-conflicts", action="store_true", help="Падать, если autodiscover нашёл >1 кандидата на файл.")
    add_thresh_args(p1)

    p2 = sub.add_parser("aggregate", help="Агрегированный отчёт по каталогу")
    p2.add_argument("--root", required=True, type=str, help="Корень с подкаталогами образцов")
    p2.add_argument("--glob", default="*/", type=str, help="Шаблон подкаталогов (напр., '*/' или 'ATOMSEQ*/')")
    p2.add_argument("--prefix", default="COHORT", type=str, help="Префикс для файлов отчёта")
    p2.add_argument("--out", default="reports", type=str, help="Куда сохранять")
    p2.add_argument("--skip-bad-samples", action="store_true", dest="skip_bad_samples",
                    help="Исключать из аналитики сэмплы без ключевых сигналов (в сводной таблице остаются).")
    p2.add_argument("--strict-conflicts", action="store_true", help="Падать, если autodiscover нашёл >1 кандидата на файл.")
    add_thresh_args(p2)

    return ap

def main():
    ap = build_parser()
    args = ap.parse_args()

    thresh = {
        "mapped_percent_min": args.mapped_min,
        "properly_paired_min": args.paired_min,
        "duplication_rate_max": args.dups_max,
        "mean_umis_per_pos_max": args.mean_pp_max,
        "max_umis_per_pos_max": args.max_pp_max,
        "eff_dedup_min": args.eff_min,
        "singletons_min": args.singletons_min,
    }

    if args.cmd == "single":
        out = single_report(
            args.input_dir,
            args.prefix,
            args.out,
            thresh,
            top_positions=getattr(args, "top_positions", 50),
            strict_conflicts=bool(getattr(args, "strict_conflicts", False))
        )
        print(f"[OK] HTML: {out}")

    elif args.cmd == "aggregate":
        out = aggregate_report(
            args.root,
            args.glob,
            args.out,
            args.prefix,
            thresh,
            skip_bad=bool(getattr(args, "skip_bad_samples", False)),
            strict_conflicts=bool(getattr(args, "strict_conflicts", False))
        )
        print(f"[OK] HTML: {out}")

if __name__ == "__main__":
    main()