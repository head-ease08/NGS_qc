#!/usr/bin/env python3
"""Минимальный веб-интерфейс для запуска NGS_QC (stdlib only).

Запуск (на сервере, из корня репозитория):
    python3 scripts/webui.py --host 0.0.0.0 --port 8080

Опционально для e-mail уведомлений (env):
    WEBUI_SMTP_HOST, WEBUI_SMTP_PORT, WEBUI_SMTP_FROM,
    WEBUI_SMTP_USER, WEBUI_SMTP_PASSWORD
"""

from __future__ import annotations

import argparse
import html
import json
import os
import shlex
import shutil
import smtplib
import subprocess
import threading
import time
import zipfile
from datetime import datetime
from email.message import EmailMessage
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

REPO = Path(__file__).resolve().parent.parent
RND_ROOT = Path("/mnt/RnD")
STATE_LOCK = threading.Lock()
STATE = {
    "running": False,
    "proc": None,
    "log": [],          # list[str]
    "returncode": None,
    "started_at": None,
    "finished_at": None,
    "cmd": "",
    "run_dir": "",
}
MAX_LOG_LINES = 4000


def _log(msg: str) -> None:
    ts = datetime.now().strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    with STATE_LOCK:
        STATE["log"].append(line)
        if len(STATE["log"]) > MAX_LOG_LINES:
            STATE["log"] = STATE["log"][-MAX_LOG_LINES:]


def _state_snapshot(from_idx: int = 0) -> dict:
    with STATE_LOCK:
        lines = STATE["log"][from_idx:]
        return {
            "running": STATE["running"],
            "returncode": STATE["returncode"],
            "started_at": STATE["started_at"],
            "finished_at": STATE["finished_at"],
            "cmd": STATE["cmd"],
            "run_dir": STATE["run_dir"],
            "log_from": from_idx,
            "log_next": from_idx + len(lines),
            "log": lines,
        }


def _send_email(to_addr: str, subject: str, body: str) -> str:
    to_addr = (to_addr or "").strip()
    if not to_addr:
        return "email not configured"
    host = os.environ.get("WEBUI_SMTP_HOST", "localhost")
    port = int(os.environ.get("WEBUI_SMTP_PORT", "25"))
    from_addr = os.environ.get("WEBUI_SMTP_FROM", "ngs-qc@localhost")
    user = os.environ.get("WEBUI_SMTP_USER", "")
    password = os.environ.get("WEBUI_SMTP_PASSWORD", "")
    msg = EmailMessage()
    msg["From"] = from_addr
    msg["To"] = to_addr
    msg["Subject"] = subject
    msg.set_content(body)
    with smtplib.SMTP(host, port, timeout=30) as s:
        if user:
            s.starttls()
            s.login(user, password)
        s.send_message(msg)
    return f"email sent to {to_addr}"


def _notify_done(to_addr: str, rc: int, cmd: str, run_dir: str) -> None:
    status = "OK" if rc == 0 else f"FAILED (rc={rc})"
    subject = f"[NGS_QC] {status}"
    body = (
        f"Pipeline finished: {status}\n"
        f"Run dir: {run_dir}\n"
        f"Command: {cmd}\n"
        f"Time: {datetime.now().isoformat(timespec='seconds')}\n"
    )
    try:
        result = _send_email(to_addr, subject, body)
        _log(result)
    except Exception as e:
        _log(f"email failed: {e}")


def _safe_under_rnd(src: str) -> Path:
    p = (RND_ROOT / src).resolve() if not os.path.isabs(src) else Path(src).resolve()
    rnd = RND_ROOT.resolve()
    # разрешаем только пути внутри /mnt/RnD (но не сам корень)
    if not str(p).startswith(str(rnd) + os.sep):
        raise ValueError(f"source must be under {RND_ROOT}")
    if not p.exists() or not p.is_dir():
        raise ValueError(f"source directory not found: {p}")
    return p


def _list_rnd() -> list[str]:
    if not RND_ROOT.exists():
        return []
    try:
        items = sorted(p.name for p in RND_ROOT.iterdir() if p.is_dir())
    except Exception:
        return []
    return items


def _run_copy(src_name: str, dst: str) -> str:
    src = _safe_under_rnd(src_name)
    dst_p = Path(dst).expanduser()
    if not str(dst_p).strip():
        raise ValueError("destination is empty")
    dst_p.mkdir(parents=True, exist_ok=True)
    cmd = ["cp", "-r", "--", str(src), str(dst_p)]
    _log(f"COPY: {' '.join(shlex.quote(c) for c in cmd)}")
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.stdout:
        for line in proc.stdout.rstrip().splitlines():
            _log(f"copy: {line}")
    if proc.stderr:
        for line in proc.stderr.rstrip().splitlines():
            _log(f"copy err: {line}")
    if proc.returncode != 0:
        raise RuntimeError(f"cp failed (rc={proc.returncode})")
    _log(f"COPY done: {src} -> {dst_p}")
    return str(dst_p / src.name)


def _build_config_args(form: dict) -> list[str]:
    # Простые ключи -> --config key=value (каждый отдельным --config)
    keys = [
        "run_dir", "sample_dir_glob", "r1_glob", "r2_glob",
        "layout", "sample_source", "genome", "protocol", "biomaterial",
        "chr_coverage", "lorenz", "bismark", "regions",
    ]
    args: list[str] = []
    for k in keys:
        v = (form.get(k) or "").strip()
        if v:
            args.extend(["--config", f"{k}={v}"])

    # umi.* (вложенный ключ — передаём JSON-значение; snakemake парсит YAML/JSON)
    if (form.get("umi_enabled") or "").strip().lower() in ("1", "true", "yes", "on"):
        umi = {
            "enabled": True,
            "mode": (form.get("umi_mode") or "per_umi").strip(),
            "extract_with_fastp": (form.get("umi_extract") or "").strip().lower() in ("1", "true", "yes", "on"),
        }
        args.extend(["--config", f"umi={json.dumps(umi)}"])

    # variant_calling.* (вложенный ключ)
    vc_s = (form.get("vc_somatic") or "").strip().lower() in ("1", "true", "yes", "on")
    vc_g = (form.get("vc_germline") or "").strip().lower() in ("1", "true", "yes", "on")
    if vc_s or vc_g:
        vc = {"somatic": vc_s, "germline": vc_g}
        args.extend(["--config", f"variant_calling={json.dumps(vc)}"])

    extra = (form.get("extra_config") or "").strip()
    if extra:
        # пользователь может дописать и --config, и другие аргументы snakemake
        args.extend(shlex.split(extra))
    return args


def _start_run(form: dict) -> None:
    with STATE_LOCK:
        if STATE["running"]:
            raise RuntimeError("run is already in progress")
        STATE["running"] = True
        STATE["log"] = []
        STATE["returncode"] = None
        STATE["started_at"] = datetime.now().isoformat(timespec="seconds")
        STATE["finished_at"] = None
        STATE["run_dir"] = (form.get("run_dir") or "").strip()

    smk_cmd = (form.get("smk_cmd") or "snakemake --cores 64 --latency-wait 60 --rerun-incomplete").strip()
    cmd = shlex.split(smk_cmd) + _build_config_args(form)
    notify = (form.get("notify_email") or "").strip()

    with STATE_LOCK:
        STATE["cmd"] = " ".join(shlex.quote(c) for c in cmd)

    def worker() -> None:
        _log("START: " + STATE["cmd"])
        try:
            proc = subprocess.Popen(
                cmd,
                cwd=str(REPO),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
            with STATE_LOCK:
                STATE["proc"] = proc
            assert proc.stdout is not None
            for line in proc.stdout:
                _log(line.rstrip("\n"))
            rc = proc.wait()
        except Exception as e:
            _log(f"ERROR: {e}")
            rc = 1
        with STATE_LOCK:
            STATE["running"] = False
            STATE["returncode"] = rc
            STATE["finished_at"] = datetime.now().isoformat(timespec="seconds")
            STATE["proc"] = None
        _log(f"FINISHED: rc={rc}")
        _notify_done(notify, rc, STATE["cmd"], STATE.get("run_dir", ""))

    t = threading.Thread(target=worker, daemon=True)
    t.start()


def _find_umi_report(run_dir: str) -> Path | None:
    rd = Path(run_dir)
    umi_dir = rd / "umi_output"
    if not umi_dir.is_dir():
        return None
    # точное имя по умолчанию или любой aggregate_report_v3_3.html
    candidates = sorted(umi_dir.glob("*_aggregate_report_v3_3.html"))
    if candidates:
        # берём самый свежий
        return max(candidates, key=lambda p: p.stat().st_mtime)
    return None


def _zip_final(run_dir: str) -> Path:
    rd = Path(run_dir)
    final_dir = rd / "final"
    if not final_dir.is_dir():
        raise FileNotFoundError(f"final dir not found: {final_dir}")
    tmp = Path(os.environ.get("TMPDIR", "/tmp")) / f"ngs_qc_final_{rd.name}_{int(time.time())}.zip"
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(final_dir.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(final_dir.parent))  # final/...
    return tmp


HTML_PAGE = r"""<!doctype html>
<html lang="ru">
<head>
  <meta charset="utf-8">
  <title>NGS_QC Web UI</title>
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <style>
    :root{--bg:#eaf4ec;--card:rgba(252,255,252,.88);--line:#cfe3d3;--ink:#1f3b2d;--soft:#5d7a68;--leaf:#3f8a64;--mint:#a9d5b8;--rose:#b4533f}
    *{box-sizing:border-box}
    body{margin:0;min-height:100vh;color:var(--ink);font:14px/1.45 "Segoe UI",system-ui,sans-serif;background:radial-gradient(circle at 15% 0,#f7fcf5,transparent 45%),radial-gradient(circle at 90% 100%,#d3ecdc,transparent 50%),var(--bg);background-attachment:fixed}
    .wrap{position:relative;z-index:1;max-width:1240px;margin:0 auto;padding:24px}
    header{padding:8px 4px 20px}
    h1{margin:0;font:600 34px/1.15 "Iowan Old Style","Palatino Linotype",Georgia,serif}
    h2{margin:0 0 14px;font:600 19px "Iowan Old Style","Palatino Linotype",Georgia,serif}
    h3{margin:20px 0 10px;padding-top:14px;border-top:1px solid var(--line);font-size:14px;color:var(--leaf)}
    header p{margin:6px 0 0}
    .grid{display:grid;grid-template-columns:minmax(0,7fr) minmax(0,5fr);gap:18px;align-items:start}
    .side{position:sticky;top:16px}
    .box{background:var(--card);border:1px solid var(--line);border-radius:18px;padding:20px;margin-bottom:18px;box-shadow:0 12px 32px -20px rgba(31,90,58,.45)}
    .fields{display:grid;grid-template-columns:repeat(auto-fill,minmax(190px,1fr));gap:12px}
    .wide{grid-column:1/-1}
    label{display:block;margin-bottom:4px;font-size:12px;font-weight:600;color:var(--soft)}
    input[type=text],select,textarea{width:100%;padding:8px 11px;border:1px solid var(--line);border-radius:10px;background:#fbfefb;color:var(--ink);font:inherit}
    textarea{height:74px;resize:vertical}
    input:focus,select:focus,textarea:focus,button:focus-visible{outline:3px solid var(--mint);outline-offset:1px}
    .checks{display:flex;flex-wrap:wrap;gap:10px;margin-top:12px}
    .check{display:flex;align-items:center;gap:8px;padding:7px 14px;border:1px solid var(--line);border-radius:99px;background:#f3faf4}
    .check label{margin:0;cursor:pointer}
    input[type=checkbox]{width:17px;height:17px;margin:0;accent-color:var(--leaf)}
    .actions{display:flex;flex-wrap:wrap;align-items:center;gap:10px;margin-top:14px}
    button{padding:9px 18px;border:1px solid var(--mint);border-radius:99px;background:#e3f3e7;color:var(--ink);font:600 13px "Segoe UI",system-ui,sans-serif;cursor:pointer;transition:background .2s}
    button:hover{background:var(--mint)}
    button.main{width:100%;padding:13px;margin-top:6px;border:0;font-size:15px;color:#fff;background:#347553}
    button.main:hover{background:#285c41}
    .muted{color:var(--soft);font-size:12.5px;overflow-wrap:anywhere}
    #status{display:inline-block;margin-left:6px;padding:3px 12px;border-radius:99px;background:#e6efe8;font-weight:700}
    #status.ok{background:#c8ead2;color:#1d6b3f}
    #status.bad{background:#f8e1da;color:var(--rose)}
    #cmd_show{font-family:ui-monospace,Consolas,monospace}
    #log{margin-top:10px;height:420px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;padding:14px;border-radius:12px;background:#17301f;color:#d5f0dc;font:12px/1.55 ui-monospace,Consolas,monospace}
    .dna{position:fixed;top:-10px;bottom:-10px;width:150px;display:flex;flex-direction:column;justify-content:space-between;opacity:.5;pointer-events:none}
    .dna.l{left:-35px}.dna.r{right:-35px}
    .dna i{position:relative;display:block;height:12px}
    .dna b,.dna u,.dna s{position:absolute;left:50%;animation:8s cubic-bezier(.37,0,.63,1) infinite alternate;animation-delay:inherit}
    .dna b,.dna u{top:0;width:12px;height:12px;margin-left:-6px;border-radius:50%;background:#4f9e75;animation-name:spin}
    .dna u{background:#9ccfae;animation-name:spin2}
    .dna s{top:5px;width:124px;height:2px;margin-left:-62px;background:linear-gradient(90deg,#4f9e75 50%,#9ccfae 50%);animation-name:turn}
    @keyframes spin{from{transform:translateX(-62px)}to{transform:translateX(62px)}}
    @keyframes spin2{from{transform:translateX(62px)}to{transform:translateX(-62px)}}
    @keyframes turn{from{transform:scaleX(1)}to{transform:scaleX(-1)}}
    @media(max-width:1500px){.dna{opacity:.25}}
    @media(max-width:900px){.grid{grid-template-columns:minmax(0,1fr)}.side{position:static}.wrap{padding:14px}}
    @media(prefers-reduced-motion:reduce){.dna *{animation-play-state:paused!important}}
  </style>
</head>
<body>
<div class="dna l" aria-hidden="true"><i style="animation-delay:-0.0s"><s></s><b></b><u></u></i><i style="animation-delay:-0.7s"><s></s><b></b><u></u></i><i style="animation-delay:-1.4s"><s></s><b></b><u></u></i><i style="animation-delay:-2.1s"><s></s><b></b><u></u></i><i style="animation-delay:-2.8s"><s></s><b></b><u></u></i><i style="animation-delay:-3.5s"><s></s><b></b><u></u></i><i style="animation-delay:-4.2s"><s></s><b></b><u></u></i><i style="animation-delay:-4.9s"><s></s><b></b><u></u></i><i style="animation-delay:-5.6s"><s></s><b></b><u></u></i><i style="animation-delay:-6.3s"><s></s><b></b><u></u></i><i style="animation-delay:-7.0s"><s></s><b></b><u></u></i><i style="animation-delay:-7.7s"><s></s><b></b><u></u></i><i style="animation-delay:-8.4s"><s></s><b></b><u></u></i><i style="animation-delay:-9.1s"><s></s><b></b><u></u></i><i style="animation-delay:-9.8s"><s></s><b></b><u></u></i><i style="animation-delay:-10.5s"><s></s><b></b><u></u></i><i style="animation-delay:-11.2s"><s></s><b></b><u></u></i><i style="animation-delay:-11.9s"><s></s><b></b><u></u></i><i style="animation-delay:-12.6s"><s></s><b></b><u></u></i><i style="animation-delay:-13.3s"><s></s><b></b><u></u></i><i style="animation-delay:-14.0s"><s></s><b></b><u></u></i><i style="animation-delay:-14.7s"><s></s><b></b><u></u></i><i style="animation-delay:-15.4s"><s></s><b></b><u></u></i><i style="animation-delay:-16.1s"><s></s><b></b><u></u></i><i style="animation-delay:-16.8s"><s></s><b></b><u></u></i><i style="animation-delay:-17.5s"><s></s><b></b><u></u></i><i style="animation-delay:-18.2s"><s></s><b></b><u></u></i><i style="animation-delay:-18.9s"><s></s><b></b><u></u></i><i style="animation-delay:-19.6s"><s></s><b></b><u></u></i><i style="animation-delay:-20.3s"><s></s><b></b><u></u></i><i style="animation-delay:-21.0s"><s></s><b></b><u></u></i><i style="animation-delay:-21.7s"><s></s><b></b><u></u></i><i style="animation-delay:-22.4s"><s></s><b></b><u></u></i><i style="animation-delay:-23.1s"><s></s><b></b><u></u></i></div>
<div class="dna r" aria-hidden="true"><i style="animation-delay:-3.0s"><s></s><b></b><u></u></i><i style="animation-delay:-3.7s"><s></s><b></b><u></u></i><i style="animation-delay:-4.4s"><s></s><b></b><u></u></i><i style="animation-delay:-5.1s"><s></s><b></b><u></u></i><i style="animation-delay:-5.8s"><s></s><b></b><u></u></i><i style="animation-delay:-6.5s"><s></s><b></b><u></u></i><i style="animation-delay:-7.2s"><s></s><b></b><u></u></i><i style="animation-delay:-7.9s"><s></s><b></b><u></u></i><i style="animation-delay:-8.6s"><s></s><b></b><u></u></i><i style="animation-delay:-9.3s"><s></s><b></b><u></u></i><i style="animation-delay:-10.0s"><s></s><b></b><u></u></i><i style="animation-delay:-10.7s"><s></s><b></b><u></u></i><i style="animation-delay:-11.4s"><s></s><b></b><u></u></i><i style="animation-delay:-12.1s"><s></s><b></b><u></u></i><i style="animation-delay:-12.8s"><s></s><b></b><u></u></i><i style="animation-delay:-13.5s"><s></s><b></b><u></u></i><i style="animation-delay:-14.2s"><s></s><b></b><u></u></i><i style="animation-delay:-14.9s"><s></s><b></b><u></u></i><i style="animation-delay:-15.6s"><s></s><b></b><u></u></i><i style="animation-delay:-16.3s"><s></s><b></b><u></u></i><i style="animation-delay:-17.0s"><s></s><b></b><u></u></i><i style="animation-delay:-17.7s"><s></s><b></b><u></u></i><i style="animation-delay:-18.4s"><s></s><b></b><u></u></i><i style="animation-delay:-19.1s"><s></s><b></b><u></u></i><i style="animation-delay:-19.8s"><s></s><b></b><u></u></i><i style="animation-delay:-20.5s"><s></s><b></b><u></u></i><i style="animation-delay:-21.2s"><s></s><b></b><u></u></i><i style="animation-delay:-21.9s"><s></s><b></b><u></u></i><i style="animation-delay:-22.6s"><s></s><b></b><u></u></i><i style="animation-delay:-23.3s"><s></s><b></b><u></u></i><i style="animation-delay:-24.0s"><s></s><b></b><u></u></i><i style="animation-delay:-24.7s"><s></s><b></b><u></u></i><i style="animation-delay:-25.4s"><s></s><b></b><u></u></i><i style="animation-delay:-26.1s"><s></s><b></b><u></u></i></div>
<div class="wrap">
<header>
  <h1>NGS_QC — запуск пайплайна</h1>
  <p class="muted">Серверный веб-интерфейс (stdlib). Копирование из /mnt/RnD опционально.</p>
</header>
<div class="grid">
<main>
<section class="box">
  <h2>1. Копирование данных (опционально)</h2>
  <div class="fields">
<div><label for="rnd_src">Источник из /mnt/RnD</label><select id="rnd_src"><option value="">(загрузка...)</option></select></div>
<div class=""><label for="copy_dst">Куда копировать (путь на сервере)</label><input type="text" id="copy_dst" placeholder="/path/to/destination"></div>
  </div>
  <div class="actions">
    <button type="button" onclick="doCopy()">Скопировать (cp -r)</button>
    <button type="button" onclick="refreshRnd()">Обновить</button>
  </div>
  <p class="muted">Копирует выбранную папку внутрь указанного пути. Можно пропустить.</p>
  <div id="copy_status" class="muted"></div>
</section>
<section class="box">
  <h2>2. Параметры запуска</h2>
  <div class="fields">
<div class="wide"><label for="run_dir">run_dir</label><input type="text" id="run_dir" placeholder="/path/to/run_dir"></div>
<div class=""><label for="sample_dir_glob">sample_dir_glob</label><input type="text" id="sample_dir_glob" value="*"></div>
<div class=""><label for="r1_glob">r1_glob</label><input type="text" id="r1_glob" value="*_R1.fq.gz"></div>
<div class=""><label for="r2_glob">r2_glob</label><input type="text" id="r2_glob" value="*_R2.fq.gz"></div>
<div><label for="layout">layout</label><select id="layout"><option>PE</option><option>SE</option></select></div>
<div><label for="sample_source">sample_source</label><select id="sample_source"><option value="fastq">fastq</option><option value="bam">bam</option></select></div>
<div><label for="genome">genome (preset)</label><select id="genome"><option>human</option><option>lambda</option></select></div>
<div><label for="protocol">protocol (preset)</label><select id="protocol"><option>SRSLY</option><option>PGTNG</option><option>SG</option><option>PTA</option><option>MALBAC</option><option>TN5</option></select></div>
<div><label for="biomaterial">biomaterial</label><select id="biomaterial"><option value="">(не задан)</option><option value="FFPE">FFPE</option></select></div>
<div><label for="chr_coverage">chr_coverage</label><select id="chr_coverage"><option value="auto">auto</option><option value="True">True</option><option value="False">False</option></select></div>
<div><label for="lorenz">lorenz</label><select id="lorenz"><option value="False">False</option><option value="True">True</option></select></div>
<div><label for="bismark">bismark</label><select id="bismark"><option value="False">False</option><option value="True">True</option></select></div>
<div><label for="regions">regions</label><select id="regions"><option value="False">False</option><option value="True">True</option></select></div>
</div>
<h3>UMI</h3>
<div class="fields"><div><label for="umi_mode">umi mode</label><select id="umi_mode"><option value="per_umi">per_umi</option><option value="consensus">consensus</option></select></div>
</div>
<div class="checks"><div class="check"><input type="checkbox" id="umi_enabled"><label for="umi_enabled">umi enabled</label></div>
<div class="check"><input type="checkbox" id="umi_extract" checked><label for="umi_extract">umi extract_with_fastp</label></div>
</div>
<h3>Variant calling</h3>
<div class="checks"><div class="check"><input type="checkbox" id="vc_somatic"><label for="vc_somatic">somatic</label></div>
<div class="check"><input type="checkbox" id="vc_germline"><label for="vc_germline">germline</label></div>
</div>
<h3>Команда / доп. конфиг</h3>
<div class="fields"><div class="wide"><label for="smk_cmd">Базовая команда</label><input type="text" id="smk_cmd" value="snakemake --cores 64 --latency-wait 60 --rerun-incomplete"></div>
<div class="wide"><label for="extra_config">Доп. --config / аргументы (сырой текст)</label><textarea id="extra_config" placeholder="например: --config enable_genome_qc=False"></textarea></div>
<div class="wide"><label for="notify_email">E-mail для уведомления (опц.)</label><input type="text" id="notify_email" placeholder="user@example.com"></div>
</div>
  <p class="muted">Для e-mail на сервере должен быть настроен SMTP (env WEBUI_SMTP_HOST/PORT/FROM/USER/PASSWORD).</p>
  <button type="button" class="main" onclick="startRun()">Запустить пайплайн</button>
</section>
</main>
<aside class="side">
<section class="box">
  <h2>3. Статус / лог</h2>
  <div>Статус: <span id="status">-</span></div>
  <div class="muted">Команда: <span id="cmd_show"></span></div>
  <div id="log"></div>
</section>
<section class="box">
  <h2>4. Скачать результаты</h2>
<div class=""><label for="dl_run_dir">run_dir для скачивания</label><input type="text" id="dl_run_dir" placeholder="тот же run_dir"></div>
  <div class="actions">
    <button type="button" onclick="downloadFinal()">Скачать final/ (zip)</button>
    <button type="button" onclick="downloadUmi()">Скачать UMI отчёт (html)</button>
  </div>
  <p class="muted">UMI-отчёт: umi_output/*_aggregate_report_v3_3.html (кнопка сработает, если файл есть).</p>
</section>
</aside>
</div>
</div>

<script>
let logNext = 0;
function v(id){ return document.getElementById(id).value; }
function c(id){ return document.getElementById(id).checked; }
function esc(s){ return (s||'').replace(/[&<>]/g, m=>({ '&':'&amp;','<':'&lt;','>':'&gt;' }[m])); }

async function refreshRnd(){
  const sel = document.getElementById('rnd_src');
  sel.innerHTML = '<option value="">(загрузка...)</option>';
  try {
    const r = await fetch('/api/rnd');
    const j = await r.json();
    sel.innerHTML = '<option value="">-- выберите папку --</option>';
    (j.items||[]).forEach(name => {
      const o = document.createElement('option'); o.value = name; o.textContent = name; sel.appendChild(o);
    });
  } catch(e){ sel.innerHTML = '<option value="">(ошибка)</option>'; }
}

async function doCopy(){
  const src = v('rnd_src');
  const dst = v('copy_dst') || v('run_dir');
  document.getElementById('copy_status').textContent = 'Копирование...';
  try {
    const r = await fetch('/api/copy', {method:'POST', headers:{'Content-Type':'application/json'},
      body: JSON.stringify({src, dst})});
    const j = await r.json();
    document.getElementById('copy_status').textContent = j.ok ? ('OK: ' + (j.result||'')) : ('Ошибка: ' + (j.error||''));
  } catch(e){ document.getElementById('copy_status').textContent = 'Ошибка: ' + e; }
}

function formData(){
  return {
    run_dir: v('run_dir'), sample_dir_glob: v('sample_dir_glob'), r1_glob: v('r1_glob'), r2_glob: v('r2_glob'),
    layout: v('layout'), sample_source: v('sample_source'), genome: v('genome'), protocol: v('protocol'),
    biomaterial: v('biomaterial'), chr_coverage: v('chr_coverage'), lorenz: v('lorenz'), bismark: v('bismark'), regions: v('regions'),
    umi_enabled: c('umi_enabled') ? '1':'', umi_mode: v('umi_mode'), umi_extract: c('umi_extract') ? '1':'',
    vc_somatic: c('vc_somatic') ? '1':'', vc_germline: c('vc_germline') ? '1':'',
    smk_cmd: v('smk_cmd'), extra_config: v('extra_config'), notify_email: v('notify_email')
  };
}

async function startRun(){
  if (!v('run_dir')) { alert('run_dir обязателен'); return; }
  document.getElementById('dl_run_dir').value = v('run_dir');
  logNext = 0; document.getElementById('log').textContent = '';
  try {
    const r = await fetch('/api/run', {method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify(formData())});
    const j = await r.json();
    if (!j.ok) alert('Ошибка: ' + (j.error||''));
  } catch(e){ alert('Ошибка: ' + e); }
}

async function poll(){
  try {
    const r = await fetch('/api/status?from=' + logNext);
    const j = await r.json();
    if (j.log && j.log.length) {
      const el = document.getElementById('log');
      el.textContent += j.log.join('\n') + '\n';
      el.scrollTop = el.scrollHeight;
      logNext = j.log_next || logNext;
    } else {
      logNext = j.log_next || logNext;
    }
    const st = document.getElementById('status');
    if (j.running) { st.textContent = 'RUNNING'; st.className='bad'; }
    else if (j.returncode === 0) { st.textContent = 'DONE (rc=0)'; st.className='ok'; }
    else if (j.returncode !== null && j.returncode !== undefined) { st.textContent = 'FAILED (rc=' + j.returncode + ')'; st.className='bad'; }
    else { st.textContent = 'idle'; st.className=''; }
    document.getElementById('cmd_show').textContent = j.cmd || '';
    if (j.run_dir && !v('dl_run_dir')) document.getElementById('dl_run_dir').value = j.run_dir;
  } catch(e) {}
}
setInterval(poll, 2000);
refreshRnd(); poll();
function downloadFinal(){
  const rd = v('dl_run_dir') || v('run_dir');
  if (!rd) { alert('run_dir не задан'); return; }
  window.location = '/api/download/final?run_dir=' + encodeURIComponent(rd);
}
function downloadUmi(){
  const rd = v('dl_run_dir') || v('run_dir');
  if (!rd) { alert('run_dir не задан'); return; }
  window.location = '/api/download/umi?run_dir=' + encodeURIComponent(rd);
}
</script>
</body>
</html>
"""


class Handler(BaseHTTPRequestHandler):
    server_version = "NGSQCWebUI/0.1"

    def _send_json(self, obj: dict, code: int = 200) -> None:
        data = json.dumps(obj, ensure_ascii=False).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def _send_html(self, text: str, code: int = 200) -> None:
        data = text.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def _send_text(self, text: str, code: int = 400) -> None:
        data = text.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "text/plain; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def _read_json(self) -> dict:
        n = int(self.headers.get("Content-Length", "0") or "0")
        raw = self.rfile.read(n) if n else b"{}"
        return json.loads(raw.decode("utf-8"))

    def do_GET(self):  # noqa: N802
        u = urlparse(self.path)
        qs = parse_qs(u.query)
        if u.path == "/":
            return self._send_html(HTML_PAGE)
        if u.path == "/api/rnd":
            return self._send_json({"ok": True, "items": _list_rnd()})
        if u.path == "/api/status":
            try:
                from_idx = int((qs.get("from") or ["0"])[0])
            except Exception:
                from_idx = 0
            return self._send_json(_state_snapshot(from_idx))
        if u.path == "/api/download/final":
            run_dir = (qs.get("run_dir") or [""])[0].strip()
            if not run_dir:
                return self._send_text("run_dir is required", 400)
            try:
                zpath = _zip_final(run_dir)
            except Exception as e:
                return self._send_text(f"error: {e}", 404)
            data = zpath.read_bytes()
            try:
                zpath.unlink()
            except Exception:
                pass
            self.send_response(200)
            self.send_header("Content-Type", "application/zip")
            self.send_header("Content-Disposition", 'attachment; filename="final.zip"')
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return
        if u.path == "/api/download/umi":
            run_dir = (qs.get("run_dir") or [""])[0].strip()
            if not run_dir:
                return self._send_text("run_dir is required", 400)
            p = _find_umi_report(run_dir)
            if not p:
                return self._send_text("UMI report not found in <run_dir>/umi_output/*_aggregate_report_v3_3.html", 404)
            data = p.read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Disposition", f'attachment; filename="{p.name}"')
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return
        return self._send_text("not found", 404)

    def do_POST(self):  # noqa: N802
        u = urlparse(self.path)
        try:
            form = self._read_json()
        except Exception as e:
            return self._send_json({"ok": False, "error": f"bad json: {e}"}, 400)
        if u.path == "/api/copy":
            src = (form.get("src") or "").strip()
            dst = (form.get("dst") or "").strip()
            if not src:
                return self._send_json({"ok": False, "error": "src is required"}, 400)
            if not dst:
                return self._send_json({"ok": False, "error": "dst is required"}, 400)
            try:
                result = _run_copy(src, dst)
                return self._send_json({"ok": True, "result": result})
            except Exception as e:
                _log(f"COPY error: {e}")
                return self._send_json({"ok": False, "error": str(e)}, 400)
        if u.path == "/api/run":
            try:
                _start_run(form)
                return self._send_json({"ok": True})
            except Exception as e:
                return self._send_json({"ok": False, "error": str(e)}, 400)
        return self._send_json({"ok": False, "error": "not found"}, 404)

    def log_message(self, fmt, *args):  # тише в консоли
        return


def main() -> None:
    ap = argparse.ArgumentParser(description="NGS_QC web UI (stdlib)")
    ap.add_argument("--host", default="0.0.0.0")
    ap.add_argument("--port", type=int, default=8080)
    args = ap.parse_args()
    srv = ThreadingHTTPServer((args.host, args.port), Handler)
    print(f"NGS_QC web UI: http://{args.host}:{args.port}  (repo: {REPO})")
    srv.serve_forever()


if __name__ == "__main__":
    main()
