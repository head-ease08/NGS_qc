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
latency-wait: 60

# -----------------------------------------------------
# Sample discovery
# -----------------------------------------------------
RUN_DIR = config["run_dir"]
SAMPLE_GLOB = config["sample_dir_glob"]
R1_GLOB = config["r1_glob"]
R2_GLOB = config["r2_glob"]
EXCLUDE = config.get("exclude_patterns", ["_filt", "_trimmo", "_unpaired"])
LAYOUT = config.get("layout", "PE")


def _is_raw(filename):
    """True if filename is a raw fq (none of exclude patterns)."""
    base = os.path.basename(filename)
    return not any(p in base for p in EXCLUDE)


def discover_samples():
    """
    Returns dict: sample_name -> {"dir": ..., "R1": ..., "R2": ...}
    For SE layout R2 key is absent.
    """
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
CHR_COV_DIR = os.path.join(RUN_DIR, "chr_coverage_output")
FINAL_DIR = os.path.join(RUN_DIR, "final")
REGIONS_DIR = os.path.join(RUN_DIR, "strat_analysis")
LORENZ_DIR = os.path.join(RUN_DIR, "lorenz_output")
BISMARK_DIR = os.path.join(RUN_DIR, "bismark_output")

# Conditional targets — chr coverage only for TN5
CHR_COV_TARGETS = (
    [os.path.join(CHR_COV_DIR, "chr_coverage.tsv")] if PROTOCOL == "TN5" else []
)

# Insert size is a PE-only metric (requires read pairs)
INSERT_SIZE_TARGETS = (
    [os.path.join(INSERT_DIR, "insert_size_summary.tsv")] if LAYOUT == "PE" else []
)

# Bulk insert size plot: кривые всех образцов на одном графике (PE only)
BULK_INSERT_TARGETS = (
    [os.path.join(INSERT_DIR, "insert_size_all_samples.png")] if LAYOUT == "PE" else []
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

# -----------------------------------------------------
# Include rules
# -----------------------------------------------------
include: "workflow/rules/qc.smk"
include: "workflow/rules/trim.smk"
include: "workflow/rules/align.smk"
include: "workflow/rules/metrics.smk"
include: "workflow/rules/final.smk"
include: "workflow/rules/plots.smk"
include: "workflow/rules/lorenz.smk"
include: "workflow/rules/bismark.smk"


# -----------------------------------------------------
# Target rule (что должно быть в итоге)
# -----------------------------------------------------
rule all:
    input:
        # FastQC + MultiQC
        os.path.join(MULTIQC_DIR, "multiqc_raw.html"),
        os.path.join(MULTIQC_DIR, "multiqc_filt.html"),
        # Aligned + indexed BAMs
        expand(os.path.join(BAM_DIR, "{sample}.bam.bai"), sample=SAMPLES),
        # Per-sample metrics
        os.path.join(FLAGSTAT_DIR, "alignment_summary.tsv"),
        os.path.join(WGA_DIR, "all_wga_metrics.tsv"),
        os.path.join(MADP_DIR, "madp_summary.tsv"),
        *INSERT_SIZE_TARGETS,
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
