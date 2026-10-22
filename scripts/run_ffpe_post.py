#!/usr/bin/env python3
"""
FFPE downstream decontamination / artifact filtering pipeline.

Orchestrates (tumor-only, no matched normal):
  1. Caller QC          - PASS filter, DP/AD/VAF thresholds
  2. FFPolish           - ML-based FFPE artifact classifier (VCF -> filtered VCF)
  3. Own pysam metrics  - strand bias, insert size, softclip fraction,
                          FFPE substitution class, read-end bias proxy
  4. Composite score    - combine all signals into FINAL_STATUS:
                          HARD_ARTIFACT / PROBABLE_FFPE_ARTIFACT / REVIEW / PASS / QC_FAIL

Variants are KEPT and flagged, never removed from the report.

Parallel architecture: FFPolish launched as a subprocess while
own metrics are computed in the main process.

Usage:
    python run_ffpe_post.py \
        --tumor-bam <BAM> --input-vcf <VCF> --reference <hg38.fa> \
        --outdir <OUTDIR> --sample-name <SAMPLE> \
        [--panel-bed <BED>]

Outputs:
    <outdir>/ffpe_post_report.tsv   - final report (columns per spec)
    <outdir>/ffpolish_out/           - FFPolish outputs
"""

import argparse
import logging
import os
import subprocess
import sys
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import pysam
from scipy import stats

# ---------------------------------------------------------------------------
# CONFIG  --  TODO: fill in all <PLACEHOLDER> values
# ---------------------------------------------------------------------------
CONFIG = {
    # --- inputs (overridable by CLI) ---
    "tumor_bam":       "<PATH_TO_TUMOR_BAM>",          # indexed BAM (.bai)
    "input_vcf":       "<PATH_TO_SOMATIC_VCF>",        # plain VCF; bgzipped+indexed here
    "reference_fasta": "<PATH_TO_HG38_FASTA>",         # hg38, indexed (.fai)
    "panel_bed":       "<PATH_TO_PANEL_BED>",          # target regions
    "panel_bed_url":   "",                             # if non-empty, download panel BED

    # --- outputs (overridable by CLI) ---
    "outdir":          "<PATH_TO_OUTPUT_DIR>",

    # --- sample info (overridable by CLI) ---
    "sample_name":     "<SAMPLE_NAME>",
    "read_length":     150,                             # TODO: set assay read length
    "adapter_r1":      "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",  # TODO: confirm
    "adapter_r2":      "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",  # TODO: confirm
    "organism":        "hg38",                          # Human/hg38/hg19/mm10/Mouse
    "panel_name":      "<PANEL_NAME>",                  # arbitrary label

    # --- external tools ---
    "ffpolish_bin":    "ffpolish",
    "samtools_bin":    "samtools",
    "bgzip_bin":       "bgzip",
    "tabix_bin":       "tabix",
    "wget_bin":        "wget",

    # --- caller QC thresholds (stage 1) ---
    "min_dp":          100,        # TODO: set
    "min_alt_reads":   5,          # TODO: set
    "min_vaf":         0.02,       # TODO: set
    "keep_nonpass":    False,      # drop variants with FILTER != PASS (else keep as QC_FAIL)
    "include_qc_fail_in_report": True,  # include QC-failed variants in final TSV as QC_FAIL

    # --- composite score thresholds (stages 9-10) ---
    "low_vaf":              0.05,   # TODO: tune
    "strand_bias_extreme":  0.05,   # alt_fwd/(alt_fwd+alt_rev) outside [1-x, x] => extreme
    "softclip_high":        0.50,   # => hard artifact signal
    "softclip_moderate":    0.30,   # => weak feature
    "read_end_p_hard":      1e-6,
    "read_end_p_weak":      0.05,
    "insert_size_z":       3.0,     # |median_alt - median_all| / mad_all > z => abnormal
    "probable_min_features": 3,

    # --- parallelism ---
    "threads":          4,          # passed to samtools where relevant
}

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger("ffpe_post")


# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------
@dataclass
class VariantKey:
    chrom: str
    pos: int      # 1-based, as in VCF
    ref: str
    alt: str

    def __hash__(self):
        return hash((self.chrom, self.pos, self.ref, self.alt))


@dataclass
class VariantMetrics:
    key: VariantKey
    vaf: float = 0.0
    dp: int = 0
    alt_depth: int = 0
    qc_pass: bool = True
    qc_reason: str = ""
    # own metrics
    alt_fwd: int = 0
    alt_rev: int = 0
    strand_bias: Optional[float] = None
    softclip_fraction: Optional[float] = None
    insert_size_median: Optional[float] = None
    insert_size_abnormal: bool = False
    read_end_bias_p: Optional[float] = None
    ffpe_substitution: str = ""
    # from tools
    ffpolish_filter: str = ""
    # final
    final_status: str = ""
    final_reason: str = ""


# ---------------------------------------------------------------------------
# Utility: run command
# ---------------------------------------------------------------------------
def run_cmd(cmd: list[str], check: bool = True, env: Optional[dict] = None) -> int:
    log.info("RUN: " + " ".join(cmd))
    p = subprocess.run(cmd, env=env)
    if check and p.returncode != 0:
        raise RuntimeError(f"Command failed ({p.returncode}): {' '.join(cmd)}")
    return p.returncode


def ensure_dir(p: str) -> str:
    os.makedirs(p, exist_ok=True)
    return p


# ---------------------------------------------------------------------------
# Stage 0: preflight
# ---------------------------------------------------------------------------
def bgzip_and_index_vcf(vcf: str, outdir: str, cfg: dict) -> str:
    """Ensure VCF is bgzipped and tabix-indexed. Returns path to .gz."""
    if vcf.endswith(".gz"):
        gz = vcf
    else:
        gz = os.path.join(outdir, os.path.basename(vcf) + ".gz")
        if not os.path.exists(gz):
            tmp = os.path.join(outdir, "_tmp.vcf.gz")
            with open(tmp, "wb") as fh:
                p = subprocess.Popen([cfg["bgzip_bin"], "-c", vcf], stdout=fh)
                rc = p.wait()
                if rc != 0:
                    raise RuntimeError(f"bgzip failed ({rc}) on {vcf}")
            os.replace(tmp, gz)
    if not os.path.exists(gz + ".tbi"):
        run_cmd([cfg["tabix_bin"], "-p", "vcf", gz])
    return gz


def download_if_url(url: str, dest: str, cfg: dict) -> Optional[str]:
    if not url:
        return None
    if os.path.exists(dest):
        log.info(f"Using existing {dest}")
        return dest
    log.info(f"Downloading {url} -> {dest}")
    run_cmd([cfg["wget_bin"], "-q", "-O", dest, url])
    return dest


def resolve_panel_bed(cfg: dict, outdir: str) -> Optional[str]:
    local = cfg["panel_bed"]
    if cfg.get("panel_bed_url"):
        dest = os.path.join(outdir, "panel.bed")
        return download_if_url(cfg["panel_bed_url"], dest, cfg)
    if local and os.path.exists(local):
        return local
    log.warning("No panel BED provided; panel-region filter disabled.")
    return None


# ---------------------------------------------------------------------------
# Stage 1: caller QC + variant extraction
# ---------------------------------------------------------------------------
def extract_variants_and_qc(vcf_path: str, cfg: dict) -> list[VariantMetrics]:
    """Parse VCF, apply caller QC, return VariantMetrics list (all variants)."""
    vcf = pysam.VariantFile(vcf_path)
    out: list[VariantMetrics] = []
    for rec in vcf:
        for alt in rec.alts or (None,):
            if alt is None:
                continue
            key = VariantKey(rec.chrom, rec.pos, rec.ref, alt)
            m = VariantMetrics(key=key)

            # depths
            dp = None
            alt_depth = None
            # FORMAT DP / AD per first sample
            for s in rec.samples:
                sm = rec.samples[s]
                if "DP" in sm:
                    dp = sm["DP"]
                if "AD" in sm:
                    ad = sm["AD"]
                    if isinstance(ad, tuple):
                        alt_depth = ad[1] if len(ad) > 1 else None
                        if dp is None:
                            dp = sum(ad)
                break
            if dp is None and "DP" in rec.info:
                dp = rec.info["DP"]
            if alt_depth is None and "AD" in rec.info:
                ad = rec.info["AD"]
                if isinstance(ad, tuple) and len(ad) > 1:
                    alt_depth = ad[1]
            dp = int(dp) if dp is not None else 0
            alt_depth = int(alt_depth) if alt_depth is not None else 0
            m.dp = dp
            m.alt_depth = alt_depth
            m.vaf = (alt_depth / dp) if dp > 0 else 0.0

            # QC
            reasons = []
            filt = rec.filter
            is_pass = (filt is None) or (len(filt) == 0) or ("PASS" in filt)
            if not is_pass and not cfg["keep_nonpass"]:
                filt_names = list(filt) if filt is not None else []
                reasons.append(f"FILTER={','.join(filt_names)}")
            if dp < cfg["min_dp"]:
                reasons.append(f"DP<{cfg['min_dp']}")
            if alt_depth < cfg["min_alt_reads"]:
                reasons.append(f"ALT<{cfg['min_alt_reads']}")
            if m.vaf < cfg["min_vaf"]:
                reasons.append(f"VAF<{cfg['min_vaf']}")

            m.qc_pass = len(reasons) == 0
            m.qc_reason = ";".join(reasons)
            out.append(m)
    vcf.close()
    log.info(f"Extracted {len(out)} variants from VCF; "
             f"{sum(1 for m in out if m.qc_pass)} pass caller QC")
    return out


# ---------------------------------------------------------------------------
# Stage 4/5/8: own pysam metrics
# ---------------------------------------------------------------------------
def analyze_read_at_pos(read, ref_pos0: int, alt_allele: str) -> dict:
    """Return alt-support info for a read at a 0-based ref position.

    Returns dict with: covers, is_alt, is_softclip_at_var, dist_5, dist_3,
    is_reverse, tlen.
    """
    res = {"covers": False, "is_alt": False, "is_softclip_at_var": False,
           "dist_5": None, "dist_3": None, "is_reverse": read.is_reverse,
           "tlen": read.template_length}
    # aligned (non-softclipped) pairs
    for qpos, rpos in read.get_aligned_pairs():
        if rpos == ref_pos0:
            if qpos is None:
                return res  # deletion in read at this position
            base = read.query_sequence[qpos]
            res["covers"] = True
            res["is_alt"] = (base == alt_allele and len(alt_allele) == 1)
            astart = read.query_alignment_start
            alen = read.query_alignment_length
            aqpos = qpos - astart
            res["dist_5"] = aqpos
            res["dist_3"] = alen - 1 - aqpos
            return res
    # position not in aligned pairs: check softclip/deletion span
    if read.reference_start is not None and read.reference_end is not None:
        if read.reference_start <= ref_pos0 < read.reference_end:
            # position in softclip or deletion; check softclipped seq for alt base
            seq = read.query_sequence or ""
            q = 0
            for op, length in read.cigartuples or []:
                if op == 4:  # soft clip
                    seg = seq[q:q + length]
                    if len(alt_allele) == 1 and alt_allele in seg:
                        res["covers"] = True
                        res["is_alt"] = True
                        res["is_softclip_at_var"] = True
                    q += length
                elif op == 5:  # hard clip
                    pass
                elif op == 0:  # M
                    q += length
                elif op == 1:  # I
                    q += length
                elif op == 2:  # D
                    pass
                elif op == 3:  # N
                    pass
    return res


def compute_own_metrics(
    variants: list[VariantMetrics],
    bam_path: str,
    cfg: dict,
) -> None:
    """Fill strand_bias, softclip_fraction, insert_size, read_end_bias_p,
    ffpe_substitution for QC-passing variants."""
    bam = pysam.AlignmentFile(bam_path, "rb")
    read_length = cfg["read_length"]

    for m in variants:
        if not m.qc_pass:
            continue
        v = m.key
        ref_pos0 = v.pos - 1
        alt_fwd = alt_rev = 0
        alt_softclip = 0
        alt_total = 0
        tlens_alt = []
        tlens_all = []
        shorter_lengths = []

        try:
            for read in bam.fetch(v.chrom, ref_pos0, ref_pos0 + 1):
                # baseline insert sizes from all proper pairs at locus
                if read.is_proper_pair and read.template_length and read.template_length != 0:
                    tlens_all.append(abs(read.template_length))

                info = analyze_read_at_pos(read, ref_pos0, v.alt)
                if not info["covers"] or not info["is_alt"]:
                    continue
                alt_total += 1
                if info["is_reverse"]:
                    alt_rev += 1
                else:
                    alt_fwd += 1
                if info["is_softclip_at_var"]:
                    alt_softclip += 1
                if info["tlen"] and read.is_proper_pair:
                    tlens_alt.append(abs(info["tlen"]))
                if info["dist_5"] is not None and info["dist_3"] is not None:
                    shorter_lengths.append(min(info["dist_5"], info["dist_3"]))
        except ValueError as e:
            log.warning(f"Fetch failed for {v.chrom}:{v.pos}: {e}")
            continue

        m.alt_fwd = alt_fwd
        m.alt_rev = alt_rev
        m.strand_bias = (alt_fwd / (alt_fwd + alt_rev)) if (alt_fwd + alt_rev) > 0 else None
        m.softclip_fraction = (alt_softclip / alt_total) if alt_total > 0 else None

        if tlens_alt:
            m.insert_size_median = float(np.median(tlens_alt))
            if tlens_all:
                med_all = float(np.median(tlens_all))
                mad_all = float(np.median(np.abs(np.array(tlens_all) - med_all))) or 1.0
                if abs(m.insert_size_median - med_all) / mad_all > cfg["insert_size_z"]:
                    m.insert_size_abnormal = True

        if shorter_lengths and read_length > 0:
            # binomial test: fraction of ALT reads with shorter supporting
            # length < 25% of read length. Under uniform placement P ~ 0.5.
            threshold = 0.25 * read_length
            n = len(shorter_lengths)
            k = int(np.sum(np.array(shorter_lengths) < threshold))
            try:
                pval = stats.binomtest(k, n, 0.5, alternative="greater").pvalue
            except Exception:
                pval = 1.0
            m.read_end_bias_p = float(pval)

        # FFPE substitution class
        r, a = v.ref.upper(), v.alt.upper()
        if (r == "C" and a == "T") or (r == "G" and a == "A"):
            m.ffpe_substitution = "C>T/G>A"
        elif (r == "C" and a == "G") or (r == "G" and a == "C"):
            m.ffpe_substitution = "C>G/G>C"
        else:
            m.ffpe_substitution = "other"

    bam.close()
    log.info("Own metrics computed.")


# ---------------------------------------------------------------------------
# Stage 2: FFPolish
# ---------------------------------------------------------------------------
def run_ffpolish(cfg: dict, vcf_gz: str, outdir: str) -> subprocess.Popen:
    ffdir = ensure_dir(os.path.join(outdir, "ffpolish_out"))
    cmd = [
        cfg["ffpolish_bin"], "filter",
        "-o", ffdir,
        "-p", "ffpolish",
        cfg["reference_fasta"], vcf_gz, cfg["tumor_bam"],
    ]
    log.info("Launching FFPolish...")
    return subprocess.Popen(cmd)


def parse_ffpolish(outdir: str) -> dict[VariantKey, str]:
    """Return {variant_key: 'PASS'|'ARTIFACT'} from FFPolish filtered VCF."""
    res: dict[VariantKey, str] = {}
    filtered_vcf = os.path.join(outdir, "ffpolish_out", "ffpolish_filtered.vcf")
    if not os.path.exists(filtered_vcf):
        log.warning(f"FFPolish output not found: {filtered_vcf}")
        return res
    vcf = pysam.VariantFile(filtered_vcf)
    for rec in vcf:
        for alt in rec.alts or (None,):
            if alt is None:
                continue
            res[VariantKey(rec.chrom, rec.pos, rec.ref, alt)] = "PASS"
    vcf.close()
    return res


# ---------------------------------------------------------------------------
# Stage 9-10: composite score + decision
# ---------------------------------------------------------------------------
def decide_status(m: VariantMetrics, cfg: dict) -> None:
    """Set m.final_status and m.final_reason."""
    if not m.qc_pass:
        m.final_status = "QC_FAIL"
        m.final_reason = m.qc_reason
        return

    reasons: list[str] = []
    hard = False

    # FFPolish artifact
    if m.ffpolish_filter == "ARTIFACT":
        hard = True
        reasons.append("FFPolish:ARTIFACT")

    # extreme softclip
    if m.softclip_fraction is not None and m.softclip_fraction >= cfg["softclip_high"]:
        hard = True
        reasons.append(f"softclip={m.softclip_fraction:.2f}")

    # extreme read-end bias
    if m.read_end_bias_p is not None and m.read_end_bias_p < cfg["read_end_p_hard"]:
        hard = True
        reasons.append(f"read_end_p={m.read_end_bias_p:.1e}")

    if hard:
        m.final_status = "HARD_ARTIFACT"
        m.final_reason = ";".join(reasons)
        return

    # weak features for PROBABLE / REVIEW
    weak = []
    if m.vaf < cfg["low_vaf"]:
        weak.append(f"low_VAF={m.vaf:.3f}")
    if m.strand_bias is not None:
        sb = m.strand_bias
        if sb < cfg["strand_bias_extreme"] or sb > (1 - cfg["strand_bias_extreme"]):
            weak.append(f"strand_bias={sb:.2f}")
    if m.read_end_bias_p is not None and m.read_end_bias_p < cfg["read_end_p_weak"]:
        weak.append(f"read_end_p={m.read_end_bias_p:.1e}")
    if m.softclip_fraction is not None and m.softclip_fraction >= cfg["softclip_moderate"]:
        weak.append(f"softclip={m.softclip_fraction:.2f}")
    if m.ffpe_substitution in ("C>T/G>A", "C>G/G>C"):
        weak.append(f"ffpe_sub={m.ffpe_substitution}")
    if m.insert_size_abnormal:
        weak.append("insert_size_abnormal")

    if len(weak) >= cfg["probable_min_features"]:
        m.final_status = "PROBABLE_FFPE_ARTIFACT"
        m.final_reason = ";".join(weak)
    elif len(weak) == 1:
        m.final_status = "REVIEW"
        m.final_reason = ";".join(weak)
    elif len(weak) >= 2:
        # borderline: 2 concordant weak features -> REVIEW (not enough for PROBABLE)
        m.final_status = "REVIEW"
        m.final_reason = ";".join(weak)
    else:
        m.final_status = "PASS"
        m.final_reason = ""


# ---------------------------------------------------------------------------
# Final report
# ---------------------------------------------------------------------------
def write_report(variants: list[VariantMetrics], out_path: str) -> None:
    rows = []
    for m in variants:
        v = m.key
        rows.append({
            "CHROM": v.chrom,
            "POS": v.pos,
            "REF": v.ref,
            "ALT": v.alt,
            "VAF": round(m.vaf, 4),
            "DP": m.dp,
            "strand_bias": (round(m.strand_bias, 4) if m.strand_bias is not None else ""),
            "alt_fwd": m.alt_fwd,
            "alt_rev": m.alt_rev,
            "read_end_bias_p": (f"{m.read_end_bias_p:.2e}" if m.read_end_bias_p is not None else ""),
            "softclip_fraction": (round(m.softclip_fraction, 4) if m.softclip_fraction is not None else ""),
            "insert_size_median": (round(m.insert_size_median, 2) if m.insert_size_median is not None else ""),
            "ffpe_substitution": m.ffpe_substitution,
            "FFPolish_filter": m.ffpolish_filter,
            "FINAL_STATUS": m.final_status,
            "FINAL_REASON": m.final_reason,
        })
    df = pd.DataFrame(rows, columns=[
        "CHROM", "POS", "REF", "ALT", "VAF", "DP",
        "strand_bias", "alt_fwd", "alt_rev",
        "read_end_bias_p", "softclip_fraction",
        "insert_size_median", "ffpe_substitution",
        "FFPolish_filter",
        "FINAL_STATUS", "FINAL_REASON",
    ])
    df.to_csv(out_path, sep="\t", index=False)
    log.info(f"Wrote final report: {out_path} ({len(df)} rows)")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="FFPE post-processing pipeline")
    ap.add_argument("--tumor-bam", dest="tumor_bam")
    ap.add_argument("--input-vcf", dest="input_vcf")
    ap.add_argument("--reference", dest="reference_fasta")
    ap.add_argument("--outdir", dest="outdir")
    ap.add_argument("--panel-bed", dest="panel_bed")
    ap.add_argument("--sample-name", dest="sample_name")
    # config-driven params (передаются из Snakemake config["ffpe_post"])
    ap.add_argument("--read-length", dest="read_length", type=int)
    ap.add_argument("--adapter-r1", dest="adapter_r1")
    ap.add_argument("--adapter-r2", dest="adapter_r2")
    ap.add_argument("--organism", dest="organism")
    ap.add_argument("--panel-name", dest="panel_name")
    ap.add_argument("--ffpolish-bin", dest="ffpolish_bin")
    args = ap.parse_args()

    cfg = dict(CONFIG)
    for k in ("tumor_bam", "input_vcf", "reference_fasta", "outdir",
              "panel_bed", "sample_name",
              "read_length", "adapter_r1", "adapter_r2",
              "organism", "panel_name", "ffpolish_bin"):
        v = getattr(args, k, None)
        if v:
            cfg[k] = v

    # sanity checks
    required = ["tumor_bam", "input_vcf", "reference_fasta", "outdir",
                "sample_name"]
    for k in required:
        if cfg.get(k, "").startswith("<") or not cfg.get(k):
            log.error(f"CONFIG['{k}'] is not set. Edit CONFIG or pass --{k.replace('_','-')}.")
            sys.exit(2)
    for k in ("tumor_bam", "input_vcf", "reference_fasta"):
        if not os.path.exists(cfg[k]):
            log.error(f"Path does not exist: {k}={cfg[k]}")
            sys.exit(2)

    outdir = ensure_dir(cfg["outdir"])

    # --- Stage 0: preflight ---
    log.info("=== Stage 0: preflight ===")
    vcf_gz = bgzip_and_index_vcf(cfg["input_vcf"], outdir, cfg)
    panel_bed = resolve_panel_bed(cfg, outdir)

    # --- Stage 1: caller QC + variant extraction ---
    log.info("=== Stage 1: caller QC ===")
    variants = extract_variants_and_qc(cfg["input_vcf"], cfg)
    qc_pass_variants = [m for m in variants if m.qc_pass]

    # --- Stages 2-8: FFPolish + own metrics ---
    log.info("=== Stages 2-8: FFPolish + own metrics ===")
    p_ff = run_ffpolish(cfg, vcf_gz, outdir)

    # own metrics in main process while FFPolish runs
    compute_own_metrics(variants, cfg["tumor_bam"], cfg)

    log.info("Waiting for FFPolish...")
    rc_ff = p_ff.wait()
    if rc_ff != 0:
        log.warning(f"FFPolish exited with code {rc_ff}")

    # --- Parse tool outputs ---
    log.info("=== Parsing tool outputs ===")
    ff_results = parse_ffpolish(outdir)

    # merge FFPolish
    for m in variants:
        if not m.qc_pass:
            continue
        m.ffpolish_filter = ff_results.get(m.key, "ARTIFACT")  # absent => filtered out

    # --- Stages 9-10: composite score + decision ---
    log.info("=== Stages 9-10: composite score + decision ===")
    for m in variants:
        decide_status(m, cfg)

    # --- Final report ---
    if not cfg["include_qc_fail_in_report"]:
        variants = [m for m in variants if m.qc_pass]
    report_path = os.path.join(outdir, "ffpe_post_report.tsv")
    write_report(variants, report_path)

    # summary
    from collections import Counter
    counts = Counter(m.final_status for m in variants)
    log.info("=== Summary ===")
    for s in ("PASS", "REVIEW", "PROBABLE_FFPE_ARTIFACT", "HARD_ARTIFACT", "QC_FAIL"):
        log.info(f"  {s}: {counts.get(s, 0)}")
    log.info(f"Report: {report_path}")


if __name__ == "__main__":
    main()
