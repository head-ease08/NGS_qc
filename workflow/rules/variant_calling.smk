# =====================================================
# Variant calling rules: Mutect2 (somatic) + freebayes (germline)
# По умолчанию выключены. Включаются через config:
#   --config variant_calling.somatic=True
#   --config variant_calling.germline=True
# =====================================================
# Оба правила — per-sample, Snakemake параллелит по --cores.
# BAM берётся из bam_output/ (marked-duplicates из align.smk)
# или напрямую из источника (BAM-режим, sample_source=bam).
# Референс — тот же что и для выравнивания (config["reference"]).
# Выходы:
#   somatic:  variant_calling_output/{sample}/mutect2/somatic.vcf.gz
#   germline: variant_calling_output/{sample}/freebayes.vcf


VC_DIR = os.path.join(RUN_DIR, "variant_calling_output")

_VC_CFG = config.get("variant_calling", {})
VC_NORMAL_BAM = _VC_CFG.get("normal_bam", "")
VC_PANEL_BED = _VC_CFG.get("panel_bed", "")

# BAM/BAI для вариантколлинга. В fastq-режиме — из bam_output/ (как раньше);
# в BAM-режиме (sample_source=bam) — напрямую из источника (SAMPLES_DICT).
# Fallback на BAM_DIR сохранён для обратной совместимости.
def _vc_bam(wc):
    entry = SAMPLES_DICT.get(wc.sample, {})
    return entry.get("bam") or os.path.join(BAM_DIR, wc.sample + ".bam")

def _vc_bai(wc):
    entry = SAMPLES_DICT.get(wc.sample, {})
    return entry.get("bai") or os.path.join(BAM_DIR, wc.sample + ".bam.bai")


# -----------------------------------------------------
# GATK reference dictionary (.dict) — required by Mutect2.
# Создаётся один раз рядом с референсом (как bwa-mem2 index).
# -----------------------------------------------------
REFERENCE = config["reference"]
# GATK CreateSequenceDictionary создаёт <ref_without_last_ext>.dict,
# т.е. для ucsc.hg38.fa -> ucsc.hg38.dict (а не ucsc.hg38.fa.dict).
REF_DICT = os.path.splitext(REFERENCE)[0] + ".dict"

rule gatk_reference_dict:
    """
    Once per reference. Создаёт .dict файл рядом с референсом
    (требуется GATK/Mutect2). Если уже есть — не пересоздаёт
    (GATK падает при перезаписи существующего .dict).
    """
    input:
        ref=REFERENCE,
    output:
        dict=REF_DICT,
    shell:
        """
        if [ -f {output.dict} ]; then
            echo "GATK .dict already exists, skipping: {output.dict}"
        else
            gatk CreateSequenceDictionary -R {input.ref}
        fi
        """


# -----------------------------------------------------
# Mutect2 somatic variant calling (tumor-only или tumor+normal)
# -----------------------------------------------------
if VC_SOMATIC_ENABLED:
    rule mutect2_somatic:
        """
        GATK Mutect2 somatic variant calling.
        Tumor-only по умолчанию; при variant_calling.normal_bam — tumor+normal.
        Выход: variant_calling_output/{sample}/mutect2/somatic.vcf.gz
        (VCF уже отфильтрован Mutect2 — FILTER колонка заполнена).
        """
        input:
            tumor_bam=_vc_bam,
            tumor_bai=_vc_bai,
            ref=REFERENCE,
            ref_dict=REF_DICT,
        output:
            vcf=os.path.join(VC_DIR, "{sample}", "mutect2", "somatic.vcf.gz"),
        params:
            outdir=lambda wc: os.path.join(VC_DIR, wc.sample, "mutect2"),
            normal_bam=VC_NORMAL_BAM,
            panel_bed=VC_PANEL_BED,
        threads: config["threads"].get("mutect2", 8)
        shell:
            """
            mkdir -p {params.outdir}
            ARGS="-R {input.ref} -I {input.tumor_bam} -O {output.vcf}"
            if [ -n "{params.normal_bam}" ]; then
                ARGS="$ARGS -I {params.normal_bam} --normal-sample $(basename {params.normal_bam} .bam)"
            fi
            if [ -n "{params.panel_bed}" ]; then
                ARGS="$ARGS --intervals {params.panel_bed}"
            fi
            gatk Mutect2 $ARGS
            """


# -----------------------------------------------------
# Freebayes germline variant calling
# -----------------------------------------------------
if VC_GERMLINE_ENABLED:
    rule freebayes_germline:
        input:
            bam=_vc_bam,
            bai=_vc_bai,
            ref=config["reference"],
        output:
            vcf=os.path.join(VC_DIR, "{sample}", "freebayes.vcf"),
        params:
            panel_bed=VC_PANEL_BED,
        threads: config["threads"].get("freebayes", 8)
        shell:
            """
            mkdir -p $(dirname {output.vcf})
            ARGS="-f {input.ref}"
            if [ -n "{params.panel_bed}" ]; then
                ARGS="$ARGS --targets {params.panel_bed}"
            fi
            freebayes $ARGS {input.bam} > {output.vcf}
            """
