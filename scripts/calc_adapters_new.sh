#!/usr/bin/env bash
# Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq>
# Печатает одну строку: sample\ttotal\tdimer\tpct (без заголовка)
R1=${1:?Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq>}
SAMPLE=${2:?Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq>}
ADAPTER=${3:?Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq>}

pigz -dc "$R1" | awk -v s="$SAMPLE" -v adapter="$ADAPTER" '
    NR%4==2 {
        total++
        p = index($0, adapter)
        if (p > 0 && p <= 5) dimer++
    }
    END {
        printf "%s\t%d\t%d\t%.4f\n", s, total, dimer, (total>0 ? dimer/total*100 : 0)
    }'
