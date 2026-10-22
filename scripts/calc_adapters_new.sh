#!/usr/bin/env bash
# Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq> [primer_pattern] [window_bp]
#
# adapter_seq - литеральная строка адаптера (напр. AGATCGGAAGAGC).
#   Используется ДВАЖДЫ, для двух разных метрик:
#     1) adapter dimers (исходная логика, не менялась): точная подстрока
#        в первых 5bp R1, толерантность по позиции 1-5.
#     2) primer dimers (см. ниже) - как "второй сигнал", подтверждающий,
#        что за праймером идёт снова адаптер/праймер, а не геном.
#
# primer_pattern (опционально) - формат "N-префикс:варианты,через,запятую",
#   напр. "NNNNN:GGG,TTT" - 5 произвольных нуклеотидов (wildcard) + один
#   из литеральных хвостов (GGG или TTT), т.к. это часть индексного
#   праймера. Проверяется СТРОГО с позиции 1 (без допуска - допуск +
#   несколько альтернатив хвоста дают ~12% ложных срабатываний на
#   случайной последовательности).
#
# window_bp (опционально, по умолчанию 60) - используется только вместе
#   с primer_pattern. Праймер-димер - это НЕ просто "рид начался с
#   праймера" (так начинается вообще любой нормально сработавший рид
#   этого протокола), а "праймер, сразу за которым снова идёт
#   адаптер/праймер, а не геном" (классическое определение димера -
#   два праймера слиплись, инсерта нет). Поэтому после того, как
#   praймерный мотив найден на позиции 1, ищем adapter_seq в окне от
#   конца мотива до позиции window_bp от начала рида. Если геном - в
#   этом окне адаптера не будет; если димер - будет.
#
# Если primer_pattern не передан или пустая строка - колонки
# Primer_dimers / Primer_dimers_% печатаются нулями (метрика выключена).
#
# Печатает одну строку без заголовка:
#   sample\ttotal\tadapter_dimer\tadapter_pct\tprimer_dimer\tprimer_pct
R1=${1:?Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq> [primer_pattern] [window_bp]}
SAMPLE=${2:?Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq> [primer_pattern] [window_bp]}
ADAPTER=${3:?Usage: calc_adapters_new.sh <R1.fq.gz> <sample_name> <adapter_seq> [primer_pattern] [window_bp]}
PRIMER=${4:-}
WINDOW=${5:-60}

pigz -dc "$R1" | awk -v s="$SAMPLE" -v adapter="$ADAPTER" -v primer="$PRIMER" -v window="$WINDOW" '
    BEGIN {
        has_primer = (primer != "")
        if (has_primer) {
            split(primer, pparts, ":")
            prefix_len = length(pparts[1])
            ntails = split(pparts[2], tails, ",")
        }
    }
    NR%4==2 {
        total++

        # -- адаптерные димеры: исходная логика, без изменений --
        p = index($0, adapter)
        if (p > 0 && p <= 5) adapter_dimer++

        # -- индексные праймер-димеры: праймер на позиции 1 + второй
        #    сигнал (адаптер) в окне после него --
        if (has_primer) {
            primer_matched = 0
            matched_tail_len = 0
            for (t = 1; t <= ntails; t++) {
                tl = length(tails[t])
                if (substr($0, 1 + prefix_len, tl) == tails[t]) {
                    primer_matched = 1
                    matched_tail_len = tl
                    break
                }
            }
            if (primer_matched) {
                win_start = 1 + prefix_len + matched_tail_len
                win_len = window - win_start + 1
                if (win_len > 0) {
                    win_seq = substr($0, win_start, win_len)
                    if (index(win_seq, adapter) > 0) primer_dimer++
                }
            }
        }
    }
    END {
        printf "%s\t%d\t%d\t%.4f\t%d\t%.4f\n", \
            s, total, \
            adapter_dimer, (total>0 ? adapter_dimer/total*100 : 0), \
            primer_dimer,  (total>0 ? primer_dimer/total*100 : 0)
    }'
