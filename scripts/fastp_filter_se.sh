#!/bin/bash

INPUT_DIR="./"
OUTPUT_DIR="./fastp_filtered/"
THREADS=8
MIN_LEN=50

mkdir -p "$OUTPUT_DIR"

echo "Checking file format"
for f in "$INPUT_DIR"/202604201935_B_VNIPT_3622_VNIPT_3622_*_*_L00.fq.gz; do
    [[ -f "$f" ]] || continue
    filename=$(basename "$f")
    if [[ $filename =~ VNIPT_3622_([0-9]+)_ ]]; then
        sample_num="${BASH_REMATCH[1]}"
        echo "File: $filename → **${sample_num}**"
    fi
done

for input_file in "$INPUT_DIR"/202604201935_B_VNIPT_3622_VNIPT_3622_*_*_L00.fq.gz; do
    [[ -f "$input_file" ]] || continue
    
    filename=$(basename "$input_file")
    
    if [[ $filename =~ VNIPT_3622_([0-9]+)_ ]]; then
        sample_num="${BASH_REMATCH[1]}"
    else
        echo "Couldn't parse: $filename"
        continue
    fi
    
    out_clean="${OUTPUT_DIR}${sample_num}_filt.fq.gz"
    out_html="${OUTPUT_DIR}${sample_num}_fastp.html"
    out_json="${OUTPUT_DIR}${sample_num}_fastp.json"
    
    echo "Sample **$sample_num**"
    echo "   $filename"
    echo "   ${sample_num}_filt.fq.gz"
    
    fastp -i "$input_file" \
          -o "$out_clean" \
          -w "$THREADS" \
          -h "$out_html" \
          -j "$out_json"
    
    echo "$(du -h "$out_clean" | cut -f1)"
    echo ""
done

echo "done!"
ls -1 "$OUTPUT_DIR"/*_filt.fq.gz
