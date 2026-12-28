#!/usr/bin/env bash

set -euo pipefail

# Configuration variables
REFERENCE_FASTA="./data/reference.fasta"
REFERENCE_GFF="./data/reference.gff"
FASTQ_DIR="./data/fastq/"
OUTPUT_DIR="./data/ecoli_breseq"

# File containing one SRA ID per line
ID_LIST="./data/sra_ids.txt"

# Run breseq for each ID

while read -r ID; do
    # skip empty lines
    [ -z "$ID" ] && continue

    FQ1="${FASTQ_DIR}/${ID}_1.fastq.gz"
    FQ2="${FASTQ_DIR}/${ID}_2.fastq.gz"
    OUT="${OUTPUT_DIR}/${ID}"

    echo "Running breseq for ${ID}..."
    echo "  Input:  $FQ1  $FQ2"
    echo "  Output: $OUT"

    breseq \
        -r "$REFERENCE_FASTA" \
        -r "$REFERENCE_GFF" \
        -o "$OUT" \
        "$FQ1" "$FQ2"

    echo "Finished: ${ID}"
    echo "-------------------------------------"

done < "$ID_LIST"
