#!/bin/bash
# Mapowanie przyciętych odczytów UHR/HBR (blok 3).
# Wymaga aktywnego środowiska conda align oraz wyników bloku 2.
# Użycie: bash mapuj.sh
set -euo pipefail

TRIM=~/analiza2026/wyniki/blok2/fastp
REFS=~/analiza2026/dane/uhr_hbr/refs
WYNIKI=~/analiza2026/wyniki/blok3
WATKI=4

mkdir -p "$WYNIKI"/{refs,bam,logs}

# 1. Referencja: chr22 + ERCC
if [[ ! -f $WYNIKI/refs/genome.fa ]]; then
  cat "$REFS/22.fa" "$REFS/ERCC92.fa" > "$WYNIKI/refs/genome.fa"
  cat "$REFS/22.gtf" "$REFS/ERCC92.gtf" > "$WYNIKI/refs/genes.gtf"
fi

# 2. Indeks HISAT2 (budowany raz)
if [[ ! -f $WYNIKI/refs/genome.1.ht2 ]]; then
  hisat2_extract_splice_sites.py "$WYNIKI/refs/genes.gtf" \
    > "$WYNIKI/refs/genes.ss"
  hisat2_extract_exons.py "$WYNIKI/refs/genes.gtf" \
    > "$WYNIKI/refs/genes.exon"
  hisat2-build -p "$WATKI" \
    --ss "$WYNIKI/refs/genes.ss" \
    --exon "$WYNIKI/refs/genes.exon" \
    "$WYNIKI/refs/genome.fa" \
    "$WYNIKI/refs/genome"
fi

# 3. Mapowanie każdej próbki
for r1 in "$TRIM"/*_R1.trim.fq.gz; do
  s=$(basename "$r1" _R1.trim.fq.gz)
  echo ">>> HISAT2: $s"
  hisat2 -p "$WATKI" --dta \
    -x "$WYNIKI/refs/genome" \
    -1 "$TRIM/${s}_R1.trim.fq.gz" \
    -2 "$TRIM/${s}_R2.trim.fq.gz" \
    2> "$WYNIKI/logs/${s}.hisat2.log" \
    | samtools sort -@ "$WATKI" -o "$WYNIKI/bam/${s}.bam"
  samtools index "$WYNIKI/bam/${s}.bam"
  samtools flagstat "$WYNIKI/bam/${s}.bam" \
    > "$WYNIKI/logs/${s}.flagstat.txt"
  samtools stats "$WYNIKI/bam/${s}.bam" \
    > "$WYNIKI/logs/${s}.stats.txt"
done

echo "Gotowe. BAM: $WYNIKI/bam"
