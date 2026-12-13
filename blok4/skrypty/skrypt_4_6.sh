#!/bin/bash
# Ćwiczenie 4.6: Test parametru kierunkowości (-s 0, 1, 2) oraz porównanie HISAT2 vs STAR (blok 4).

set -euo pipefail

BAM_HISAT=~/analiza2026/wyniki/blok3/bam
BAM_STAR=~/analiza2026/wyniki/blok3/star_bam
GTF=~/analiza2026/wyniki/blok3/refs/genes.gtf
OUT=~/analiza2026/wyniki/blok4
WATKI=4

mkdir -p "$OUT"

if [[ ! -f $GTF ]]; then
  echo "Brak $GTF — złóżcie anotację jak w bloku 3." >&2
  exit 1
fi

# 1. Trzykrotne zliczenie próbki HBR_1 dla -s 0, -s 1, -s 2
for STRAND in 0 1 2; do
  featureCounts -T "$WATKI" \
    -p --countReadPairs \
    -B -C \
    -s "$STRAND" \
    -a "$GTF" -t exon -g gene_id \
    -o "$OUT/HBR_1_s${STRAND}.counts.txt" \
    "$BAM_HISAT/HBR_1.bam" \
    2> "$OUT/featureCounts_s${STRAND}.log"
done

# 2. Zliczenie wszystkich 6 próbek z mapowania STAR (-s 2, te same parametry co dla HISAT2)
featureCounts -T "$WATKI" \
  -p --countReadPairs \
  -B -C \
  -s 2 \
  -a "$GTF" -t exon -g gene_id \
  -o "$OUT/counts_star.txt" \
  "$BAM_STAR"/HBR_1.bam "$BAM_STAR"/HBR_2.bam "$BAM_STAR"/HBR_3.bam \
  "$BAM_STAR"/UHR_1.bam "$BAM_STAR"/UHR_2.bam "$BAM_STAR"/UHR_3.bam \
  2> "$OUT/featureCounts_star.log"

echo "Porównanie Assigned dla HBR_1"
grep -E "^(Status|Assigned|Unassigned_NoFeatures|Unassigned_Ambiguity)" "$OUT"/HBR_1_s*.counts.txt.summary

echo "Podsumowanie STAR (counts_star.txt.summary)"
column -t "$OUT/counts_star.txt.summary"

echo "Liczba genów z count > 0 (STAR)"
awk 'NR>2 {s=0; for(i=7;i<=NF;i++) s+=$i; if(s>0) c++} END {print "Geny STAR > 0:", c+0}' "$OUT/counts_star.txt"
