#!/bin/bash
# Mapowanie przyciętych odczytów UHR/HBR za pomocą STAR (blok 3, ćw. 3.8).
# Wymaga aktywnego środowiska conda star oraz wyników bloku 2.
# Użycie: bash mapuj_star.sh
set -euo pipefail

TRIM=~/analiza2026/wyniki/blok2/fastp
WYNIKI=~/analiza2026/wyniki/blok3
WATKI=4

mkdir -p "$WYNIKI"/{star_index,star_bam,star_logs}
rm -rf "$WYNIKI"/star_bam/*._STARtmp

# 1. Indeks STAR (budowany raz na chr22 + ERCC)
if [[ ! -f $WYNIKI/star_index/SA ]]; then
  rm -rf /tmp/star_idx
  STAR --runThreadN "$WATKI" \
    --runMode genomeGenerate \
    --genomeDir "$WYNIKI/star_index" \
    --genomeFastaFiles "$WYNIKI/refs/genome.fa" \
    --sjdbGTFfile "$WYNIKI/refs/genes.gtf" \
    --sjdbOverhang 99 \
    --genomeSAindexNbases 11 \
    --outTmpDir /tmp/star_idx
fi

for r1 in "$TRIM"/*_R1.trim.fq.gz; do
  s=$(basename "$r1" _R1.trim.fq.gz)
  echo ">>> STAR: $s"
  rm -rf "/tmp/star_${s}"
  STAR --runThreadN "$WATKI" \
    --genomeDir "$WYNIKI/star_index" \
    --readFilesIn "$TRIM/${s}_R1.trim.fq.gz" "$TRIM/${s}_R2.trim.fq.gz" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$WYNIKI/star_bam/${s}." \
    --outTmpDir "/tmp/star_${s}" \
    --outSAMtype BAM SortedByCoordinate
  mv "$WYNIKI/star_bam/${s}.Aligned.sortedByCoord.out.bam" "$WYNIKI/star_bam/${s}.bam"
  mv "$WYNIKI/star_bam/${s}.Log.final.out" "$WYNIKI/star_logs/${s}.Log.final.out"
  mv "$WYNIKI/star_bam/${s}.Log.out" "$WYNIKI/star_logs/${s}.Log.out"
  mv "$WYNIKI/star_bam/${s}.Log.progress.out" "$WYNIKI/star_logs/${s}.Log.progress.out"
  mv "$WYNIKI/star_bam/${s}.SJ.out.tab" "$WYNIKI/star_logs/${s}.SJ.out.tab"
  samtools index "$WYNIKI/star_bam/${s}.bam"
  samtools flagstat "$WYNIKI/star_bam/${s}.bam" > "$WYNIKI/star_logs/${s}.flagstat.txt"
  samtools stats "$WYNIKI/star_bam/${s}.bam" > "$WYNIKI/star_logs/${s}.stats.txt"
done

echo "Gotowe. BAM (STAR): $WYNIKI/star_bam"
