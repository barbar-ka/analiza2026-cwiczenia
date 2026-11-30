#!/bin/bash
# Kontrola jakości i przycinanie odczytów UHR/HBR (blok 2).
# Wymaga aktywnego środowiska conda qc.
# Użycie: bash qc.sh
set -euo pipefail

DANE=~/analiza2026/dane/uhr_hbr/reads
WYNIKI=~/analiza2026/wyniki/blok2
WATKI=4

mkdir -p "$WYNIKI"/{fastqc_surowe,fastp,fastqc_przyciete}

# 1. FastQC na surowych odczytach
fastqc -t "$WATKI" --outdir "$WYNIKI/fastqc_surowe" "$DANE"/*.fq.gz

# 2. Przycinanie parami
for r1 in "$DANE"/*_R1.fq.gz; do
  s=$(basename "$r1" _R1.fq.gz)
  echo ">>> fastp: $s"
  fastp \
    -i "$r1" -I "$DANE/${s}_R2.fq.gz" \
    -o "$WYNIKI/fastp/${s}_R1.trim.fq.gz" \
    -O "$WYNIKI/fastp/${s}_R2.trim.fq.gz" \
    --detect_adapter_for_pe \
    --cut_tail --cut_mean_quality 20 \
    --qualified_quality_phred 20 \
    --length_required 50 \
    --thread "$WATKI" \
    --html "$WYNIKI/fastp/${s}.fastp.html" \
    --json "$WYNIKI/fastp/${s}.fastp.json" \
    --report_title "$s" \
    2> "$WYNIKI/fastp/${s}.fastp.log"
done

# 3. FastQC na przyciętych odczytach
fastqc -t "$WATKI" --outdir "$WYNIKI/fastqc_przyciete" \
  "$WYNIKI"/fastp/*.trim.fq.gz

# 4. Raport zbiorczy
multiqc -f -d -dd 1 \
  "$WYNIKI"/fastqc_surowe "$WYNIKI"/fastp "$WYNIKI"/fastqc_przyciete \
  -o "$WYNIKI/multiqc_wszystko" -n multiqc_wszystko.html

echo "Gotowe. Raport: $WYNIKI/multiqc_wszystko/multiqc_wszystko.html"
