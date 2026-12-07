#!/bin/bash
# Zliczanie odczytów UHR/HBR featureCounts (blok 4).
# Wymaga aktywnego środowiska conda count oraz BAM-ów z bloku 3.
# Użycie: bash zlicz.sh
set -euo pipefail
BAM=~/analiza2026/wyniki/blok3/bam
GTF=~/analiza2026/wyniki/blok3/refs/genes.gtf
OUT=~/analiza2026/wyniki/blok4
WATKI=4
STRAND=2
mkdir -p "$OUT"
if [[ ! -f $GTF ]]; then
echo "Brak $GTF — złóżcie anotację jak w bloku 3." >&2
exit 1
fi
featureCounts -T "$WATKI" \
-p --countReadPairs \
-B -C \
-s "$STRAND" \
-a "$GTF" -t exon -g gene_id \
-o "$OUT/counts.txt" \
"$BAM"/HBR_1.bam "$BAM"/HBR_2.bam "$BAM"/HBR_3.bam \
"$BAM"/UHR_1.bam "$BAM"/UHR_2.bam "$BAM"/UHR_3.bam \
2> "$OUT/featureCounts.log"
echo "Gotowe: $OUT/counts.txt"
echo "Summary: $OUT/counts.txt.summary"
