# Dziennik pracy — Analiza transkryptomu

## Blok 1

Pobrano program Vagrant, utworzono maszynę wirtualną z Ubuntu przez Vagrant i skonfigurowano katalog roboczy 'projekt/demo'. Napisano skrypt 'lista_katalogow.sh' i przećwiczono potoki z poleceniem 'awk' na pliku geny.tsv. Utworzono środowsiko w mambie o nazwie 'qc' i wyeksportowano te pakiety. Utworzonorepozytorium na GitHub.
Skonfigurowano dostęp SSH do klastra BEM2 (działa) i utworzono katalog ~/analiza2026.

## Blok2 

Pracowano na sparowanych odczytach RNA-seq (paired-end) dla dwóch referencyjnych próbek ludzkich: HBR (tkanka mózgowa) oraz UHR (mieszanina linii komórek nowotworowych z różnych tkanek), po 3 powtórzenia w każdej grupie. Przed uruchomieniem narzędzi sprawdzono sumę kontrolną MD5 archiwum, strukturę plików FASTQ/FASTA/GTF, zgodność identyfikatorów i liczby odczytów między parami R1 i R2 oraz kodowanie jakości Phred+33. Następnie dobrano umiarkowane parametry przycinania w fastp (próg jakości Q20 i minimalna długość 50 pz), co usunęło adaptery i słabe końcówki 3' przy zachowaniu 97,7–99,1% odczytów, a cały potok zautomatyzowano w skrypcie `qc.sh`.

### Ćwiczenie 2.1 

Pobrano archiwum sample_data.zip, sprawdzono jego sumę kontrolną MD5 (e7b37e5bb577dfa668be43f44a3419e3 — zgodna z plikiem sample_data.zip.md5), rozpakowano dane i zmieniono nazwę katalogu na uhr_hbr. Utworzono katalog na wyniki ~/analiza2026/wyniki/blok2 oraz katalogi blok2/skrypty i blok2/raporty w repozytorium.

Polecenia:
```bash
md5sum sample_data.zip
unzip sample_data.zip
mv sample_data uhr_hbr
mkdir -p ~/analiza2026/wyniki/blok2
mkdir -p ~/analiza2026/analiza2026-cwiczenia/blok2/skrypty
mkdir -p ~/analiza2026/analiza2026-cwiczenia/blok2/raporty
du -sh reads/ refs/
```
Rozmiary katalogów: reads/ zajmuje 114M, a refs/ zajmuje 76M. Średni rozmiar jednego pliku FASTQ (po podzieleniu rozmiaru reads/ przez 12 plików) wynosi ok. [wynik] MB.

### Ćwiczenie 2.2

Sprawdzono strukturę oraz zawartość plików FASTQ, FASTA i GTF poleceniami powłoki:

1. Liczba odczytów (zcat i wc -l / 4): wszystkie pary R1 i R2 mają identyczną liczbę odczytów (dla próbek: HBR_1: 118571, HBR_2:  144826, HBR_3: 129786, a dla UHR_1: 227392, UHR_2: 162373, UHR_3: 185442).
Polecenie:
```bash
for f in *.fq.gz; do
  n=$(zcat "$f" | wc -l)
  echo -e "$f\t$(( n / 4 ))"
done
```

2. Długość odczytów: wszystkie odczyty mają stałą długość 100 zasad.
Polecenie:
```bash
zcat HBR_1_R1.fq.gz | awk 'NR % 4 == 2 { print length($0) }' | sort -n | uniq -c
```

3. Zgodność par: porównano identyfikatory odczytów R1 i R2 dla próbki UHR_1 — brak różnic potwierdził pełną zgodność par.
Polecenie:
```bash
nazwy() {
  zcat "$1" | awk 'NR % 4 == 1 { sub(/\/[12]$/, "", $1); print $1 }'
}
paste <(nazwy UHR_1_R1.fq.gz) <(nazwy UHR_1_R2.fq.gz) | awk '$1 != $2' | head
```

4. Chromosom 22 (22.fa): długość wynosi 50818468 zasad, z czego 11658691 to znaki N ( 22,94183% całej sekwencji).
Polecenia:
```bash
awk '/^>/ { if (id) print id, len; id = substr($1, 2); len = 0; next } { len += length($0) } END { print id, len }' 22.fa
grep -v '>' 22.fa | tr -cd 'Nn' | wc -c
echo "scale=7; 11658691/ 50818468" | bc
```

5. Zakres długości transkryptów ERCC (ERCC92.fa): od (ERCC-00077) 273pz do (ERCC-00033 i ERCC-00104)  2022 par zasad .
Polecenie:
```bash
awk '/^>/ { if (id) print id, len; id = substr($1, 2); len = 0; next } { len += length($0) } END { print id, len }' ERCC92.fa | sort -k2,2n
```

6. Anotacja 22.gtf: opisuje 1371 unikalnych genów. Trzy najliczniejsze typy (gene_type) to protein_coding (438 genów), lincRNA (167 genów) oraz processed_pseudogene (155 genów).
Polecenia:
```bash
grep -o 'gene_id "[^"]*"' 22.gtf | sort -u | wc -l
awk -F'\t' '$3 == "gene"' 22.gtf | grep -o 'gene_type "[^"]*"' | sort | uniq -c | sort -k1,1nr | head
```

7. Porównanie ERCC92.gtf z 22.gtf: plik 22.gtf zawiera hierarchię cech (gene, transcript, exon, CDS, UTR itd.), natomiast ERCC92.gtf zawiera wyłącznie 92 wpisy typu exon (po jednym na każdy syntetyczny transkrypt), ponieważ wzorce ERCC to sztuczne, bezintronowe cząsteczki RNA o z góry znanej sekwencji bez alternatywnego składania.
Polecenia:
```bash
head -n 3 ERCC92.gtf
cut -f 3 ERCC92.gtf | sort | uniq -c
```

### Ćwiczenie 2.3

1. Znak 'F' koduje jakośc Q=70-33=37, ':' jakość 25 i znak ',' jakość równą 11.
Polecenia:
```bash
printf '%d\n' "'F"
printf '%d\n' "':"
printf '%d\n' "',"
```

2. Średnia jakość poniżej 30: 33 odczyty w pliku HBR_1 mają jakość średnią poniżej 30.
Polecenie:
```bash
zcat HBR_1_R1.fq.gz | head -n 4000 | awk '
BEGIN { for (i = 33; i < 127; i++) kod[sprintf("%c", i)] = i }
NR % 4 == 0 {
s = 0
for (j = 1; j <= length($0); j++) s += kod[substr($0, j, 1)] - 33
if (s / length($0) < 30) print NR / 4
}' | wc -l
```

3. Najczęściej występujący znak w 1000 odczytach to 'J' występuje 25804 razy. Odpowiada jakośco Q40. 
Polecenie:
```bash
zcat HBR_1_R1.fq.gz | head -n 4000 | awk 'NR % 4 == 0' | fold -w 1 | sort | uniq -c | sort -k1,1nr
```

### Ćwiczenie 2.4

Analiza raportów FastQC dla próbek HBR_1_R1 oraz HBR_1_R2:
Polecenia:
```bash
mkdir -p ~/analiza2026/wyniki/blok2/fastqc_surowe
fastqc -t 4 --outdir ~/analiza2026/wyniki/blok2/fastqc_surowe *.fq.gz
ls ~/analiza2026/wyniki/blok2/fastqc_surowe
```

1. Moduły z oceną ostrzeżenia (WARN) lub nieprawidłowości (FAIL):
W obu raportach (HBR_1_R1 oraz HBR_1_R2) ostrzeżenia lub błędy pojawiają się przy modułach: Per base sequence content (błąd),Per sequence GC content, Sequence Duplication Levels oraz Overrepresented sequences (ostrzeżenia).

2. Ocena, czy to prawdziwy problem, czy oczekiwana cecha danych RNA-seq:
- Per base sequence content (błąd): oczekiwana cecha danych RNA-seq, ponieważ podczas odwrotnej transkrypcji startery z losowych heksamerów (random hexamers) wiążą się preferencyjnie z określonymi motywami sekwencji, co zaburza równowagę nukleotydów na pierwszych 10-12 pozycjach odczytu.
- Per sequence GC content (ostrzeżenie): oczekiwana cecha danych RNA-seq, ponieważ zawartość GC w transkryptomie nie ma idealnego rozkładu normalnego, a silnie eksprymowane geny o specyficznym składzie GC tworzą dodatkowe piki na wykresie.
- Sequence Duplication Levels (ostrzeżenie): oczekiwana cecha danych RNA-seq, wynikająca z dużych różnic w poziomie ekspresji genów.
- Overrepresented sequences (ostrzeżenie): oczekiwana cecha danych RNA-seq, spowodowana obecnością bardzo licznych transkryptów pochodzących z najsilniej eksprymowanych genów lub wzorców ERCC.

3. Różnica w profilu jakości między R1 a R2:
Odczyt R2 ma niższą jakość niż R1, szczególnie pod koniec odczytu (na końcu 3'). Wynika to z sekwencjonowania R2 w drugiej kolejności (po odwróceniu nici na płytce), gdy odczynniki są już częściowo zużyte, a w klastrach narasta defazowanie, co osłabia sygnał fluorescencyjny.

### Ćwiczenie 2.5

Przycięto odczyty w trybie paired-end programem fastp (`--detect_adapter_for_pe`, `--cut_tail --cut_mean_quality 20`, `--qualified_quality_phred 20`, `--length_required 50`), wykonano ponowną kontrolę jakości FastQC na przyciętych plikach oraz wygenerowano zbiorczy raport MultiQC (`multiqc_wszystko.html`). Szczegółowe odpowiedzi i wnioski zapisano w pliku `blok2/wnioski_qc.md`.
Polecenia: 
```bash
mkdir -p ~/analiza2026/wyniki/blok2/{fastp,fastqc_przyciete} fastp -i $R/${s}_R1.fq.gz -I $R/${s}_R2.fq.gz -o $WYNIKI/fastp/${s}_R1.trim.fq.gz -O $WYNIKI/fastp/${s}_R2.trim.fq.gz --detect_adapter_for_pe --cut_tail --cut_mean_quality 20 --qualified_quality_phred 20 --length_required 50 --thread 4 --html $WYNIKI/fastp/${s}.fastp.html --json $WYNIKI/fastp/${s}.fastp.json --report_title "$s" fastqc -t 4 --outdir $WYNIKI/fastqc_przyciete $WYNIKI/fastp/*.trim.fq.gz multiqc -f -d -dd 1 $WYNIKI/fastqc_surowe $WYNIKI/fastp $WYNIKI/fastqc_przyciete -o $WYNIKI/multiqc_wszystko -n multiqc_wszystko.html
```

### Ćwiczenie 2.6

Zebrano wszystkie kroki kontroli jakości i przycinania (FastQC surowych odczytów, przycinanie w pętli programem fastp, FastQC przyciętych odczytów oraz raport MultiQC) w jednym odtwarzalnym skrypcie `blok2/skrypty/qc.sh`. Przetestowano skrypt od zera po usunięciu katalogu wyników, skopiowano raport `multiqc_wszystko.html` do `blok2/raporty/` i wypchnięto zmiany na GitHub.
Polecenia: 
```bash
rm -rf ~/analiza2026/wyniki/blok2 bash blok2/skrypty/qc.sh cp ~/analiza2026/wyniki/blok2/multiqc_wszystko/multiqc_wszystko.html blok2/raporty/ git add blok2/ dziennik.md git commit -m "Blok 2: kontrola jakości i przycinanie odczytów UHR/HBR" git push
```

## Blok 3

### Ćwiczenie 3.1

Aktywowano środowisko align, w repozytorium założono katalogi `blok3/skrypty` i `blok3/raporty`. Sprawdzono wersje HISAT2 (wersja 2.2.3) oraz samtools (wersja 1.25).
Polecenie:
```bash 
hisat2 --version | head -1
samtools --version | head -1
```

### Ćwiczenie 3.2

Utworzono katalogi robocze `wyniki/blok3/{refs,bam,logs}`, połączono sekwencje referencyjne chromosomu 22 i wzorców ERCC w jeden plik `genome.fa` (93 sekwencje) oraz odpowiadające im anotacje w `genes.gtf`. Następnie wyodrębniono znane miejsca splicingu (`genes.ss` — 7605 linii) i eksony (`genes.exon` — 6603 linii) oraz zbudowano indeks HISAT2 (`genome.1.ht2`–`genome.8.ht2`). Cały katalog referencyjny `wyniki/blok3/refs/` zajmuje 156M.
Polecenia:
```bash
mkdir -p ~/analiza2026/wyniki/blok3/{refs,bam,logs}
REFS=~/analiza2026/dane/uhr_hbr/refs
OUT=~/analiza2026/wyniki/blok3/refs
cat "$REFS/22.fa" "$REFS/ERCC92.fa" > "$OUT/genome.fa"
cat "$REFS/22.gtf" "$REFS/ERCC92.gtf" > "$OUT/genes.gtf"
grep -c "^>" "$OUT/genome.fa"
hisat2_extract_splice_sites.py "$OUT/genes.gtf" > "$OUT/genes.ss"
hisat2_extract_exons.py "$OUT/genes.gtf" > "$OUT/genes.exon"
wc -l "$OUT/genes.ss" "$OUT/genes.exon"
hisat2-build -p 4 --ss "$OUT/genes.ss" --exon "$OUT/genes.exon" "$OUT/genome.fa" "$OUT/genome"
du -sh "$OUT"
```

### Ćwiczenie 3.3

Zmapowano próbkę testową `HBR_1` w trybie paired-end na indeks `chr22 + ERCC` programem HISAT2 (`--dta`), posortowano wynik w locie do formatu BAM (`samtools sort`), utworzono indeks `.bai` (`samtools index`) oraz wygenerowano statystyki (`samtools flagstat`). Z logu HISAT2 odczytano 117 079 par wejściowych i 99.92% ogólnego zmapowania (`overall alignment rate`), natomiast z `flagstat` uzyskano 99.92% zmapowanych rekordów (`236 247 / 236 433`) oraz 99.86% poprawnie sparowanych (`properly paired`). Obie metryki są ze sobą spójne, a drobne różnice wynikają ze sposobu zliczania (HISAT2 zlicza pary odczytów (117 079), a `flagstat` pojedyncze rekordy R1/R2 wraz z dopasowaniami wtórnymi).
Polecenia:
```bash
TRIM=~/analiza2026/wyniki/blok2/fastp
IDX=~/analiza2026/wyniki/blok3/refs/genome
BAM=~/analiza2026/wyniki/blok3/bam
LOG=~/analiza2026/wyniki/blok3/logs
s=HBR_1
hisat2 -p 4 --dta \
-x "$IDX" \
-1 "$TRIM/${s}_R1.trim.fq.gz" \
-2 "$TRIM/${s}_R2.trim.fq.gz" \
2> "$LOG/${s}.hisat2.log" \
| samtools sort -@ 4 -o "$BAM/${s}.bam"
samtools index "$BAM/${s}.bam"
samtools flagstat "$BAM/${s}.bam" | tee "$LOG/${s}.flagstat.txt"
tail -1 ~/analiza2026/wyniki/blok3/logs/HBR_1.hisat2.log
```

### Ćwiczenie 3.4

Ćwiczenie 3.4
Sprawdzono nagłówek i strukturę rekordów w `HBR_1.bam` oraz wygenerowano szczegółowe statystyki za pomocą `samtools stats`. Wyszukano odczyty przechodzące przez złącza ekson–intron (zawierające operację `N` w polu CIGAR):
- Przykładowe 3 rekordy z intronem na `chr22`:
  1. Pozycja `15784998`, CIGAR: `60M2114N40M` (intron 2114 pz)
  2. Pozycja `15785022`, CIGAR: `36M3527N64M` (intron 3527 pz)
  3. Pozycja `15788613`, CIGAR: `87M120N13M` (intron 120 pz)

Polecenie:
```bash
samtools view -H "$BAM/HBR_1.bam" | head
samtools view "$BAM/HBR_1.bam" | awk '$6 ~ /N/' | head -3
```
- Łączna liczba rekordów zawierających `N` w polu CIGAR w pliku `HBR_1.bam`: 23 444.
- Zakres długości intronów (`N`) w pierwszej setce takich odczytów: od 82 pz do 19 720 pz.

Polecenie:
```bash
samtools stats "$BAM/HBR_1.bam" > "$LOG/HBR_1.stats.txt"
grep ^SN "$LOG/HBR_1.stats.txt" | head
samtools view "$BAM/HBR_1.bam" | awk '$6 ~ /N/' | wc -l
samtools view "$BAM/HBR_1.bam" | awk '$6 ~ /N/' \vert{} head -100 \vert{} cut -f 6 \vert{} grep -oE '[0-9]+N' \vert{} sed 's/N//' \vert{} sort -n \vert{} sed -n '1p;$p'
```

### Ćwiczenie 3.5

Utworzono i uruchomiono skrypt `blok3/skrypty/mapuj.sh` wykonujący automatyczne mapowanie za pomocą HISAT2 oraz generujący posortowane pliki BAM, indeksy `.bai`, raporty `samtools flagstat` i `samtools stats`. Zestawienie odsetków ogólnego zmapowania oraz poprawnie sparowanych odczytów zapisano w pliku `blok3/wnioski_mapowanie.md`.

Polecenia:
```bash
mamba activate align
cd ~/analiza2026/analiza2026-cwiczenia
mkdir blok3/skrypty
nano blok3/skrypty/mapuj.sh
chmod +x blok3/skrypty/mapuj.sh
bash blok3/skrypty/mapuj.sh
```

### Ćwiczenie 3.6

Wygenerowano raport multiqc_mapowanie.html (blok3/raporty/). Zweryfikowano w IGV i samtools view (chr22:15,784,500-15,790,000) złącza ekson–intron (N w CIGAR) oraz różnice ekspresji HBR_1 vs UHR_1 (zapisano w blok3/wnioski_mapowanie.md ze zrzutem igv_chr22.png).

Polecenia:
```bash
mamba activate qc
multiqc -f ~/analiza2026/wyniki/blok3/logs -o ~/analiza2026/wyniki/blok3/multiqc_mapowanie -n multiqc_mapowanie.html
cp ~/analiza2026/wyniki/blok3/multiqc_mapowanie/multiqc_mapowanie.html ~/analiza2026/analiza2026-cwiczenia/blok3/raporty/
mamba activate align
samtools view -c ~/analiza2026/wyniki/blok3/bam/HBR_1.bam chr22:15784500-15790000
samtools view -c ~/analiza2026/wyniki/blok3/bam/UHR_1.bam chr22:15784500-15790000
```

### Ćwiczenie 3.7
Usunięto katalog `~/analiza2026/wyniki/blok3/bam`, a następnie uruchomiono ponownie skrypt `blok3/skrypty/mapuj.sh` z zachowaniem wcześniej zbudowanego indeksu genomu. Skrypt odtworzył pliki`.bam`, ich indeksy `.bai` bez błędu.
- Wejście: przycięte odczyty z Bloku 2 (`~/analiza2026/wyniki/blok2/fastp/*_R1/R2.trim.fq.gz`) oraz połączona referencja `chr22 + ERCC` (`genome.fa` i `genes.gtf`).
- Indeks: z pliku `genes.gtf` wyodrębniono współrzędne miejsc splicingu i eksonów (`hisat2_extract_splice_sites.py`, `hisat2_extract_exons.py`), po czym zbudowano indeks za pomocą `hisat2-build`.
- Ocena jakości: w raporcie `multiqc_mapowanie.html` uzyskano 99,9% zmapowanych odczytów, 99,6–99,9% właściwych par (proper pairs) i 0,10–0,13% błędów dopasowania. Podgląd w IGV (`chr22:15,784,500-15,790,000`) potwierdził pokrycie eksonów i złącza intronowe (`N` w CIGAR).

Polecenia:
```bash
rm -rf ~/analiza2026/wyniki/blok3/bam
cd ~/analiza2026/analiza2026-cwiczenia
bash blok3/skrypty/mapuj.sh
ls -lh ~/analiza2026/wyniki/blok3/bam/
```

### Ćwiczenie 3.8
Utworzono środowisko `star` i zautomatyzowano budowę indeksu STAR (`chr22 + ERCC`, `genes.gtf`) oraz mapowanie wszystkich 6 próbek wraz z sortowaniem i indeksowaniem BAM w skrypcie `blok3/skrypty/mapuj_star.sh`. Porównano statystyki STAR i HISAT2 w pliku `blok3/wnioski_mapowanie.md`.

Polecenia:
```bash
mamba create -n star -c bioconda -c conda-forge star samtools -y
mamba activate star
bash ~/analiza2026/analiza2026-cwiczenia/blok3/skrypty/mapuj_star.sh
grep -E "Uniquely mapped reads %|% of reads mapped to multiple loci" ~/analiza2026/wyniki/blok3/star_logs/*.Log.final.out
```


## Blok 4

### Ćwiczenie 4.1
Aktywacja środowicka count i sprawdzenie wersji featureCounts (v 2.1.1). Utworzenie struktury w repozytorium `blok4/skrypty`, `blok4/raporty`.

Polecenia:
```bash
mamba activate count
featureCounts -v
mkdir -p blok4/skrypty blok4/raporty
```

### Ćwiczenie 4.2
Dla próbki `HBR_1.bam` (parametry: `-p --countReadPairs -B -C -s 2 -t exon -g gene_id`) uzyskano następujące wyniki z pliku `HBR_1.counts.txt.summary`:
- Assigned: 94 288
- Unassigned_NoFeatures: 20 309
- Unassigned_MultiMapping: 1 863
- Unassigned_Ambiguity: 1 617
- Odsetek fragmentów przypisanych do genów: 79,76% (94 288 z 118 222 fragmentów).

Polecenia:
```bash
mamba activate count
mkdir -p ~/analiza2026/wyniki/blok4
BAM=~/analiza2026/wyniki/blok3/bam
GTF=~/analiza2026/wyniki/blok3/refs/genes.gtf
featureCounts -T 4 \
-p --countReadPairs \
-B -C \
-s 2 \
-a "$GTF" -t exon -g gene_id \
-o ~/analiza2026/wyniki/blok4/HBR_1.counts.txt \
"$BAM/HBR_1.bam"
```

### Ćwiczenie 4.3
Odsetek fragmentów przypisanych do genów (`Assigned`) wyniósł odpowiednio:
- HBR_1: 79,92% (95 283 / 119 217)
- HBR_2: 80,12% (115 391 / 144 016)
- HBR_3: 79,70% (103 531 / 129 902)
- UHR_1: 79,53% (178 200 / 224 063)
- UHR_2: 73,64% (120 439 / 163 547)
- UHR_3: 80,07% (148 169 / 185 041)

W pięciu z sześciu próbek poziom przypisania jest bardzo spójny i oscyluje wokół 79,5%–80,1%. Jedyną próbką wyraźnie odstającą jest `UHR_2` (73,64%), w której odnotowano podwyższony udział odczytów z kategorii `Unassigned_NoFeatures` (33 737 fragmentów, tj. ~20,6% całości próbki).

Liczba wykrytych genów i kontroli ERCC:
- Łączna liczba genów z sumą zliczeń > 0: 926
- Liczba genów kontrolnych ERCC z count > 0 w co najmniej jednej próbce: 78

Kontrola jakości macierzy:
- Wysoka ekspresja w HBR: `gene_id` = `ERCC-00002` (liczba zliczeń: 18 853, 23 460, 20 954 w próbkach `HBR_1..3` wobec 19 707, 12 812, 16 776 w `UHR_1..3`).
- Wysoka ekspresja w UHR: `gene_id` = `ERCC-00130` (liczba zliczeń: 30 350, 22 197, 28 310 w próbkach `UHR_1..3` wobec 4 016, 5 311, 4 360 w `HBR_1..3`).
- Spójność zliczeń wewnątrz replikatów biologicznych oraz wyraźne różnice między grupami HBR i UHR potwierdzają poprawność utworzonej macierzy.

Polecenia:
```bash
BAM=~/analiza2026/wyniki/blok3/bam
GTF=~/analiza2026/wyniki/blok3/refs/genes.gtf
OUT=~/analiza2026/wyniki/blok4
featureCounts -T 4 \
-p --countReadPairs \
-B -C \
-s 2 \
-a "$GTF" -t exon -g gene_id \
-o "$OUT/counts.txt" \
"$BAM"/HBR_1.bam "$BAM"/HBR_2.bam "$BAM"/HBR_3.bam \
"$BAM"/UHR_1.bam "$BAM"/UHR_2.bam "$BAM"/UHR_3.bam

column -t "$OUT/counts.txt.summary" | less -S

awk 'NR>2 {
s=0; for(i=7;i<=NF;i++) s+=$i
if (s>0) c++
}
END { print c+0 }' "$OUT/counts.txt"

grep "^ERCC" "$OUT/counts.txt" | awk '{s=0; for(i=7;i<=NF;i++) s+=$i; if(s>0) c++} END {print "Geny ERCC > 0:", c+0}'

echo "Top HBR:" && tail -n +3 "$OUT/counts.txt" | sort -k7,7nr | head -2 | cut -f1,7-12
echo "Top UHR:" && tail -n +3 "$OUT/counts.txt" | sort -k10,10nr | head -2 | cut -f1,7-12
```
### Ćwiczenie 4.4
Utworzono skrypt `blok4/skrypty/zlicz.sh` i przetstowano jego działanie.

### Ćwiczenie 4.5
Uzupełniono plik `blok4/wnioski_zliczanie.md` o wyniki dla próbki `HBR_1` oraz macierzy zbiorczej dla wszystkich sześciu próbek (`HBR_1..3`, `UHR_1..3`). Jako wejście wykorzystano posortowane pliki `*.bam` z bloku 3 (HISAT2) oraz połączoną anotację `genes.gtf` (`chr22 + ERCC92`). Parametr `-s 2` dobrano ze względu na nić-specyficzną bibliotekę w orientacji odwrotnej (Illumina TruSeq Stranded), natomiast `-g gene_id` wybrano do agregacji eksonów po unikalnych identyfikatorach genów (zamiast nieunikalnych `gene_name`). Jakość zliczania oceniono pozytywnie na podstawie wyrównanego odsetka `Assigned` (~79,5%–80,1% w pięciu próbkach; niższy wynik 73,64% w `UHR_2`), niskiego udziału `Unassigned_Ambiguity` oraz wykrycia 926 genów z niezerową ekspresją (w tym 78 kontroli ERCC). Do repozytorium Git dodano skrypt `zlicz.sh`, raporty `counts.txt`, `counts.txt.summary`, `multiqc_zliczanie.html` oraz zaktualizowany dziennik.

Polecenia:
```bash
cd ~/analiza2026/analiza2026-cwiczenia
cp ~/analiza2026/wyniki/blok4/counts.txt ~/analiza2026/wyniki/blok4/counts.txt.summary blok4/raporty/
cp ~/analiza2026/wyniki/blok4/multiqc_zliczanie/multiqc_zliczanie.html blok4/raporty/
git add blok4/ dziennik.md
git commit -m "Blok 4: featureCounts, macierz zliczeń UHR/HBR"
git push 
```

### Ćwiczenie 4.6
Przeprowadzono testy porównawcze za pomocą skryptu `blok4/skrypty/skrypt_4_6.sh`:
1. Przeliczono próbkę `HBR_1.bam` dla wariantów `-s 0`, `-s 1` i `-s 2`, potwierdzając, że biblioteka jest nić-specyficzna w orientacji odwrotnej (`-s 2`: 94 288 `Assigned`, `Unassigned_Ambiguity` = 1 617; `-s 1`: tylko 3 300 `Assigned`; `-s 0`: wzrost `Unassigned_Ambiguity` do 3 206).
2. Porównano zliczanie (`-s 2`) dla plików BAM ze STAR i HISAT2: łączna liczba `Assigned` wyniosła 771 318 dla STAR vs 761 013 dla HISAT2, przy identycznej liczbie wykrytych genów z `count > 0` (926).
Wyniki dopisano do `blok4/wnioski_zliczanie.md`, a małe pliki `.summary` dołączono do `blok4/raporty/`.
