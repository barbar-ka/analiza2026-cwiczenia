# Dziennik pracy — Analiza transkryptomu

## Blok 1

Pobrano program Vagrant, utworzono maszynę wirtualną z Ubuntu przez Vagrant i skonfigurowano katalog roboczy 'projekt/demo'. Napisano skrypt 'lista_katalogow.sh' i przećwiczono potoki z poleceniem 'awk' na pliku geny.tsv. Utworzono środowsiko w mambie o nazwie 'qc' i wyeksportowano te pakiety. Utworzonorepozytorium na GitHub.
Skonfigurowano dostęp SSH do klastra BEM2 (działa) i utworzono katalog ~/analiza2026.

## Blok2 

### Ćwiczenie 2.1 

Pobrano archiwum sample_data.zip, sprawdzono jego sumę kontrolną MD5 (e7b37e5bb577dfa668be43f44a3419e3 — zgodna z plikiem sample_data.zip.md5), rozpakowano dane i zmieniono nazwę katalogu na uhr_hbr. Utworzono katalog na wyniki ~/analiza2026/wyniki/blok2 oraz katalogi blok2/skrypty i blok2/raporty w repozytorium.

Polecenia:
md5sum sample_data.zip
unzip sample_data.zip
mv sample_data uhr_hbr
mkdir -p ~/analiza2026/wyniki/blok2
mkdir -p ~/analiza2026/analiza2026-cwiczenia/blok2/skrypty
mkdir -p ~/analiza2026/analiza2026-cwiczenia/blok2/raporty
du -sh reads/ refs/

Rozmiary katalogów: reads/ zajmuje 114M, a refs/ zajmuje 76M. Średni rozmiar jednego pliku FASTQ (po podzieleniu rozmiaru reads/ przez 12 plików) wynosi ok. [wynik] MB.

### Ćwiczenie 2.2

Sprawdzono strukturę oraz zawartość plików FASTQ, FASTA i GTF poleceniami powłoki:

1. Liczba odczytów (zcat i wc -l / 4): wszystkie pary R1 i R2 mają identyczną liczbę odczytów (dla próbek: HBR_1: 118571, HBR_2:  144826, HBR_3: 129786, a dla UHR_1: 227392, UHR_2: 162373, UHR_3: 185442).
Polecenie:
for f in *.fq.gz; do
  n=$(zcat "$f" | wc -l)
  echo -e "$f\t$(( n / 4 ))"
done

2. Długość odczytów: wszystkie odczyty mają stałą długość 100 zasad.
Polecenie:
zcat HBR_1_R1.fq.gz | awk 'NR % 4 == 2 { print length($0) }' | sort -n | uniq -c

3. Zgodność par: porównano identyfikatory odczytów R1 i R2 dla próbki UHR_1 — brak różnic potwierdził pełną zgodność par.
Polecenie:
nazwy() {
  zcat "$1" | awk 'NR % 4 == 1 { sub(/\/[12]$/, "", $1); print $1 }'
}
paste <(nazwy UHR_1_R1.fq.gz) <(nazwy UHR_1_R2.fq.gz) | awk '$1 != $2' | head

4. Chromosom 22 (22.fa): długość wynosi 50818468 zasad, z czego 11658691 to znaki N ( 22,94183% całej sekwencji).
Polecenia:
awk '/^>/ { if (id) print id, len; id = substr($1, 2); len = 0; next } { len += length($0) } END { print id, len }' 22.fa
grep -v '>' 22.fa | tr -cd 'Nn' | wc -c
echo "scale=7; 11658691/ 50818468" | bc

5. Zakres długości transkryptów ERCC (ERCC92.fa): od (ERCC-00077) 273pz do (ERCC-00033 i ERCC-00104)  2022 par zasad .
Polecenie:
awk '/^>/ { if (id) print id, len; id = substr($1, 2); len = 0; next } { len += length($0) } END { print id, len }' ERCC92.fa | sort -k2,2n

6. Anotacja 22.gtf: opisuje 1371 unikalnych genów. Trzy najliczniejsze typy (gene_type) to protein_coding (438 genów), lincRNA (167 genów) oraz processed_pseudogene (155 genów).
Polecenia:
grep -o 'gene_id "[^"]*"' 22.gtf | sort -u | wc -l
awk -F'\t' '$3 == "gene"' 22.gtf | grep -o 'gene_type "[^"]*"' | sort | uniq -c | sort -k1,1nr | head

7. Porównanie ERCC92.gtf z 22.gtf: plik 22.gtf zawiera hierarchię cech (gene, transcript, exon, CDS, UTR itd.), natomiast ERCC92.gtf zawiera wyłącznie 92 wpisy typu exon (po jednym na każdy syntetyczny transkrypt), ponieważ wzorce ERCC to sztuczne, bezintronowe cząsteczki RNA o z góry znanej sekwencji bez alternatywnego składania.
Polecenia:
head -n 3 ERCC92.gtf
cut -f 3 ERCC92.gtf | sort | uniq -c

### Ćwiczenie 2.3

1. Znak 'F' koduje jakośc Q=70-33=37, ':' jakość 25 i znak ',' jakość równą 11.
Polecenia:
printf '%d\n' "'F"
printf '%d\n' "':"
printf '%d\n' "',"

2. Średnia jakość poniżej 30: 33 odczyty w pliku HBR_1 mają jakość średnią poniżej 30.
Polecenie:
zcat HBR_1_R1.fq.gz | head -n 4000 | awk '
BEGIN { for (i = 33; i < 127; i++) kod[sprintf("%c", i)] = i }
NR % 4 == 0 {
s = 0
for (j = 1; j <= length($0); j++) s += kod[substr($0, j, 1)] - 33
if (s / length($0) < 30) print NR / 4
}' | wc -l

3. Najczęściej występujący znak w 1000 odczytach to 'I' występuje 25804 razy. Odpowiada jakośco Q40. 
Polecenie:
zcat HBR_1_R1.fq.gz | head -n 4000 | awk 'NR % 4 == 0' | fold -w 1 | sort | uniq -c | sort -k1,1nr


### Ćwiczeni 2.4

Analiza raportów FastQC dla próbek HBR_1_R1 oraz HBR_1_R2:
Polecenia:
mkdir -p ~/analiza2026/wyniki/blok2/fastqc_surowe
fastqc -t 4 --outdir ~/analiza2026/wyniki/blok2/fastqc_surowe *.fq.gz
ls ~/analiza2026/wyniki/blok2/fastqc_surowe

1. Moduły z oceną ostrzeżenia (WARN) lub nieprawidłowości (FAIL):
W obu raportach (HBR_1_R1 oraz HBR_1_R2) ostrzeżenia lub błędy pojawiają się przy modułach: Per base sequence content (błąd),Per sequence GC content, Sequence Duplication Levels oraz Overrepresented sequences (ostrzeżenia).

2. Ocena, czy to prawdziwy problem, czy oczekiwana cecha danych RNA-seq:
- Per base sequence content (błąd): oczekiwana cecha danych RNA-seq, ponieważ podczas odwrotnej transkrypcji startery z losowych heksamerów (random hexamers) wiążą się preferencyjnie z określonymi motywami sekwencji, co zaburza równowagę nukleotydów na pierwszych 10-12 pozycjach odczytu.
- Per sequence GC content (ostrzeżenie): oczekiwana cecha danych RNA-seq, ponieważ zawartość GC w transkryptomie nie ma idealnego rozkładu normalnego, a silnie eksprymowane geny o specyficznym składzie GC tworzą dodatkowe piki na wykresie.
- Sequence Duplication Levels (ostrzeżenie): oczekiwana cecha danych RNA-seq, wynikająca z dużych różnic w poziomie ekspresji genów.
- Overrepresented sequences (ostrzeżenie): oczekiwana cecha danych RNA-seq, spowodowana obecnością bardzo licznych transkryptów pochodzących z najsilniej eksprymowanych genów lub wzorców ERCC.

3. Różnica w profilu jakości między R1 a R2:
Odczyt R2 ma niższą jakość niż R1, szczególnie pod koniec odczytu (na końcu 3'). Wynika to z sekwencjonowania R2 w drugiej kolejności (po odwróceniu nici na płytce), gdy odczynniki są już częściowo zużyte, a w klastrach narasta defazowanie, co osłabia sygnał fluorescencyjny.
