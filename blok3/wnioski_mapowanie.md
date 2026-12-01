# Wnioski z mapowania — Blok 3

## 1. Zestawienie jakości mapowania (HISAT2) (Ćwiczenie 3.5)

| Próbka | % overall alignment (HISAT2) | % properly paired (flagstat) |
| :--- | :---: | :---: |
| HBR_1 |99.92%  |99.86% |
| HBR_2 |99.92%  |99.87% |
| HBR_3 |99.92%  |99.87% |
| UHR_1 |99.89%  |99.64% |
| UHR_2 |99.90%  |99.70% |
| UHR_3 |99.90%  |99.68% |

### Wniosek
Żadna próbka nie odstaje jakościowo — wszystkie sześć bibliotek osiągnęło bardzo wysoki, wyrównany odsetek zmapowanych par (powyżej 99%) oraz poprawnie sparowanych odczytów (`properly paired` na poziomie 99.6% - 99.8%). Potwierdza to wysoką jakość bibliotek po przycinaniu w `fastp` oraz poprawność zbudowanego indeksu referencyjnego (`chr22 + ERCC`).

## 2. Podgląd mapowania (Ćwiczenie 3.6)

### W IGV
![Podgląd mapowania HBR_1 i UHR_1 w IGV](raporty/igv_chr22.png)

- Wybrany region / transkrypty: `chr22:15,784,500-15,790,000` (transkrypty `ENST00000413768.5` oraz `ENST00000437781.5` `ENST00000383038.7` oraz `ENST00000447898.5` z pliku `genes.gtf`).
- Obserwacje:
  - Zmapowane odczyty w obu próbkach skupiają się na czterech ciemnoniebieskich eksonach zdefiniowanych w anotacji, a przez regiony intronowe przebiegają cienkie poziome linie łączące bloki jednego odczytu (operacja `N` w polu CIGAR).
  - Widoczna jest wyraźna różnica poziomu ekspresji (głębokości pokrycia) między bibliotekami: w `HBR_1.bam` maksymalne pokrycie wynosi 6, natomiast w `UHR_1.bam` osiąga 39.

### W samtools view
- Region:`chr22:15,784,500-15,790,000`
- Liczba zmapowanych odczytów (`samtools view -c`): w `HBR_1.bam` zmapowało się 18 odczytów, natomiast w `UHR_1.bam` 266 odczytów (niemal 15-krotnie wyższa ekspresja w bibliotece UHR, spójna z różnicą maksymalnego pokrycia `6` vs `39` w IGV).
- Struktura ekson–intron (pole CIGAR):** filtrowanie odczytów zawierających operację `N` (`awk '$6 ~ /N/'`) potwierdza występowanie złączy ekson–intron odpowiadających przerwom na wizualizacji IGV:
  - `HWI-ST718_146963544:7:2306:13698:25729` (`chr22:15784998`, `CIGAR=60M2114N40M`) — przeskok przez pierwszy intron o długości 2114 pz,
  - `HWI-ST718_146963544:8:1214:18739:33311` (`chr22:15785022`, `CIGAR=36M3527N64M`) — alternatywne złożenie z pominięciem drugiego eksonu (przeskok 3527 pz),
  - `HWI-ST718_146963544:7:1306:3256:25947` (`chr22:15788613`, `CIGAR=87M120N13M`) — przeskok przez krótki, 120-pz intron między trzecim a czwartym eksonem.

## 3. Porównanie mapperów HISAT2 i STAR (Ćwiczenie 3.8)

| Próbka | STAR – unikalnie zmapowane | STAR – wiele miejsc (multimapping) | STAR – łącznie zmapowane |
|---|---|---|---|
| **HBR_1** | 99,42% | 0,53% | 99,95% |
| **HBR_2** | 99,40% | 0,55% | 99,95% |
| **HBR_3** | 99,42% | 0,54% | 99,96% |
| **UHR_1** | 97,91% | 2,05% | 99,96% |
| **UHR_2** | 97,92% | 2,04% | 99,96% |
| **UHR_3** | 97,94% | 2,01% | 99,95% |

- Oba narzędzia (HISAT2 i STAR) osiągają łączny poziom mapowania powyżej 99,8–99,9% dla wszystkich 6 bibliotek, co potwierdza wysoką jakość przyciętych odczytów oraz kompletność referencji (`chr22 + ERCC`).
- W próbkach UHR odsetek odczytów mapujących się w wielu miejscach (multimapping) jest wyższy (~2,01–2,05% w STAR) niż w próbkach HBR (~0,53–0,55%), co wynika z bardziej złożonego profilu transkrypcyjnego mieszaniny linii nowotworowych (większy udział transkryptów z powtarzalnych rodzin genów i pseudogenów na chr22).
- STAR wykonuje mapowanie znacznie szybciej kosztem większego zużycia pamięci RAM przy ładowaniu tablicy sufiksowej indeksu, podczas gdy HISAT2 wymaga minimalnej ilości RAM przy zachowaniu porównywalnej czułości wykrywania złączy ekson–intron.
