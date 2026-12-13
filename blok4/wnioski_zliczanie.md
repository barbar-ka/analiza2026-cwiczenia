
## Ćwiczenie 4.2
Dla próbki `HBR_1.bam` (parametry: `-p --countReadPairs -B -C -s 2 -t exon -g gene_id`) uzyskano następujące wyniki z pliku `HBR_1.counts.txt.summary`:
- Assigned: 94 288
- Unassigned_NoFeatures: 20 309
- Unassigned_MultiMapping: 1 863
- Unassigned_Ambiguity: 1 617
- Odsetek fragmentów przypisanych do genów: 79,76% (94 288 z 118 222 przetworzonych fragmentów).

## Ćwiczenie 4.3

### Odsetek fragmentów przypisanych do genów (`Assigned`)
- HBR_1: 79,92% (95 283 / 119 217)
- HBR_2: 80,12% (115 391 / 144 016)
- HBR_3: 79,70% (103 531 / 129 902)
- UHR_1: 79,53% (178 200 / 224 063)
- UHR_2: 73,64% (120 439 / 163 547)
- UHR_3: 80,07% (148 169 / 185 041)

W pięciu z sześciu próbek poziom przypisania jest bardzo spójny i oscyluje wokół 79,5%–80,1%. Jedyną próbką wyraźnie odstającą jest `UHR_2` (73,64%), w której odnotowano podwyższony udział odczytów nieprzypisanych do eksonów (`Unassigned_NoFeatures` = 33 737).

### Liczba wykrytych genów i kontroli ERCC
- Łączna liczba genów z sumą zliczeń > 0: 926
- Liczba genów kontrolnych ERCC z count > 0 w co najmniej jednej próbce: 78

### Kontrola jakości macierzy — po jednym genie o wysokiej liczbie zliczeń w HBR i UHR
- Wysoko w HBR: `gene_id` = `ENSG00000100201.18` (zliczenia w `HBR_1..3`: 1 526, 1 787, 1 628; w `UHR_1..3`: 2 788, 1 796, 2 224).
- Wysoko w UHR: `gene_id` = `ENSG00000100316.15` (zliczenia w `UHR_1..3`: 3 959, 2 353, 2 986; w `HBR_1..3`: 650, 755, 713).

## Ćwiczenie 4.6 

### Wpływ parametru `-s` (`-s 0`, `-s 1`, `-s 2`) na próbkę `HBR_1`
Dla pliku `HBR_1.bam` (118 222 fragmenty po filtrowaniu `-B -C`) uzyskano następujące wyniki:

| Parametr | `Assigned` | Odsetek `Assigned` | `Unassigned_NoFeatures` | `Unassigned_Ambiguity` |
| :--- | :---: | :---: | :---: | :---: |
| `-s 0` (niespecyficzne) | 93 805 | 79,35% | 19 203 | 3 206 |
| `-s 1` (zgodne z nicią) | 3 300 | 2,79% | 112 855 | 59 |
| `-s 2` (odwrotne — TruSeq) | 94 288 | 79,76% | 20 309 | 1 617 |

Wniosek: Jedynym sensownym ustawieniem dla tych danych jest `-s 2` (biblioteka nić-specyficzna w orientacji odwrotnej, np. Illumina TruSeq Stranded). Ustawienie `-s 1` przypisuje odczyty do błędnej nici (tylko 2,79% `Assigned`), natomiast `-s 0` ignoruje informację o nici, przez co dwukrotnie wzrasta liczba niejednoznacznych przypisań (`Unassigned_Ambiguity` z 1 617 do 3 206) w regionach nakładania się genów na przeciwnych niciach DNA.

### Porównanie macierzy zliczeń: STAR vs HISAT2 (`-s 2`)

| Próbka | HISAT2 (`Assigned`) | STAR (`Assigned`) | Różnica (STAR − HISAT2) |
| :--- | :---: | :---: | :---: |
| HBR_1 | 95 283 | 94 799 | −484 |
| HBR_2 | 115 391 | 118 270 | +2 879 |
| HBR_3 | 103 531 | 103 764 | +233 |
| UHR_1 | 178 200 | 184 042 | +5 842 |
| UHR_2 | 120 439 | 120 338 | −101 |
| UHR_3 | 148 169 | 150 105 | +1 936 |
| SUMA | 761 013 | 771 318 | +10 305 (+1,35%) |

* Liczba wykrytych genów (`count > 0`): 926 dla STAR oraz 926 dla HISAT2 (identyczny zestaw wykrytych genów).
* Wniosek: Oba mappery dają bardzo spójne rezultaty na poziomie zliczeń genowych. STAR pozwolił na przypisanie nieco większej łącznej liczby fragmentów (+10 305, głównie w próbkach `UHR_1`, `HBR_2` i `UHR_3`), przy czym w pliku BAM ze STAR nie występują już odczyty niezmapowane (`Unassigned_Unmapped = 0`), ponieważ domyślnie nie są zapisywane do BAM.
