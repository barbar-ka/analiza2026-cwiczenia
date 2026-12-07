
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
- Wysoko w HBR: `gene_id` = `ENSG00000100201.18` (zliczenia w `HBR_1..3`: 1 526, 1 787, 1 628; w `UHR_1..3`: 2 788, 1 7>
- Wysoko w UHR: `gene_id` = `ENSG00000100316.15` (zliczenia w `UHR_1..3`: 3 959, 2 353, 2 986; w `HBR_1..3`: 650, 755, >
