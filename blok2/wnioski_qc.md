## Wnioski z kontroli jakości i przycinannia odczytów

o### Ćwiczenie 2.5 

1. Odsetek zachowanych odczytów po filtrowaniu `fastp`: HBR_1: 98,7% (234 158), HBR_2: 98,5% (285 184), HBR_3: 99,1% (257 256), UHR_1: 98,3% (446 888), UHR_2: 98,2% (318 800), UHR_3: 97,7% (362 260). Najwięcej odczytów straciła próbka UHR_3 (2,3%), ponieważ zawierała najwięcej sekwencji adapterowych (2,1%) — po ich odcięciu oraz przycięciu końców o niskiej jakości część odczytów spadła poniżej 50 pz i została odrzucona razem z drugim odczytem z pary.
2. Adaptery: w surowych danych występowało 0,8–2,1% adapterów Illumina na końcach 3', a po przycięciu w `fastp` krzywa na wykresie `Adapter Content` spadła dowartości bliskich 0% (0,00% -0.13%) we wszystkich próbkach.
3. Rozkład długości: przed przycinaniem wszystkie odczyty miały stałą długość 100 pz, natomiast po przycięciu rozkład rozciągnął się w przedziale 50–100 pz.
4. Różnice między grupami: powtórzenia wewnątrz grup są spójne, a między grupami widać systematyczne różnice wynikające z materiału biologicznego — próbki HBR (mózg) mają nieco wyższą zawartość GC (50,3–50,7%) i niższą duplikację (42,3–44,8%) niż próbki UHR (48,9–49,6% GC oraz 44,6–52,2% duplikacji).
5. Przydatność do mapowania: dane nadają się do mapowania — zachowano 97,7–99,1% par, usunięto adaptery i końcówki niskiej jakości, zachowując długość ≥50 pz i pełną synchronizację par R1/R2.
