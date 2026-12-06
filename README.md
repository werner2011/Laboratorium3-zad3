# Zadanie 3 – konwersja i rekonstrukcja struktury RNA

## 1. Cel zadania

Celem zadania jest przekształcenie pełnoatomowej struktury RNA o identyfikatorze PDB **430D** do reprezentacji gruboziarnistej (ang. *coarse-grained*, CG), a następnie odbudowa struktury pełnoatomowej na podstawie czterech szablonów nukleotydów. Do przetwarzania struktur wykorzystano bibliotekę Biopython, a do wizualizacji i porównania struktur – program PyMOL.

## 2. Wymagania i instalacja

- Python 3
- Biblioteka Biopython
- PyMOL (do wizualizacji i obliczenia RMSD nałożonych struktur)

Instalacja biblioteki Biopython w terminalu:

```bash
python -m pip install biopython
```

Wszystkie polecenia należy uruchamiać w katalogu zawierającym skrypty oraz plik `430D.pdb`. Strukturę wejściową można pobrać z bazy [RCSB PDB – 430D](https://www.rcsb.org/structure/430D).

## 3. Uruchomienie skryptów

### Krok 1. Konwersja do reprezentacji gruboziarnistej

```bash
python all_to_cg.py 430D.pdb 430D_cg.pdb
```

Skrypt wykorzystuje klasy `PDBParser`, `PDBIO` i własną klasę `CGSelect`, dziedziczącą po klasie `Select`. Podczas zapisu zachowywane są następujące atomy:

| Rodzaj reszty | Atomy reprezentacji gruboziarnistej |
| --- | --- |
| Puryny (A, G) | P, C4', N9, C2, C6 |
| Pirymidyny (C, U) oraz CBV | P, C4', N1, C2, C4 |

Pozostałe atomy, w tym woda i jony magnezu, są pomijane. Współrzędne zachowanych atomów nie są zmieniane.

Oczekiwany wynik: `Zapisano: 430D_cg.pdb`.

### Krok 2. Przygotowanie pełnoatomowych szablonów

```bash
python przygotuj_szablony.py
```

Skrypt pobiera cztery reszty z łańcucha A pierwszego modelu oryginalnej struktury 430D i zapisuje je w osobnych plikach PDB. Katalog `szablony` tworzony jest automatycznie.

| Nukleotyd | Numer reszty | Plik | Liczba atomów |
| --- | ---: | --- | ---: |
| A | 9 | `szablony/A.pdb` | 22 |
| C | 6 | `szablony/C.pdb` | 20 |
| G | 2 | `szablony/G.pdb` | 23 |
| U | 4 | `szablony/U.pdb` | 20 |

### Krok 3. Rekonstrukcja struktury pełnoatomowej

```bash
python cg_to_all.py 430D_cg.pdb 430D_rec.pdb
```

Dla każdej reszty struktury gruboziarnistej pobierana jest kopia odpowiedniego szablonu. Za pomocą klasy `Superimposer` i metody `set_atoms()` obliczana jest rotacja i translacja na podstawie odpowiadających sobie atomów. Metoda `apply()` wykonuje obliczoną transformację na brakujących atomach, które następnie dodawane są do reszty. Współrzędne istniejących atomów CG pozostają bez zmian.

Jeżeli reszta nie zawiera atomu P, skrypt nie dodaje atomów P, OP1 ani OP2, przyjmując założenie o braku grupy fosforanowej. Zmodyfikowana cytydyna CBV jest odbudowywana na podstawie szablonu C i zapisywana jako standardowa reszta C.

Skrypt wyświetla lokalne RMSD dopasowania szablonu dla każdego nukleotydu oraz zapisuje plik `430D_rec.pdb`. Przykładowy fragment otrzymanego wyniku:

```text
G 1: RMSD = 0.125 A
G 2: RMSD = 0.000 A
G 3: RMSD = 0.115 A
U 4: RMSD = 0.000 A
...
C 29: RMSD = 0.478 A
Zapisano: 430D_rec.pdb
```

## 4. Wyniki

| Struktura | Liczba atomów |
| --- | ---: |
| Oryginalna (`430D.pdb`) | 640 (w tym 622 atomy RNA) |
| Gruboziarnista (`430D_cg.pdb`) | 144 |
| Odbudowana (`430D_rec.pdb`) | 621 |

Struktura RNA zawiera 29 nukleotydów. Pierwsza reszta nie posiada atomu P, dlatego reprezentacja gruboziarnista zawiera 144 zamiast 145 atomów. Podczas rekonstrukcji dodano 477 atomów. Różnica w liczbie atomów RNA pomiędzy strukturą oryginalną a odbudowaną wynika z zastąpienia CBV standardową resztą C.

Reszty G2, U4, C6 i A9 uzyskały lokalne RMSD równe 0,000 Å (z dokładnością do trzech miejsc po przecinku), ponieważ wykorzystano je jako szablony. Największe lokalne RMSD uzyskano dla G10 (1,275 Å) oraz A20 (1,048 Å). Wartości te dotyczą dopasowania atomów referencyjnych pojedynczych reszt, a nie porównania całych struktur.

## 5. Wizualizacja i superpozycja w PyMOL

Do programu PyMOL wczytano oryginalną i odbudowaną strukturę RNA:

```text
load 430D.pdb, oryginalna
load 430D_rec.pdb, odbudowana
align oryginalna, odbudowana
```

Następnie wykonano nałożenie bez odrzucania odstających par atomów:

```text
align oryginalna, odbudowana, cycles=0
```

Otrzymano następujące wyniki:

| Polecenie | RMSD [Å] | Liczba porównanych par atomów |
| --- | ---: | ---: |
| `align oryginalna, odbudowana` | 0,205 | 431 |
| `align oryginalna, odbudowana, cycles=0` | 0,752 | 620 |

W domyślnej procedurze `align` wykonano pięć cykli odrzucania odstających par atomów. Odrzucono łącznie 189 z 620 początkowo dopasowanych par. Parametr `cycles=0` wyłącza ten etap, dlatego wartość **0,752 Å** jest bardziej reprezentatywna dla oceny dokładności rekonstrukcji wszystkich dopasowanych atomów RNA.

### Wizualizacja nałożonych struktur

![Nałożenie oryginalnej i odbudowanej struktury RNA w PyMOL](Nalozenie_struktur.png)

## 6. Przyczyny różnic i wnioski

Wartość RMSD większa od zera wynika przede wszystkim z utraty informacji o dokładnym położeniu atomów podczas konwersji do reprezentacji gruboziarnistej. W procesie rekonstrukcji wykorzystano tylko jeden pełnoatomowy szablon dla każdego rodzaju nukleotydu, a poszczególne reszty mogą różnić się konformacją przestrzenną. Superpozycja polega na obrocie i przesunięciu szablonu, bez zmiany jego wewnętrznej geometrii, dlatego nie zawsze możliwe jest dokładne odtworzenie położenia brakujących atomów. Nie przeprowadzano również dodatkowej optymalizacji geometrycznej. Zastąpienie CBV standardową cytydyną powoduje dodatkowo różnicę w składzie atomowym porównywanych struktur.

Uzyskane RMSD równe 0,752 Å oraz wizualizacja nałożonych struktur wskazują na dobre zachowanie ogólnej geometrii przestrzennej RNA, mimo lokalnych różnic w położeniu atomów. Niska wartość RMSD nie gwarantuje jednak poprawności wszystkich długości wiązań i kątów w odbudowanej strukturze.

## 7. Struktura katalogu projektu

```text
Laboratorium3-zad3/
├── README.md
├── 430D.pdb
├── all_to_cg.py
├── przygotuj_szablony.py
├── cg_to_all.py
├── 430D_cg.pdb
├── 430D_rec.pdb
├── nalozenie_struktur.png
└── szablony/
    ├── A.pdb
    ├── C.pdb
    ├── G.pdb
    └── U.pdb
```
