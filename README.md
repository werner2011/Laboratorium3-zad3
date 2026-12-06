# Zadanie 3 - konwersja i rekonstrukcja struktury RNA

## 1. Cel zadania

Celem zadania jest przekształcenie pełnoatomowej struktury RNA o identyfikatorze PDB **430D** do reprezentacji gruboziarnistej (ang. *coarse-grained*, CG), a następnie odbudowa struktury pełnoatomowej na podstawie czterech szablonów nukleotydów. Do przetwarzania struktur wykorzystano bibliotekę Biopython, a do wizualizacji i porównania struktur - program PyMOL.

## 2. Wymagania i instalacja

- Python 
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
| Pirymidyny (C, U) | P, C4', N1, C2, C4 |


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

Dla każdej reszty struktury gruboziarnistej pobierana jest kopia odpowiedniego szablonu. Za pomocą klasy `Superimposer` i metody `set_atoms()` obliczana jest rotacja i translacja na podstawie odpowiadających sobie atomów. 

## 4. Wyniki

| Struktura | Liczba atomów |
| --- | ---: |
| Oryginalna (`430D.pdb`) | 640 |
| Gruboziarnista (`430D_cg.pdb`) | 144 |
| Odbudowana (`430D_rec.pdb`) | 621 |


## 5. Wizualizacja i superpozycja w PyMOL

Do programu PyMOL wczytano oryginalną i odbudowaną strukturę RNA:

```text
load 430D.pdb, oryginalna
load 430D_rec.pdb, odbudowana
align oryginalna, odbudowana
```

Otrzymano następujące wyniki:

| Polecenie | RMSD [Å] 
| --- | ---: 
| `align oryginalna, odbudowana` | 0,205 |

### Wizualizacja nałożonych struktur

![Nałożenie oryginalnej i odbudowanej struktury RNA w PyMOL](Nalozenie_struktur.png)

## 6. Przyczyny różnic i wnioski

Wartość RMSD większa od zera wynika przede wszystkim z utraty informacji o dokładnym położeniu atomów podczas konwersji do reprezentacji gruboziarnistej. W procesie rekonstrukcji wykorzystano tylko jeden pełnoatomowy szablon dla każdego rodzaju nukleotydu, a poszczególne reszty mogą różnić się konformacją przestrzenną. Superpozycja polega na obrocie i przesunięciu szablonu, bez zmiany jego wewnętrznej geometrii. Nie przeprowadzano również dodatkowej optymalizacji geometrycznej. Zastąpienie CBV standardową cytydyną powoduje dodatkowo różnicę w składzie atomowym porównywanych struktur.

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
