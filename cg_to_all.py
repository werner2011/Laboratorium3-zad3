import argparse
from Bio.PDB import PDBParser, PDBIO, Superimposer
"""
Zaimportowanie trzech klas z Biopythona 
- PDBParser - odczytywanie struktur z plików .pdb 
- PBDIO - zapisywanie struktur do plików .pdb 
- Superimposer - przestrzenne dopasowywanie atomów 
"""
# Argumenty wejsciowe
args_parser = argparse.ArgumentParser()
args_parser.add_argument("input")
args_parser.add_argument("output")
args = args_parser.parse_args() #odczytanie argumentów 

# Wczytanie struktury gruboziarnistej
parser = PDBParser()
struktura = parser.get_structure("RNA", args.input)
# Wczytanie szablonow
szablony = {} #slownik, przechowuje szablony nukleotydow

for name in ["A", "C", "G", "U"]: #petla wykonujaca sie 4 razy, tyle ile jest nukleotydow 
    szablon = parser.get_structure(name, f"szablony/{name}.pdb") #wczytuje szablon 
    reszty = list(szablon.get_residues()) 
    szablony[name] = reszty[0] 

# Iteracja po nukleotydach za pomocą petli for 
"""
- strukturs - wczytana gruboziarnista struktua RNA 
- get_residues() metoda Biopythona, umożliwia pobieranie kolejnych reszt ze struktury 
- residue zmienna przechowująca rozpatrywaną resztę 
"""
for residue in struktura.get_residues(): 
    name = residue.get_resname() 
    #zamiana zmodyfikowanej cytozyny
    if name == "CBV":
        name = "C"
        residue.resname = "C"
        residue.id = (" ", residue.id[1], residue.id[2]) 

    szablon = szablony[name].copy()
    #atomy gruboziarniste 
    fixed_atoms = list(residue.get_atoms()) 
    #atomy szablonu
    moving_atoms = [] 

    for atom in fixed_atoms:# iteracja po atomach wersji gruboziarnistej 
        atom_name = atom.get_name()
        moving_atoms.append(szablon[atom_name])

    #rotacja i translacja - obliczenia 
    sup  = Superimposer()
    sup.set_atoms(fixed=fixed_atoms, moving=moving_atoms)
    # Jak najlepiej dopoasowac szablon do struktury pelnoziarnistej? 

    pomin_atomy = [] 
    if "P" not in residue:
        pomin_atomy = ["P", "OP1", "OP2"] 

    pozostale_atomy = [] 
    for atom in szablon: 
        atom_name = atom.get_name() 

        if atom_name not in residue:
            if atom_name not in pomin_atomy:
                pozostale_atomy.append(atom) 

    sup.apply(pozostale_atomy) #zmiana wspolrzednych przestrzennych brakujacych atomow 

    for atom in pozostale_atomy:
        residue.add(atom.copy()) 

# Zapis struktury
io = PDBIO()
io.set_structure(struktura)
io.save(args.output)

print(f"Zapisano: {args.output}")
