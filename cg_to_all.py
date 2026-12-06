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
    reszty = list(szablon.get_residues()) #pobranie listy reszt 
    szablony[name] = reszty[0] #zapis pierwszej reszty w slowniku 

# Iteracja po nukleotydach za pomocą petli for 
"""
- strukturs - wczytana gruboziarnista struktua RNA 
- get_residues() metoda Biopythona, umożliwia pobieranie kolejnych reszt ze struktury 
- residue zmienna przechowująca rozpatrywaną resztę 
"""
for residue in struktura.get_residues():
    name = residue.get_resname()
    #pobiera nazwe aktualnie rozpatrywanej reszty 
    if name == "CBV": #zmodyfikowana cytozyna 
        name = "C"

    #pobranie szablonu
    szablon = szablony[name].copy()
    fixed_atoms = list(residue.get_atoms())

    moving_atoms=[]
    for atom in fixed_atoms:
        moving_atoms.append(szablon[atom.get_name()])

    # Superpozycja
    sup = Superimposer()
    sup.set_atoms(fixed_atoms, moving_atoms)

    # Wybor brakujacych atomow
    remaining_atoms = [] 
    for atom in szablon:
        if atom.get_name() not in residue:
            remaining_atoms.append(atom)

    # Wykluczenie grupy fosforanowej
    if "P" not in residue:
        for atom in remaining_atoms.copy():
            if atom.get_name() in ["P", "OP1", "OP2"]:
                remaining_atoms.remove(atom)

    # Wykonanie rotacji i translacji
    sup.apply(remaining_atoms)

    # Dodawanie brakujących atomów
    for atom in remaining_atoms:
        residue.add(atom.copy())

    #Zmodyfikowana cytydyny
    if residue.get_resname() == "CBV":
        residue.resname = "C"
        residue.id = (" ", residue.id[1], residue.id[2])

    print(f"{name} {residue.id[1]}: RMSD = {sup.rms:.3f} A")

# Zapis struktury
io = PDBIO()
io.set_structure(struktura)
io.save(args.output)

print(f"Zapisano: {args.output}")
