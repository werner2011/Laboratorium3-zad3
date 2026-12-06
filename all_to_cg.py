import argparse
from Bio.PDB import PDBParser, PDBIO, Select 
"""
Zaimportowanie trzech elementów: 
- PDBParser odczytywanie i interpretowanie plików PDB 
- PDBIO zapisywanie struktur przestrzennych 
- Select do selekcji elementów 
"""

#Klasa dziedzicząca z klasy Select z Biopythona 
class CGSelect(Select): 
    def accept_atom(self, atom):
        # self - odwolanie do instancji klasy CGSelect, atom reprezentuje aktualnie rozpatrywany atom struktury
        #nadpisanie metody accept_atom() 
        residue = atom.get_parent().get_resname() #pobranie nazwy rezty, do ktorej nalezy analizowany atom 
        name = atom.get_name() #nazwa atomu, np. P, N9
        #kryteria selekcji 
        if residue in ["A", "G"]: 
            return name in ["P", "C4'", "N9", "C2", "C6"]
        elif residue in ["C", "U", "CBV"]:
            return name in ["P", "C4'", "N1", "C2", "C4"]

        return False 

#Definicja argumentow programu
args_parser = argparse.ArgumentParser() 
args_parser.add_argument("input") 
args_parser.add_argument("output") 
args = args_parser.parse_args() 

parser = PDBParser() 
struktura = parser.get_structure("RNA", args.input) 

zapis = PDBIO() #zapis do pliku .pdb 
zapis.set_structure(struktura) #struktura do zapisu
zapis.save(args.output, CGSelect()) 

print(f"Zapisano: {args.output}")