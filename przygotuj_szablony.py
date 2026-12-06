from pathlib import Path 
from Bio.PDB import PDBParser, PDBIO 
parser = PDBParser() 
struktura = parser.get_structure("RNA", "430D.pdb") #wczytanie struktury pełnoziarnistej 
model = struktura[0]
chain = model["A"] 

folder = Path("szablony")
folder.mkdir(exist_ok=True) 

#slownik, przechowuje pary klucz-wartość 
#klucz - nazwa nukleotydu 
#wartość - numer reszty w łańcuchu 430D 
szablony_dict = {
    "A":9, 
    "C": 6, 
    "G":2, 
    "U":4
}

io=PDBIO()

for name, number in szablony_dict.items():#iterowanie po slowniku 
    residue = chain[number] #pobranie reszty z lancucha 
    io.set_structure(residue) #wskazanie reszty do zapisu 
    io.save(f"szablony/{name}.pdb")# zapis szablonu do pliku 
    print(f"Zapisano: szablony/{name}.pdb") 
    