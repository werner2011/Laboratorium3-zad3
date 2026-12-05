from pathlib import Path 
from Bio.PDB import PDBParser, PDBIO 
parser = PDBParser(QUIET=True) 
struktura = parser.get_structure("RNA", "430D.pdb") 

chain = struktura[0]["A"] 
templates = {
    "A":9, 
    "C": 6, 
    "G":2, 
    "U":4
}

for name, number in templates.items():
    residue = chain[number]
    io=PDBIO()
    io.set_structure(residue)
    io.save(f"szablony/{name}.pdb")

    print(f"Zapisano") 
    