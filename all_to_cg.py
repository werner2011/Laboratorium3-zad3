import argparse
from Bio.PDB import PDBParser, PDBIO, Select 

class CGSelect(Select): 
    def accept_atom(self, atom):
        residue = atom.get_parent().get_resname() 
        name = atom.get_name() 

        if residue in ["A", "G"]: 
            return name in ["P", "C4'", "N9", "C2", "C6"]
        elif residue in ["C", "U", "CBV"]:
            return name in ["P", "C4'", "N1", "C2", "C4"]

        return False 

args_parser = argparse.ArgumentParser() 
args_parser.add_argument("input") 
args_parser.add_argument("output") 
args = args_parser.parse_args() 
parser = PDBParser(QUIET=True) 
struktura = parser.get_structure("RNA", args.input) 

io = PDBIO()
io.set_structure(struktura)
io.save(args.output, CGSelect()) 

print(f"Saved: {args.output}")