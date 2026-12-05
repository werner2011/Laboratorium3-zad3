import argparse
from Bio.PDB import PDBParser, PDBIO, Superimposer

args_parser = argparse.ArgumentParser()
args_parser.add_argument("input") 
args_parser.add_argument("output")
args = args_parser.parse_args() 

parser = PDBParser(QUIET=True) 
struktura = parser.get_structure("RNA", args.input) 

szablony = {} 

for name in ["A", "C", "G", "U"]:
    szablon = parser.get_structure(name, f'szablony/{name}.pdb') 

for residue in struktura.get_residues():
    name = residue.get_resname() 
    