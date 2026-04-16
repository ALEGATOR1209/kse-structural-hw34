from rdkit import Chem
from rdkit.Chem import AllChem

# From SMILES
mol = Chem.MolFromSmiles("COC(=O)/C=C/C(=O)O")
mol = Chem.AddHs(mol)
AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())   # generate 3D coords
AllChem.MMFFOptimizeMolecule(mol)                # optional: energy minimise

Chem.MolToPDBFile(mol, "monomethyl_fumarate.pdb")
print("PDB file 'monomethyl_fumarate.pdb' created successfully.")
