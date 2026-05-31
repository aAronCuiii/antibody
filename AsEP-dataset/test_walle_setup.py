import os
os.environ['PYTORCH_JIT'] = '0'

from pathlib import Path
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, Select, Polypeptide

mmcif_path = Path('af3_outputs/seed1/csv_01_aatcggtgtgcatcta_e38_b/fold_csv_01_aatcggtgtgcatcta_e38_b_model_0.cif')

# Parse original mmCIF
print("="*80)
print("CHECKING ORIGINAL MMCIF")
print("="*80)
parser = MMCIFParser(QUIET=True)
structure = parser.get_structure('complex', str(mmcif_path))

for model in structure:
    for chain in model:
        if chain.id in ['A', 'B']:
            residues = [r for r in chain if r.id[0] == ' '][:5]
            print(f"\nChain {chain.id} - First 5 residues:")
            for res in residues:
                resname = res.resname
                try:
                    one_letter = Polypeptide.three_to_one(resname)
                except:
                    one_letter = 'X'
                print(f"  {res.id} → {resname} → {one_letter}")

# Try converting to PDB
print("\n" + "="*80)
print("AFTER CONVERSION TO PDB")
print("="*80)

class ChainSelect(Select):
    def __init__(self, chain_ids):
        self.chain_ids = chain_ids
    def accept_chain(self, chain):
        return chain.id in self.chain_ids

io = PDBIO()
io.set_structure(structure)
io.save('test_debug.pdb', ChainSelect(['A', 'B']))

# Parse the PDB
pdb_structure = PDBParser(QUIET=True).get_structure('test', 'test_debug.pdb')

for model in pdb_structure:
    for chain in model:
        residues = [r for r in chain if r.id[0] == ' '][:5]
        print(f"\nChain {chain.id} - First 5 residues:")
        for res in residues:
            resname = res.resname
            try:
                one_letter = Polypeptide.three_to_one(resname)
            except:
                one_letter = 'X'
            print(f"  {res.id} → {resname} → {one_letter}")
            
# Check residue types
print("\n" + "="*80)
print("ALL RESIDUE TYPES IN STRUCTURE")
print("="*80)
all_resnames = set()
for model in structure:
    for chain in model:
        if chain.id in ['A', 'B']:
            for res in chain:
                all_resnames.add(res.resname)

print(f"Found {len(all_resnames)} unique residue types:")
for resname in sorted(all_resnames):
    print(f"  {resname}")


