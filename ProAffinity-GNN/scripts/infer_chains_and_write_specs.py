import re
import pandas as pd
from pathlib import Path

EXAMPLES = Path("data/A6/out/a6_examples.csv")
PDBQT_DIR = Path("data/A6/pdbqt")
OUT_DIR = Path("data/A6/out/chains")
OUT_DIR.mkdir(parents=True, exist_ok=True)

AA3_TO_AA1 = {
    "ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H","ILE":"I",
    "LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q","ARG":"R","SER":"S",
    "THR":"T","VAL":"V","TRP":"W","TYR":"Y"
}

def seqs_from_pdbqt(pdbqt_path: Path):
    # Build per-chain sequence by unique residue (chain, resseq, icode)
    seen = set()
    chain_res = {}
    with open(pdbqt_path, "r") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            chain = line[21].strip()
            resn3 = line[17:20].strip().upper()
            resseq = line[22:26].strip()
            icode = line[26].strip()
            key = (chain, resseq, icode)
            if key in seen:
                continue
            seen.add(key)
            aa1 = AA3_TO_AA1.get(resn3, "X")
            chain_res.setdefault(chain, []).append(aa1)
    return {c: "".join(seq) for c, seq in chain_res.items()}

def find_chain_exact(chain_seqs, target):
    for c, s in chain_seqs.items():
        if s == target:
            return c
    return None

def find_chain_contains(chain_seqs, motif):
    for c, s in chain_seqs.items():
        if motif in s:
            return c
    return None

df = pd.read_csv(EXAMPLES)

cdr3a = "CAVTTDSWGKLQF"
cdr3b = "CASRPGLAGGRPEQYF"

rows = []
for i, r in df.iterrows():
    sid = str(r["structure_id"])
    pep = str(r["PEPseq"]).strip()

    pdbqt = PDBQT_DIR / f"{sid}.pdbqt"
    if not pdbqt.exists():
        # allow lowercase filenames
        pdbqt = PDBQT_DIR / f"{sid.lower()}.pdbqt"
    if not pdbqt.exists():
        print(f"[missing pdbqt] {sid}")
        continue

    chain_seqs = seqs_from_pdbqt(pdbqt)

    pep_chain = find_chain_exact(chain_seqs, pep) or find_chain_contains(chain_seqs, pep)
    a_chain = find_chain_contains(chain_seqs, cdr3a)
    b_chain = find_chain_contains(chain_seqs, cdr3b)

    tcr_chains = [c for c in [a_chain, b_chain] if c is not None]
    pmhc_chains = [c for c in chain_seqs.keys() if c not in tcr_chains]

    # Preferred chain list to pass to -c: include all chains in the complex (ordered)
    # If you want to exclude non-interface stuff, you can later refine, but start inclusive.
    all_chains = []
    if a_chain: all_chains.append(a_chain)
    if b_chain and b_chain not in all_chains: all_chains.append(b_chain)
    # ensure peptide comes early (optional)
    if pep_chain and pep_chain not in all_chains: all_chains.append(pep_chain)
    for c in chain_seqs.keys():
        if c not in all_chains:
            all_chains.append(c)

    spec = {
        "structure_id": sid,
        "pdbqt_path": str(pdbqt),
        "chains_all": all_chains,
        "chain_seqs": {k: v for k, v in chain_seqs.items()},
        "pepseq": pep,
        "pep_chain": pep_chain,
        "tcr_alpha_chain": a_chain,
        "tcr_beta_chain": b_chain
    }
    out = OUT_DIR / f"{sid}.json"
    out.write_text(__import__("json").dumps(spec, indent=2))
    rows.append((sid, ",".join(all_chains), pep_chain, a_chain, b_chain))

print("Wrote chain specs:", len(rows))
