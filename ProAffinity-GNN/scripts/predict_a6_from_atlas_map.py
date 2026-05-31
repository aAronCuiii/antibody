import re
import subprocess
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
from tqdm import tqdm

# -----------------------------
# Config
# -----------------------------
MAP_CSV   = Path("data/A6/out/a6_atlas_pdbqt_map.csv")
OUT_DIR   = Path("data/A6/out/a6_atlas_predictions")
OUT_DIR.mkdir(parents=True, exist_ok=True)

OUT_ROWS  = OUT_DIR / "a6_predictions_rows.csv"
OUT_UNIQ  = OUT_DIR / "a6_predictions_unique_structures.csv"
LOG_PATH  = OUT_DIR / "run.log"

INFER_DIR = Path("/workspace/ProAffinity-GNN/ProAffinity-GNN_inference")
INFER_PY  = INFER_DIR / "ProAffinity-GNN_inference.py"

# -----------------------------
# PDBQT → chain sequences
# -----------------------------
AA3_TO_AA1 = {
    "ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H","ILE":"I",
    "LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q","ARG":"R","SER":"S",
    "THR":"T","VAL":"V","TRP":"W","TYR":"Y"
}

def chain_sequences_from_pdbqt(pdbqt_path: Path):
    seen = set()
    chain_seq = defaultdict(list)
    with open(pdbqt_path, "r") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            chain = line[21].strip()
            resn3 = line[17:20].strip().upper()
            resseq = line[22:26].strip()
            icode  = line[26].strip()
            key = (chain, resseq, icode)
            if key in seen:
                continue
            seen.add(key)
            chain_seq[chain].append(AA3_TO_AA1.get(resn3, "X"))
    return {c: "".join(s) for c, s in chain_seq.items()}

def infer_chain_groups(chain_seqs: dict, pepseq: str):
    """
    ProAffinity expects: -c "GROUP1,GROUP2" where each group is concatenated chain IDs.
    We set GROUP1=TCR (alpha+beta), GROUP2=pMHC (MHC+peptide).
    """
    cdr3a = "CAVTTDSWGKLQF"
    cdr3b = "CASRPGLAGGRPEQYF"
    pepseq = (pepseq or "").strip()

    # peptide chain by exact/substring; fallback shortest (8-25)
    pep_chain = None
    if pepseq:
        for c, s in chain_seqs.items():
            if s == pepseq or pepseq in s:
                pep_chain = c
                break
    if pep_chain is None:
        candidates = [(c, len(s)) for c, s in chain_seqs.items() if 8 <= len(s) <= 25]
        if candidates:
            pep_chain = sorted(candidates, key=lambda x: x[1])[0][0]

    a_chain = None
    b_chain = None
    for c, s in chain_seqs.items():
        if cdr3a in s: a_chain = c
        if cdr3b in s: b_chain = c

    tcr_chains = [c for c in [a_chain, b_chain] if c]

    # fallback: two longest chains
    if len(tcr_chains) == 0:
        by_len = sorted(chain_seqs.items(), key=lambda kv: len(kv[1]), reverse=True)
        tcr_chains = [kv[0] for kv in by_len[:2]]

    partner_chains = [c for c in chain_seqs.keys() if c not in tcr_chains]
    ordered_partner = []
    if pep_chain and pep_chain in partner_chains:
        ordered_partner.append(pep_chain)
    for c in partner_chains:
        if c not in ordered_partner:
            ordered_partner.append(c)

    tcr_group = "".join(tcr_chains)
    partner_group = "".join(ordered_partner)

    meta = {
        "pep_chain": pep_chain or "",
        "tcr_alpha_chain": a_chain or "",
        "tcr_beta_chain": b_chain or "",
        "tcr_group": tcr_group,
        "partner_group": partner_group,
    }
    return tcr_group, partner_group, meta

# -----------------------------
# ProAffinity inference
# -----------------------------
def run_proaffinity(pdbqt_path: Path, c_arg: str):
    cmd = ["python", str(INFER_PY), "-f", str(pdbqt_path.resolve()), "-c", c_arg]
    out = subprocess.check_output(cmd, text=True, stderr=subprocess.STDOUT, cwd=str(INFER_DIR))

    m = re.search(r"pKa:\s*([0-9.]+)", out)
    if not m:
        raise RuntimeError(f"Could not parse pKa from output:\n{out}")
    pka = float(m.group(1))

    dev = ""
    m2 = re.search(r"USING DEVICE:\s*(.+)", out)
    if m2:
        dev = m2.group(1).strip()

    return pka, dev, out

# -----------------------------
# Main
# -----------------------------
df = pd.read_csv(MAP_CSV)

# keep only matched rows
df = df[df["selected_pdbqt_path"].astype(str).str.len() > 0].copy()
df["selected_pdbqt_path"] = df["selected_pdbqt_path"].astype(str).str.replace("affinity/ATLAS", "data/A6")

unique_paths = sorted(df["selected_pdbqt_path"].unique().tolist())

with LOG_PATH.open("w") as logf:
    logf.write(f"[start] rows_matched={len(df)} unique_structures={len(unique_paths)}\n")
    logf.write(f"INFER={INFER_PY}\n\n")

uniq_preds = {}  # path -> dict

for p in tqdm(unique_paths, desc="Inference per unique PDBQT"):
    pdbqt_path = Path(p)
    try:
        chain_seqs = chain_sequences_from_pdbqt(pdbqt_path)
        if len(chain_seqs) < 2:
            raise RuntimeError(f"Too few chains parsed: {list(chain_seqs.keys())}")

        # use pepseq from any row that maps to this structure
        pepseq = df.loc[df["selected_pdbqt_path"] == p, "PEPseq"].astype(str).iloc[0]
        tcr_group, partner_group, meta = infer_chain_groups(chain_seqs, pepseq)
        if not tcr_group or not partner_group:
            raise RuntimeError(f"Bad grouping: tcr='{tcr_group}' partner='{partner_group}' chains={list(chain_seqs.keys())}")

        c_arg = f"{tcr_group},{partner_group}"
        pka, dev, _raw = run_proaffinity(pdbqt_path, c_arg)

        uniq_preds[p] = {
            "pKa_pred": pka,
            "device": dev,
            "c_arg": c_arg,
            "chains_present": "".join(list(chain_seqs.keys())),
            **meta
        }

        with LOG_PATH.open("a") as logf:
            logf.write(f"[ok] {pdbqt_path.name} pKa={pka:.3f} device={dev} -c {c_arg}\n")

    except Exception as e:
        with LOG_PATH.open("a") as logf:
            logf.write(f"[fail] {pdbqt_path.name} err={e}\n")
        continue

# merge per-row
pred_cols = ["pKa_pred","device","c_arg","chains_present","pep_chain","tcr_alpha_chain","tcr_beta_chain","tcr_group","partner_group"]
for c in pred_cols:
    df[c] = ""

for i, r in df.iterrows():
    p = r["selected_pdbqt_path"]
    if p in uniq_preds:
        for c in pred_cols:
            df.at[i, c] = uniq_preds[p].get(c, "")

# write outputs
df.to_csv(OUT_ROWS, index=False)

uniq_df = pd.DataFrame([
    {"pdbqt_path": p, **v} for p, v in uniq_preds.items()
])
uniq_df.to_csv(OUT_UNIQ, index=False)

print("Wrote:", OUT_ROWS, "rows =", len(df))
print("Wrote:", OUT_UNIQ, "unique =", len(uniq_df))
print("Log:", LOG_PATH)
