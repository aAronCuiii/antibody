# scripts/make_a6_examples_from_atlas.py
import math
import pandas as pd
import numpy as np
from pathlib import Path

ATLAS = Path("data/A6/ATLAS.tsv")
OUT   = Path("data/A6/out/a6_examples.csv")

R_KCAL = 0.0019872041  # kcal/mol/K
LN10   = math.log(10.0)

def to_float(x):
    try:
        return float(x)
    except:
        return np.nan

def pick_first_pdb(x):
    if x is None or str(x).strip().lower() in ["nan", "", "none"]:
        return np.nan
    s = str(x).strip()
    for sep in ["|", ",", ";", " "]:
        if sep in s:
            s = s.split(sep)[0].strip()
    return s

df = pd.read_csv(ATLAS, sep="\t")

# Normalize column names we rely on
rename_map = {}
if "MHCname" in df.columns and "MHC" not in df.columns:
    rename_map["MHCname"] = "MHC"
df = df.rename(columns=rename_map)

# Filter to A6
df = df[df["TCRname"].astype(str).str.upper() == "A6"].copy()

# Numeric labels
if "Kd_microM" in df.columns:
    df["Kd_uM"] = df["Kd_microM"].apply(to_float)
else:
    df["Kd_uM"] = np.nan

df["DeltaG"] = df["DeltaG_kcal_per_mol"].apply(to_float) if "DeltaG_kcal_per_mol" in df.columns else np.nan
df["TempK"]  = df["Temperature_K"].apply(to_float) if "Temperature_K" in df.columns else np.nan
df["TempK"]  = df["TempK"].fillna(298.15)

# Choose structure id
for col in ["true_PDB", "template_PDB"]:
    if col in df.columns:
        df[col] = df[col].apply(pick_first_pdb)
    else:
        df[col] = np.nan

df["structure_id"] = np.where(df["true_PDB"].notna(), df["true_PDB"], df["template_PDB"])

# Convert to ProAffinity-friendly target:
# Prefer Kd if available: pKd = 6 - log10(Kd_uM)
# Else use DeltaG: pKd = -DeltaG / (R T ln10)
def to_pkd(row):
    kd = row["Kd_uM"]
    if not np.isnan(kd) and kd > 0:
        return 6.0 - math.log10(kd)
    dg = row["DeltaG"]
    if not np.isnan(dg):
        return -(dg) / (R_KCAL * row["TempK"] * LN10)
    return np.nan

df["pKd_label"] = df.apply(to_pkd, axis=1)

# Keep only rows with structure + label
df = df[df["structure_id"].notna() & df["pKd_label"].notna()].copy()

# Keep only columns that exist (avoids KeyErrors)
wanted = [
    "structure_id","true_PDB","template_PDB",
    "PEPseq","PEP_mut",
    "MHC","MHCname_PDB","MHC_mut","MHC_mut_chain",
    "TCR_mut","TCR_mut_chain",
    "pKd_label","Kd_uM","DeltaG","TempK",
    "PMID","TCR_PDB_chain"
]
keep = [c for c in wanted if c in df.columns]

OUT.parent.mkdir(parents=True, exist_ok=True)
df[keep].reset_index(drop=True).to_csv(OUT, index=False)

print("Wrote", OUT, "rows =", len(df))
print("Columns:", keep)
