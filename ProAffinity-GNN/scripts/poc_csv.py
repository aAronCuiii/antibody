#!/usr/bin/env python3
from __future__ import annotations

import re
import math
import json
import subprocess
from pathlib import Path
from typing import Dict, Tuple, List

import numpy as np
import pandas as pd
from tqdm import tqdm

# ========= paths (match your workspace layout) =========
ATLAS_TSV = Path("data/A6/ATLAS.tsv")  # the TSV you uploaded earlier
MAP_CSV   = Path("data/A6/out/a6_atlas_pdbqt_map.csv")  # your mapping output (178 exact etc.)
PDBQT_DIR = Path("data/A6/pdbqt")
OUT_DIR   = Path("data/A6/out/a6_atlas_predictions")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# ProAffinity-GNN inference entrypoint (repo says run from this folder) 
INFER_DIR = Path("/workspace/ProAffinity-GNN/ProAffinity-GNN_inference")
INFER_PY  = INFER_DIR / "ProAffinity-GNN_inference.py"

# Your RMSF IMGT files (the ones that caused the KeyError)
RMSF_PATH = Path("data/A6/rmsf_ca_by_residue.csv")



# ========= knobs =========
TCR_NAME = "A6"
INTERFACE_CUTOFF = 8.0          # Angstrom, hard interface threshold
SOFT_SIGMA = 4.0                # Angstrom, soft weighting scale
SOFT_TAU   = 0.5                # threshold for "soft-contact fraction"

FEATURES_CSV = OUT_DIR / "features_proaff_bindingRMSF.csv"
LOG_TXT      = OUT_DIR / "make_features_binding_rmsf.log"


# ========= misc helpers =========
def log(msg: str):
    print(msg)
    with LOG_TXT.open("a") as f:
        f.write(msg + "\n")

def s_clean(x) -> str:
    if x is None:
        return ""
    s = str(x).strip()
    return "" if s.lower() in ["nan", "none", ""] else s

def first_token(x) -> str:
    s = s_clean(x)
    if not s:
        return ""
    for sep in ["|", ",", ";", " "]:
        if sep in s:
            s = s.split(sep)[0].strip()
    return s

def to_float(x):
    try:
        return float(x)
    except Exception:
        return np.nan

# ===== label: prefer Kd(uM) then ΔG =====
R_KCAL = 0.0019872041
LN10   = math.log(10.0)

def pkd_from_kd_uM(kd_uM: float) -> float:
    # pKd = -log10(Kd[M]) = 6 - log10(Kd[uM])
    return 6.0 - math.log10(kd_uM)

def pkd_from_dG(dG_kcal: float, T: float = 298.15) -> float:
    # ΔG = RT ln Kd => log10(Kd)=ΔG/(RT ln10) => pKd = -log10(Kd)
    return -(dG_kcal) / (R_KCAL * T * LN10)

def make_pkd_label(row: pd.Series) -> float:
    kd = to_float(row.get("Kd_microM", np.nan))
    if not np.isnan(kd) and kd > 0:
        return pkd_from_kd_uM(kd)

    dg = to_float(row.get("DeltaG_kcal_per_mol", np.nan))
    if not np.isnan(dg):
        T = to_float(row.get("Temperature_K", 298.15))
        if np.isnan(T) or T <= 0:
            T = 298.15
        return pkd_from_dG(dg, T)

    return np.nan

def norm_pdbqt_path(p: str) -> str:
    p = str(p).strip()
    if not p:
        return ""
    pp = Path(p)
    if pp.exists():
        return str(pp)
    # if it's just a name, join it to PDBQT_DIR
    cand = PDBQT_DIR / pp.name
    return str(cand) if cand.exists() else str(cand)  # keep for debugging

# ========= RMSF loader (IMGT -> seq_idx = 1..N by sorted IMGT position) =========

def load_rmsf(path: Path, chain_type: str | None = None) -> pd.DataFrame:
    """
    Returns a dataframe with columns: seq_idx (1..N), rmsf.
    Supports:
      - seq_idx / res_index / i already present
      - IMGT_Num + IMGT_Ins (and/or imgt_pos)
      - ResSeq (+ ICode)  [your rmsf_ca_by_residue.csv]
    If chain_type is provided (e.g. 'A' for alpha, 'B' for beta), it will filter on Chain_Type.
    """
    df = pd.read_csv(path)

    # Optional filter by Chain_Type (alpha/beta in your file)
    if chain_type is not None and "Chain_Type" in df.columns:
        df = df[df["Chain_Type"].astype(str).str.upper() == str(chain_type).upper()].copy()

    # RMSF column
    rmsf_col = None
    for c in df.columns:
        cl = c.lower()
        if cl == "rmsf" or cl == "rmsf_ca_angstrom" or "rmsf" in cl:
            rmsf_col = c
            break
    if rmsf_col is None:
        raise KeyError(f"Missing RMSF column in {path}; cols={list(df.columns)}")

    lower = {c.lower(): c for c in df.columns}

    # Case 1: already sequence indexed
    for k in ["seq_idx", "res_index", "i"]:
        if k in lower:
            idx_col = lower[k]
            out = df[[idx_col, rmsf_col]].copy()
            out.columns = ["seq_idx", "rmsf"]
            out["seq_idx"] = out["seq_idx"].astype(int)
            out["rmsf"] = out["rmsf"].astype(float)
            out = out.sort_values("seq_idx").reset_index(drop=True)
            return out

    # Case 2: ResSeq (+ ICode)  (your rmsf_ca_by_residue.csv)
    if "resseq" in lower:
        res_col = lower["resseq"]
        icode_col = lower.get("icode", None)

        tmp = df[[res_col, rmsf_col] + ([icode_col] if icode_col else [])].copy()
        tmp[res_col] = pd.to_numeric(tmp[res_col], errors="coerce")

        if icode_col:
            tmp[icode_col] = tmp[icode_col].fillna("").astype(str)
            tmp = tmp.sort_values([res_col, icode_col], kind="mergesort").reset_index(drop=True)
        else:
            tmp = tmp.sort_values([res_col], kind="mergesort").reset_index(drop=True)

        tmp["seq_idx"] = np.arange(1, len(tmp) + 1, dtype=int)
        out = tmp[["seq_idx", rmsf_col]].copy()
        out.columns = ["seq_idx", "rmsf"]
        out["rmsf"] = out["rmsf"].astype(float)
        return out

    # Case 3: IMGT_Num + IMGT_Ins
    if "imgt_num" in lower and "imgt_ins" in lower:
        num_col = lower["imgt_num"]
        ins_col = lower["imgt_ins"]

        tmp = df[[num_col, ins_col, rmsf_col]].copy()
        tmp[num_col] = pd.to_numeric(tmp[num_col], errors="coerce")
        tmp[ins_col] = tmp[ins_col].fillna("").astype(str)

        tmp = tmp.sort_values([num_col, ins_col], kind="mergesort").reset_index(drop=True)
        tmp["seq_idx"] = np.arange(1, len(tmp) + 1, dtype=int)

        out = tmp[["seq_idx", rmsf_col]].copy()
        out.columns = ["seq_idx", "rmsf"]
        out["rmsf"] = out["rmsf"].astype(float)
        return out

    # Case 4: imgt_pos like "105A"
    if "imgt_pos" in lower:
        pos_col = lower["imgt_pos"]
        tmp = df[[pos_col, rmsf_col]].copy()
        tmp[pos_col] = tmp[pos_col].astype(str)

        def pos_key(s):
            m = re.match(r"^(\d+)([A-Za-z]?)$", s.strip())
            if not m:
                return (10**9, "")
            return (int(m.group(1)), m.group(2) or "")

        tmp["_k"] = tmp[pos_col].apply(pos_key)
        tmp = tmp.sort_values("_k", kind="mergesort").reset_index(drop=True)
        tmp["seq_idx"] = np.arange(1, len(tmp) + 1, dtype=int)

        out = tmp[["seq_idx", rmsf_col]].copy()
        out.columns = ["seq_idx", "rmsf"]
        out["rmsf"] = out["rmsf"].astype(float)
        return out

    raise KeyError(
        f"RMSF file {path} not understood; cols={list(df.columns)}. "
        f"Expected one of: seq_idx/res_index/i OR ResSeq(+ICode) OR IMGT_Num+IMGT_Ins OR imgt_pos."
    )



# ========= PDBQT parsing (CA-only) =========
PDBQT_ATOM_RE = re.compile(
    r"^ATOM\s+(?P<atomid>\d+)\s+(?P<atomname>.{4})\s+(?P<resname>.{3})\s(?P<chain>.)(?P<resid>-?\d+)\s+"
    r"(?P<x>-?\d+\.\d+)\s+(?P<y>-?\d+\.\d+)\s+(?P<z>-?\d+\.\d+)"
)

AA3_TO_AA1 = {
    "ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H","ILE":"I",
    "LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q","ARG":"R","SER":"S",
    "THR":"T","VAL":"V","TRP":"W","TYR":"Y"
}

AA3_TO_AA1 = {
    "ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H","ILE":"I",
    "LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q","ARG":"R","SER":"S",
    "THR":"T","VAL":"V","TRP":"W","TYR":"Y"
}

def parse_pdbqt_ca(pdbqt_path: str) -> pd.DataFrame:
    """
    Robust CA parser for PDBQT/PDB fixed-width format.
    Handles ATOM/HETATM, variable spacing, negative resids, etc.
    """
    rows = []
    with open(pdbqt_path, "r", errors="ignore") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue

            # Fixed-width fields (PDB format)
            # atom name: cols 13-16 (1-indexed), i.e. [12:16] 0-indexed
            atomname = line[12:16].strip()
            if atomname != "CA":
                continue

            resname = line[17:20].strip()
            chain   = line[21:22].strip()
            resid_s = line[22:26].strip()

            # coords: [30:38], [38:46], [46:54]
            xs = line[30:38].strip()
            ys = line[38:46].strip()
            zs = line[46:54].strip()

            if not (chain and resid_s and xs and ys and zs):
                continue

            try:
                resid = int(resid_s)
                x = float(xs); y = float(ys); z = float(zs)
            except Exception:
                continue

            rows.append({
                "chain": chain,
                "resid": resid,
                "resname": resname,
                "x": x, "y": y, "z": z
            })

    if not rows:
        # helpful debug: show first few ATOM/HETATM lines
        head = []
        with open(pdbqt_path, "r", errors="ignore") as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")):
                    head.append(line.rstrip("\n"))
                if len(head) >= 5:
                    break
        raise RuntimeError(f"No CA parsed from {pdbqt_path}. Example ATOM/HETATM lines:\n" + "\n".join(head))

    df = pd.DataFrame(rows).drop_duplicates(subset=["chain","resid"], keep="first")
    return df

def chain_sequences_from_ca(df_ca: pd.DataFrame) -> Dict[str, str]:
    seqs = {}
    for ch, sub in df_ca.groupby("chain"):
        sub = sub.sort_values("resid")
        seqs[ch] = "".join(AA3_TO_AA1.get(r, "X") for r in sub["resname"].tolist())
    return seqs

def infer_chain_groups_for_A6(chain_seqs: Dict[str, str], pepseq: str) -> Tuple[str, str, Dict[str,str]]:
    """
    Heuristic: detect A6 alpha/beta chains by CDR3 motifs from your A6 sequence context.
    Partner = remaining chains (pMHC + peptide). Needed for ProAffinity -c AB,C. :contentReference[oaicite:3]{index=3}
    """
    cdr3a = "CAVTTDSWGKLQF"
    cdr3b = "CASRPGLAGGRPEQYF"
    pepseq = (pepseq or "").strip()

    pep_chain = None
    if pepseq:
        for c, s in chain_seqs.items():
            if s == pepseq or pepseq in s:
                pep_chain = c
                break
    if pep_chain is None:
        cand = [(c, len(s)) for c, s in chain_seqs.items() if 8 <= len(s) <= 25]
        if cand:
            pep_chain = sorted(cand, key=lambda x: x[1])[0][0]

    a_chain = None
    b_chain = None
    for c, s in chain_seqs.items():
        if cdr3a in s: a_chain = c
        if cdr3b in s: b_chain = c

    tcr_chains = [c for c in [a_chain, b_chain] if c]
    if not tcr_chains:
        by_len = sorted(chain_seqs.items(), key=lambda kv: len(kv[1]), reverse=True)
        tcr_chains = [kv[0] for kv in by_len[:2]]
        a_chain = tcr_chains[0]
        b_chain = tcr_chains[1] if len(tcr_chains) > 1 else ""

    partner_chains = [c for c in chain_seqs.keys() if c not in tcr_chains]
    ordered_partner = []
    if pep_chain and pep_chain in partner_chains:
        ordered_partner.append(pep_chain)
    for c in partner_chains:
        if c not in ordered_partner:
            ordered_partner.append(c)

    meta = {
        "pep_chain": pep_chain or "",
        "alpha_chain": a_chain or "",
        "beta_chain": b_chain or "",
        "chains_present": "".join(sorted(chain_seqs.keys()))
    }
    return "".join(tcr_chains), "".join(ordered_partner), meta


# ========= binding-position distances/weights =========
def min_dist_to_partner(chain_xyz: np.ndarray, partner_xyz: np.ndarray) -> np.ndarray:
    # chain_xyz: (N,3), partner_xyz: (M,3)
    d2 = ((chain_xyz[:, None, :] - partner_xyz[None, :, :])**2).sum(-1)
    return np.sqrt(d2.min(axis=1))

def hard_weights(dmin: np.ndarray, cutoff: float) -> np.ndarray:
    return (dmin < cutoff).astype(np.float32)

def soft_weights(dmin: np.ndarray, sigma: float) -> np.ndarray:
    return np.exp(-(dmin**2) / (2.0 * sigma**2)).astype(np.float32)

def wstats(rmsf: np.ndarray, w: np.ndarray, hard_like: bool, tau: float) -> Dict[str, float]:
    eps = 1e-8
    wsum = float(w.sum() + eps)
    wmean = float((w * rmsf).sum() / wsum)
    if hard_like:
        mask = (w > 0)
    else:
        mask = (w > tau)
    wmax = float(rmsf[mask].max()) if mask.any() else float("nan")
    frac = float(mask.mean()) if rmsf.size > 0 else float("nan")
    return {"w_sum": wsum, "w_mean": wmean, "w_max": wmax, "contact_frac": frac}

def rmsf_map_by_seqorder(df_ca: pd.DataFrame, chain: str, rmsf_df: pd.DataFrame) -> Dict[int, float]:
    """
    Map PDB residue IDs -> RMSF using *sequence order* (sorted resid).
    This is a PoC mapping (no explicit IMGT↔residue alignment).
    """
    sub = df_ca[df_ca["chain"] == chain].sort_values("resid")
    resids = sub["resid"].tolist()
    L = int(rmsf_df["seq_idx"].max())
    out = {}
    for k, resid in enumerate(resids):
        seq_idx = k + 1
        if seq_idx <= L:
            v = float(rmsf_df.loc[rmsf_df["seq_idx"] == seq_idx, "rmsf"].values[0])
            out[resid] = v
    return out


# ========= ProAffinity inference =========
def run_proaffinity(pdbqt_path: str, c_arg: str) -> Tuple[float, str]:
    cmd = ["python", str(INFER_PY), "-f", str(Path(pdbqt_path).resolve()), "-c", c_arg]
    out = subprocess.check_output(cmd, text=True, stderr=subprocess.STDOUT, cwd=str(INFER_DIR))
    m = re.search(r"pKa:\s*([0-9.]+)", out)
    if not m:
        raise RuntimeError(f"Could not parse pKa:\n{out[:2000]}")
    return float(m.group(1)), out


def main():
    LOG_TXT.write_text("")

    if not ATLAS_TSV.exists():
        raise FileNotFoundError(ATLAS_TSV)
    if not MAP_CSV.exists():
        raise FileNotFoundError(MAP_CSV)
    if not INFER_PY.exists():
        raise FileNotFoundError(INFER_PY)
    if not RMSF_PATH.exists():
        raise FileNotFoundError(f"Missing RMSF file: {RMSF_PATH}")

    atlas = pd.read_csv(ATLAS_TSV, sep="\t")
    atlas = atlas[atlas["TCRname"].astype(str).str.upper() == TCR_NAME].reset_index(drop=True)
    
    # ensure atlas has a stable row id
    if "row_id" not in atlas.columns:
        atlas = atlas.reset_index().rename(columns={"index": "row_id"})
    
    map_df = pd.read_csv(MAP_CSV)
    
    # ensure mapping has row_id too
    if "row_id" not in map_df.columns:
        # assume mapping rows correspond to atlas rows (only if you built it that way)
        map_df = map_df.reset_index().rename(columns={"index": "row_id"})
    
    # merge
    df = atlas.merge(
        map_df[["row_id", "selected_pdbqt_path", "match_type", "selected_pdbqt_stem"]].drop_duplicates("row_id"),
        on="row_id",
        how="inner",
    )
    
    df["pKd_label"] = df.apply(make_pkd_label, axis=1)
    
    usable = df[
        df["pKd_label"].notna() &
        df["selected_pdbqt_path"].astype(str).str.len().gt(0)
    ].copy().reset_index(drop=True)

    

    log(f"[usable] rows={len(usable)} match_type_counts=\n{usable['match_type'].value_counts() if 'match_type' in usable.columns else '(no match_type)'}")

    # load RMSF (IMGT -> seq_idx)
    rmsf_a = load_rmsf(RMSF_PATH, chain_type="A")  # alpha
    rmsf_b = load_rmsf(RMSF_PATH, chain_type="B")  # beta
    log(f"[rmsf] alpha_len={len(rmsf_a)} beta_len={len(rmsf_b)}")

    # cache ProAffinity per unique pdbqt
    uniq_paths = sorted(usable["selected_pdbqt_path"].unique().tolist())
    log(f"[structures] unique_pdbqt={len(uniq_paths)}")

    struct_cache = {}  # pdbqt_path -> dict(pKa, c_arg, meta, df_ca, rmsf_maps, partner_xyz)
    for pdbqt_path in tqdm(uniq_paths, desc="cache structures"):
        try:
            df_ca = parse_pdbqt_ca(pdbqt_path)
            chain_seqs = chain_sequences_from_ca(df_ca)
            pepseq = s_clean(usable.loc[usable["selected_pdbqt_path"] == pdbqt_path, "PEPseq"].astype(str).iloc[0]) if "PEPseq" in usable.columns else ""
            tcr_group, partner_group, meta = infer_chain_groups_for_A6(chain_seqs, pepseq)
            c_arg = f"{tcr_group},{partner_group}"

            pka, raw = run_proaffinity(pdbqt_path, c_arg)

            # precompute partner CA coords
            partner_chains = list(partner_group)
            partner_ca = df_ca[df_ca["chain"].isin(partner_chains)]
            partner_xyz = partner_ca[["x","y","z"]].to_numpy(np.float32)

            # RMSF maps residueID -> rmsf (seq-order PoC)
            a_chain = meta["alpha_chain"]
            b_chain = meta["beta_chain"]
            a_map = rmsf_map_by_seqorder(df_ca, a_chain, rmsf_a) if a_chain else {}
            b_map = rmsf_map_by_seqorder(df_ca, b_chain, rmsf_b) if b_chain else {}

            struct_cache[pdbqt_path] = {
                "pKa_pred": pka,
                "c_arg": c_arg,
                "meta": meta,
                "df_ca": df_ca,
                "partner_xyz": partner_xyz,
                "a_map": a_map,
                "b_map": b_map,
            }

        except Exception as e:
            log(f"[fail-cache] {Path(pdbqt_path).name} err={e}")

    # build row-level features
    out_rows = []
    for _, r in tqdm(usable.iterrows(), total=len(usable), desc="row features"):
        pdbqt_path = r["selected_pdbqt_path"]
        if pdbqt_path not in struct_cache:
            continue

        C = struct_cache[pdbqt_path]
        df_ca = C["df_ca"]
        partner_xyz = C["partner_xyz"]
        meta = C["meta"]
        a_chain = meta["alpha_chain"]
        b_chain = meta["beta_chain"]

        def chain_features(chain: str, rmap: Dict[int,float], prefix: str) -> Dict[str, float]:
            if not chain:
                return {
                    f"{prefix}_n": 0,
                    f"{prefix}_hard_mean": np.nan,
                    f"{prefix}_hard_max": np.nan,
                    f"{prefix}_hard_frac": np.nan,
                    f"{prefix}_soft_mean": np.nan,
                    f"{prefix}_soft_max": np.nan,
                    f"{prefix}_soft_frac": np.nan,
                }

            sub = df_ca[df_ca["chain"] == chain].sort_values("resid")
            resids = sub["resid"].astype(int).to_numpy()
            xyz = sub[["x","y","z"]].to_numpy(np.float32)

            # residue-level rmsf aligned to sorted resids (drop missing)
            rmsf_list = []
            xyz_list = []
            for resid, x in zip(resids, xyz):
                if resid in rmap:
                    rmsf_list.append(rmap[resid])
                    xyz_list.append(x)
            if len(rmsf_list) == 0:
                return {
                    f"{prefix}_n": 0,
                    f"{prefix}_hard_mean": np.nan,
                    f"{prefix}_hard_max": np.nan,
                    f"{prefix}_hard_frac": np.nan,
                    f"{prefix}_soft_mean": np.nan,
                    f"{prefix}_soft_max": np.nan,
                    f"{prefix}_soft_frac": np.nan,
                }

            rmsf = np.asarray(rmsf_list, dtype=np.float32)
            xyz2 = np.asarray(xyz_list, dtype=np.float32)

            dmin = min_dist_to_partner(xyz2, partner_xyz)  # binding-position signal from structure
            wh = hard_weights(dmin, INTERFACE_CUTOFF)
            ws = soft_weights(dmin, SOFT_SIGMA)

            sh = wstats(rmsf, wh, hard_like=True, tau=SOFT_TAU)
            ss = wstats(rmsf, ws, hard_like=False, tau=SOFT_TAU)

            return {
                f"{prefix}_n": int(rmsf.size),
                f"{prefix}_hard_mean": sh["w_mean"],
                f"{prefix}_hard_max": sh["w_max"],
                f"{prefix}_hard_frac": sh["contact_frac"],
                f"{prefix}_soft_mean": ss["w_mean"],
                f"{prefix}_soft_max": ss["w_max"],
                f"{prefix}_soft_frac": ss["contact_frac"],
                f"{prefix}_soft_wsum": ss["w_sum"],
            }

        fa = chain_features(a_chain, C["a_map"], "alpha")
        fb = chain_features(b_chain, C["b_map"], "beta")

        out_rows.append({
            # identifiers
            "row_id": int(r["row_id"]) if "row_id" in r else int(_),
            "pdbqt_path": pdbqt_path,
            "selected_pdbqt_stem": r.get("selected_pdbqt_stem", ""),
            "match_type": r.get("match_type", ""),
            "template_PDB": first_token(r.get("template_PDB","")),
            "true_PDB": first_token(r.get("true_PDB","")),
            "PEPseq": s_clean(r.get("PEPseq","")),
            # label & baseline prediction
            "pKd_label": float(r["pKd_label"]),
            "pKa_pred": float(C["pKa_pred"]),
            "c_arg": C["c_arg"],
            "chains_present": meta.get("chains_present",""),
            "pep_chain": meta.get("pep_chain",""),
            "alpha_chain": a_chain,
            "beta_chain": b_chain,
            # binding-position RMSF features
            **fa,
            **fb,
            # combined (helpful)
            "bind_hard_mean_ab": np.nanmean([fa["alpha_hard_mean"], fb["beta_hard_mean"]]),
            "bind_soft_mean_ab": np.nanmean([fa["alpha_soft_mean"], fb["beta_soft_mean"]]),
        })

    feat_df = pd.DataFrame(out_rows)
    feat_df.to_csv(FEATURES_CSV, index=False)
    log(f"[write] {FEATURES_CSV} rows={len(feat_df)} unique_struct={feat_df['pdbqt_path'].nunique() if len(feat_df)>0 else 0}")
    if len(feat_df) > 1:
        log(f"[sanity] corr(pKa_pred,pKd_label)={feat_df['pKa_pred'].corr(feat_df['pKd_label'])}")

if __name__ == "__main__":
    main()
