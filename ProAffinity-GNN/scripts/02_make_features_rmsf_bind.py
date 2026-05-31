#!/usr/bin/env python3
from __future__ import annotations

import re
import math
from pathlib import Path
from typing import Dict, Tuple
import numpy as np
import pandas as pd
from tqdm import tqdm

MAP_CSV     = Path("data/A6/out/a6_atlas_pdbqt_map.csv")
RMSF_CSV    = Path("data/A6/rmsf_ca_by_residue.csv")
OUT_CSV     = Path("data/A6/out/features_rmsf_bind.csv")
OUT_CSV.parent.mkdir(parents=True, exist_ok=True)

# geometry params
SOFT_SIGMA = 4.0
HARD_CUTOFF = 8.0
EPS = 1e-8

R_KCAL = 0.0019872041
LN10   = math.log(10.0)

def pkd_from_kd_uM(kd_uM: float) -> float:
    return 6.0 - math.log10(kd_uM)

def pkd_from_dG(dG_kcal: float, T: float = 298.15) -> float:
    return -(dG_kcal) / (R_KCAL * T * LN10)

def to_float(x):
    try:
        return float(x)
    except Exception:
        return np.nan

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

def parse_pdbqt_ca(p: Path) -> pd.DataFrame:
    rows = []
    with p.open("r", errors="ignore") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            atomname = line[12:16].strip()
            if atomname != "CA":
                continue
            chain = line[21:22].strip()
            resid_s = line[22:26].strip()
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
            rows.append({"chain": chain, "resid": resid, "x": x, "y": y, "z": z})
    if not rows:
        raise RuntimeError(f"No CA parsed from {p}")
    return pd.DataFrame(rows).drop_duplicates(["chain","resid"], keep="first")

def min_dist_to_partner(xyz_chain: np.ndarray, xyz_partner: np.ndarray) -> np.ndarray:
    d2 = ((xyz_chain[:, None, :] - xyz_partner[None, :, :])**2).sum(-1)
    return np.sqrt(d2.min(axis=1))

def soft_w(d: np.ndarray, sigma: float) -> np.ndarray:
    return np.exp(-(d**2)/(2*sigma**2)).astype(np.float32)

def hard_w(d: np.ndarray, cutoff: float) -> np.ndarray:
    return (d < cutoff).astype(np.float32)

def load_rmsf_seqorder(path: Path) -> Tuple[np.ndarray, np.ndarray]:
    """
    Your rmsf_ca_by_residue.csv: has Chain_Type (A/B), ResSeq, RMSF...
    We return two arrays rmsfA (len LA), rmsfB (len LB) in SEQ ORDER (sorted ResSeq).
    """
    df = pd.read_csv(path)
    # find RMSF column
    rmsf_col = None
    for c in df.columns:
        if "rmsf" in c.lower():
            rmsf_col = c
            break
    if rmsf_col is None:
        raise KeyError(f"No RMSF col in {path}; cols={list(df.columns)}")

    def one(chain_type: str) -> np.ndarray:
        sub = df[df["Chain_Type"].astype(str).str.upper() == chain_type].copy()
        sub["ResSeq"] = pd.to_numeric(sub["ResSeq"], errors="coerce")
        sub = sub.dropna(subset=["ResSeq"]).sort_values("ResSeq")
        return sub[rmsf_col].astype(float).to_numpy()

    return one("A"), one("B")

def map_resid_to_rmsf_seqorder(df_ca: pd.DataFrame, chain: str, rmsf_vec: np.ndarray) -> Dict[int, float]:
    sub = df_ca[df_ca["chain"] == chain].sort_values("resid")
    resids = sub["resid"].astype(int).to_list()
    out = {}
    L = len(rmsf_vec)
    for k, resid in enumerate(resids):
        if k < L:
            out[resid] = float(rmsf_vec[k])
    return out

def chain_rmsf_bind_features(df_ca: pd.DataFrame, chain: str, partner_chains: str, resid2rmsf: Dict[int,float]) -> Dict[str, float]:
    if not chain:
        return {"n": 0, "rmsf_bind_soft_mean": np.nan, "rmsf_bind_hard_mean": np.nan}

    sub = df_ca[df_ca["chain"] == chain].sort_values("resid")
    partner = df_ca[df_ca["chain"].isin(list(partner_chains))].sort_values(["chain","resid"])
    if len(sub) == 0 or len(partner) == 0:
        return {"n": 0, "rmsf_bind_soft_mean": np.nan, "rmsf_bind_hard_mean": np.nan}

    xyz_chain_all = sub[["x","y","z"]].to_numpy(np.float32)
    xyz_partner = partner[["x","y","z"]].to_numpy(np.float32)

    # keep only residues that have RMSF mapped
    kept_xyz = []
    kept_rmsf = []
    for resid, xyz in zip(sub["resid"].astype(int).to_numpy(), xyz_chain_all):
        if resid in resid2rmsf:
            kept_xyz.append(xyz)
            kept_rmsf.append(resid2rmsf[resid])
    if not kept_xyz:
        return {"n": 0, "rmsf_bind_soft_mean": np.nan, "rmsf_bind_hard_mean": np.nan}

    xyz = np.asarray(kept_xyz, np.float32)
    rmsf = np.asarray(kept_rmsf, np.float32)

    dmin = min_dist_to_partner(xyz, xyz_partner)
    ws = soft_w(dmin, SOFT_SIGMA)
    wh = hard_w(dmin, HARD_CUTOFF)

    soft_mean = float((ws*rmsf).sum() / (ws.sum() + EPS))
    hard_mean = float((wh*rmsf).sum() / (wh.sum() + EPS)) if wh.sum() > 0 else float("nan")

    return {"n": int(len(rmsf)), "rmsf_bind_soft_mean": soft_mean, "rmsf_bind_hard_mean": hard_mean}

def main():
    df = pd.read_csv(MAP_CSV)

    # minimal required columns
    for c in ["row_id", "selected_pdbqt_path", "selected_pdbqt_stem"]:
        if c not in df.columns:
            raise KeyError(f"Missing {c} in {MAP_CSV}. cols={list(df.columns)}")

    # label
    df["pKd_label"] = df.apply(make_pkd_label, axis=1)

    # you should already have this in your mapping; if not, default
    if "chain_arg" not in df.columns:
        df["chain_arg"] = "DE,AC"

    # partner chains = second group in chain_arg
    def partner_from_chain_arg(s: str) -> str:
        parts = str(s).split(",")
        return parts[1] if len(parts) == 2 else ""

    # TCR chains = first group in chain_arg
    def tcr_from_chain_arg(s: str) -> str:
        parts = str(s).split(",")
        return parts[0] if len(parts) == 2 else ""

    # A6-specific assumption: TCR alpha+beta are the two chains in tcr group; RMSF_A maps to first, RMSF_B to second
    rmsfA, rmsfB = load_rmsf_seqorder(RMSF_CSV)

    out_rows = []
    for _, r in tqdm(df.iterrows(), total=len(df), desc="features"):
        if pd.isna(r["pKd_label"]):
            continue

        pdbqt = Path(str(r["selected_pdbqt_path"]))
        if not pdbqt.exists():
            continue

        chain_arg = str(r["chain_arg"])
        tcr_chains = tcr_from_chain_arg(chain_arg)
        partner_chains = partner_from_chain_arg(chain_arg)
        if len(tcr_chains) < 2 or len(partner_chains) < 1:
            continue

        # alpha chain = first char of tcr group; beta chain = second char
        alpha_chain = tcr_chains[0]
        beta_chain  = tcr_chains[1]

        try:
            ca = parse_pdbqt_ca(pdbqt)
            a_map = map_resid_to_rmsf_seqorder(ca, alpha_chain, rmsfA)
            b_map = map_resid_to_rmsf_seqorder(ca, beta_chain,  rmsfB)

            fa = chain_rmsf_bind_features(ca, alpha_chain, partner_chains, a_map)
            fb = chain_rmsf_bind_features(ca, beta_chain,  partner_chains, b_map)

            out_rows.append({
                "row_id": int(r["row_id"]),
                "stem": str(r["selected_pdbqt_stem"]),
                "pdbqt_path": str(pdbqt),
                "chain_arg": chain_arg,
                "alpha_chain": alpha_chain,
                "beta_chain": beta_chain,
                "partner_chains": partner_chains,
                "pKd_label": float(r["pKd_label"]),
                "alpha_rmsf_bind_soft_mean": fa["rmsf_bind_soft_mean"],
                "alpha_rmsf_bind_hard_mean": fa["rmsf_bind_hard_mean"],
                "beta_rmsf_bind_soft_mean": fb["rmsf_bind_soft_mean"],
                "beta_rmsf_bind_hard_mean": fb["rmsf_bind_hard_mean"],
            })
        except Exception:
            continue

    feat = pd.DataFrame(out_rows).sort_values("row_id").reset_index(drop=True)
    feat.to_csv(OUT_CSV, index=False)
    print(f"[write] {OUT_CSV} rows={len(feat)} unique_stem={feat['stem'].nunique() if len(feat)>0 else 0}")

if __name__ == "__main__":
    main()