#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_a6_row_spec_from_mapcsv.py

Input:
  data/A6/out/a6_atlas_pdbqt_map.csv    # your combined ATLAS + mapping table

Output:
  data/A6/out/a6_row_spec.csv           # downstream-ready "row-spec" table

What row-spec contains (per ATLAS row):
  - label pKd_label
  - chosen structure pdbqt_path (+ stem + match_type)
  - chain grouping for ProAffinity: c_arg == "TCRCHAINS,PARTNERCHAINS"
  - alpha/beta/pep chains for RMSF_bind (later)
  - stable split_group (default uses PEPseq to avoid leakage)
  - embedding output paths (to be produced later)
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, Tuple, Any, List

import numpy as np
import pandas as pd
from tqdm import tqdm

# ---------------- config ----------------
TCR_NAME = "A6"

# Your combined CSV (the one whose header you pasted)
MAP_CSV = Path("data/A6/out/a6_atlas_pdbqt_map.csv")

PDBQT_DIR = Path("data/A6/pdbqt")

OUT_DIR = Path("data/A6/out")
OUT_DIR.mkdir(parents=True, exist_ok=True)

ROW_SPEC_CSV = OUT_DIR / "a6_row_spec.csv"
LOG_TXT = OUT_DIR / "make_a6_row_spec_from_mapcsv.log"

EMB_DIR = OUT_DIR / "embeddings"
EMB_DIR.mkdir(parents=True, exist_ok=True)

# ---------------- helpers ----------------
def log(msg: str) -> None:
    print(msg, flush=True)
    with LOG_TXT.open("a", encoding="utf-8") as f:
        f.write(msg + "\n")


def s_clean(x: Any) -> str:
    if x is None:
        return ""
    s = str(x).strip()
    # handle ATLAS-style missing values like \N
    if s.lower() in ["nan", "none", "", "\\n", r"\n", "\\N".lower()]:
        return ""
    if s == r"\N":
        return ""
    return s


def to_float(x: Any) -> float:
    try:
        s = s_clean(x)
        if not s:
            return float("nan")
        # sometimes contains "0.19 ? 0.11" -> keep left token
        s = s.replace("?", " ").strip()
        s = s.split()[0]
        return float(s)
    except Exception:
        return float("nan")


def first_token(x: Any) -> str:
    s = s_clean(x)
    if not s:
        return ""
    for sep in ["|", ",", ";", " "]:
        if sep in s:
            s = s.split(sep)[0].strip()
    return s


def norm_pdbqt_path(p: Any) -> str:
    """Allow either full path or just filename; normalize to existing file under PDBQT_DIR."""
    s = s_clean(p)
    if not s:
        return ""
    pp = Path(s)
    if pp.exists():
        return str(pp)
    cand = PDBQT_DIR / pp.name
    return str(cand)


# -------- label (pKd) --------
R_KCAL = 0.0019872041
LN10 = math.log(10.0)

def pkd_from_kd_uM(kd_uM: float) -> float:
    # pKd = -log10(Kd[M]) = 6 - log10(Kd[uM])
    return 6.0 - math.log10(kd_uM)

def pkd_from_dG(dG_kcal: float, T: float = 298.15) -> float:
    # ΔG = RT ln Kd  => log10(Kd)=ΔG/(RT ln10) => pKd = -log10(Kd)
    return -(dG_kcal) / (R_KCAL * T * LN10)

def make_pkd_label(row: pd.Series) -> Tuple[float, str]:
    kd = to_float(row.get("Kd_microM", np.nan))
    if not np.isnan(kd) and kd > 0:
        return pkd_from_kd_uM(kd), "Kd_microM"

    dg = to_float(row.get("DeltaG_kcal_per_mol", np.nan))
    if not np.isnan(dg):
        T = to_float(row.get("Temperature_K", 298.15))
        if np.isnan(T) or T <= 0:
            T = 298.15
        return pkd_from_dG(dg, T), "DeltaG"

    return float("nan"), ""


# ---------------- PDBQT CA parsing (for chain inference only) ----------------
AA3_TO_AA1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F", "GLY": "G",
    "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L", "MET": "M", "ASN": "N",
    "PRO": "P", "GLN": "Q", "ARG": "R", "SER": "S", "THR": "T", "VAL": "V",
    "TRP": "W", "TYR": "Y",
}

def parse_pdbqt_ca(pdbqt_path: str) -> pd.DataFrame:
    """Robust fixed-width CA parser for PDBQT/PDB-like files."""
    rows = []
    with open(pdbqt_path, "r", errors="ignore") as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            atomname = line[12:16].strip()
            if atomname != "CA":
                continue
            resname = line[17:20].strip()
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
            rows.append({"chain": chain, "resid": resid, "resname": resname, "x": x, "y": y, "z": z})
    if not rows:
        raise RuntimeError(f"No CA parsed from {pdbqt_path}")
    return pd.DataFrame(rows).drop_duplicates(subset=["chain","resid"], keep="first")

def chain_sequences_from_ca(df_ca: pd.DataFrame) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    for ch, sub in df_ca.groupby("chain"):
        sub = sub.sort_values("resid")
        seqs[ch] = "".join(AA3_TO_AA1.get(rn, "X") for rn in sub["resname"].tolist())
    return seqs

def infer_chain_groups_for_A6(chain_seqs: Dict[str, str], pepseq: str) -> Tuple[str, str, Dict[str, str]]:
    """
    Heuristic:
      - peptide chain: match PEPseq substring/exact; else shortest chain in [8,25]
      - alpha/beta: detect A6 CDR3 substrings; else take two longest chains as TCR
      - partner = remaining chains, order peptide chain first if known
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
        if cdr3a in s:
            a_chain = c
        if cdr3b in s:
            b_chain = c

    tcr_chains = [c for c in [a_chain, b_chain] if c]
    if len(tcr_chains) < 2:
        by_len = sorted(chain_seqs.items(), key=lambda kv: len(kv[1]), reverse=True)
        tcr_chains = [kv[0] for kv in by_len[:2]]
        a_chain = tcr_chains[0] if len(tcr_chains) > 0 else ""
        b_chain = tcr_chains[1] if len(tcr_chains) > 1 else ""

    chains_tcr = "".join(tcr_chains)
    partner = [c for c in chain_seqs.keys() if c not in tcr_chains]

    ordered_partner: List[str] = []
    if pep_chain and pep_chain in partner:
        ordered_partner.append(pep_chain)
    for c in partner:
        if c not in ordered_partner:
            ordered_partner.append(c)

    meta = {
        "pep_chain": pep_chain or "",
        "alpha_chain": a_chain or "",
        "beta_chain": b_chain or "",
        "chains_present": "".join(sorted(chain_seqs.keys())),
    }
    return chains_tcr, "".join(ordered_partner), meta


def main() -> None:
    LOG_TXT.write_text("", encoding="utf-8")

    if not MAP_CSV.exists():
        raise FileNotFoundError(MAP_CSV)
    if not PDBQT_DIR.exists():
        raise FileNotFoundError(PDBQT_DIR)

    df = pd.read_csv(MAP_CSV)

    # Filter A6 (your file seems already A6-only, but keep robust)
    df = df[df["TCRname"].astype(str).str.upper() == TCR_NAME].copy()
    df = df.reset_index(drop=True)

    # row_id is required for deterministic join/split
    if "row_id" not in df.columns:
        raise KeyError("MAP_CSV must contain 'row_id' column")

    # Normalize pdbqt paths and require them
    if "selected_pdbqt_path" not in df.columns:
        raise KeyError("MAP_CSV must contain 'selected_pdbqt_path' column")

    df["selected_pdbqt_path"] = df["selected_pdbqt_path"].map(norm_pdbqt_path)
    df["pdbqt_exists"] = df["selected_pdbqt_path"].map(lambda p: Path(p).exists())
    log(f"[paths] exists_frac={df['pdbqt_exists'].mean():.3f}")

    # Compute labels
    labels = df.apply(make_pkd_label, axis=1, result_type="expand")
    df["pKd_label"] = labels[0].astype(float)
    df["label_source"] = labels[1].astype(str)

    usable = df[df["pKd_label"].notna() & df["pdbqt_exists"]].copy()
    usable = usable.reset_index(drop=True)

    log(f"[usable] rows={len(usable)} / {len(df)}")
    if len(usable) == 0:
        log("[stop] No usable rows. Check Kd_microM / DeltaG_kcal_per_mol columns.")
        usable.to_csv(ROW_SPEC_CSV, index=False)
        return

    # Cache per-structure chain groups
    uniq_paths = sorted(usable["selected_pdbqt_path"].unique().tolist())
    log(f"[structures] unique_pdbqt={len(uniq_paths)}")

    struct_cache: Dict[str, Dict[str, Any]] = {}
    for pdbqt_path in tqdm(uniq_paths, desc="infer chains (per pdbqt)"):
        try:
            df_ca = parse_pdbqt_ca(pdbqt_path)
            chain_seqs = chain_sequences_from_ca(df_ca)
            pepseq = s_clean(usable.loc[usable["selected_pdbqt_path"] == pdbqt_path, "PEPseq"].astype(str).iloc[0]) \
                     if "PEPseq" in usable.columns else ""
            chains_tcr, chains_partner, meta = infer_chain_groups_for_A6(chain_seqs, pepseq)

            if not chains_tcr or not chains_partner:
                raise RuntimeError(f"Bad grouping: tcr={chains_tcr!r}, partner={chains_partner!r}")

            c_arg = f"{chains_tcr},{chains_partner}"
            struct_cache[pdbqt_path] = {
                "pdbqt_stem": Path(pdbqt_path).stem,
                "chains_tcr": chains_tcr,
                "chains_partner": chains_partner,
                "c_arg": c_arg,
                "meta": meta,
            }
        except Exception as e:
            log(f"[fail-struct] {Path(pdbqt_path).name} err={e}")

    log(f"[cache] ok={len(struct_cache)} fail={len(uniq_paths)-len(struct_cache)}")

    # Build row-spec
    rows: List[Dict[str, Any]] = []
    for _, r in tqdm(usable.iterrows(), total=len(usable), desc="build row_spec"):
        pdbqt_path = r["selected_pdbqt_path"]
        C = struct_cache.get(pdbqt_path)
        if C is None:
            continue

        stem = C["pdbqt_stem"]
        pepseq = s_clean(r.get("PEPseq", ""))
        # split_group: avoid leakage; peptide identity usually best
        split_group = pepseq if pepseq else first_token(r.get("true_PDB", "")) or stem

        rows.append({
            # identifiers / split
            "row_id": int(r["row_id"]),
            "Index": int(r["Index"]) if "Index" in r and not pd.isna(r["Index"]) else "",
            "TCRname": s_clean(r.get("TCRname","")),
            "MHCname": s_clean(r.get("MHCname","")),
            "PEPseq": pepseq,
            "split_group": split_group,

            # target
            "pKd_label": float(r["pKd_label"]),
            "label_source": s_clean(r.get("label_source","")),

            # structure mapping
            "true_PDB": first_token(r.get("true_PDB","")),
            "template_PDB": first_token(r.get("template_PDB","")),
            "match_type": s_clean(r.get("match_type","")),
            "match_score": to_float(r.get("match_score", np.nan)),
            "expected_stem": s_clean(r.get("expected_stem","")),

            "pdbqt_path": pdbqt_path,
            "pdbqt_stem": stem,

            # chains for ProAffinity
            "chains_tcr": C["chains_tcr"],
            "chains_partner": C["chains_partner"],
            "c_arg": C["c_arg"],

            # chains for RMSF_bind
            "alpha_chain": C["meta"].get("alpha_chain",""),
            "beta_chain": C["meta"].get("beta_chain",""),
            "pep_chain": C["meta"].get("pep_chain",""),
            "chains_present": C["meta"].get("chains_present",""),

            # pre-defined embedding paths (to be created later)
            "emb_path_fc1": str((EMB_DIR / f"{stem}__fc1.npy").resolve()),
            "emb_path_concat": str((EMB_DIR / f"{stem}__concat.npy").resolve()),
        })

    out = pd.DataFrame(rows)
    out.to_csv(ROW_SPEC_CSV, index=False)
    log(f"[write] {ROW_SPEC_CSV} rows={len(out)} unique_struct={out['pdbqt_path'].nunique() if len(out)>0 else 0}")

    if len(out) > 0:
        log(f"[sanity] c_arg_two_groups_frac={out['c_arg'].astype(str).str.count(',').eq(1).mean():.3f}")
        log(f"[sanity] label_nonnull_frac={out['pKd_label'].notna().mean():.3f}")

if __name__ == "__main__":
    main()