#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import random
from pathlib import Path
from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
from sklearn.model_selection import GroupKFold
from tqdm import tqdm

FEATURES_CSV = Path("data/A6/out/features_rmsf_bind.csv")
EMB_DIR      = Path("data/A6/out/embeddings")   # contains {stem}.pt
MODEL_DIR    = Path("model/a6_poc_rmsf")
MODEL_DIR.mkdir(parents=True, exist_ok=True)

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")

SEED = 7
FOLDS = 5
EPOCHS = 200
BATCH = 64
LR = 1e-3
WD = 1e-4
PATIENCE = 25

# choose embedding key from your dumped payload: "z_fc1" (dim=32) or "z_concat" (dim=192)
EMB_KEY = "z_fc1"

RMSF_COLS = [
    "alpha_rmsf_bind_soft_mean",
    "beta_rmsf_bind_soft_mean",
    "alpha_rmsf_bind_hard_mean",
    "beta_rmsf_bind_hard_mean",
]

def set_seed(seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)

class MLP(nn.Module):
    def __init__(self, in_dim: int, hidden: int = 128, drop: float = 0.2):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, hidden),
            nn.ReLU(),
            nn.Dropout(drop),
            nn.Linear(hidden, hidden),
            nn.ReLU(),
            nn.Dropout(drop),
            nn.Linear(hidden, 1),
        )
    def forward(self, x):
        return self.net(x).squeeze(-1)

def load_embedding(stem: str) -> np.ndarray:
    p = EMB_DIR / f"{stem}.pt"
    obj = torch.load(p, map_location="cpu")
    z = obj[EMB_KEY].detach().cpu().numpy().astype(np.float32)
    return z

def corr(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 2:
        return float("nan")
    return float(np.corrcoef(x, y)[0,1])

def rmse(x: np.ndarray, y: np.ndarray) -> float:
    return float(np.sqrt(np.mean((x-y)**2)))

def run_one_setting(df: pd.DataFrame, setting: str) -> pd.DataFrame:
    """
    setting in {"full","no_rmsf","shuffled_rmsf","random_rmsf"}
    """
    assert setting in {"full","no_rmsf","shuffled_rmsf","random_rmsf"}

    # group split by structure stem to avoid leakage across same structure
    groups = df["stem"].astype(str).values
    gkf = GroupKFold(n_splits=min(FOLDS, len(np.unique(groups))))

    all_rows = []
    for fold, (tr, te) in enumerate(gkf.split(df, groups=groups)):
        tr_df = df.iloc[tr].reset_index(drop=True)
        te_df = df.iloc[te].reset_index(drop=True)

        # build X
        Xtr_z = np.stack([load_embedding(s) for s in tr_df["stem"]], axis=0)
        Xte_z = np.stack([load_embedding(s) for s in te_df["stem"]], axis=0)

        Xtr_r = tr_df[RMSF_COLS].to_numpy(np.float32)
        Xte_r = te_df[RMSF_COLS].to_numpy(np.float32)

        # standardize RMSF using train stats (so "random_rmsf" is meaningful)
        r_mean = Xtr_r.mean(axis=0, keepdims=True)
        r_std  = Xtr_r.std(axis=0, keepdims=True) + 1e-8
        Xtr_rn = (Xtr_r - r_mean) / r_std
        Xte_rn = (Xte_r - r_mean) / r_std

        if setting == "no_rmsf":
            Xtr_rn = np.zeros_like(Xtr_rn)
            Xte_rn = np.zeros_like(Xte_rn)

        if setting == "shuffled_rmsf":
            perm = np.random.permutation(len(Xtr_rn))
            Xtr_rn = Xtr_rn[perm]
            # IMPORTANT: do NOT shuffle test

        if setting == "random_rmsf":
            # Gaussian with train mean/std AFTER standardization => N(0,1)
            Xtr_rn = np.random.randn(*Xtr_rn.shape).astype(np.float32)
            Xte_rn = np.random.randn(*Xte_rn.shape).astype(np.float32)

        Xtr = np.concatenate([Xtr_z, Xtr_rn], axis=1)
        Xte = np.concatenate([Xte_z, Xte_rn], axis=1)

        ytr = tr_df["pKd_label"].to_numpy(np.float32)
        yte = te_df["pKd_label"].to_numpy(np.float32)

        # torch loaders
        Xtr_t = torch.from_numpy(Xtr)
        ytr_t = torch.from_numpy(ytr)
        Xte_t = torch.from_numpy(Xte)
        yte_t = torch.from_numpy(yte)

        train_loader = DataLoader(list(zip(Xtr_t, ytr_t)), batch_size=BATCH, shuffle=True, drop_last=False)
        test_loader  = DataLoader(list(zip(Xte_t, yte_t)), batch_size=BATCH, shuffle=False, drop_last=False)

        model = MLP(in_dim=Xtr.shape[1]).to(DEVICE)
        opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WD)
        loss_fn = nn.MSELoss()

        best = {"epoch": -1, "val_rmse": float("inf"), "state": None}

        bad = 0
        pbar = tqdm(range(EPOCHS), desc=f"Fold {fold} [{setting}]")
        for epoch in pbar:
            model.train()
            for xb, yb in train_loader:
                xb = xb.to(DEVICE); yb = yb.to(DEVICE)
                pred = model(xb)
                loss = loss_fn(pred, yb)
                opt.zero_grad()
                loss.backward()
                opt.step()

            # eval (use test as “val” per fold; if you want inner-val, add another split)
            model.eval()
            preds = []
            with torch.no_grad():
                for xb, _ in test_loader:
                    xb = xb.to(DEVICE)
                    preds.append(model(xb).detach().cpu().numpy())
            yhat = np.concatenate(preds, axis=0)

            val_rmse = rmse(yhat, yte)
            if val_rmse < best["val_rmse"]:
                best = {"epoch": epoch, "val_rmse": val_rmse, "state": {k:v.cpu() for k,v in model.state_dict().items()}}
                bad = 0
            else:
                bad += 1

        # save best checkpoint for this fold+setting
        ckpt_dir = MODEL_DIR / setting / f"fold{fold}"
        ckpt_dir.mkdir(parents=True, exist_ok=True)
        ckpt_path = ckpt_dir / "best.pt"

        torch.save({
            "setting": setting,
            "fold": fold,
            "seed": SEED,
            "emb_key": EMB_KEY,
            "rmsf_cols": RMSF_COLS,
            "model_in_dim": int(Xtr.shape[1]),
            "state_dict": best["state"],
        }, ckpt_path)

        # final evaluate using that best
        model.load_state_dict(best["state"])
        model.eval()
        preds = []
        with torch.no_grad():
            for xb, _ in test_loader:
                xb = xb.to(DEVICE)
                preds.append(model(xb).detach().cpu().numpy())
        yhat = np.concatenate(preds, axis=0)

        fold_row = {
            "setting": setting,
            "fold": fold,
            "n_train": len(tr_df),
            "n_test": len(te_df),
            "rmse": rmse(yhat, yte),
            "pearson": corr(yhat, yte),
            "best_epoch": best["epoch"],
            "best_val_rmse": best["val_rmse"],
            "ckpt": str(ckpt_path),
        }
        all_rows.append(fold_row)

    return pd.DataFrame(all_rows)

def main():
    set_seed(SEED)
    print("DEVICE:", DEVICE, flush=True)

    df = pd.read_csv(FEATURES_CSV)

    # require embeddings exist
    df = df[df["stem"].apply(lambda s: (EMB_DIR / f"{s}.pt").exists())].copy()

    # require label + rmsf cols
    df = df.dropna(subset=["pKd_label"] + RMSF_COLS).reset_index(drop=True)

    # print("usable rows:", len(df), "unique stems:", df["stem"].nunique(), flush=True)

    results = []
    for setting in ["full", "no_rmsf", "shuffled_rmsf", "random_rmsf"]:
        print("\n=== setting:", setting, "===\n", flush=True)
        set_seed(SEED)  # keep deterministic per setting
        res = run_one_setting(df, setting)
        results.append(res)

    out = pd.concat(results, axis=0).reset_index(drop=True)
    out_csv = MODEL_DIR / "results.csv"
    out.to_csv(out_csv, index=False)

    # save run config
    (MODEL_DIR / "run_config.json").write_text(json.dumps({
        "seed": SEED,
        "folds": FOLDS,
        "epochs": EPOCHS,
        "batch": BATCH,
        "lr": LR,
        "wd": WD,
        "patience": PATIENCE,
        "emb_key": EMB_KEY,
        "rmsf_cols": RMSF_COLS,
        "features_csv": str(FEATURES_CSV),
        "emb_dir": str(EMB_DIR),
    }, indent=2))

    print("\n[write]", out_csv)
    print(out.groupby("setting")[["rmse","pearson"]].mean())

if __name__ == "__main__":
    main()