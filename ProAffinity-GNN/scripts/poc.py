#!/usr/bin/env python3
"""
Run controlled ablations to test whether RMSF features add predictive signal
beyond a fixed ProAffinity-GNN baseline prediction.

Ablations (same MLP architecture, same input dimensionality):
  1) full          : base + RMSF (real)
  2) no_rmsf       : base + 0*RMSF  (RMSF removed, same head capacity)
  3) shuffled_rmsf : base + permuted RMSF within split (destroys association)
  4) random_rmsf   : base + Gaussian RMSF with train mean/std (placebo)

Supports grouped splits to reduce leakage (e.g., group by PEPseq or template_PDB).

Input CSV requirements (configurable via args):
  - y column (float target)
  - base feature columns (default: pKa_pred)
  - RMSF columns (auto-detected by regex "^rmsf_" unless overridden)
  - optional group column for grouped CV

Outputs:
  - metrics CSV (per fold, per ablation)
  - optional saved best model per ablation/fold

Example:
  python scripts/run_rmsf_ablations.py \
    --csv data/A6/out/a6_atlas_predictions/features_proaff_rmsf.csv \
    --y_col pKd_label \
    --base_cols pKa_pred \
    --group_col PEPseq \
    --n_splits 5 \
    --epochs 200 \
    --out_dir data/A6/out/a6_atlas_predictions/ablations
"""

from __future__ import annotations
import argparse
import os
import json
import math
import random
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, Dataset


# ----------------------------
# Utils: reproducibility
# ----------------------------
def set_seed(seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


# ----------------------------
# Metrics
# ----------------------------
def rmse(y, p) -> float:
    y = np.asarray(y, dtype=np.float64)
    p = np.asarray(p, dtype=np.float64)
    return float(np.sqrt(np.mean((p - y) ** 2)))

def mae(y, p) -> float:
    y = np.asarray(y, dtype=np.float64)
    p = np.asarray(p, dtype=np.float64)
    return float(np.mean(np.abs(p - y)))

def pearson(y, p) -> float:
    y = np.asarray(y, dtype=np.float64)
    p = np.asarray(p, dtype=np.float64)
    if y.size < 2:
        return float("nan")
    c = np.corrcoef(y, p)[0, 1]
    return float(c)

def spearman(y, p) -> float:
    y = np.asarray(y, dtype=np.float64)
    p = np.asarray(p, dtype=np.float64)
    if y.size < 2:
        return float("nan")

    def rank(a):
        # average ranks for ties
        order = np.argsort(a)
        ranks = np.empty_like(order, dtype=np.float64)
        ranks[order] = np.arange(len(a), dtype=np.float64)
        # tie handling (simple)
        _, inv, counts = np.unique(a, return_inverse=True, return_counts=True)
        for k, cnt in enumerate(counts):
            if cnt > 1:
                idx = np.where(inv == k)[0]
                ranks[idx] = ranks[idx].mean()
        return ranks

    ry = rank(y)
    rp = rank(p)
    return float(np.corrcoef(ry, rp)[0, 1])


# ----------------------------
# Grouped K-fold splitter (no sklearn)
# ----------------------------
def group_kfold_indices(groups: np.ndarray, n_splits: int, seed: int) -> List[Tuple[np.ndarray, np.ndarray]]:
    """
    Split by unique groups.
    """
    groups = np.asarray(groups)
    uniq = np.unique(groups)
    rng = np.random.RandomState(seed)
    rng.shuffle(uniq)

    # split uniq groups into folds
    folds = np.array_split(uniq, n_splits)
    splits = []
    for k in range(n_splits):
        test_groups = set(folds[k].tolist())
        test_mask = np.array([g in test_groups for g in groups], dtype=bool)
        te_idx = np.where(test_mask)[0]
        tr_idx = np.where(~test_mask)[0]
        splits.append((tr_idx, te_idx))
    return splits


# ----------------------------
# Dataset + model
# ----------------------------
class TabDS(Dataset):
    def __init__(self, X: np.ndarray, y: np.ndarray):
        self.X = torch.tensor(X, dtype=torch.float32)
        self.y = torch.tensor(y, dtype=torch.float32).view(-1, 1)
    def __len__(self): return self.X.shape[0]
    def __getitem__(self, i): return self.X[i], self.y[i]

class MLP(nn.Module):
    def __init__(self, d_in: int, d_hidden: int = 128, depth: int = 3, dropout: float = 0.1):
        super().__init__()
        layers = []
        d = d_in
        for _ in range(depth):
            layers += [
                nn.Linear(d, d_hidden),
                nn.LayerNorm(d_hidden),
                nn.GELU(),
                nn.Dropout(dropout),
            ]
            d = d_hidden
        layers += [nn.Linear(d, 1)]
        self.net = nn.Sequential(*layers)

    def forward(self, x): return self.net(x)


# ----------------------------
# Feature transforms for ablations
# ----------------------------
def make_features(
    X_base: np.ndarray,
    X_rmsf: np.ndarray,
    mode: str,
    seed: int,
    train: bool,
    train_stats: Dict[str, np.ndarray] | None = None
) -> Tuple[np.ndarray, Dict[str, np.ndarray] | None]:
    """
    X_base: (N, Db)
    X_rmsf: (N, Dr)

    Returns (X_full, stats) where X_full is (N, Db+Dr) always.

    mode:
      - "full": real RMSF
      - "no_rmsf": RMSF replaced by zeros
      - "shuffled_rmsf": RMSF rows permuted within the split
      - "random_rmsf": RMSF replaced by N(0,1) scaled to train mean/std per column
    """
    rng = np.random.RandomState(seed + (0 if train else 10_000))

    if X_rmsf.size == 0:
        # no rmsf columns; just return base
        return X_base.copy(), None

    if mode == "full":
        Xr = X_rmsf.copy()
        return np.concatenate([X_base, Xr], axis=1), train_stats

    if mode == "no_rmsf":
        Xr = np.zeros_like(X_rmsf)
        return np.concatenate([X_base, Xr], axis=1), train_stats

    if mode == "shuffled_rmsf":
        perm = rng.permutation(X_rmsf.shape[0])
        Xr = X_rmsf[perm].copy()
        return np.concatenate([X_base, Xr], axis=1), train_stats

    if mode == "random_rmsf":
        if train:
            mu = X_rmsf.mean(axis=0, keepdims=True)
            sd = X_rmsf.std(axis=0, keepdims=True) + 1e-6
            stats = {"mu": mu, "sd": sd}
        else:
            if train_stats is None:
                raise ValueError("train_stats required for random_rmsf on test")
            mu = train_stats["mu"]
            sd = train_stats["sd"]
            stats = train_stats

        Xr = rng.randn(*X_rmsf.shape).astype(np.float32) * sd + mu
        return np.concatenate([X_base, Xr], axis=1), stats

    raise ValueError(f"Unknown mode={mode}")


# ----------------------------
# Train/eval loop
# ----------------------------
def train_one(
    Xtr: np.ndarray, ytr: np.ndarray,
    Xte: np.ndarray, yte: np.ndarray,
    d_hidden: int, depth: int, dropout: float,
    epochs: int, batch: int, lr: float,
    seed: int, device: torch.device,
) -> Tuple[Dict[str, float], Dict[str, object]]:
    set_seed(seed)

    # standardize (fit on train only)
    mu = Xtr.mean(axis=0, keepdims=True)
    sd = Xtr.std(axis=0, keepdims=True) + 1e-6
    Xtrn = (Xtr - mu) / sd
    Xten = (Xte - mu) / sd

    train_ds = TabDS(Xtrn, ytr)
    test_ds  = TabDS(Xten, yte)
    train_loader = DataLoader(train_ds, batch_size=batch, shuffle=True, drop_last=False)
    test_loader  = DataLoader(test_ds, batch_size=batch, shuffle=False, drop_last=False)

    model = MLP(d_in=Xtrn.shape[1], d_hidden=d_hidden, depth=depth, dropout=dropout).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=1e-3)
    loss_fn = nn.MSELoss()

    best_rmse = float("inf")
    best_state = None

    for ep in range(1, epochs + 1):
        model.train()
        for xb, yb in train_loader:
            xb = xb.to(device)
            yb = yb.to(device)
            pred = model(xb)
            loss = loss_fn(pred, yb)
            opt.zero_grad()
            loss.backward()
            opt.step()

        # eval
        model.eval()
        preds = []
        with torch.no_grad():
            for xb, _yb in test_loader:
                xb = xb.to(device)
                pr = model(xb).cpu().numpy().reshape(-1)
                preds.append(pr)
        preds = np.concatenate(preds)
        cur = rmse(yte, preds)
        if cur < best_rmse:
            best_rmse = cur
            best_state = {k: v.detach().cpu() for k, v in model.state_dict().items()}

    # final metrics with best
    model.load_state_dict(best_state)
    model.eval()
    preds = []
    with torch.no_grad():
        for xb, _yb in test_loader:
            xb = xb.to(device)
            pr = model(xb).cpu().numpy().reshape(-1)
            preds.append(pr)
    preds = np.concatenate(preds)

    metrics = {
        "rmse": rmse(yte, preds),
        "mae": mae(yte, preds),
        "pearson": pearson(yte, preds),
        "spearman": spearman(yte, preds),
    }

    artifacts = {
        "state_dict": best_state,
        "mu": mu,
        "sd": sd,
        "preds": preds,
    }
    return metrics, artifacts


# ----------------------------
# Main
# ----------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--y_col", required=True, help="target column (float)")
    ap.add_argument("--base_cols", nargs="+", default=["pKa_pred"], help="base feature cols (e.g., pKa_pred)")
    ap.add_argument("--rmsf_regex", default=r"^rmsf_", help="regex to pick RMSF cols")
    ap.add_argument("--rmsf_cols", nargs="*", default=None, help="optional explicit rmsf cols override")
    ap.add_argument("--group_col", default="", help="group split col (e.g., PEPseq or template_PDB)")
    ap.add_argument("--n_splits", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)

    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--hidden", type=int, default=128)
    ap.add_argument("--depth", type=int, default=3)
    ap.add_argument("--dropout", type=float, default=0.1)

    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--save_models", action="store_true")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.csv)
    df = df.dropna(subset=[args.y_col])
    # base cols must exist & non-null
    for c in args.base_cols:
        if c not in df.columns:
            raise KeyError(f"Missing base col '{c}'. Columns={list(df.columns)[:30]}...")
    df = df.dropna(subset=args.base_cols)

    # rmsf cols
    if args.rmsf_cols is not None and len(args.rmsf_cols) > 0:
        rmsf_cols = [c for c in args.rmsf_cols if c in df.columns]
        if len(rmsf_cols) != len(args.rmsf_cols):
            missing = [c for c in args.rmsf_cols if c not in df.columns]
            raise KeyError(f"Missing rmsf cols: {missing}")
    else:
        pat = re.compile(args.rmsf_regex)
        rmsf_cols = [c for c in df.columns if pat.search(c)]

    # keep only rows with RMSF cols if they exist
    if len(rmsf_cols) > 0:
        df = df.dropna(subset=rmsf_cols)

    y = df[args.y_col].to_numpy(dtype=np.float32)
    Xb = df[args.base_cols].to_numpy(dtype=np.float32)
    Xr = df[rmsf_cols].to_numpy(dtype=np.float32) if len(rmsf_cols) > 0 else np.zeros((len(df), 0), dtype=np.float32)

    # split
    if args.group_col:
        if args.group_col not in df.columns:
            raise KeyError(f"group_col '{args.group_col}' not in CSV")
        groups = df[args.group_col].astype(str).to_numpy()
        splits = group_kfold_indices(groups, n_splits=min(args.n_splits, len(np.unique(groups))), seed=args.seed)
    else:
        # random split into n_splits folds by index
        idx = np.arange(len(df))
        rng = np.random.RandomState(args.seed)
        rng.shuffle(idx)
        folds = np.array_split(idx, args.n_splits)
        splits = []
        for k in range(args.n_splits):
            te_idx = folds[k]
            tr_idx = np.concatenate([folds[j] for j in range(args.n_splits) if j != k])
            splits.append((tr_idx, te_idx))

    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    print("device:", device, "n_rows:", len(df), "base_dim:", Xb.shape[1], "rmsf_dim:", Xr.shape[1])
    print("group_col:", args.group_col or "(none)", "n_splits:", len(splits))

    modes = ["full", "no_rmsf", "shuffled_rmsf", "random_rmsf"]
    all_rows = []
    for fold, (tr_idx, te_idx) in enumerate(splits):
        ytr, yte = y[tr_idx], y[te_idx]
        Xb_tr, Xb_te = Xb[tr_idx], Xb[te_idx]
        Xr_tr, Xr_te = Xr[tr_idx], Xr[te_idx]

        for mode in modes:
            # build features with fixed dim
            stats = None
            Xtr, stats = make_features(Xb_tr, Xr_tr, mode=mode, seed=args.seed + 1000*fold, train=True, train_stats=None)
            Xte, _     = make_features(Xb_te, Xr_te, mode=mode, seed=args.seed + 1000*fold, train=False, train_stats=stats)

            metrics, artifacts = train_one(
                Xtr, ytr, Xte, yte,
                d_hidden=args.hidden, depth=args.depth, dropout=args.dropout,
                epochs=args.epochs, batch=args.batch, lr=args.lr,
                seed=args.seed + 10_000*fold + (0 if mode == "full" else 123),
                device=device
            )

            row = {
                "fold": fold,
                "mode": mode,
                "n_train": int(len(tr_idx)),
                "n_test": int(len(te_idx)),
                "rmse": metrics["rmse"],
                "mae": metrics["mae"],
                "pearson": metrics["pearson"],
                "spearman": metrics["spearman"],
                "base_cols": json.dumps(args.base_cols),
                "rmsf_cols": json.dumps(rmsf_cols),
                "group_col": args.group_col or "",
                "seed": args.seed,
            }
            all_rows.append(row)
            print(f"[fold={fold}] {mode:12s} rmse={metrics['rmse']:.4f} mae={metrics['mae']:.4f} pearson={metrics['pearson']:.3f}")

            if args.save_models:
                mdir = out_dir / "models" / f"fold{fold:02d}" / mode
                mdir.mkdir(parents=True, exist_ok=True)
                torch.save({
                    "state_dict": artifacts["state_dict"],
                    "mu": artifacts["mu"],
                    "sd": artifacts["sd"],
                    "base_cols": args.base_cols,
                    "rmsf_cols": rmsf_cols,
                    "mode": mode,
                    "fold": fold,
                    "seed": args.seed,
                }, mdir / "mlp.pt")

    res = pd.DataFrame(all_rows)
    res.to_csv(out_dir / "ablation_metrics.csv", index=False)

    # summary
    summ = (res.groupby("mode")[["rmse","mae","pearson","spearman"]]
              .agg(["mean","std"])
              .reset_index())
    summ.to_csv(out_dir / "ablation_summary.csv", index=False)

    print("Wrote:", out_dir / "ablation_metrics.csv")
    print("Wrote:", out_dir / "ablation_summary.csv")


if __name__ == "__main__":
    import re
    main()


"""
python scripts/poc.py \
  --csv data/A6/out/a6_atlas_predictions/features_proaff_rmsf.csv \
  --y_col pKd_label \
  --base_cols pKa_pred \
  --group_col PEPseq \
  --n_splits 5 \
  --epochs 100 \
  --out_dir data/A6/out/a6_atlas_predictions/ablations_pep

"""
