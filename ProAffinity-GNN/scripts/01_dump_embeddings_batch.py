#!/usr/bin/env python3
from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pandas as pd
from tqdm import tqdm

# ---------- inputs ----------
MAP_CSV = Path("data/A6/out/a6_atlas_pdbqt_map.csv")

# Save embeddings HERE (absolute path to avoid cwd confusion)
OUT_DIR = Path("data/A6/out/embeddings").resolve()
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Inference script lives here
INFER_DIR = Path("/workspace/ProAffinity-GNN/ProAffinity-GNN_inference").resolve()
INFER_PY  = (INFER_DIR / "ProAffinity-GNN_inference.py").resolve()

DEFAULT_C_ARG = "DE,AC"  # must be exactly 2 groups: "TCRGROUP,PARTNERGROUP"

LOG_PATH = (OUT_DIR / "dump_embeddings.log").resolve()

def log(msg: str) -> None:
    print(msg, flush=True)
    with LOG_PATH.open("a") as f:
        f.write(msg + "\n")

def run_one(pdbqt_path: Path, c_arg: str, emb_out: Path) -> tuple[float, str]:
    # Run with cwd=INFER_DIR so inference behaves consistently.
    cmd = [
        "python", str(INFER_PY),
        "-f", str(pdbqt_path.resolve()),
        "-c", c_arg,
        "--dump_emb",
        "--emb_out", str(emb_out.resolve()),
    ]
    out = subprocess.check_output(
        cmd,
        text=True,
        stderr=subprocess.STDOUT,
        cwd=str(INFER_DIR),
    )
    m = re.search(r"pKa:\s*([0-9.]+)", out)
    if not m:
        raise RuntimeError(f"Could not parse pKa. Output head:\n{out[:1500]}")
    return float(m.group(1)), out

def main():
    LOG_PATH.write_text("")  # reset log

    if not MAP_CSV.exists():
        raise FileNotFoundError(f"Missing {MAP_CSV}")
    if not INFER_PY.exists():
        raise FileNotFoundError(f"Missing {INFER_PY}")

    log(f"[paths] MAP_CSV={MAP_CSV.resolve()}")
    log(f"[paths] INFER_PY={INFER_PY}")
    log(f"[paths] INFER_DIR={INFER_DIR}")
    log(f"[paths] OUT_DIR={OUT_DIR}")

    df = pd.read_csv(MAP_CSV)

    # Required columns
    need = ["row_id", "selected_pdbqt_path"]
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise KeyError(f"MAP_CSV missing columns: {missing}. Have: {list(df.columns)}")

    use_c_arg = "c_arg" in df.columns

    ok = 0
    fail = 0
    skipped_missing = 0

    for _, r in tqdm(df.iterrows(), total=len(df), desc="dump embeddings"):
        row_id = int(r["row_id"])
        pdbqt_s = str(r["selected_pdbqt_path"]).strip()

        if not pdbqt_s or pdbqt_s.lower() == "nan":
            skipped_missing += 1
            continue

        pdbqt = Path(pdbqt_s)
        if not pdbqt.exists():
            fail += 1
            log(f"[fail] row_id={row_id} missing_pdbqt={pdbqt}")
            continue

        c_arg = DEFAULT_C_ARG
        if use_c_arg:
            cand = str(r["c_arg"]).strip()
            if cand and cand.lower() != "nan":
                c_arg = cand

        # Important: ensure exactly 2 groups like "DE,AC"
        if c_arg.count(",") != 1:
            fail += 1
            log(f"[fail] row_id={row_id} bad_c_arg={c_arg!r} (must be like 'DE,AC')")
            continue

        pdbqt_stem = pdbqt.stem
        emb_out = OUT_DIR / f"{pdbqt_stem}.pt"

        # Don’t silently skip: log if already exists
        if emb_out.exists():
            ok += 1
            continue

        try:
            pka, raw = run_one(pdbqt, c_arg, emb_out)
            # Verify write happened
            if not emb_out.exists():
                fail += 1
                log(f"[fail] row_id={row_id} pka={pka:.3f} BUT no file written: {emb_out}")
                log(f"[stdout-head]\n{raw[:1200]}\n[/stdout-head]")
                continue

            ok += 1
            log(f"[ok] row_id={row_id} stem={pdbqt.stem} pKa={pka:.3f} saved={emb_out.name}")

        except subprocess.CalledProcessError as e:
            fail += 1
            log(f"[fail] row_id={row_id} stem={pdbqt.stem} cmd_err_exit={e.returncode}")
            log(f"[stdout-head]\n{(e.output or '')[:2000]}\n[/stdout-head]")
        except Exception as e:
            fail += 1
            log(f"[fail] row_id={row_id} stem={pdbqt.stem} err={e}")

    log(f"[done] ok={ok} fail={fail} skipped_missing_path={skipped_missing} out_dir={OUT_DIR}")
    log(f"[note] If ok=0, inspect {LOG_PATH} for the real error messages.")

if __name__ == "__main__":
    main()