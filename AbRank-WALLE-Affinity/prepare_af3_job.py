#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd


AA_VALID = set("ACDEFGHIKLMNPQRSTVWY")  # 20 standard amino acids


def clean_seq(seq: str) -> str:
    if seq is None:
        return ""
    s = str(seq).upper()
    s = re.sub(r"\s+", "", s)  # remove whitespace
    return s


def validate_seq(seq: str, label: str) -> None:
    if not seq:
        raise ValueError(f"{label}: empty sequence")
    bad = sorted(set(seq) - AA_VALID)
    if bad:
        raise ValueError(f"{label}: invalid amino acid letters found: {bad}")


def sanitize_filename(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.]+", "_", name)
    return s[:120] if len(s) > 120 else s


def mk_af3_input(name: str, chains: List[Tuple[str, str]], seeds: List[int]) -> Dict:
    return {
        "name": name,
        "sequences": [{"protein": {"id": cid, "sequence": seq}} for cid, seq in chains],
        "modelSeeds": seeds,
        "dialect": "alphafold3",
        "version": 1,
    }


def extract_gsrs_heavy_light(gsrs_obj: Dict, heavy_subunit: int = 1, light_subunit: int = 3) -> Tuple[str, str]:
    H = ""
    L = ""
    for s in gsrs_obj.get("protein", {}).get("subunits", []):
        if s.get("subunitIndex") == heavy_subunit:
            H = s.get("sequence", "")
        if s.get("subunitIndex") == light_subunit:
            L = s.get("sequence", "")
    return clean_seq(H), clean_seq(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True, help="Path to bcr_cdr_vj_summary_filtered.csv")
    ap.add_argument("--outdir", required=True, help="Output folder for AF3 input JSONs")
    ap.add_argument("--n_csv", type=int, default=15, help="How many rows from CSV to export")
    ap.add_argument("--csv_ids", default="", help="Optional comma separated list of Ids to export instead of first N")
    ap.add_argument("--gsrs_json", nargs="*", default=[], help="Paths to GSRS antibody JSON files")
    ap.add_argument("--seeds", default="1", help="Comma separated random seeds, example: 1,2,3")
    ap.add_argument("--use_full_from_gsrs", action="store_true",
                    help="If set, GSRS inputs use full heavy and light sequences. Default is full as well.")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    input_dir = outdir / "input_json"
    input_dir.mkdir(parents=True, exist_ok=True)

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    if not seeds:
        raise ValueError("Provide at least one seed via --seeds")

    df = pd.read_csv(args.csv, dtype=str)

    if args.csv_ids.strip():
        wanted = {x.strip() for x in args.csv_ids.split(",") if x.strip()}
        df_sel = df[df["Id"].astype(str).isin(wanted)].copy()
    else:
        df_sel = df.head(args.n_csv).copy()

    manifest_rows = []

    # 1) From CSV, use VH and VL variable domains
    for i, row in df_sel.reset_index(drop=True).iterrows():
        rid = str(row.get("Id", f"row{i}"))
        vh = clean_seq(row.get("H_variable", ""))
        vl = clean_seq(row.get("L_variable", ""))

        validate_seq(vh, f"CSV {rid} H_variable")
        validate_seq(vl, f"CSV {rid} L_variable")

        name = f"csv_{i+1:02d}_{rid}"
        fn = sanitize_filename(name) + ".json"
        fold_input = mk_af3_input(name=name, chains=[("H", vh), ("L", vl)], seeds=seeds)

        (input_dir / fn).write_text(json.dumps(fold_input, indent=2))

        manifest_rows.append({
            "source": "csv",
            "Id": rid,
            "name": name,
            "json_file": f"input_json/{fn}",
            "H_len": len(vh),
            "L_len": len(vl),
            "seeds": ",".join(map(str, seeds)),
        })

    # 2) From GSRS JSONs, use heavy subunitIndex 1 and light subunitIndex 3
    for jp in args.gsrs_json:
        p = Path(jp)
        obj = json.loads(p.read_text())

        H, L = extract_gsrs_heavy_light(obj, heavy_subunit=1, light_subunit=3)
        validate_seq(H, f"GSRS {p.name} heavy")
        validate_seq(L, f"GSRS {p.name} light")

        name = f"gsrs_{p.stem}"
        fn = sanitize_filename(name) + ".json"
        fold_input = mk_af3_input(name=name, chains=[("H", H), ("L", L)], seeds=seeds)

        (input_dir / fn).write_text(json.dumps(fold_input, indent=2))

        manifest_rows.append({
            "source": "gsrs_json",
            "Id": "",
            "name": name,
            "json_file": f"input_json/{fn}",
            "H_len": len(H),
            "L_len": len(L),
            "seeds": ",".join(map(str, seeds)),
        })

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(outdir / "manifest.csv", index=False)

    print(f"Wrote {len(manifest_rows)} AF3 inputs into: {input_dir}")
    print(f"Manifest: {outdir / 'manifest.csv'}")


if __name__ == "__main__":
    main()