#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
from typing import Dict, List, Tuple, Any

import pandas as pd


# AlphaFold Server protein chains accept only 20 standard amino acids
AA_VALID = set("ACDEFGHIKLMNPQRSTVWY")


def clean_seq(seq: Any) -> str:
    if seq is None:
        return ""
    s = str(seq).upper()
    s = re.sub(r"\s+", "", s)
    return s


def validate_aa(seq: str, label: str) -> None:
    if not seq:
        raise ValueError(f"{label}: empty sequence")
    bad = sorted(set(seq) - AA_VALID)
    if bad:
        raise ValueError(f"{label}: invalid amino acid letters {bad}")


def sanitize_name(x: str, max_len: int = 180) -> str:
    x = re.sub(r"[^A-Za-z0-9_.]+", "_", str(x).strip())
    return x[:max_len] if len(x) > max_len else x


def read_single_fasta(fasta_path: str) -> str:
    """
    Read a FASTA file and return a single concatenated sequence.
    Raises if multiple FASTA records are present.
    """
    p = Path(fasta_path)
    if not p.exists():
        raise FileNotFoundError(f"FASTA not found: {fasta_path}")

    n_headers = 0
    seq_chunks: List[str] = []

    with p.open("r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                n_headers += 1
                if n_headers > 1:
                    raise ValueError(
                        f"{fasta_path} contains multiple FASTA records. "
                        "Please provide a single antigen sequence FASTA."
                    )
                continue
            seq_chunks.append(line)

    if n_headers == 0:
        # Support plain sequence file, but FASTA is preferred
        seq = clean_seq("".join(seq_chunks))
    else:
        seq = clean_seq("".join(seq_chunks))

    return seq


def get_json_display_name(obj: Dict, fallback: str) -> str:
    for n in obj.get("names", []):
        if n.get("displayName") and n.get("name"):
            return str(n["name"])
    if obj.get("approvalID"):
        return str(obj["approvalID"])
    return fallback


def get_json_unii(obj: Dict) -> str:
    for c in obj.get("codes", []):
        if c.get("codeSystem") == "FDA UNII" and c.get("code"):
            return str(c["code"])
    return str(obj.get("approvalID", ""))


def get_subunit_seq(obj: Dict, subunit_index: int) -> str:
    for s in obj.get("protein", {}).get("subunits", []):
        if s.get("subunitIndex") == subunit_index:
            return clean_seq(s.get("sequence", ""))
    return ""


def make_server_job(
    name: str,
    heavy_seq: str,
    light_seq: str,
    antigen_seq: str | None = None,
    antigen_count: int = 1,
    model_seeds: List[str] | None = None,
    max_template_date: str | None = None,
    use_structure_template: bool | None = None,
) -> Dict:
    """
    AlphaFold Server job schema (alphafoldserver dialect, version 1)
    """
    h_chain: Dict[str, Any] = {"sequence": heavy_seq, "count": 1}
    l_chain: Dict[str, Any] = {"sequence": light_seq, "count": 1}

    if max_template_date:
        h_chain["maxTemplateDate"] = max_template_date
        l_chain["maxTemplateDate"] = max_template_date

    if use_structure_template is not None:
        h_chain["useStructureTemplate"] = bool(use_structure_template)
        l_chain["useStructureTemplate"] = bool(use_structure_template)

    seq_entries: List[Dict[str, Any]] = [
        {"proteinChain": h_chain},
        {"proteinChain": l_chain},
    ]

    if antigen_seq:
        a_chain: Dict[str, Any] = {
            "sequence": antigen_seq,
            "count": int(antigen_count),
        }
        if max_template_date:
            a_chain["maxTemplateDate"] = max_template_date
        if use_structure_template is not None:
            a_chain["useStructureTemplate"] = bool(use_structure_template)
        seq_entries.append({"proteinChain": a_chain})

    return {
        "name": name,
        # AlphaFold Server README recommends [] so server assigns one random seed
        "modelSeeds": model_seeds if model_seeds is not None else [],
        "sequences": seq_entries,
        "dialect": "alphafoldserver",
        "version": 1,
    }


def chunk_list(xs: List[Any], n: int) -> List[List[Any]]:
    if n <= 0:
        return [xs]
    return [xs[i:i + n] for i in range(0, len(xs), n)]


def write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2))


def main():
    ap = argparse.ArgumentParser(
        description="Prepare AlphaFold Server JSON batch jobs from CSV and GSRS antibody JSONs."
    )

    # CSV inputs
    ap.add_argument("--csv", required=True, help="Path to bcr_cdr_vj_summary_filtered.csv")
    ap.add_argument("--outdir", required=True, help="Output directory")
    ap.add_argument("--n_csv", type=int, default=18, help="Number of CSV rows to include if --csv_ids not set")
    ap.add_argument("--csv_ids", default="", help="Comma separated Ids to include instead of first N rows")
    ap.add_argument("--csv_id_col", default="Id", help="CSV ID column")
    ap.add_argument("--csv_h_col", default="H_variable", help="CSV heavy chain sequence column")
    ap.add_argument("--csv_l_col", default="L_variable", help="CSV light chain sequence column")

    # GSRS JSON inputs
    ap.add_argument("--gsrs_json", nargs="*", default=[], help="Paths to GSRS antibody JSON files")
    ap.add_argument("--gsrs_h_subunit", type=int, default=1, help="GSRS heavy subunit index")
    ap.add_argument("--gsrs_l_subunit", type=int, default=3, help="GSRS light subunit index")
    ap.add_argument(
        "--gsrs_mode",
        choices=["full_hl", "variable_only"],
        default="variable_only",
        help="GSRS sequence mode: full_hl or variable_only (slices to 118/113 aa)",
    )

    # Optional antigen
    ap.add_argument("--antigen_fasta", default="", help="Optional antigen FASTA to add as third protein chain")
    ap.add_argument("--antigen_count", type=int, default=1, help="Antigen copy number (default 1)")

    # AlphaFold Server options
    ap.add_argument("--batch_size", type=int, default=30, help="Jobs per batch JSON")
    ap.add_argument(
        "--model_seeds",
        default="1",
        help='Comma separated uint32 seed strings, example "1593933729,4273". Default empty -> []',
    )
    ap.add_argument("--max_template_date", default="", help="Optional YYYY-MM-DD template cutoff")
    ap.add_argument("--disable_templates", action="store_true", help="Set useStructureTemplate=false")

    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    model_seeds = [s.strip() for s in args.model_seeds.split(",") if s.strip()]
    max_template_date = args.max_template_date.strip() or None
    use_structure_template = False if args.disable_templates else None

    # Optional antigen sequence
    antigen_seq: str | None = None
    if args.antigen_fasta.strip():
        antigen_seq = read_single_fasta(args.antigen_fasta)
        validate_aa(antigen_seq, f"Antigen FASTA {args.antigen_fasta}")

    # Load CSV
    df = pd.read_csv(args.csv, dtype=str).fillna("")

    for col in [args.csv_id_col, args.csv_h_col, args.csv_l_col]:
        if col not in df.columns:
            raise KeyError(f"CSV missing required column: {col}")

    # Select CSV rows
    if args.csv_ids.strip():
        wanted = [x.strip() for x in args.csv_ids.split(",") if x.strip()]
        df_sel = df[df[args.csv_id_col].astype(str).isin(wanted)].copy()
    else:
        df_sel = df.head(args.n_csv).copy()

    jobs: List[Dict[str, Any]] = []
    manifest_rows: List[Dict[str, Any]] = []

    # 1) CSV -> AF Server jobs (typically VH + VL)
    for i, row in df_sel.reset_index(drop=True).iterrows():
        rid = str(row[args.csv_id_col]).strip() or f"row{i+1}"
        H = clean_seq(row[args.csv_h_col])
        L = clean_seq(row[args.csv_l_col])

        validate_aa(H, f"CSV {rid} heavy ({args.csv_h_col})")
        validate_aa(L, f"CSV {rid} light ({args.csv_l_col})")

        job_name = sanitize_name(f"csv_{i+1:02d}_{rid}")

        job = make_server_job(
            name=job_name,
            heavy_seq=H,
            light_seq=L,
            antigen_seq=antigen_seq,
            antigen_count=args.antigen_count,
            model_seeds=model_seeds,
            max_template_date=max_template_date,
            use_structure_template=use_structure_template,
        )
        jobs.append(job)

        manifest_rows.append(
            {
                "source": "csv",
                "job_name": job_name,
                "Id": rid,
                "H_len": len(H),
                "L_len": len(L),
                "A_len": len(antigen_seq) if antigen_seq else 0,
                "seq_type": f"{args.csv_h_col}+{args.csv_l_col}" + ("+antigen" if antigen_seq else ""),
                "notes": "",
            }
        )

    # 2) GSRS JSON -> AF Server jobs
    for jp in args.gsrs_json:
        p = Path(jp)
        obj = json.loads(p.read_text())

        H = get_subunit_seq(obj, args.gsrs_h_subunit)
        L = get_subunit_seq(obj, args.gsrs_l_subunit)

        if args.gsrs_mode == "variable_only":
            # Common mAb GSRS records often annotate VH and VL as the first variable-domain spans.
            # For your earlier GSRS examples, this matched 118 aa (VH) and 113 aa (VL).
            H = H[:118]
            L = L[:113]

        validate_aa(H, f"GSRS {p.name} heavy subunit {args.gsrs_h_subunit}")
        validate_aa(L, f"GSRS {p.name} light subunit {args.gsrs_l_subunit}")

        label = get_json_display_name(obj, p.stem)
        unii = get_json_unii(obj)

        job_name = sanitize_name(f"gsrs_{p.stem}")

        job = make_server_job(
            name=job_name,
            heavy_seq=H,
            light_seq=L,
            antigen_seq=antigen_seq,
            antigen_count=args.antigen_count,
            model_seeds=model_seeds,
            max_template_date=max_template_date,
            use_structure_template=use_structure_template,
        )
        jobs.append(job)

        manifest_rows.append(
            {
                "source": "gsrs_json",
                "job_name": job_name,
                "Id": unii,
                "H_len": len(H),
                "L_len": len(L),
                "A_len": len(antigen_seq) if antigen_seq else 0,
                "seq_type": ("full_hl" if args.gsrs_mode == "full_hl" else "variable_only")
                           + ("+antigen" if antigen_seq else ""),
                "notes": f"{p.name} | {label}",
            }
        )

    # Write combined JSON
    write_json(outdir / "all_jobs.json", jobs)

    # Write daily batch JSONs
    batch_dir = outdir / "batches"
    batch_dir.mkdir(parents=True, exist_ok=True)
    job_batches = chunk_list(jobs, args.batch_size)
    for i, batch in enumerate(job_batches, start=1):
        write_json(batch_dir / f"day_{i:02d}.json", batch)

    # Write manifest
    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(outdir / "manifest.csv", index=False)

    # Write submit order
    with (outdir / "submit_order.txt").open("w") as f:
        for i, job in enumerate(jobs, start=1):
            f.write(f"{i:03d}\t{job['name']}\n")

    # Write a short README
    with (outdir / "README.txt").open("w") as f:
        f.write("AlphaFold Server job package\n")
        f.write(f"Total jobs: {len(jobs)}\n")
        f.write(f"Batches: {len(job_batches)} (batch_size={args.batch_size})\n")
        f.write(f"Antigen included: {'yes' if antigen_seq else 'no'}\n")
        if antigen_seq:
            f.write(f"Antigen length: {len(antigen_seq)}\n")
            f.write(f"Antigen count: {args.antigen_count}\n")
        f.write("\nFiles:\n")
        f.write("  all_jobs.json\n")
        f.write("  batches/day_XX.json\n")
        f.write("  manifest.csv\n")
        f.write("  submit_order.txt\n")

    print(f"Prepared {len(jobs)} AlphaFold Server jobs")
    print(f"Combined JSON: {outdir / 'all_jobs.json'}")
    print(f"Batches: {len(job_batches)} in {batch_dir}")
    print(f"Manifest: {outdir / 'manifest.csv'}")
    if antigen_seq:
        print(f"Antigen FASTA included, length={len(antigen_seq)}")
    else:
        print("No antigen FASTA included")

if __name__ == "__main__":
    main()
