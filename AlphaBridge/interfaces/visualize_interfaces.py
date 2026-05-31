"""
visualize_interfaces.py  (v2)
------------------------------
Epitope + paratope maps across antibodies.

  Epitope panel  : antigen residues coloured by who contacts them
                   ■ red    = VH only (chain A)
                   ■ green  = VL only (chain B)
                   ■ purple = both VH and VL
  Paratope panels: VH and VL residues renumbered to IMGT scheme via anarci
                   so CDR positions are comparable across antibodies

Requires: pandas, matplotlib, scipy, anarci

Usage:
    python visualize_interfaces.py \
        -i interfaces.csv \
        --root af3_outputs \
        --seed seed1 \
        --antigen_chain C \
        --vh_chain A \
        --vl_chain B \
        --cutoff 8.0 \
        --label_col sample \
        -o epitope_paratope.png
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap, BoundaryNorm
import numpy as np
import pandas as pd
from anarci import anarci


# ─────────────────────────────────────────────────────────────────────────────
# IMGT utilities
# ─────────────────────────────────────────────────────────────────────────────

def build_imgt_map(sequence: str, chain_type: str = "H") -> dict[int, str]:
    """
    Run anarci on a VH/VL sequence, return {seq_pos (1-indexed): imgt_label}.
    seq_pos matches the residue numbers in alphabridge_data.json (link_range).
    """
    results, _, _ = anarci([("ab", sequence)], scheme="imgt",
                            assign_germline=False, output=False)
    if results[0] is None:
        return {}

    numbering = results[0][0][0]   # first hit → numbering list
    mapping: dict[int, str] = {}
    seq_pos = 1
    for (pos, ins), aa in numbering:
        if aa != "-":
            mapping[seq_pos] = str(pos) + ins.strip()
            seq_pos += 1
    return mapping


def imgt_sort_key(label: str) -> tuple:
    """Sort IMGT labels numerically then by insertion letter: 111 < 111A < 111B."""
    num = int("".join(c for c in label if c.isdigit()))
    ins = "".join(c for c in label if c.isalpha())
    return (num, ins)


def expand_residues(res_str: str) -> list[int]:
    if not res_str or pd.isna(res_str):
        return []
    return [int(r) for r in str(res_str).split(",") if r.strip()]


# ─────────────────────────────────────────────────────────────────────────────
# Sequence extraction from alphabridge_data.json
# ─────────────────────────────────────────────────────────────────────────────

def load_sequences(json_path: Path, vh_chain: str, vl_chain: str) -> dict[str, str]:
    """Return {chain_id: sequence} for VH and VL from one alphabridge_data.json."""
    with open(json_path) as f:
        data = json.load(f)
    chains = {c["label_asym_id"]: c["sequence"]
              for c in data["structure"][0]["chains"]["polymer"]}
    seqs = {}
    for cid in [vh_chain, vl_chain]:
        if cid in chains:
            seqs[cid] = chains[cid]
        else:
            print(f"  [WARN] Chain {cid} not found in {json_path.name}")
    return seqs


def find_json(root: Path, seed: str, sample: str) -> Path | None:
    candidate = root / seed / sample / "AlphaBridge" / "alphabridge_data.json"
    if candidate.exists():
        return candidate
    # fallback: glob for case-insensitive folder match
    matches = list((root / seed).glob(f"*{sample}*/AlphaBridge/alphabridge_data.json"))
    return matches[0] if matches else None


# ─────────────────────────────────────────────────────────────────────────────
# Contact matrix builders
# ─────────────────────────────────────────────────────────────────────────────

def build_epitope_matrix(df: pd.DataFrame,
                          label_col: str,
                          antigen_chain: str,
                          vh_chain: str,
                          vl_chain: str) -> pd.DataFrame:
    """
    Returns a DataFrame with values:
        0 = no contact
        1 = VH only
        2 = VL only
        3 = both
    Rows = antibodies, columns = antigen residue positions (sorted).
    """
    antibodies = sorted(df[label_col].unique())
    all_residues: set[int] = set()

    def get_ag_residues(ab_df, ab_chain):
        res = set()
        m1 = (ab_df["chain_1"] == antigen_chain) & (ab_df["chain_2"] == ab_chain)
        m2 = (ab_df["chain_2"] == antigen_chain) & (ab_df["chain_1"] == ab_chain)
        for s in ab_df.loc[m1, "residues_1"]: res |= set(expand_residues(s))
        for s in ab_df.loc[m2, "residues_2"]: res |= set(expand_residues(s))
        return res

    # collect all residues across all antibodies
    for ab in antibodies:
        ab_df = df[df[label_col] == ab]
        all_residues |= get_ag_residues(ab_df, vh_chain)
        all_residues |= get_ag_residues(ab_df, vl_chain)

    cols = sorted(all_residues)
    matrix = pd.DataFrame(0, index=antibodies, columns=cols, dtype=int)

    for ab in antibodies:
        ab_df = df[df[label_col] == ab]
        vh_res = get_ag_residues(ab_df, vh_chain)
        vl_res = get_ag_residues(ab_df, vl_chain)
        for r in cols:
            in_vh = r in vh_res
            in_vl = r in vl_res
            if in_vh and in_vl:
                matrix.at[ab, r] = 3
            elif in_vh:
                matrix.at[ab, r] = 1
            elif in_vl:
                matrix.at[ab, r] = 2

    return matrix


def build_paratope_matrix(df: pd.DataFrame,
                           label_col: str,
                           ab_chain: str,
                           antigen_chain: str,
                           imgt_maps: dict[str, dict[int, str]]) -> pd.DataFrame:
    """
    Returns binary DataFrame: rows=antibodies, columns=IMGT labels.
    Only includes antibodies that have an IMGT map for ab_chain.
    """
    antibodies = sorted(df[label_col].unique())
    all_imgt: set[str] = set()

    ab_contacted: dict[str, set[str]] = {}
    for ab in antibodies:
        if ab not in imgt_maps:
            continue
        imgt_map = imgt_maps[ab]
        ab_df = df[df[label_col] == ab]

        contacted_raw: set[int] = set()
        m1 = (ab_df["chain_1"] == ab_chain) & (ab_df["chain_2"] == antigen_chain)
        m2 = (ab_df["chain_2"] == ab_chain) & (ab_df["chain_1"] == antigen_chain)
        for s in ab_df.loc[m1, "residues_1"]: contacted_raw |= set(expand_residues(s))
        for s in ab_df.loc[m2, "residues_2"]: contacted_raw |= set(expand_residues(s))

        contacted_imgt = {imgt_map[r] for r in contacted_raw if r in imgt_map}
        ab_contacted[ab] = contacted_imgt
        all_imgt |= contacted_imgt

    if not all_imgt:
        return pd.DataFrame()

    cols = sorted(all_imgt, key=imgt_sort_key)
    valid_abs = [ab for ab in antibodies if ab in ab_contacted]
    matrix = pd.DataFrame(0, index=valid_abs, columns=cols, dtype=int)
    for ab, imgt_residues in ab_contacted.items():
        for r in imgt_residues:
            matrix.at[ab, r] = 1

    return matrix


# ─────────────────────────────────────────────────────────────────────────────
# Plotting
# ─────────────────────────────────────────────────────────────────────────────

def plot_epitope(ax, matrix: pd.DataFrame, title: str, row_order: list[str]):
    """3-colour epitope heatmap: 0=white, 1=VH red, 2=VL green, 3=both purple."""
    if matrix.empty:
        ax.text(0.5, 0.5, "No contacts", ha="center", va="center",
                transform=ax.transAxes)
        ax.set_title(title, fontsize=11, fontweight="bold")
        return

    matrix = matrix.reindex(row_order)
    data = matrix.values
    n_rows, n_cols = data.shape

    cmap = ListedColormap(["#f7f7f7", "#d62728", "#2ca02c", "#9467bd"])
    norm = BoundaryNorm([-.5, .5, 1.5, 2.5, 3.5], cmap.N)

    ax.imshow(data, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")

    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(row_order, fontsize=max(6, min(9, 120 // n_rows)))

    step = max(1, n_cols // 60)
    ticks = list(range(0, n_cols, step))
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(matrix.columns[i]) for i in ticks],
                       rotation=90, fontsize=7)

    for y in np.arange(-0.5, n_rows, 1):
        ax.axhline(y, color="white", linewidth=0.5)

    ax.set_xlabel("Antigen residue position", fontsize=9)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=8)

    # contact count labels
    for i, row in enumerate(row_order):
        n = int((matrix.loc[row] > 0).sum())
        ax.text(n_cols + 0.3, i, f" {n}", va="center", fontsize=7, color="gray")


def plot_paratope(ax, matrix: pd.DataFrame, title: str, xlabel: str,
                  row_order: list[str], color: str):
    """Binary paratope heatmap with IMGT-labelled columns."""
    if matrix.empty:
        ax.text(0.5, 0.5, "No contacts\nor anarci failed",
                ha="center", va="center", transform=ax.transAxes, fontsize=9)
        ax.set_title(title, fontsize=11, fontweight="bold")
        return

    # Align rows to global row_order, fill missing with 0
    matrix = matrix.reindex(row_order).fillna(0).astype(int)
    data = matrix.values
    n_rows, n_cols = data.shape

    cmap = ListedColormap(["#f7f7f7", color])
    norm = BoundaryNorm([-.5, .5, 1.5], cmap.N)

    ax.imshow(data, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")

    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(row_order, fontsize=max(6, min(9, 120 // n_rows)))

    step = max(1, n_cols // 60)
    ticks = list(range(0, n_cols, step))
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(matrix.columns[i]) for i in ticks],
                       rotation=90, fontsize=7)

    for y in np.arange(-0.5, n_rows, 1):
        ax.axhline(y, color="white", linewidth=0.5)

    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_title(title, fontsize=11, fontweight="bold", pad=8)

    # IMGT CDR region shading — drawn as reference landmarks across the full axis.
    # We shade between the first and last column whose IMGT number falls in each
    # CDR range. If a CDR has no contacted residues in the matrix, we still draw
    # a thin bracket above the axis so the user knows that region exists.
    cdrs = {
        "H": [(26, 33, "H1"), (51, 57, "H2"), (96, 113, "H3")],
        "L": [(27, 32, "L1"), (50, 52, "L2"), (89, 97, "L3")],
    }
    chain_type = "H" if "VH" in title else "L"
    cols = list(matrix.columns)

    for cdr_start, cdr_end, cdr_name in cdrs[chain_type]:
        # Find columns that fall inside this CDR
        in_cdr = [i for i, c in enumerate(cols)
                  if cdr_start <= int("".join(d for d in c if d.isdigit()) or 0) <= cdr_end]

        if in_cdr:
            # Shade columns that are present
            ax.axvspan(min(in_cdr) - 0.5, max(in_cdr) + 0.5,
                       alpha=0.15, color="gold", zorder=0)
            ax.text((min(in_cdr) + max(in_cdr)) / 2, -1.2, cdr_name,
                    ha="center", va="top", fontsize=6.5, color="#b8860b",
                    fontweight="bold")
        else:
            # CDR exists but no contacts — draw a bracket above the plot
            # Find the insertion point in the sorted column list
            imgt_nums = [int("".join(d for d in c if d.isdigit()) or 0) for c in cols]
            # x position just before where CDR would start
            insert_x = next((i - 0.5 for i, n in enumerate(imgt_nums) if n > cdr_start),
                            len(cols) - 0.5)
            ax.annotate(f"{cdr_name}\n(no contacts)",
                        xy=(insert_x, 0), xytext=(insert_x, -0.8),
                        fontsize=5.5, color="#b8860b", ha="center", va="top",
                        arrowprops=dict(arrowstyle="-", color="#b8860b", lw=0.8))

    for i, row in enumerate(row_order):
        n = int(data[i].sum())
        ax.text(n_cols + 0.3, i, f" {n}", va="center", fontsize=7, color="gray")


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input",   required=True)
    parser.add_argument("--root",          required=True,
                        help="Root directory, e.g. af3_outputs")
    parser.add_argument("--seed",          default="seed1")
    parser.add_argument("--antigen_chain", default="C")
    parser.add_argument("--vh_chain",      default="A")
    parser.add_argument("--vl_chain",      default="B")
    parser.add_argument("--cutoff",        type=float, default=8.0)
    parser.add_argument("--label_col",     default="sample")
    parser.add_argument("-o", "--output",  default="epitope_paratope.png")
    args = parser.parse_args()

    # ── Load & filter CSV ──────────────────────────────────────────────────
    df = pd.read_csv(args.input)
    df = df[df["cutoff"] == args.cutoff].copy()
    if df.empty:
        print(f"[ERROR] No rows at cutoff={args.cutoff}", file=sys.stderr); sys.exit(1)

    # Keep only Ab↔Ag contacts (drop A-B)
    ab_chains = {args.vh_chain, args.vl_chain}
    ag_chain  = args.antigen_chain
    mask = df.apply(
        lambda r: (r["chain_1"] in ab_chains and r["chain_2"] == ag_chain) or
                  (r["chain_2"] in ab_chains and r["chain_1"] == ag_chain), axis=1)
    df = df[mask].copy()
    print(f"[INFO] {len(df)} rows after Ab↔Ag filter (cutoff={args.cutoff})")

    antibodies = sorted(df[args.label_col].unique())
    n_abs = len(antibodies)
    print(f"[INFO] {n_abs} antibodies: {antibodies}")

    # ── Build IMGT maps for every antibody ────────────────────────────────
    root = Path(args.root)
    imgt_vh: dict[str, dict[int, str]] = {}   # sample → {seq_pos: imgt_label}
    imgt_vl: dict[str, dict[int, str]] = {}

    print("\n[INFO] Running anarci...")
    for ab in antibodies:
        jf = find_json(root, args.seed, ab)
        if jf is None:
            print(f"  [WARN] JSON not found for {ab}, skipping IMGT numbering")
            continue
        seqs = load_sequences(jf, args.vh_chain, args.vl_chain)

        if args.vh_chain in seqs:
            m = build_imgt_map(seqs[args.vh_chain], "H")
            imgt_vh[ab] = m
            print(f"  {ab} VH: {len(m)} residues numbered")
        if args.vl_chain in seqs:
            m = build_imgt_map(seqs[args.vl_chain], "L")
            imgt_vl[ab] = m
            print(f"  {ab} VL: {len(m)} residues numbered")

    # ── Build matrices ─────────────────────────────────────────────────────
    epi_matrix = build_epitope_matrix(df, args.label_col,
                                       ag_chain, args.vh_chain, args.vl_chain)

    vh_matrix  = build_paratope_matrix(df, args.label_col,
                                        args.vh_chain, ag_chain, imgt_vh)

    vl_matrix  = build_paratope_matrix(df, args.label_col,
                                        args.vl_chain, ag_chain, imgt_vl)

    # ── Sort antibodies by epitope similarity ─────────────────────────────
    row_order = antibodies
    if n_abs > 2 and not epi_matrix.empty:
        try:
            from scipy.spatial.distance import pdist
            from scipy.cluster.hierarchy import linkage, leaves_list
            binary = (epi_matrix.values > 0).astype(float)
            dist = pdist(binary, metric="jaccard")
            dist = np.nan_to_num(dist)
            order = leaves_list(linkage(dist, method="average"))
            row_order = [epi_matrix.index[i] for i in order]
        except Exception:
            pass

    # ── Plot ───────────────────────────────────────────────────────────────
    epi_w = max(1, len(epi_matrix.columns) if not epi_matrix.empty else 1)
    vh_w  = max(1, len(vh_matrix.columns)  if not vh_matrix.empty  else 1)
    vl_w  = max(1, len(vl_matrix.columns)  if not vl_matrix.empty  else 1)

    fig_h = max(4, 0.35 * n_abs + 3)
    fig, axes = plt.subplots(
        1, 3, figsize=(max(16, (epi_w + vh_w + vl_w) * 0.2 + 6), fig_h),
        gridspec_kw={"width_ratios": [epi_w, vh_w, vl_w]}
    )

    fig.suptitle(
        f"Interface maps  —  cutoff {args.cutoff} Å  |  "
        f"antigen: {ag_chain}   VH: {args.vh_chain}   VL: {args.vl_chain}",
        fontsize=12, fontweight="bold", y=1.02
    )

    plot_epitope(axes[0], epi_matrix,
                 title=f"Epitope  (antigen chain {ag_chain})",
                 row_order=row_order)

    plot_paratope(axes[1], vh_matrix,
                  title=f"Paratope VH  (chain {args.vh_chain}, IMGT)",
                  xlabel="IMGT position",
                  row_order=row_order,
                  color="#d62728")

    plot_paratope(axes[2], vl_matrix,
                  title=f"Paratope VL  (chain {args.vl_chain}, IMGT)",
                  xlabel="IMGT position",
                  row_order=row_order,
                  color="#2ca02c")

    # Legend
    handles = [
        mpatches.Patch(color="#d62728", label=f"VH (chain {args.vh_chain}) only"),
        mpatches.Patch(color="#2ca02c", label=f"VL (chain {args.vl_chain}) only"),
        mpatches.Patch(color="#9467bd", label="Both VH + VL"),
        mpatches.Patch(color="#f7f7f7", ec="lightgray", label="No contact"),
        mpatches.Patch(color="gold",    alpha=0.4, label="CDR region (IMGT)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8,
               bbox_to_anchor=(0.5, -0.06), frameon=False)

    plt.tight_layout()
    out = Path(args.output)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"\n[OK] → {out}")

    # ── Text summary ───────────────────────────────────────────────────────
    if not epi_matrix.empty:
        print(f"\n--- Epitope frequency (antigen residues, n={n_abs} antibodies) ---")
        contact_any = (epi_matrix > 0).sum(axis=0).sort_values(ascending=False)
        vh_only     = (epi_matrix == 1).sum(axis=0)
        vl_only     = (epi_matrix == 2).sum(axis=0)
        both        = (epi_matrix == 3).sum(axis=0)
        for res in contact_any.head(20).index:
            bar = "█" * contact_any[res] + "░" * (n_abs - contact_any[res])
            tag = []
            if vh_only[res]: tag.append(f"VH×{vh_only[res]}")
            if vl_only[res]: tag.append(f"VL×{vl_only[res]}")
            if both[res]:    tag.append(f"both×{both[res]}")
            print(f"  Ag {res:>4d}  [{bar}]  {contact_any[res]}/{n_abs}  ({', '.join(tag)})")


if __name__ == "__main__":
    main()
