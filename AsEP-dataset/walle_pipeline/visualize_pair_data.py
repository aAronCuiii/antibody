#!/usr/bin/env python3
"""
Visualize the structure-derived antibody-antigen graph from an mmCIF input.

Unlike the full inference path, this script does not load AntiBERTy or ESM2.
It only performs structure-based preprocessing:
- chain extraction from mmCIF
- antibody CDR selection from the CDR CSV
- antigen surface selection from DSSP RSA
- graph edge construction

example usage:

python -m walle_pipeline.visualize_pair_data \
  --mmcif af3_outputs/seed1/csv_01_aatcggtgtgcatcta_e38_b/fold_csv_01_aatcggtgtgcatcta_e38_b_model_0.cif \
  --output sample_graph.png \
  --ab-chains A B \
  --ag-chains C \
  --label-nodes

"""

import argparse
import re
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select
from torch_geometric.data import Batch as PygBatch
from torch_geometric.utils import dense_to_sparse

from asep.data.graph_pair import PairData
from asep.preprocess import (
    GRAPHEIN_CFG,
    generate_bipartite_adj_matrix_placeholder,
    generate_intra_graph_adj,
    process_graph,
    read_pdb_as_graph,
)


_NODEID_RE = re.compile(r"^([A-Za-z0-9])[:_](\d+)(?::([^:]+))?$")
AA3_TO_AA1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


def three_to_one(resname: str) -> str:
    return AA3_TO_AA1.get(str(resname).strip().upper(), "X")


def node_id_to_key(
    node_id: str,
    chain_fallback=None,
    residue_number_fallback=None,
) -> Tuple[str, int, str]:
    s = str(node_id)
    match = _NODEID_RE.match(s)
    if match:
        chain_id = match.group(1)
        resseq = int(match.group(2))
        icode = match.group(3)
        icode = (str(icode).strip() if icode is not None else "") or " "
        return (chain_id, resseq, icode)
    if chain_fallback is not None and residue_number_fallback is not None:
        return (str(chain_fallback), int(residue_number_fallback), " ")
    raise ValueError(f"Unrecognized node_id format: {s}")


def build_seq_and_keys_from_pdb(
    pdb_path: Path, chain_ids: List[str]
) -> Tuple[str, List[Tuple[str, int, str]]]:
    structure = PDBParser(QUIET=True).get_structure("x", str(pdb_path))
    model = structure[0]

    seq_chars: List[str] = []
    keys: List[Tuple[str, int, str]] = []
    for chain in model:
        if chain.id not in chain_ids:
            continue
        for residue in chain:
            if residue.id[0] != " ":
                continue
            resseq = int(residue.id[1])
            icode = (residue.id[2] or " ").strip() or " "
            keys.append((chain.id, resseq, icode))
            seq_chars.append(three_to_one(residue.resname))

    return "".join(seq_chars), keys


def find_subseq_positions(full_seq: str, subseq: str) -> List[int]:
    if not subseq:
        return []
    out: List[int] = []
    start = 0
    while True:
        pos = full_seq.find(subseq, start)
        if pos < 0:
            break
        out.extend(range(pos, pos + len(subseq)))
        start = pos + 1
    return out


def get_antibody_id_from_filename(mmcif_path: Path) -> str:
    stem = mmcif_path.stem
    stem = re.sub(r"_model_\d+$", "", stem)
    stem = stem.replace("fold_", "")
    if "gsrs" in stem:
        stem = stem.replace("gsrs_", "")
    parts = stem.split("_")
    for idx, part in enumerate(parts):
        if len(part) >= 8 and part.islower():
            return "_".join(parts[idx:]).upper()
    raise ValueError(
        f"Could not infer antibody id from filename: {mmcif_path.name}. "
        "Pass --antibody-id for non-AF3 naming schemes."
    )


def get_cdr_sequences(cdr_df: pd.DataFrame, antibody_id: str) -> Dict[str, str]:
    id_cols = [c for c in cdr_df.columns if c.lower() in ("antibody_id", "id", "ab_id")]
    if not id_cols:
        raise ValueError(f"Cannot find an antibody id column in CSV. Columns: {list(cdr_df.columns)}")
    id_col = id_cols[0]
    hit = cdr_df[cdr_df[id_col].astype(str).str.upper() == str(antibody_id).upper()]
    if len(hit) == 0:
        raise ValueError(f"Antibody id not found in CDR CSV: {antibody_id}")
    row = hit.iloc[0].to_dict()
    return {
        key: str(row.get(key, "")).strip() if pd.notna(row.get(key, "")) else ""
        for key in ["H_CDR1", "H_CDR2", "H_CDR3", "L_CDR1", "L_CDR2", "L_CDR3"]
    }


def add_cdr_annotations(
    df: pd.DataFrame,
    antibody_id: str,
    cdr_df: pd.DataFrame,
    ab_chain_seqs: Dict[str, str],
    chain_offsets: Dict[str, int],
    antibody_chains: List[str],
) -> pd.DataFrame:
    if len(antibody_chains) < 2:
        raise ValueError("Expected antibody_chains = [heavy_chain, light_chain]")
    heavy_chain, light_chain = antibody_chains[0], antibody_chains[1]
    cdr_seqs = get_cdr_sequences(cdr_df, antibody_id)

    cdr_positions = set()
    for key in ["H_CDR1", "H_CDR2", "H_CDR3"]:
        for pos in find_subseq_positions(ab_chain_seqs.get(heavy_chain, ""), cdr_seqs.get(key, "")):
            cdr_positions.add(chain_offsets[heavy_chain] + pos)
    for key in ["L_CDR1", "L_CDR2", "L_CDR3"]:
        for pos in find_subseq_positions(ab_chain_seqs.get(light_chain, ""), cdr_seqs.get(key, "")):
            cdr_positions.add(chain_offsets[light_chain] + pos)

    out = df.copy()
    out["is_cdr"] = out["seq_pos"].isin(cdr_positions)
    return out


def add_surface_annotations(df: pd.DataFrame, graph, rsa_threshold: float = 0.2) -> pd.DataFrame:
    if "dssp_df" not in graph.graph:
        raise ValueError("G.graph['dssp_df'] missing. Check mkdssp installation and Graphein config.")
    dssp_df = graph.graph["dssp_df"]
    if "rsa" not in dssp_df.columns:
        raise ValueError("dssp_df has no 'rsa' column. Check Graphein DSSP config.")
    surface_nodes = set(dssp_df.query(f"rsa > {rsa_threshold}").index.values)
    out = df.copy()
    out["is_surface"] = out["node_id"].isin(surface_nodes)
    return out


def convert_mmcif_to_pdb(mmcif_path: Path, pdb_path: Path, chains: List[str]) -> None:
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("complex", str(mmcif_path))

    class ChainSelect(Select):
        def __init__(self, chain_ids):
            self.chain_ids = set(chain_ids)

        def accept_chain(self, chain):
            return 1 if chain.id in self.chain_ids else 0

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb_path), ChainSelect(chains))


def read_graph_safely(pdb_path: Path, chain_ids: List[str]):
    # DSSP/mkdssp can emit a harmless mmCIF parse warning while probing input.
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message=r"parse error at line 1: This file does not seem to be an mmCIF file",
            category=UserWarning,
        )
        return read_pdb_as_graph(pdb_path, GRAPHEIN_CFG, chains=chain_ids)


def build_structure_only_pair_data(
    mmcif_path: Path,
    antibody_chains: List[str],
    antigen_chains: List[str],
    cdr_csv_path: str,
    antibody_id: Optional[str] = None,
    working_dir: Optional[Path] = None,
    rsa_threshold: float = 0.2,
):
    working_dir = working_dir or Path("./tmp_walle_conversion")
    working_dir.mkdir(parents=True, exist_ok=True)

    antibody_id = antibody_id or get_antibody_id_from_filename(mmcif_path)
    cdr_df = pd.read_csv(cdr_csv_path)

    pdb_ab = working_dir / f"{mmcif_path.stem}_ab.pdb"
    pdb_ag = working_dir / f"{mmcif_path.stem}_ag.pdb"
    convert_mmcif_to_pdb(mmcif_path, pdb_ab, antibody_chains)
    convert_mmcif_to_pdb(mmcif_path, pdb_ag, antigen_chains)

    graph_ab = read_graph_safely(pdb_ab, antibody_chains)
    graph_ag = read_graph_safely(pdb_ag, antigen_chains)

    df_ab = process_graph(graph_ab).drop_duplicates("node_id").reset_index(drop=True)
    df_ag = process_graph(graph_ag).drop_duplicates("node_id").reset_index(drop=True)

    structure_ab = PDBParser(QUIET=True).get_structure("ab", str(pdb_ab))
    ab_chain_seqs = {}
    for chain in structure_ab[0]:
        if chain.id in antibody_chains:
            ab_chain_seqs[chain.id] = "".join(
                [three_to_one(res.resname) for res in chain if res.id[0] == " "]
            )
    chain_offsets = {}
    offset = 0
    for chain_id in antibody_chains:
        chain_offsets[chain_id] = offset
        offset += len(ab_chain_seqs.get(chain_id, ""))

    _, ab_keys = build_seq_and_keys_from_pdb(pdb_ab, antibody_chains)
    _, ag_keys = build_seq_and_keys_from_pdb(pdb_ag, antigen_chains)
    ab_key_to_pos = {key: i for i, key in enumerate(ab_keys)}
    ag_key_to_pos = {key: i for i, key in enumerate(ag_keys)}

    df_ab["res_key"] = df_ab.apply(
        lambda row: node_id_to_key(row["node_id"], row.get("chain_id", None), row.get("residue_number", None)),
        axis=1,
    )
    df_ag["res_key"] = df_ag.apply(
        lambda row: node_id_to_key(row["node_id"], row.get("chain_id", None), row.get("residue_number", None)),
        axis=1,
    )
    df_ab["seq_pos"] = df_ab["res_key"].map(lambda key: ab_key_to_pos.get(key, -1))
    df_ag["seq_pos"] = df_ag["res_key"].map(lambda key: ag_key_to_pos.get(key, -1))

    df_ab = add_cdr_annotations(
        df=df_ab,
        antibody_id=antibody_id,
        cdr_df=cdr_df,
        ab_chain_seqs=ab_chain_seqs,
        chain_offsets=chain_offsets,
        antibody_chains=antibody_chains,
    )
    df_ag = add_surface_annotations(df_ag, graph_ag, rsa_threshold=rsa_threshold)

    df_ab_cdr = df_ab[df_ab["is_cdr"]].reset_index(drop=True)
    df_ag_surf = df_ag[df_ag["is_surface"]].reset_index(drop=True)

    if len(df_ab_cdr) == 0:
        raise ValueError("No CDR residues found for the selected antibody chains.")
    if len(df_ag_surf) == 0:
        raise ValueError("No surface residues found for the selected antigen chains.")

    df_ab_atoms = process_graph(graph_ab)
    df_ag_atoms = process_graph(graph_ag)
    keep_b = set(df_ab_cdr["node_id"].tolist())
    keep_g = set(df_ag_surf["node_id"].tolist())
    df_ab_atoms_sel = df_ab_atoms[df_ab_atoms["node_id"].isin(keep_b)].reset_index(drop=True)
    df_ag_atoms_sel = df_ag_atoms[df_ag_atoms["node_id"].isin(keep_g)].reset_index(drop=True)

    adj_b = generate_intra_graph_adj(df_ab_atoms_sel, coord_columns=["x_coord", "y_coord", "z_coord"])
    adj_g = generate_intra_graph_adj(df_ag_atoms_sel, coord_columns=["x_coord", "y_coord", "z_coord"])
    adj_bg = generate_bipartite_adj_matrix_placeholder(df_ab_cdr, df_ag_surf)

    edge_index_b, _ = dense_to_sparse(torch.from_numpy(adj_b.astype(np.float32)))
    edge_index_g, _ = dense_to_sparse(torch.from_numpy(adj_g.astype(np.float32)))
    edge_index_bg, _ = dense_to_sparse(torch.from_numpy(adj_bg.astype(np.float32)))

    # Dummy node features are enough for visualization.
    pair_data = PairData(
        x_b=torch.zeros((len(df_ab_cdr), 1), dtype=torch.float32),
        x_g=torch.zeros((len(df_ag_surf), 1), dtype=torch.float32),
        edge_index_b=edge_index_b.long(),
        edge_index_g=edge_index_g.long(),
        edge_index_bg=edge_index_bg.long(),
        abdbid=antibody_id,
    )
    pair_data.ab_residue_ids = df_ab_cdr["node_id"].astype(str).tolist()
    pair_data.ag_residue_ids = df_ag_surf["node_id"].astype(str).tolist()
    ab_coords = (
        df_ab_atoms_sel.groupby("node_id")[["x_coord", "y_coord", "z_coord"]]
        .mean()
        .reindex(pair_data.ab_residue_ids)
        .to_numpy(dtype=np.float32)
    )
    ag_coords = (
        df_ag_atoms_sel.groupby("node_id")[["x_coord", "y_coord", "z_coord"]]
        .mean()
        .reindex(pair_data.ag_residue_ids)
        .to_numpy(dtype=np.float32)
    )
    pair_data.ab_coords = torch.from_numpy(ab_coords)
    pair_data.ag_coords = torch.from_numpy(ag_coords)
    pair_data.source_mmcif = str(mmcif_path)
    return PygBatch.from_data_list([pair_data])


def _edge_index_to_pairs(edge_index) -> List[tuple[int, int]]:
    return list(zip(edge_index[0].tolist(), edge_index[1].tolist()))


def _label_values(values: Optional[Sequence[str]], fallback_prefix: str, count: int) -> List[str]:
    if values is None:
        return [f"{fallback_prefix}{i}" for i in range(count)]
    values = list(values)
    if len(values) != count:
        return [f"{fallback_prefix}{i}" for i in range(count)]
    return [str(v) for v in values]


def draw_pair_data_2d(
    pair_batch,
    output_path: Path,
    title: Optional[str] = None,
    label_nodes: bool = False,
    show_intra_edges: bool = False,
    show_bipartite_edges: bool = False,
    figsize: tuple[float, float] = (14, 10),
):
    edge_index_b = pair_batch.edge_index_b.cpu()
    edge_index_g = pair_batch.edge_index_g.cpu()
    edge_index_bg = pair_batch.edge_index_bg.cpu()

    nb = int(pair_batch.x_b.shape[0])
    ng = int(pair_batch.x_g.shape[0])
    ab_labels = _label_values(getattr(pair_batch, "ab_residue_ids", None), "B", nb)
    ag_labels = _label_values(getattr(pair_batch, "ag_residue_ids", None), "G", ng)

    intra_b_edges = [(f"b{u}", f"b{v}") for u, v in _edge_index_to_pairs(edge_index_b)]
    intra_g_edges = [(f"g{u}", f"g{v}") for u, v in _edge_index_to_pairs(edge_index_g)]
    bipartite_edges = [(f"b{u}", f"g{v}") for u, v in _edge_index_to_pairs(edge_index_bg)]

    plt.figure(figsize=figsize)
    ax = plt.gca()
    ax.set_title(title or f"Structure-Only Node View (Ab={nb}, Ag={ng})")

    x_ab = np.zeros(nb)
    y_ab = np.arange(nb)
    x_ag = np.full(ng, 3.5)
    y_ag = np.arange(ng)

    if show_intra_edges:
        for u, v in _edge_index_to_pairs(edge_index_b):
            ax.plot([x_ab[u], x_ab[v]], [y_ab[u], y_ab[v]], color="#d95f02", alpha=0.08, linewidth=0.6, zorder=1)
        for u, v in _edge_index_to_pairs(edge_index_g):
            ax.plot([x_ag[u], x_ag[v]], [y_ag[u], y_ag[v]], color="#1b9e77", alpha=0.08, linewidth=0.6, zorder=1)

    if show_bipartite_edges and len(bipartite_edges) > 0:
        for u, v in _edge_index_to_pairs(edge_index_bg):
            ax.plot([x_ab[u], x_ag[v]], [y_ab[u], y_ag[v]], color="#666666", alpha=0.15, linewidth=0.7, zorder=1)

    ax.scatter(x_ab, y_ab, color="#d95f02", s=18, alpha=0.95, zorder=2)
    ax.scatter(x_ag, y_ag, color="#1b9e77", s=18, alpha=0.95, zorder=2)

    if label_nodes:
        for i, label in enumerate(ab_labels):
            ax.text(x_ab[i] - 0.08, y_ab[i], label, ha="right", va="center", fontsize=6)
        for j, label in enumerate(ag_labels):
            ax.text(x_ag[j] + 0.08, y_ag[j], label, ha="left", va="center", fontsize=6)

    ax.text(0.0, 1.02, "Antibody (CDR nodes)", transform=ax.transAxes, ha="left", va="bottom", fontsize=10)
    ax.text(1.0, 1.02, "Antigen (surface nodes)", transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
    ax.set_xlim(-0.6, 4.1)
    ax.set_ylim(max(nb, ng), -1)
    ax.set_axis_off()
    plt.tight_layout()

    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()


def draw_pair_data_3d(
    pair_batch,
    output_path: Path,
    title: Optional[str] = None,
    label_nodes: bool = False,
    show_intra_edges: bool = False,
    show_bipartite_edges: bool = False,
    figsize: tuple[float, float] = (12, 10),
):
    edge_index_b = pair_batch.edge_index_b.cpu()
    edge_index_g = pair_batch.edge_index_g.cpu()
    edge_index_bg = pair_batch.edge_index_bg.cpu()
    ab_coords = pair_batch.ab_coords.cpu().numpy()
    ag_coords = pair_batch.ag_coords.cpu().numpy()
    ab_labels = _label_values(getattr(pair_batch, "ab_residue_ids", None), "B", len(ab_coords))
    ag_labels = _label_values(getattr(pair_batch, "ag_residue_ids", None), "G", len(ag_coords))

    fig = plt.figure(figsize=figsize)
    ax = fig.add_subplot(111, projection="3d")
    ax.set_title(title or f"Structure-Only 3D View (Ab={len(ab_coords)}, Ag={len(ag_coords)})")

    if show_intra_edges:
        for u, v in _edge_index_to_pairs(edge_index_b):
            pts = ab_coords[[u, v]]
            ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="#d95f02", alpha=0.18, linewidth=0.8)
        for u, v in _edge_index_to_pairs(edge_index_g):
            pts = ag_coords[[u, v]]
            ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="#1b9e77", alpha=0.18, linewidth=0.8)

    if show_bipartite_edges:
        for u, v in _edge_index_to_pairs(edge_index_bg):
            pts = np.vstack([ab_coords[u], ag_coords[v]])
            ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color="#666666", alpha=0.2, linewidth=0.8)

    ax.scatter(ab_coords[:, 0], ab_coords[:, 1], ab_coords[:, 2], color="#d95f02", s=26, alpha=0.95, label="Antibody (CDR)")
    ax.scatter(ag_coords[:, 0], ag_coords[:, 1], ag_coords[:, 2], color="#1b9e77", s=18, alpha=0.9, label="Antigen (surface)")

    if label_nodes:
        for i, label in enumerate(ab_labels):
            ax.text(ab_coords[i, 0], ab_coords[i, 1], ab_coords[i, 2], label, fontsize=6)
        for j, label in enumerate(ag_labels):
            ax.text(ag_coords[j, 0], ag_coords[j, 1], ag_coords[j, 2], label, fontsize=6)

    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.legend(loc="upper right")
    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()


def main():
    parser = argparse.ArgumentParser(description="Visualize structure-only PairData generated from mmCIF preprocessing")
    parser.add_argument("--mmcif", required=True, help="Path to input mmCIF/CIF file")
    parser.add_argument("--output", required=True, help="Output PNG path")
    parser.add_argument("--ab-chains", nargs="+", default=["A", "B"], help="Antibody chain IDs")
    parser.add_argument("--ag-chains", nargs="+", default=["C"], help="Antigen chain IDs")
    parser.add_argument("--antibody-id", help="Override antibody ID used for CDR lookup")
    parser.add_argument("--cdr-csv", default="bcr_cdr_vj_summary_filtered.csv", help="Path to antibody CDR CSV")
    parser.add_argument("--working-dir", help="Directory for temporary converted PDB files")
    parser.add_argument("--rsa-threshold", type=float, default=0.2, help="RSA threshold for defining antigen surface residues")
    parser.add_argument("--view", choices=["3d", "2d"], default="3d", help="Visualization mode")
    parser.add_argument("--label-nodes", action="store_true", help="Draw residue labels on nodes")
    parser.add_argument("--show-intra-edges", action="store_true", help="Overlay antibody/antigen intra-graph edges")
    parser.add_argument("--show-bipartite-edges", action="store_true", help="Overlay bipartite edges if present")
    parser.add_argument("--title", help="Optional custom figure title")
    args = parser.parse_args()

    pair_batch = build_structure_only_pair_data(
        mmcif_path=Path(args.mmcif),
        antibody_chains=args.ab_chains,
        antigen_chains=args.ag_chains,
        cdr_csv_path=args.cdr_csv,
        antibody_id=args.antibody_id,
        working_dir=Path(args.working_dir) if args.working_dir else None,
        rsa_threshold=args.rsa_threshold,
    )

    draw_fn = draw_pair_data_3d if args.view == "3d" else draw_pair_data_2d
    draw_fn(
        pair_batch=pair_batch,
        output_path=Path(args.output),
        title=args.title,
        label_nodes=args.label_nodes,
        show_intra_edges=args.show_intra_edges,
        show_bipartite_edges=args.show_bipartite_edges,
    )
    print(f"Saved graph visualization to {args.output}")


if __name__ == "__main__":
    main()
