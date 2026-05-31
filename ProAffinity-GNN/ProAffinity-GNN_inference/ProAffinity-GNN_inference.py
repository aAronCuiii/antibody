#!/usr/bin/env python3
from __future__ import annotations

import copy
import math
import re
import argparse
from itertools import chain
from pathlib import Path
from typing import Dict, List, Tuple, Any

import numpy as np
import torch
import torch.nn.functional as F
from torch_geometric.data import Data
from torch_geometric.loader import DataLoader
from torch_geometric.nn.models import AttentiveFP

# -------------------------
# Device
# -------------------------
DEVICE = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
print("USING DEVICE:", DEVICE, flush=True)

# -------------------------
# Amino acid map
# -------------------------
aminoacid_abbr = {
    "GLY": "G", "ALA": "A", "VAL": "V", "LEU": "L", "ILE": "I",
    "PHE": "F", "TRP": "W", "TYR": "Y", "ASP": "D", "ASN": "N",
    "GLU": "E", "LYS": "K", "GLN": "Q", "MET": "M", "SER": "S",
    "THR": "T", "CYS": "C", "PRO": "P", "HIS": "H", "ARG": "R",
    "UNK": "X"
}

# -------------------------
# Atom pair bins (FIXED: missing comma in your list)
# -------------------------
atom_pair = [
    "A_A", "A_C", "A_OA", "A_N", "A_NA", "A_SA", "A_HD",
    "C_C", "C_OA", "C_N", "C_NA", "C_SA", "C_HD",
    "OA_OA", "OA_N", "OA_NA", "OA_SA", "OA_HD",
    "N_N", "N_NA", "N_SA", "N_HD",
    "NA_NA", "NA_SA", "NA_HD",
    "SA_SA", "SA_HD",
    "HD_HD",
]
BIN_NUMBER = 10
TYPE_NUMBER = len(atom_pair)
INTER_DISTANCE = 6.0
INTRA_DISTANCE = 3.5

# -------------------------
# PDBQT residue parsing (robust; contiguous idx)
# -------------------------
def get_residue_chains_from_pdbqt(pdbqt_path: str, chain_group: str) -> Tuple[List[List[dict]], List[str]]:
    """
    Returns:
      residue_chain_list: list of chains; each chain is a list of residues (dict) with 'atoms', 'type', 'chain'
      chain_seqs: list of chain sequences (AA1) matching residue_chain_list order

    IMPORTANT: residues are filtered to those that have CA.
    """
    residue_chain_list: List[List[dict]] = []
    chain_seqs: List[str] = []

    # treat chain_group like "DE" -> iterate D then E
    chains = list(chain_group)
    if len(chains) == 0:
        return residue_chain_list, chain_seqs

    with open(pdbqt_path, "r", errors="ignore") as f:
        lines = f.readlines()

    for chain_id in chains:
        residuelist: List[dict] = []
        atomlist: List[dict] = []
        prev_resid = None
        prev_resname = None

        def flush_residue():
            nonlocal atomlist, prev_resid, prev_resname
            if prev_resid is None:
                return
            # ensure CA exists
            has_ca = any(a["type"] == "CA" for a in atomlist)
            if not has_ca:
                atomlist = []
                return
            res = {
                "resid_raw": prev_resid,
                "type": aminoacid_abbr.get(prev_resname, "X"),
                "atoms": copy.deepcopy(atomlist),
                "chain": chain_id,
            }
            residuelist.append(res)
            atomlist = []

        for line in lines:
            if not (line.startswith("ATOM") or line.startswith("HETATM") or line.startswith("TER")):
                continue

            # chain column in PDB is position 22 (0-index 21)
            if len(line) < 80:
                continue
            if line[21] != chain_id:
                continue

            if line.startswith("TER"):
                flush_residue()
                prev_resid, prev_resname = None, None
                continue

            atom_name = line[12:16].strip()
            resname = line[17:20].strip()
            resid_s = line[22:26].strip()

            # coordinates
            xs, ys, zs = line[30:38].strip(), line[38:46].strip(), line[46:54].strip()
            # atom type at the end in PDBQT often in cols 78-79
            pdbqt_type = line[77:79].strip()

            try:
                resid = int(re.findall(r"-?\d+", resid_s)[0])  # robust
                x = float(xs); y = float(ys); z = float(zs)
            except Exception:
                continue

            # new residue?
            if prev_resid is None:
                prev_resid, prev_resname = resid, resname
            elif resid != prev_resid:
                flush_residue()
                prev_resid, prev_resname = resid, resname

            atomlist.append({
                "pdbqt_type": pdbqt_type,
                "type": atom_name,
                "x": x, "y": y, "z": z
            })

        flush_residue()

        # finalize chain
        residue_chain_list.append(residuelist)
        chain_seqs.append("".join(r["type"] for r in residuelist))

    return residue_chain_list, chain_seqs


def assign_contiguous_idx(residue_chain_list: List[List[dict]]) -> List[dict]:
    """Flatten residues and assign idx=0..N-1"""
    flat = list(chain.from_iterable(residue_chain_list))
    for i, r in enumerate(flat):
        r["idx"] = i
    return flat


# -------------------------
# Distance / edge construction
# -------------------------
def get_distance(a: dict, b: dict) -> float:
    return math.sqrt((a["x"] - b["x"])**2 + (a["y"] - b["y"])**2 + (a["z"] - b["z"])**2)


def residue_pairs_inter(dis_thred: float, resA: List[dict], resB: List[dict]) -> List[Tuple[dict, dict]]:
    pairs = []
    for ra in resA:
        for rb in resB:
            hit = False
            for aa in ra["atoms"]:
                for bb in rb["atoms"]:
                    if get_distance(aa, bb) <= dis_thred:
                        pairs.append((ra, rb))
                        hit = True
                        break
                if hit:
                    break
    return pairs


def residue_pairs_intra(dis_thred: float, res: List[dict]) -> List[Tuple[dict, dict]]:
    pairs = []
    n = len(res)
    for i in range(n):
        for j in range(i + 1, n):
            hit = False
            for aa in res[i]["atoms"]:
                for bb in res[j]["atoms"]:
                    if get_distance(aa, bb) <= dis_thred:
                        pairs.append((res[i], res[j]))
                        hit = True
                        break
                if hit:
                    break
    return pairs


def make_edge_index_bidirectional(pairs: List[Tuple[dict, dict]], offset_b: int = 0) -> torch.Tensor:
    """
    For inter graph: offset_b = len(A) to map B nodes after concatenation.
    """
    src = []
    dst = []
    for ra, rb in pairs:
        ia = int(ra["idx"])
        ib = int(rb["idx"]) + offset_b
        src.append(ia); dst.append(ib)
        src.append(ib); dst.append(ia)
    if len(src) == 0:
        return torch.empty((2, 0), dtype=torch.long)
    return torch.tensor([src, dst], dtype=torch.long)


def make_edge_attr(pairs: List[Tuple[dict, dict]], dis_max: float) -> torch.Tensor:
    """
    Edge feature: histogram over (atom_pair, distance_bin), duplicated for bidirectional edges.
    """
    feats = []
    for ra, rb in pairs:
        enc = np.zeros(TYPE_NUMBER * BIN_NUMBER, dtype=np.float32)
        for aa in ra["atoms"]:
            t1 = aa["pdbqt_type"]
            for bb in rb["atoms"]:
                t2 = bb["pdbqt_type"]
                d = get_distance(aa, bb)
                bin_n = int(math.ceil(d / (dis_max / BIN_NUMBER)))
                bin_n = max(1, min(BIN_NUMBER, bin_n))

                if f"{t1}_{t2}" in atom_pair:
                    pt = f"{t1}_{t2}"
                elif f"{t2}_{t1}" in atom_pair:
                    pt = f"{t2}_{t1}"
                else:
                    continue

                pt_i = atom_pair.index(pt)
                enc_i = (bin_n - 1) * TYPE_NUMBER + pt_i
                enc[enc_i] += 1.0
        edge_feat = torch.from_numpy(enc)
        feats.extend([edge_feat, edge_feat.clone()])

    if len(feats) == 0:
        return torch.empty((0, TYPE_NUMBER * BIN_NUMBER), dtype=torch.float32)

    return torch.stack(feats, dim=0).float()


def validate_graph(x: torch.Tensor, edge_index: torch.Tensor, edge_attr: torch.Tensor, name: str) -> Tuple[torch.Tensor, torch.Tensor]:
    """
    Remove edges that are out of range. Ensures edge_attr matches edge_index columns.
    """
    n = x.size(0)
    if edge_index.numel() == 0:
        return edge_index, edge_attr

    src = edge_index[0]
    dst = edge_index[1]
    ok = (src >= 0) & (src < n) & (dst >= 0) & (dst < n)
    if ok.all():
        return edge_index, edge_attr

    idx = ok.nonzero(as_tuple=False).view(-1)
    edge_index2 = edge_index[:, idx]
    edge_attr2 = edge_attr[idx] if edge_attr.size(0) == edge_index.size(1) else edge_attr
    print(f"[warn] {name}: dropped {edge_index.size(1) - edge_index2.size(1)} invalid edges (n={n})", flush=True)
    return edge_index2, edge_attr2


# -------------------------
# ESM embeddings (GPU)
# -------------------------
from transformers import AutoTokenizer, EsmModel

TOKENIZER = AutoTokenizer.from_pretrained("facebook/esm2_t33_650M_UR50D")
ESM = EsmModel.from_pretrained("facebook/esm2_t33_650M_UR50D").to(DEVICE)
ESM.eval()

@torch.no_grad()
def esm_embed_concat(chain_seqs: List[str]) -> torch.Tensor:
    """
    Returns per-residue embeddings concatenated across chains: (N_res, 1280)
    """
    outs = []
    for seq in chain_seqs:
        toks = TOKENIZER(seq, return_tensors="pt")
        toks = {k: v.to(DEVICE) for k, v in toks.items()}
        y = ESM(**toks).last_hidden_state.squeeze(0)  # (L+2, 1280)
        y = y[1:-1]  # remove BOS/EOS -> (L, 1280)
        outs.append(y.detach().cpu())
    return torch.cat(outs, dim=0) if outs else torch.empty((0, 1280))


# -------------------------
# GNN model (same as yours, but return_emb supported)
# -------------------------
class AttentiveFPModel(torch.nn.Module):
    def __init__(self, in_channels, hidden_channels, out_channels, edge_dim, num_layers, num_timesteps, dropout):
        super().__init__()
        self.model = AttentiveFP(in_channels, hidden_channels, out_channels, edge_dim, num_layers, num_timesteps, dropout)

    def forward(self, data):
        return self.model(data.x, data.edge_index, data.edge_attr, data.batch)


class GraphNetwork(torch.nn.Module):
    def __init__(self, in_channels, hidden_channels, out_channels, edge_dim, num_layers, num_timesteps, dropout, linear_out1, linear_out2):
        super().__init__()
        self.graph1 = AttentiveFPModel(in_channels, hidden_channels, out_channels, edge_dim, num_layers, num_timesteps, dropout)
        self.graph2 = AttentiveFPModel(in_channels, hidden_channels, out_channels, edge_dim, num_layers, num_timesteps, dropout)
        self.graph3 = AttentiveFPModel(in_channels, hidden_channels, out_channels, edge_dim, num_layers, num_timesteps, dropout)

        self.fc1 = torch.nn.Linear(out_channels * 3, linear_out1)
        self.fc2 = torch.nn.Linear(linear_out1, linear_out2)

    def forward(self, inter_data, intra_data1, intra_data2, return_emb: bool = False):
        z_inter = self.graph1(inter_data)      # (B, out_channels)
        z_a = self.graph2(intra_data1)         # (B, out_channels)
        z_b = self.graph3(intra_data2)         # (B, out_channels)

        z_concat = torch.cat([z_inter, z_a, z_b], dim=1)   # (B, 3*out_channels)
        z_fc1 = torch.relu(self.fc1(z_concat))            # (B, linear_out1)
        y = self.fc2(z_fc1)                               # (B, 1)
        return (y, z_concat, z_fc1) if return_emb else y


# -------------------------
# Main
# -------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-f", "--file", required=True, type=str, help="pdbqt path")
    ap.add_argument("-c", "--chain", required=True, type=str, help="two groups: e.g. DE,AC")
    ap.add_argument("--dump_emb", action="store_true", help="dump embeddings to --emb_out")
    ap.add_argument("--emb_out", type=str, default="", help="output .pt path")
    args = ap.parse_args()

    pdbfile = args.file
    groups = args.chain.split(",")
    if len(groups) != 2:
        raise ValueError(f"-c must be exactly 2 groups, e.g. DE,AC. Got: {groups}")

    groupA, groupB = groups[0].strip(), groups[1].strip()
    if not groupA or not groupB:
        raise ValueError(f"Empty chain group in -c {args.chain}")

    # Parse residues (CA-filtered) + sequences
    resA_chains, seqA = get_residue_chains_from_pdbqt(pdbfile, groupA)
    resB_chains, seqB = get_residue_chains_from_pdbqt(pdbfile, groupB)

    flatA = assign_contiguous_idx(resA_chains)  # idx 0..NA-1
    flatB = assign_contiguous_idx(resB_chains)  # idx 0..NB-1

    NA, NB = len(flatA), len(flatB)
    if NA == 0 or NB == 0:
        raise RuntimeError(f"No residues parsed (NA={NA}, NB={NB}) for {pdbfile} with -c {args.chain}")

    # Node features from ESM (CPU tensor)
    xA = esm_embed_concat(seqA)  # (NA, 1280)
    xB = esm_embed_concat(seqB)  # (NB, 1280)
    if xA.size(0) != NA or xB.size(0) != NB:
        raise RuntimeError(f"ESM length mismatch: xA={xA.size(0)} NA={NA}, xB={xB.size(0)} NB={NB}")

    x_inter = torch.cat([xA, xB], dim=0)  # (NA+NB, 1280)

    # Inter edges
    inter_pairs = residue_pairs_inter(INTER_DISTANCE, flatA, flatB)
    edge_index_inter = make_edge_index_bidirectional(inter_pairs, offset_b=NA)
    edge_attr_inter = make_edge_attr(inter_pairs, dis_max=INTER_DISTANCE)

    edge_index_inter, edge_attr_inter = validate_graph(x_inter, edge_index_inter, edge_attr_inter, "inter")

    data_inter = Data(x=x_inter, edge_index=edge_index_inter, edge_attr=edge_attr_inter)

    # Intra edges (A)
    intra_pairs_A = residue_pairs_intra(INTRA_DISTANCE, flatA)
    edge_index_A = make_edge_index_bidirectional(intra_pairs_A, offset_b=0)
    edge_attr_A = make_edge_attr(intra_pairs_A, dis_max=INTRA_DISTANCE)
    edge_index_A, edge_attr_A = validate_graph(xA, edge_index_A, edge_attr_A, "intraA")
    data_A = Data(x=xA, edge_index=edge_index_A, edge_attr=edge_attr_A)

    # Intra edges (B)
    intra_pairs_B = residue_pairs_intra(INTRA_DISTANCE, flatB)
    edge_index_B = make_edge_index_bidirectional(intra_pairs_B, offset_b=0)
    edge_attr_B = make_edge_attr(intra_pairs_B, dis_max=INTRA_DISTANCE)
    edge_index_B, edge_attr_B = validate_graph(xB, edge_index_B, edge_attr_B, "intraB")
    data_B = Data(x=xB, edge_index=edge_index_B, edge_attr=edge_attr_B)

    # Ensure float edge_attr
    data_inter.edge_attr = data_inter.edge_attr.float()
    data_A.edge_attr = data_A.edge_attr.float()
    data_B.edge_attr = data_B.edge_attr.float()

    # Load model
    in_channels = data_inter.num_node_features      # 1280
    edge_dim = data_inter.num_edge_features         # TYPE_NUMBER*BIN_NUMBER
    hidden_channels = 256
    out_channels = 64
    linear_out1 = 32
    linear_out2 = 1
    num_layers = 3
    num_timesteps = 2
    dropout = 0.5

    model = GraphNetwork(
        in_channels, hidden_channels, out_channels, edge_dim,
        num_layers, num_timesteps, dropout,
        linear_out1, linear_out2
    ).to(DEVICE)

    ckpt = Path(__file__).resolve().parent / "model.pkl"
    print(str(ckpt), flush=True)
    sd = torch.load(ckpt, map_location=DEVICE)
    model.load_state_dict(sd)
    model.eval()

    # Inference
    loader_inter = DataLoader([data_inter], batch_size=1)
    loader_A = DataLoader([data_A], batch_size=1)
    loader_B = DataLoader([data_B], batch_size=1)

    with torch.no_grad():
        for bi, ba, bb in zip(loader_inter, loader_A, loader_B):
            bi = bi.to(DEVICE)
            ba = ba.to(DEVICE)
            bb = bb.to(DEVICE)

            if args.dump_emb:
                y, z_concat, z_fc1 = model(bi, ba, bb, return_emb=True)
            else:
                y = model(bi, ba, bb, return_emb=False)

            y = y.view(-1)[0].detach().cpu().item()

            if args.dump_emb:
                out_path = args.emb_out if args.emb_out else (pdbfile + ".pt")
                payload = {
                    "pdbfile": pdbfile,
                    "chain_arg": args.chain,
                    "device": str(DEVICE),
                    "pKa_pred": float(y),
                    "z_concat": z_concat.detach().cpu()[0],  # (3*out_channels,)
                    "z_fc1": z_fc1.detach().cpu()[0],        # (linear_out1,)
                    "NA": NA,
                    "NB": NB,
                    "n_edges_inter": int(edge_index_inter.size(1)),
                    "n_edges_intraA": int(edge_index_A.size(1)),
                    "n_edges_intraB": int(edge_index_B.size(1)),
                }
                torch.save(payload, out_path)
                print("EMB_OUT:", out_path, flush=True)

            print("pKa:", round(y, 3), flush=True)


if __name__ == "__main__":
    main()
