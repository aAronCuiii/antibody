#!/usr/bin/env python3
"""
Thin mmCIF-to-`PairData` adapter for the WALLE pipeline.

Model architecture, training, and core graph/model code live in `asep`.
This module only handles mmCIF-specific conversion and metadata needed for
inference on new structures.
"""

import os
os.environ["PYTORCH_JIT"] = "0"

import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import torch

from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select

from asep.preprocess import (
    read_pdb_as_graph,
    process_graph,
    GRAPHEIN_CFG,
    generate_intra_graph_adj,
)
from asep.data.graph_pair import PairData
from torch_geometric.utils import dense_to_sparse

from torch_geometric.data import Batch as PygBatch
from transformers import EsmModel, EsmTokenizer


AA3_TO_AA1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

_NODEID_RE = re.compile(r"^([A-Za-z0-9])[:_](\d+)(?::([^:]+))?$")


def three_to_one(resname: str) -> str:
    return AA3_TO_AA1.get(str(resname).strip().upper(), "X")


def node_id_to_key(node_id: str, chain_fallback=None, residue_number_fallback=None) -> Tuple[str, int, str]:
    """
    Convert Graphein residue node_id to (chain, resseq, icode).
    Supports common formats: "A:123", "A:123: ", "A_123".
    """
    s = str(node_id)
    m = _NODEID_RE.match(s)
    if m:
        ch = m.group(1)
        resseq = int(m.group(2))
        icode = m.group(3)
        icode = (str(icode).strip() if icode is not None else "") or " "
        return (ch, resseq, icode)

    if chain_fallback is not None and residue_number_fallback is not None:
        return (str(chain_fallback), int(residue_number_fallback), " ")

    raise ValueError(f"Unrecognized node_id format: {s}")


def build_seq_and_keys_from_pdb(pdb_path: Path, chain_ids: List[str]) -> Tuple[str, List[Tuple[str, int, str]]]:
    """
    Build sequence and per-residue keys in PDB order.
    keys[i] corresponds to seq[i].
    """
    structure = PDBParser(QUIET=True).get_structure("x", str(pdb_path))
    model = structure[0]

    seq_chars: List[str] = []
    keys: List[Tuple[str, int, str]] = []

    for ch in model:
        if ch.id not in chain_ids:
            continue
        for res in ch:
            if res.id[0] != " ":
                continue
            resseq = int(res.id[1])
            icode = (res.id[2] or " ").strip() or " "
            keys.append((ch.id, resseq, icode))
            seq_chars.append(three_to_one(res.resname))

    return "".join(seq_chars), keys


def find_subseq_positions(full_seq: str, subseq: str) -> List[int]:
    if not subseq:
        return []
    out: List[int] = []
    start = 0
    while True:
        j = full_seq.find(subseq, start)
        if j < 0:
            break
        out.extend(range(j, j + len(subseq)))
        start = j + 1
    return out


class AF3ToWALLE:
    def __init__(
        self,
        cdr_csv_path: str = "bcr_cdr_vj_summary_filtered.csv",
        esm_model_name_or_path: str = "/root/.cache/huggingface/esm2_t33_650M",
    ):
        self.parser = MMCIFParser(QUIET=True)
        self.cdr_df = pd.read_csv(cdr_csv_path)
        self.esm_model_name_or_path = esm_model_name_or_path
        print(f"[INFO] Loaded CDR table rows: {len(self.cdr_df)}")
        self._init_embedding_models()

    def _init_embedding_models(self) -> None:
        print("[INFO] Initializing embedding models...")

        from antiberty import AntiBERTyRunner
        self.antiberty = AntiBERTyRunner()
        print("[INFO] ✓ AntiBERTy loaded (512-dim)")

        self.esm_tokenizer = EsmTokenizer.from_pretrained(self.esm_model_name_or_path)
        self.esm_model = EsmModel.from_pretrained(self.esm_model_name_or_path)
        self.esm_model.eval()
        if torch.cuda.is_available():
            self.esm_model = self.esm_model.cuda()
        print("[INFO] ✓ ESM2-t33-650M loaded (1280-dim)")

    def get_antibody_id_from_filename(self, mmcif_path: Path):
        stem = mmcif_path.stem
        stem = re.sub(r"_model_\d+$", "", stem)
        stem = stem.replace("fold_", "")
        if "gsrs" in stem:
            stem = stem.replace("gsrs_", "")
        # Remove 'csv_01_' or similar prefixes
        parts = stem.split("_")
        # Find the barcode part (starts with lowercase hex-like string)
        for i, part in enumerate(parts):
            if len(part) >= 8 and part.islower():
                # Reconstruct ID: BARCODE_CONDITION
                antibody_id = "_".join(parts[i:]).upper()
                return antibody_id
        raise ValueError(
            f"Could not infer antibody id from filename: {mmcif_path.name}. "
            "Pass antibody_id explicitly for non-AF3 naming schemes."
        )

    def _three_to_one(self, three_letter: str) -> str:
        return three_to_one(three_letter)

    def convert_mmcif_to_pdb(self, mmcif_path: Path, pdb_path: Path, chains: List[str]) -> None:
        """Convert mmCIF to PDB containing only selected chains."""
        structure = self.parser.get_structure("complex", str(mmcif_path))

        class ChainSelect(Select):
            def __init__(self, chain_ids):
                self.chain_ids = set(chain_ids)

            def accept_chain(self, chain):
                return 1 if chain.id in self.chain_ids else 0

        io = PDBIO()
        io.set_structure(structure)
        io.save(str(pdb_path), ChainSelect(chains))

    def get_antibody_embeddings(self, sequence: str) -> torch.Tensor:
        """AntiBERTy per-residue embeddings, shape (L, 512)."""
        emb = self.antiberty.embed(sequence)
        if isinstance(emb, list):
            emb = torch.stack([torch.as_tensor(x) for x in emb], dim=0)
        else:
            emb = torch.as_tensor(emb)
        emb = emb.float()
        if emb.ndim == 3:
            emb = emb[:, -1, :]
        if emb.ndim != 2:
            emb = emb.squeeze()
        return emb

    @torch.no_grad()
    def get_antigen_embeddings(self, sequence: str) -> torch.Tensor:
        inputs = self.esm_tokenizer(
            sequence,
            return_tensors="pt",
            add_special_tokens=True,   # adds BOS/EOS tokens
        )
        if torch.cuda.is_available():
            inputs = {k: v.cuda() for k, v in inputs.items()}
        out = self.esm_model(**inputs)
        # last_hidden_state: (1, L+2, 1280) — strip BOS [0] and EOS [-1]
        reps = out.last_hidden_state[0, 1:-1, :].contiguous().float().cpu()
        return reps

    def get_cdr_sequences(self, antibody_id: str) -> Dict[str, str]:
        """
        Read CDR sequences from the provided CSV.
        Keeps your original behavior (sequence matching).
        """
        id_cols = [c for c in self.cdr_df.columns if c.lower() in ("antibody_id", "id", "ab_id")]
        if not id_cols:
            raise ValueError(f"Cannot find an antibody id column in CSV. Columns: {list(self.cdr_df.columns)}")
        id_col = id_cols[0]

        hit = self.cdr_df[self.cdr_df[id_col].astype(str).str.upper() == str(antibody_id).upper()]
        if len(hit) == 0:
            raise ValueError(f"Antibody id not found in CDR CSV: {antibody_id}")

        row = hit.iloc[0].to_dict()
        out = {}
        for k in ["H_CDR1", "H_CDR2", "H_CDR3", "L_CDR1", "L_CDR2", "L_CDR3"]:
            out[k] = str(row.get(k, "")).strip() if pd.notna(row.get(k, "")) else ""
        return out

    def add_cdr_annotations(
        self,
        df: pd.DataFrame,
        antibody_id: str,
        ab_chain_seqs: Dict[str, str],
        chain_offsets: Dict[str, int],
        antibody_chains: List[str],
    ) -> pd.DataFrame:
        if "seq_pos" not in df.columns:
            raise ValueError("df must have 'seq_pos' before calling add_cdr_annotations")

        if len(antibody_chains) < 2:
            raise ValueError("Expected antibody_chains = [heavy_chain, light_chain]")

        heavy_chain, light_chain = antibody_chains[0], antibody_chains[1]
        cdr_seqs = self.get_cdr_sequences(antibody_id)

        cdr_positions = set()

        for name in ["H_CDR1", "H_CDR2", "H_CDR3"]:
            subseq = cdr_seqs.get(name, "")
            for pos in find_subseq_positions(ab_chain_seqs.get(heavy_chain, ""), subseq):
                cdr_positions.add(chain_offsets[heavy_chain] + pos)

        for name in ["L_CDR1", "L_CDR2", "L_CDR3"]:
            subseq = cdr_seqs.get(name, "")
            for pos in find_subseq_positions(ab_chain_seqs.get(light_chain, ""), subseq):
                cdr_positions.add(chain_offsets[light_chain] + pos)

        out = df.copy()
        out["is_cdr"] = out["seq_pos"].isin(cdr_positions)
        return out

    def add_surface_annotations(self, df: pd.DataFrame, G=None, rsa_threshold: float = 0.2) -> pd.DataFrame:
        """
        Add/overwrite df['is_surface'] using DSSP RSA from Graphein.
        Requires G.graph['dssp_df'] with column 'rsa'.
        """
        if G is None:
            raise ValueError("add_surface_annotations requires the Graphein graph G (antigen)")

        if "dssp_df" not in G.graph:
            raise ValueError("G.graph['dssp_df'] missing. Check mkdssp installation and Graphein config.")

        dssp_df = G.graph["dssp_df"]
        if "rsa" not in dssp_df.columns:
            raise ValueError("dssp_df has no 'rsa' column. Check Graphein DSSP config.")

        surface_nodes = set(dssp_df.query(f"rsa > {rsa_threshold}").index.values)

        out = df.copy()
        out["is_surface"] = out["node_id"].isin(surface_nodes)
        return out

    def convert(
        self,
        mmcif_path: Path,
        antibody_chains: List[str] = ["A", "B"],
        antigen_chains: List[str] = ["C"],
        working_dir: Optional[Path] = None,
        antibody_id: Optional[str] = None,
    ) -> PairData:
        """Convert AF3 structure to WALLE PairData."""
        if working_dir is None:
            working_dir = Path("./tmp_walle_conversion")
        working_dir.mkdir(exist_ok=True, parents=True)

        print(f"\n{'='*80}")
        print(f"Converting: {mmcif_path.name}")
        print(f"{'='*80}")

        antibody_id = antibody_id or self.get_antibody_id_from_filename(mmcif_path)
        print(f"  Antibody ID: {antibody_id}")

        print("\n[1/5] Converting mmCIF → PDB...")
        pdb_ab = working_dir / f"{mmcif_path.stem}_ab.pdb"
        pdb_ag = working_dir / f"{mmcif_path.stem}_ag.pdb"
        self.convert_mmcif_to_pdb(mmcif_path, pdb_ab, antibody_chains)
        self.convert_mmcif_to_pdb(mmcif_path, pdb_ag, antigen_chains)

        print("\n[2/5] Parsing structures...")
        G_ab = read_pdb_as_graph(pdb_ab, GRAPHEIN_CFG, chains=antibody_chains)
        G_ag = read_pdb_as_graph(pdb_ag, GRAPHEIN_CFG, chains=antigen_chains)

        df_ab = process_graph(G_ab).drop_duplicates("node_id").reset_index(drop=True)
        df_ag = process_graph(G_ag).drop_duplicates("node_id").reset_index(drop=True)

        structure_ab = PDBParser(QUIET=True).get_structure("ab", str(pdb_ab))
        ab_chain_seqs = {}
        for chain in structure_ab[0]:
            if chain.id in antibody_chains:
                ab_chain_seqs[chain.id] = "".join(
                    [self._three_to_one(res.resname) for res in chain if res.id[0] == " "]
                )

        chain_offsets = {}
        offset = 0
        for ch in antibody_chains:
            seq = ab_chain_seqs.get(ch, "")
            chain_offsets[ch] = offset
            offset += len(seq)

        ab_seq = "".join(ab_chain_seqs.get(ch, "") for ch in antibody_chains)

        structure_ag = PDBParser(QUIET=True).get_structure("ag", str(pdb_ag))
        ag_seq = ""
        for chain in structure_ag[0]:
            if chain.id in antigen_chains:
                ag_seq += "".join([self._three_to_one(res.resname) for res in chain if res.id[0] == " "])

        print(f"  Antibody sequence: {len(ab_seq)} residues")
        print(f"  Antigen sequence: {len(ag_seq)} residues")

        _, ab_keys = build_seq_and_keys_from_pdb(pdb_ab, antibody_chains)
        _, ag_keys = build_seq_and_keys_from_pdb(pdb_ag, antigen_chains)
        ab_key_to_pos = {k: i for i, k in enumerate(ab_keys)}
        ag_key_to_pos = {k: i for i, k in enumerate(ag_keys)}

        df_ab["res_key"] = df_ab.apply(
            lambda r: node_id_to_key(r["node_id"], r.get("chain_id", None), r.get("residue_number", None)),
            axis=1,
        )
        df_ab["seq_pos"] = df_ab["res_key"].map(lambda k: ab_key_to_pos.get(k, -1))
        if (df_ab["seq_pos"] < 0).any():
            bad = df_ab[df_ab["seq_pos"] < 0][["node_id", "res_key"]].head(10)
            raise ValueError(f"Unmapped antibody residues (node_id->seq_pos). Example:\n{bad}")

        df_ag["res_key"] = df_ag.apply(
            lambda r: node_id_to_key(r["node_id"], r.get("chain_id", None), r.get("residue_number", None)),
            axis=1,
        )
        df_ag["seq_pos"] = df_ag["res_key"].map(lambda k: ag_key_to_pos.get(k, -1))
        if (df_ag["seq_pos"] < 0).any():
            bad = df_ag[df_ag["seq_pos"] < 0][["node_id", "res_key"]].head(10)
            raise ValueError(f"Unmapped antigen residues (node_id->seq_pos). Example:\n{bad}")

        print("\n[3/5] Identifying CDRs and surface residues...")
        df_ab = self.add_cdr_annotations(df_ab, antibody_id, ab_chain_seqs, chain_offsets, antibody_chains)
        df_ag = self.add_surface_annotations(df_ag, G_ag, rsa_threshold=0.2)

        cdr_mask = df_ab["is_cdr"].values.astype(bool)
        surface_mask = df_ag["is_surface"].values.astype(bool)

        n_cdr = int(cdr_mask.sum())
        n_surf = int(surface_mask.sum())

        print(f"  CDR residues: {n_cdr}/{len(df_ab)}")
        print(f"  Surface residues: {n_surf}/{len(df_ag)}")

        if n_cdr == 0:
            raise ValueError("No CDR residues found (is_cdr).")
        if n_surf == 0:
            raise ValueError("No surface residues found (is_surface).")

        print("\n[4/5] Computing embeddings...")
        emb_ab_full = self.get_antibody_embeddings(ab_seq)
        emb_ag_full = self.get_antigen_embeddings(ag_seq)

        df_ab_cdr = df_ab[cdr_mask].reset_index(drop=True)
        df_ag_surf = df_ag[surface_mask].reset_index(drop=True)

        ab_sel_pos = torch.as_tensor(df_ab_cdr["seq_pos"].to_numpy(), dtype=torch.long)
        ag_sel_pos = torch.as_tensor(df_ag_surf["seq_pos"].to_numpy(), dtype=torch.long)

        emb_ab = emb_ab_full[ab_sel_pos].contiguous()
        emb_ag = emb_ag_full[ag_sel_pos].contiguous()

        print("\n[5/5] Building graphs...")
        df_ab_atoms = process_graph(G_ab)
        df_ag_atoms = process_graph(G_ag)

        keep_b = set(df_ab_cdr["node_id"].tolist())
        keep_g = set(df_ag_surf["node_id"].tolist())

        df_ab_atoms_sel = df_ab_atoms[df_ab_atoms["node_id"].isin(keep_b)].reset_index(drop=True)
        df_ag_atoms_sel = df_ag_atoms[df_ag_atoms["node_id"].isin(keep_g)].reset_index(drop=True)

        adj_b = generate_intra_graph_adj(df_ab_atoms_sel, coord_columns=["x_coord", "y_coord", "z_coord"])
        adj_g = generate_intra_graph_adj(df_ag_atoms_sel, coord_columns=["x_coord", "y_coord", "z_coord"])

        edge_index_b, _ = dense_to_sparse(torch.from_numpy(adj_b.astype(np.float32)))
        edge_index_g, _ = dense_to_sparse(torch.from_numpy(adj_g.astype(np.float32)))
        edge_index_bg = torch.zeros((2, 0), dtype=torch.long)

        print(f"  ✓ Antibody: {edge_index_b.shape[1]} edges")
        print(f"  ✓ Antigen: {edge_index_g.shape[1]} edges")

        pair_data = PairData(
            x_b=emb_ab.float(),
            x_g=emb_ag.float(),
            edge_index_b=edge_index_b.long(),
            edge_index_g=edge_index_g.long(),
            edge_index_bg=edge_index_bg.long(),
            abdbid=antibody_id,
        )
        pair_data.ab_residue_ids = df_ab_cdr["node_id"].astype(str).tolist()
        pair_data.ag_residue_ids = df_ag_surf["node_id"].astype(str).tolist()
        pair_data.source_mmcif = str(mmcif_path)

        pair_data.x_b_batch = torch.zeros(emb_ab.shape[0], dtype=torch.long)
        pair_data.x_g_batch = torch.zeros(emb_ag.shape[0], dtype=torch.long)

        pair_data = PygBatch.from_data_list([pair_data])

        return pair_data
