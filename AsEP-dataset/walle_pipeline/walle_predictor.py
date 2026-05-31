"""
WALLE Predictor - uses AsEP model construction and checkpoint config.
"""
import os

os.environ["PYTORCH_JIT"] = "0"

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import pandas as pd
import torch
import yaml

from asep.train_model import create_model


def _strip_prefix(state_dict: Dict[str, torch.Tensor], prefix: str) -> Dict[str, torch.Tensor]:
    if not any(key.startswith(prefix) for key in state_dict):
        return state_dict
    return {key[len(prefix):]: value for key, value in state_dict.items() if key.startswith(prefix)}


def _normalize_model_config(config: Dict[str, Any]) -> Dict[str, Any]:
    normalized = dict(config)
    hparams = dict(normalized.get("hparams", {}))

    if hparams.get("model_type") == "gcn":
        hparams["model_type"] = "graph"

    normalized["hparams"] = hparams
    return normalized


class WALLEPredictor:
    """Load an AsEP checkpoint and run residue-level inference."""

    def __init__(
        self,
        checkpoint_path: str,
        config_path: Optional[str] = None,
        device: Optional[str] = None,
    ):
        self.checkpoint_path = Path(checkpoint_path)
        self.config_path = (
            Path(config_path)
            if config_path is not None
            else self.checkpoint_path.with_name("config.yaml")
        )
        self.device = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))

        print(f"[INFO] Loading checkpoint from: {self.checkpoint_path}")
        print(f"[INFO] Loading model config from: {self.config_path}")

        with open(self.config_path) as handle:
            raw_config = yaml.safe_load(handle)
        self.config = _normalize_model_config(raw_config)

        checkpoint = torch.load(
            self.checkpoint_path,
            map_location=self.device,
            weights_only=False,
        )

        self.model = create_model(self.config).to(self.device)

        if "model_state_dict" in checkpoint:
            state_dict = checkpoint["model_state_dict"]
        elif "state_dict" in checkpoint:
            state_dict = checkpoint["state_dict"]
        else:
            raise KeyError(
                f"Checkpoint has no model weights key. keys={list(checkpoint.keys())}"
            )

        state_dict = _strip_prefix(state_dict, "model.")
        state_dict = _strip_prefix(state_dict, "net.")

        missing_keys, unexpected_keys = self.model.load_state_dict(state_dict, strict=False)
        self.model.eval()

        if missing_keys:
            print(f"[WARN] Missing model keys: {len(missing_keys)}")
        if unexpected_keys:
            print(f"[WARN] Unexpected checkpoint keys: {len(unexpected_keys)}")

    @torch.no_grad()
    def predict(self, pair_batch, threshold: Optional[float] = None) -> Dict[str, Any]:
        pair_batch = pair_batch.to(self.device)

        out = self.model(pair_batch)
        edge_probs = out["edge_index_bg_pred"][0].detach().cpu()

        num_edge_cutoff = threshold
        if num_edge_cutoff is None:
            num_edge_cutoff = self.config.get("hparams", {}).get("num_edge_cutoff", 3)

        paratope_scores = edge_probs.sum(dim=1).numpy()
        epitope_scores = edge_probs.sum(dim=0).numpy()

        pred_paratope = (paratope_scores > num_edge_cutoff).astype(int)
        pred_epitope = (epitope_scores > num_edge_cutoff).astype(int)

        results = {
            "edge_index_bg_pred": edge_probs.numpy(),
            "edge_prob_shape": tuple(edge_probs.shape),
            "score_cutoff": float(num_edge_cutoff),
            "edge_cutoff": float(self.config.get("hparams", {}).get("edge_cutoff", 0.5)),
            "paratope_prob": paratope_scores,
            "epitope_prob": epitope_scores,
            "paratope_pred": pred_paratope,
            "epitope_pred": pred_epitope,
            "n_paratope": int(pred_paratope.sum()),
            "n_epitope": int(pred_epitope.sum()),
        }

        for attr_name, result_key in (
            ("ab_residue_ids", "paratope_residue_ids"),
            ("ag_residue_ids", "epitope_residue_ids"),
        ):
            if hasattr(pair_batch, attr_name):
                values = getattr(pair_batch, attr_name)
                results[result_key] = self._flatten_string_values(values)

        return results

    def save_predictions(self, results: Dict[str, Any], output_path: str):
        output_path = Path(output_path)
        output_path.parent.mkdir(exist_ok=True, parents=True)

        paratope_df = pd.DataFrame(
            {
                "residue_idx": range(len(results["paratope_prob"])),
                "residue_id": results.get("paratope_residue_ids"),
                "probability": results["paratope_prob"],
                "prediction": results["paratope_pred"],
            }
        )
        epitope_df = pd.DataFrame(
            {
                "residue_idx": range(len(results["epitope_prob"])),
                "residue_id": results.get("epitope_residue_ids"),
                "probability": results["epitope_prob"],
                "prediction": results["epitope_pred"],
            }
        )

        paratope_path = f"{output_path}_paratope.csv"
        epitope_path = f"{output_path}_epitope.csv"
        paratope_df.to_csv(paratope_path, index=False)
        epitope_df.to_csv(epitope_path, index=False)

        print("\n[SAVED]")
        print(f"  {paratope_path}")
        print(f"  {epitope_path}")

        return paratope_path, epitope_path

    @staticmethod
    def _flatten_string_values(values: Any) -> List[str]:
        if isinstance(values, str):
            return [values]
        if isinstance(values, Sequence):
            flattened: List[str] = []
            for item in values:
                if isinstance(item, str):
                    flattened.append(item)
                elif isinstance(item, Sequence):
                    flattened.extend(str(x) for x in item)
                else:
                    flattened.append(str(item))
            return flattened
        return [str(values)]
