"""
Thin orchestration package for running WALLE inference on external structures.

Core model and training code live in `asep`. This package only exposes the
mmCIF conversion wrapper and the checkpoint-backed predictor used by the
pipeline entrypoint.
"""
from importlib import import_module

__all__ = ["AF3ToWALLE", "WALLEPredictor"]


def __getattr__(name):
    if name == "AF3ToWALLE":
        return import_module("walle_pipeline.af3_to_walle").AF3ToWALLE
    if name == "WALLEPredictor":
        return import_module("walle_pipeline.walle_predictor").WALLEPredictor
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
