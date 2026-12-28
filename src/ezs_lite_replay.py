"""Replay a frozen Lite head on an existing panel. No threshold selection or model writes."""

import math
from pathlib import Path

import numpy as np
import torch

from .ezs_lite import LiteClassifier
from .ezs_lite_features import SCHEMA, feature_tables
from .ezs_lite_train import Tables, predict
from .ezs_nc_data import canonical_smiles, normalize_sequence


def save_model(path, model, chosen):
    """Save the selected validation cutoff with the exact feature and head configuration."""
    cutoff = float(chosen["cutoff"])
    if not math.isfinite(cutoff):
        raise ValueError("Expected a finite validation cutoff")
    torch.save({
        "variant": model.variant, "schema": SCHEMA, "chosen": {"cutoff": cutoff},
        "state_dict": {k: v.detach().cpu() for k, v in model.state_dict().items()},
    }, Path(path))


def load_model(path, device="cpu"):
    payload = torch.load(Path(path), map_location="cpu", weights_only=True)
    if not isinstance(payload, dict) or payload.get("schema") != SCHEMA:
        raise ValueError("Incompatible Lite feature schema")
    model = LiteClassifier(payload["variant"])
    model.load_state_dict(payload["state_dict"], strict=True)
    cutoff = float(payload["chosen"]["cutoff"])
    if (not math.isfinite(cutoff) or not all(torch.isfinite(v).all() for v in model.state_dict().values())
            or (model.std <= 0).any()):
        raise ValueError("Invalid Lite weights, normalization or threshold")
    return model.to(device).eval(), cutoff


def predict_pairs(frame, path, device="cpu", cache=None, batch_size=2048):
    """Return panel logits in input order, and the stored validation cutoff, also in logits."""
    if frame.empty or not frame.columns.is_unique or not {"sequence", "smiles"} <= set(frame):
        raise ValueError("Expected sequence and smiles columns on a nonempty panel")
    model, cutoff = load_model(path, device)
    proteins, molecules = {}, {}
    pairs = []
    for s, m in zip(frame["sequence"], frame["smiles"]):
        p_id = proteins.setdefault(normalize_sequence(s), len(proteins))
        m_id = molecules.setdefault(canonical_smiles(m), len(molecules))
        pairs.append((p_id, m_id))
    features = feature_tables(list(proteins), list(molecules), device, cache)
    logits = predict(model, Tables(features, device), np.asarray(pairs), batch_size)
    return logits, cutoff
