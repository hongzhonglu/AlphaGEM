"""Frozen ESM-2 t33 residue features. No sequence averaging or coordinates."""

import argparse
import hashlib
from pathlib import Path
import tempfile

import esm
import numpy as np
import torch

from .ezs_nc_protein import _batches

ENCODER = "esm2_t33_650M_UR50D"
CHECKSUM = "ea9d0522b335a8778dea6535a65301f10208dece28cd5865482b0b1fc446168c"
WIDTH = 1280
WINDOW = 1022
STRIDE = 768


def window_starts(length):
    """Evenly space full windows, including both ends (maximum stride 768)."""
    last = max(0, length - WINDOW)
    steps = (last + STRIDE - 1) // STRIDE
    return np.linspace(0, last, steps + 1, dtype=int).tolist()


def prepare_windows(root, sequences, device):
    fragments = [s[i:i + WINDOW] for s in sequences for i in window_starts(len(s))]
    prepare(root, fragments, device, budget=2100)


def read_windows(root, sequence):
    """Blend overlapping residue vectors, never logits or padded tokens."""
    if len(sequence) <= WINDOW:
        return read(root, sequence)
    total = np.zeros((len(sequence), WIDTH), dtype=np.float32)
    counts = np.zeros((len(sequence), 1), dtype=np.float32)
    for start in window_starts(len(sequence)):
        region = slice(start, start + WINDOW)
        total[region] += read(root, sequence[region])
        counts[region] += 1
    if not counts.all():
        raise ValueError("ESM window coverage gap")
    return (total / counts).astype(np.float16)


def path_for(root, sequence):
    key = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    return Path(root) / "protein" / f"{ENCODER}-33-{CHECKSUM[:12]}" / f"{key}.npy"


def read(root, sequence):
    value = np.load(path_for(root, sequence), allow_pickle=False)
    if value.dtype != np.float16 or value.shape != (len(sequence), WIDTH):
        raise ValueError("Unexpected ESM residue representation")
    if not np.isfinite(value).all():
        raise ValueError("Non-finite ESM residue representation")
    return value


@torch.inference_mode()
def prepare(root, sequences, device="cpu", budget=4096):
    missing = []
    for s in dict.fromkeys(sequences):
        if not 1 <= len(s) <= 1022:
            raise ValueError("Expected 1..1022 residues; no truncation")
        if not path_for(root, s).is_file():
            missing.append(s)
    if not missing:
        return
    path_for(root, missing[0]).parent.mkdir(parents=True, exist_ok=True)
    weights = Path(torch.hub.get_dir()) / "checkpoints" / (ENCODER + ".pt")
    if not weights.is_file():
        raise FileNotFoundError(f"Install the official ESM2 650M checkpoint first: {weights}")
    digest = hashlib.sha256()
    with weights.open("rb") as f:
        for block in iter(lambda: f.read(8 << 20), b""):
            digest.update(block)
    if digest.hexdigest() != CHECKSUM:
        raise ValueError("Wrong ESM-2 650M weights")
    with torch.serialization.safe_globals([argparse.Namespace]):
        model, alphabet = esm.pretrained.load_model_and_alphabet_local(str(weights))
    model.eval().requires_grad_(False)
    if torch.device(device).type == "cuda":
        model.half()
    model.to(device)
    convert = alphabet.get_batch_converter()
    total = 0
    for batch in _batches(missing, budget):
        _, _, tokens = convert([("", s) for s in batch])
        output = model(tokens.to(device), repr_layers=[33], return_contacts=False)
        values = output["representations"][33].half()
        if not values.isfinite().all():
            raise ValueError("Non-finite output from ESM-2")
        features = values.cpu().numpy()
        for i, seq in enumerate(batch):
            dest = path_for(root, seq)
            with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as tmp:
                np.save(tmp, features[i, 1:1 + len(seq)], allow_pickle=False)
            Path(tmp.name).replace(dest)
        total += len(batch)
        if total % 250 < len(batch) or total == len(missing):
            print(f"ESM2 650M: {total}/{len(missing)}", flush=True)
        del values, output
