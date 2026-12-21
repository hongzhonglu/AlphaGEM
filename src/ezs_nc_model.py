"""AlphaGEM NC: independent sequence–substrate model, not an EZSpecificity checkpoint."""

from pathlib import Path

import numpy as np
import pandas as pd
import torch
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator as fp
from torch import nn

from .ezs_nc_protein import ENCODER, SEGMENTS, WIDTH, encode

RADIUS = 3
BITS = 4096
MODEL_ID = "alphagem-nc-1"
HIDDEN = 128


def molecules(smiles):
    """One sparse count vector per radius. Retain stereochemistry and all components."""
    generator = fp.GetMorganGenerator(radius=RADIUS, includeChirality=True, fpSize=BITS)
    out = np.zeros((len(smiles), RADIUS + 1, BITS), dtype=np.uint16)
    with rdBase.BlockLogs():
        for i, s in enumerate(smiles):
            mol = Chem.MolFromSmiles(s)
            if mol is None or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
                raise ValueError(f"Invalid substrate at position {i}")
            info = fp.AdditionalOutput()
            info.AllocateBitInfoMap()
            generator.GetFingerprint(mol, additionalOutput=info)
            for bit, environments in info.GetBitInfoMap().items():
                for _, radius in environments:
                    out[i, radius, bit] += 1
    if np.any(out.max(axis=(1, 2)) == 0):
        raise ValueError("Empty molecular fingerprint")
    return out


class Inputs:
    def __init__(self, frame, device, cache):
        self.device = torch.device(device)
        seq_ids, seqs = pd.factorize(frame.sequence)
        mol_ids, smiles = pd.factorize(frame.smiles)
        if len(frame) == 0 or min(seq_ids.min(), mol_ids.min()) < 0:
            raise ValueError("Incomplete sequence–substrate pairs")
        self.rows = torch.tensor(np.stack((seq_ids, mol_ids), axis=1),
                                 dtype=torch.long, device=device)
        embeddings = encode(seqs, device, cache)
        self.protein = torch.as_tensor(embeddings, device=device)
        counts = molecules(smiles)
        # Compress the sparse counts, not the scores.
        self.ligand = torch.from_numpy(counts).to(device=device, dtype=torch.float16)
        self.ligand = self.ligand.log1p()

    def batch(self, pairs):
        i, j = pairs.unbind(1)
        return self.protein.index_select(0, i), self.ligand.index_select(0, j).float()


class NCModel(nn.Module):
    def __init__(self):
        super().__init__()
        self.register_buffer("mean", torch.zeros(WIDTH))
        self.register_buffer("std", torch.ones(WIDTH))
        self.protein = nn.Sequential(nn.Dropout(0.15), nn.Linear(WIDTH, HIDDEN),
                                     nn.LayerNorm(HIDDEN), nn.GELU())
        self.ligand = nn.Sequential(nn.Dropout(0.1), nn.Linear(BITS, HIDDEN),
                                    nn.LayerNorm(HIDDEN), nn.GELU())
        self.queries = nn.Linear(HIDDEN, HIDDEN, bias=False)
        self.keys = nn.Linear(HIDDEN, HIDDEN, bias=False)
        self.head = nn.Sequential(nn.LayerNorm(HIDDEN * 5), nn.Dropout(0.2),
                                  nn.Linear(HIDDEN * 5, HIDDEN), nn.GELU(),
                                  nn.Dropout(0.25), nn.Linear(HIDDEN, 1))

    def forward(self, protein, ligand):
        p = self.protein((protein - self.mean) / self.std)
        m = self.ligand(ligand)
        weights = self.queries(p) @ self.keys(m).transpose(1, 2) / HIDDEN ** 0.5
        pm = weights.softmax(2) @ m
        mp = weights.transpose(1, 2).softmax(2) @ p
        a, b = p.mean(1), m.mean(1)
        x = torch.cat([a, b, a * b, (p * pm).mean(1), (m * mp).mean(1)], 1)
        return self.head(x).squeeze(1)


@torch.inference_mode()
def scores(model, inputs, rows, batch_size=512):
    model.eval()
    previous = torch.get_float32_matmul_precision() if inputs.device.type == "cuda" else None
    try:
        if inputs.device.type == "cuda":
            torch.set_float32_matmul_precision("high")
        logits = torch.cat([model(*inputs.batch(batch)) for batch in rows.split(batch_size)])
    finally:
        if previous is not None and previous != "high":
            torch.set_float32_matmul_precision(previous)
    if not torch.isfinite(logits).all():
        raise ValueError("Non-finite specificity predictions")
    return logits.sigmoid().cpu().numpy()


def metadata():
    return dict(model=MODEL_ID, protein=ENCODER, segments=SEGMENTS, radius=RADIUS,
                bits=BITS, rdkit=rdBase.rdkitVersion)


def load_model(checkpoint, device):
    blob = torch.load(Path(checkpoint), map_location="cpu", weights_only=True)
    if blob["features"] != metadata():
        raise ValueError("Incompatible model or featurizer version")
    threshold = float(blob["threshold"])
    if not 0 <= threshold <= 1:
        raise ValueError("Invalid decision threshold")
    model = NCModel()
    model.load_state_dict(blob["state_dict"], strict=True)
    return model.eval().to(device), threshold


def predict_pairs(frame, checkpoint, device="cpu", cache=None):
    """Score normalized sequences and isomeric SMILES in input order."""
    model, threshold = load_model(checkpoint, device)
    inputs = Inputs(frame[["sequence", "smiles"]], device, cache)
    return scores(model, inputs, inputs.rows), threshold
