"""Residue–atom attention without structure, docking or supervised EZS weights."""

import torch
from torch import nn


HIDDEN = 128
HEADS = 8
VARIANTS = ("restore", "enhanced")


def _mean(x, valid):
    return (x * valid.unsqueeze(-1)).sum(1) / valid.sum(1, keepdim=True)


class Interaction(nn.Module):
    """Summarize local interactions, letting each query select relevant sites."""

    def __init__(self):
        super().__init__()
        self.norm = nn.LayerNorm(HIDDEN)
        self.gate = nn.Linear(HIDDEN, 1)

    def forward(self, query, attended, valid):
        response = self.norm(query * attended)
        weight = self.gate(response).squeeze(-1).masked_fill(~valid, -torch.inf)
        return (weight.softmax(1).unsqueeze(-1) * response).sum(1)


class ResidueAtom(nn.Module):
    """Two separately parameterized cross-attentions and a six-input classifier."""

    def __init__(self, variant):
        super().__init__()
        if variant not in VARIANTS:
            raise ValueError(f"Unknown 650M model: {variant}")
        self.variant = variant
        enhanced = variant == "enhanced"
        self.protein = nn.Linear(1280, HIDDEN)
        self.atom = nn.Sequential(nn.Linear(2400, HIDDEN), nn.Linear(HIDDEN, HIDDEN))
        self.pooled = nn.Linear(4885, HIDDEN)
        self.morgan = nn.Linear(1024, HIDDEN)
        dropout = 0.15 if enhanced else 0.9
        self.enzyme_attention = nn.MultiheadAttention(HIDDEN, HEADS, dropout, batch_first=True)
        self.substrate_attention = nn.MultiheadAttention(HIDDEN, HEADS, dropout, batch_first=True)
        if enhanced:
            self.protein_norm = nn.LayerNorm(HIDDEN)
            self.atom_norm = nn.LayerNorm(HIDDEN)
            self.residue_interaction = Interaction()
            self.atom_interaction = Interaction()
        self.head = nn.Sequential(
            nn.Linear(HIDDEN * (8 if enhanced else 6), HIDDEN), nn.ReLU(),
            nn.Linear(HIDDEN, HIDDEN), nn.ReLU(), nn.Linear(HIDDEN, 1),
        )

    def forward(self, protein, atoms, pooled, morgan, protein_valid, atom_valid):
        if self.variant == "restore":
            # The published GROVER export concatenates atom_from_bond twice.
            bond = atoms[..., :1200]
            atoms = torch.cat((bond, bond), dim=-1)
        p, a = self.protein(protein), self.atom(atoms)
        if self.variant == "enhanced":
            p, a = self.protein_norm(p), self.atom_norm(a)
        p_context, _ = self.enzyme_attention(
            p, a, a, key_padding_mask=~atom_valid, need_weights=False)
        a_context, _ = self.substrate_attention(
            a, p, p, key_padding_mask=~protein_valid, need_weights=False)
        features = [_mean(p, protein_valid), _mean(a, atom_valid),
                    _mean(p_context, protein_valid), _mean(a_context, atom_valid),
                    self.pooled(pooled), self.morgan(morgan)]
        if self.variant == "enhanced":
            features.extend([self.residue_interaction(p, p_context, protein_valid),
                             self.atom_interaction(a, a_context, atom_valid)])
        return self.head(torch.cat(features, dim=1)).squeeze(1).float()
