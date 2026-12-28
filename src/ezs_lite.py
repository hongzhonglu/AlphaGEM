"""Small sequence–molecule classifiers. Region weights are not coordinates."""

import torch
from torch import nn

VARIANTS = ("global", "region", "lite")
WIDTH = 96
FEATURE_DIMS = (640, 8, 2048, 12)


def compatibility(composition, descriptors):
    """Smooth, dimensionless feature products; no claim of a physical energy."""
    acid, base, polar, aromatic, nonpolar, flexible, _, _ = composition.unbind(-1)
    pos, neg, donor, acceptor, aromatic_fraction, logp, area, mass, rot, *_ = descriptors[:, None].unbind(-1)
    return torch.stack((
        acid * pos + base * neg, acid * neg + base * pos,
        polar * donor, polar * acceptor, aromatic * aromatic_fraction, nonpolar * logp,
        polar * area, flexible * rot, nonpolar * mass, aromatic * logp,
    ), dim=-1)


class LiteClassifier(nn.Module):
    """An interaction gate over eight sequence bins and three small expert heads."""

    def __init__(self, variant="lite"):
        super().__init__()
        if variant not in VARIANTS:
            raise ValueError("Unknown variant")
        self.variant = variant
        p, c, b, d = FEATURE_DIMS
        self.register_buffer("mean", torch.zeros(p))
        self.register_buffer("std", torch.ones(p))
        self.protein = nn.Sequential(nn.Linear(p + c, WIDTH), nn.LayerNorm(WIDTH), nn.GELU())
        self.molecule = nn.Sequential(nn.Linear(b + d, WIDTH), nn.LayerNorm(WIDTH), nn.GELU())
        if variant != "global":
            self.relevance = nn.Linear(WIDTH, WIDTH, bias=False)
        if variant == "lite":
            self.bias = nn.Sequential(nn.Linear(10, 16), nn.SiLU(), nn.Linear(16, 1))
            self.router = nn.Linear(WIDTH * 3, 3)
        size = 3 * WIDTH if variant == "global" else 5 * WIDTH
        self.trunk = nn.Sequential(nn.Linear(size, WIDTH), nn.LayerNorm(WIDTH),
                                   nn.GELU(), nn.Dropout(0.15))
        if variant == "lite":
            # Limit each final logit to its own independent subnetwork.
            self.experts = nn.ModuleList([
                nn.Sequential(nn.Linear(WIDTH, 32), nn.GELU(), nn.Linear(32, 1))
                for _ in range(3)
            ])
        else:
            self.experts = nn.Sequential(nn.Linear(WIDTH, WIDTH), nn.GELU(), nn.Linear(WIDTH, 1))

    @torch.no_grad()
    def fit_normalization(self, protein, train_ids):
        """Only unique training identities, never the validation or test rows."""
        train_ids = torch.unique(train_ids)
        if not train_ids.numel():
            raise ValueError("No training proteins")
        # Accumulate per-protein moments so the input table need not be duplicated.
        x = protein.float()
        mean = x.mean(1).index_select(0, train_ids).mean(0)
        second = x.square().mean(1).index_select(0, train_ids).mean(0)
        self.mean.copy_(mean)
        self.std.copy_((second - mean.square()).clamp_min(1e-6).sqrt())

    def forward(self, protein, composition, counts, descriptors):
        normalized = ((protein.float() - self.mean) / self.std).clamp(-8, 8)
        p = self.protein(torch.cat((normalized, composition * 4), dim=-1))
        m = self.molecule(torch.cat((counts.float().log1p(), descriptors), dim=-1))
        avg = p.mean(1)
        features = [avg, m, avg * m]
        if self.variant != "global":
            scores = (self.relevance(p) * m[:, None]).sum(-1) / WIDTH**0.5
            if self.variant == "lite":
                scores = scores + self.bias(compatibility(composition, descriptors)).squeeze(-1)
            local = (scores.softmax(1).unsqueeze(-1) * p).sum(1)
            features.extend([local, local * m])
        hidden = self.trunk(torch.cat(features, dim=1))
        if self.variant == "lite":
            gate = self.router(torch.cat((avg, m, local), dim=-1)).softmax(1)
            logits = torch.cat([expert(hidden) for expert in self.experts], dim=-1)
            return (gate * logits).sum(1)
        return self.experts(hidden).squeeze(1)
