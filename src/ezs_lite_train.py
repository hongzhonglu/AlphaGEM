"""Offline supervised fitting for the compact classifiers, with validation-only selection."""

from copy import deepcopy

import numpy as np
import torch
from torch.nn import functional as F

from .ezs_binary_audit import binary_summary, validation_cutoff
from .ezs_lite import FEATURE_DIMS, LiteClassifier


class Tables:
    def __init__(self, data, device):
        self.device = torch.device(device)
        keys = ("protein", "composition", "counts", "descriptors")
        p, c, m, d = (torch.as_tensor(data[k], device=device) for k in keys)
        if (p.ndim != 3 or c.shape[:2] != p.shape[:2] or p.shape[1] != 8
                or c.ndim != 3 or m.ndim != 2 or d.ndim != 2 or len(m) != len(d)
                or tuple(a.shape[-1] for a in (p, c, m, d)) != FEATURE_DIMS
                or not all(torch.isfinite(x).all() for x in (p, c, m, d))
                or (m < 0).any()):
            raise ValueError("Incompatible feature tables")
        self.protein, self.composition = p, c.float()
        self.counts, self.descriptors = m, d.float()

    def indices(self, pairs):
        if (pairs.ndim != 2 or pairs.shape[1] != 2 or not len(pairs)
                or pairs.dtype.kind not in "iu" or pairs.min() < 0
                or pairs[:, 0].max() >= len(self.protein)
                or pairs[:, 1].max() >= len(self.counts)):
            raise ValueError("Pair outside the supplied feature tables")
        return torch.as_tensor(pairs, dtype=torch.long, device=self.device)

    def batch(self, ids):
        p, m = ids.unbind(1)
        return (self.protein.index_select(0, p), self.composition.index_select(0, p),
                self.counts.index_select(0, m), self.descriptors.index_select(0, m))


@torch.inference_mode()
def predict(model, tables, pairs, batch_size=2048):
    """Return raw logits in the original order."""
    model.eval()
    indices = tables.indices(pairs)
    result = torch.cat([model(*tables.batch(i)) for i in indices.split(batch_size)])
    if not torch.isfinite(result).all():
        raise ValueError("Nonfinite prediction")
    return result.cpu().numpy()


def group_weights(groups, size):
    """Reduce the influence of large sources using training counts alone."""
    groups = np.asarray(groups)
    if groups.shape != (size,) or groups.dtype.kind not in "iu" or groups.min() < 0:
        raise ValueError("Expected one nonnegative group ID per training row")
    _, indices, counts = np.unique(groups, return_inverse=True, return_counts=True)
    weights = 1 / np.sqrt(counts[indices])
    return (weights / weights.mean()).astype(np.float32)


def fit(tables, train, val, variant, *, seed=3407, batch_size=4096, epochs=20,
        training_groups=None):
    """Train and select without taking a test array, applying the same rule to every arm."""
    if min(batch_size, epochs) < 1:
        raise ValueError("Expected positive batch size and epochs")
    for rows in (train, val):
        if rows.ndim != 2 or rows.shape[1] != 3 or set(np.unique(rows[:, 2])) != {0, 1}:
            raise ValueError("Expected protein, molecule and binary label, with both classes")
    indices = tables.indices(train[:, :2])
    tables.indices(val[:, :2])
    union = np.vstack([train[:, :2], val[:, :2]]).astype(np.int64)
    if len(np.unique(union[:, 0] * len(tables.counts) + union[:, 1])) != len(union):
        raise ValueError("Repeated pair in training or validation")
    y = torch.as_tensor(train[:, 2], dtype=torch.float32, device=tables.device)
    weights = None
    if training_groups is not None:
        weights = torch.as_tensor(group_weights(training_groups, len(train)), device=tables.device)
    torch.manual_seed(seed)
    model = LiteClassifier(variant).to(tables.device)
    model.fit_normalization(tables.protein, indices[:, 0])
    cuda = tables.device.type == "cuda"
    opt = torch.optim.AdamW(model.parameters(), lr=0.002, weight_decay=0.012, fused=cuda)
    steps = epochs * ((len(train) + batch_size - 1) // batch_size)
    # PyTorch's first phase divides by pct_start * steps - 1.
    schedule = torch.optim.lr_scheduler.OneCycleLR(
        opt, max_lr=0.002, total_steps=steps, pct_start=0.2 if steps == 10 else 0.1,
        final_div_factor=10, cycle_momentum=False)
    history = []
    best_key = None
    for epoch in range(1, epochs + 1):
        model.train()
        total = torch.zeros((), device=tables.device)
        for subset in torch.randperm(len(train), device=tables.device).split(batch_size):
            batch = tables.batch(indices.index_select(0, subset))
            opt.zero_grad(set_to_none=True)
            with torch.autocast("cuda", dtype=torch.bfloat16, enabled=cuda):
                logits = model(*batch)
                loss = F.binary_cross_entropy_with_logits(
                    logits, y[subset], weight=None if weights is None else weights[subset])
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.)
            opt.step()
            schedule.step()
            total += loss.detach() * len(subset)
        if not torch.isfinite(total):
            raise ValueError("Nonfinite training loss")
        scores = predict(model, tables, val[:, :2])
        cutoff = validation_cutoff(val[:, 2], scores)
        report = binary_summary(val[:, 2], scores, cutoff)
        row = dict(epoch=epoch, loss=float(total / len(train)), cutoff=cutoff, **report)
        history.append(row)
        key = report["f1"], report["mcc"] if report["mcc"] is not None else -1.
        if best_key is None or key > best_key:
            best_key = key
            best = deepcopy(model).eval()
            chosen = row
    return best, chosen, history
