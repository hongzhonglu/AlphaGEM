"""Variable-length, two-input runtime for the AlphaGEM 650M classifiers."""

from pathlib import Path

import numpy as np
import pandas as pd
import torch

from . import ezs650_ligand as ligand
from . import ezs650_protein as protein
from .ezs650_model import ResidueAtom

SCHEMA = ("alphagem-nc650-v1", protein.ENCODER, protein.CHECKSUM, ligand.SCHEMA)


def _pack(items, lengths, width, device="cpu"):
    table = torch.empty((sum(lengths), width), dtype=torch.float16, device=device)
    offset = 0
    for item, n in zip(items, lengths):
        if item.shape != (n, width) or n < 1:
            raise ValueError("Unexpected token dimensions")
        table[offset:offset+n].copy_(torch.from_numpy(item))
        offset += n
    if offset != len(table):
        raise ValueError("Missing input features")
    return table


def _expand(table, start, lengths, maximum):
    pos = torch.arange(maximum, device=table.device)
    valid = pos[None, :] < lengths[:, None]
    ids = (start[:, None] + pos).masked_fill_(~valid, 0)
    values = table.index_select(0, ids.flatten()).view(len(lengths), maximum, -1)
    return values, valid


class PairBank:
    """Keep molecule features and one contiguous slab of proteins on the device."""

    def __init__(self, frame, device, cache, resources, slab_tokens=350000, *, resident=False,
                 windowed=False):
        self.device = torch.device(device)
        cache = Path(cache)
        if slab_tokens < 1 or frame.empty or frame[["sequence", "smiles"]].isnull().any().any():
            raise ValueError("Expected complete, normalized protein–substrate pairs")
        pi, seqs = pd.factorize(frame.sequence)
        mi, smiles = pd.factorize(frame.smiles)
        order = np.random.default_rng(3407).permutation(len(seqs))
        pi = np.argsort(order)[pi]
        seqs = seqs[order]
        prepare = protein.prepare_windows if windowed else protein.prepare
        read = protein.read_windows if windowed else protein.read
        # Research CPU inference encodes in FP32, CUDA uses FP16. Keep the
        # CPU fragments out of the historical GPU feature directory.
        protein_cache = cache / "research-cpu" if windowed and self.device.type == "cpu" else cache
        prepare(protein_cache, seqs, device)
        lig_dir = cache / "ligand"
        ligand.ensure_ligands(smiles, lig_dir, resources, device=device)
        if self.device.type == "cuda":
            torch.cuda.empty_cache()
        self.plen = np.array(list(map(len, seqs)), dtype=np.int64)
        self.pstart = self.plen.cumsum() - self.plen
        # On large GPUs populate the same token table directly on the device.
        # Keep slab boundaries so the training sampler is unaffected.
        self.proteins = _pack((read(protein_cache, s) for s in seqs), self.plen, protein.WIDTH,
                              device=self.device if resident else "cpu")
        features = [ligand.load_ligand(s, lig_dir) for s in smiles]
        self.alen = np.array([len(x[0]) for x in features], dtype=np.int64)
        self.astart = self.alen.cumsum() - self.alen
        self.atoms = _pack((x[0] for x in features), self.alen, 2400,
                           device=self.device if resident else "cpu").to(device)
        self.pooled = torch.from_numpy(np.stack([x[1] for x in features])).to(device)
        self.morgan = torch.from_numpy(np.stack([x[2] for x in features])).float().to(device)
        self.pi, self.mi = pi, mi
        self.slabs = []
        i = 0
        while i < len(seqs):
            j = int(self.pstart.searchsorted(self.pstart[i] + slab_tokens))
            right = self.pstart[j] if j < len(seqs) else len(self.proteins)
            self.slabs.append((i, j, self.pstart[i], right))
            i = j
        self.size = len(frame)
        self.rows = torch.tensor(np.stack([self.pstart[pi], self.plen[pi],
                                           self.astart[mi], self.alen[mi], mi], 1), device=device)

    def batches(self, indices, batch_size, rng=None):
        """Length buckets limit padding. Never discard a short last batch."""
        if batch_size < 1:
            raise ValueError("Expected positive batch size")
        indices = np.asarray(indices)
        ps = self.pi[indices]
        order = np.arange(len(self.slabs))
        if rng is not None:
            rng.shuffle(order)
        for slot in order:
            i, j, left, right = self.slabs[slot]
            sel = indices[(ps >= i) & (ps < j)]
            if not len(sel):
                continue
            if rng is not None:
                rng.shuffle(sel)
            key = (self.plen[self.pi[sel]] // 96 * 512 + self.alen[self.mi[sel]] // 12)
            sel = sel[np.argsort(key, kind="stable")]
            starts = np.arange(0, len(sel), batch_size)
            if rng is not None:
                rng.shuffle(starts)
            slab = self.proteins[left:right].to(self.device)
            for start in starts:
                batch = sel[start:start+batch_size]
                longest = int(self.plen[self.pi[batch]].max())
                most = int(self.alen[self.mi[batch]].max())
                ids = torch.as_tensor(batch, device=self.device)
                p, plen, a, alen, m = self.rows.index_select(0, ids).unbind(1)
                x, xp = _expand(slab, p - int(left), plen, longest)
                y, yp = _expand(self.atoms, a, alen, most)
                if self.device.type == "cpu":
                    x, y = x.float(), y.float()
                yield ids, (x, y, self.pooled[m], self.morgan[m], xp, yp)
            del slab


@torch.no_grad()
def predict(model, bank, indices, batch_size=128, *, mixed=False, logits=False):
    model.eval()
    result = torch.full((bank.size,), float("nan"), device=bank.device)
    # BF16 attention can reorder close pairs when batch padding changes. Use
    # FP32 for the final validation cutoff, test metrics and standalone scores.
    with torch.autocast("cuda", dtype=torch.bfloat16, enabled=mixed and bank.device.type == "cuda"):
        for ids, data in bank.batches(indices, batch_size):
            if not mixed:
                p, a, g, bits, pm, am = data
                data = (p.float(), a.float(), g.float(), bits.float(), pm, am)
            raw = model(*data)
            result[ids] = raw if logits else raw.sigmoid()
    pred = result.cpu().numpy()[indices]
    if not np.isfinite(pred).all():
        raise ValueError("Missing or non-finite model scores")
    return pred


def load_model(checkpoint, device, *, expected=None):
    record = torch.load(checkpoint, weights_only=True, map_location="cpu")
    if record.get("schema") != SCHEMA:
        raise ValueError("Invalid NC650 checkpoint or feature version")
    for key, value in (expected or {}).items():
        if record.get(key) != value:
            raise ValueError(f"Incompatible NC650 training checkpoint: {key}")
    threshold = float(record["threshold"])
    if not 0 <= threshold <= 1:
        raise ValueError("Invalid decision threshold")
    model = ResidueAtom(record["variant"])
    model.load_state_dict(record["state_dict"], strict=True)
    return model.eval().to(device), threshold


def predict_pairs(frame, checkpoint, device, cache, resources):
    model, threshold = load_model(checkpoint, device)
    bank = PairBank(frame, device, cache, resources)
    return predict(model, bank, np.arange(bank.size)), threshold
