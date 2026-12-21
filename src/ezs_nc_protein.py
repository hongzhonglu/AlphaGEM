"""Frozen sequence encoder used by AlphaGEM's independent pair classifier."""

import hashlib
from pathlib import Path
from tempfile import NamedTemporaryFile

import esm
import numpy as np
import torch

ENCODER = "esm2_t30_150M_UR50D"
SEGMENTS = 8
WIDTH = 640


def _batches(sequences, budget):
    batch = []
    for seq in sorted(sequences, key=len):
        if batch and (len(batch) + 1) * (len(seq) + 2) > budget:
            yield batch
            batch = []
        batch.append(seq)
    if batch:
        yield batch


def _cache_key(seq):
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


@torch.inference_mode()
def encode(sequences, device, cache=None, budget=2400):
    """Return [protein, 8, 640] segment means, excluding padding and BOS/EOS."""
    paths = {}
    missing = {}
    output = np.empty((len(sequences), SEGMENTS, WIDTH), dtype=np.float32)
    if cache is not None:
        precision = "cuda-fp16" if torch.device(device).type == "cuda" else "cpu-fp32"
        directory = Path(cache) / f"{ENCODER}-segments{SEGMENTS}-v1-{precision}"
        directory.mkdir(exist_ok=True, parents=True)
    for i, seq in enumerate(sequences):
        if not 1 <= len(seq) <= 1022:
            raise ValueError("Protein length must be 1..1022 residues")
        if cache is not None:
            path = directory / (_cache_key(seq) + ".npy")
            paths[seq] = path
            if path.exists():
                x = np.load(path, allow_pickle=False)
                if x.shape != (SEGMENTS, WIDTH) or not np.isfinite(x).all():
                    raise ValueError(f"Invalid cached protein embedding: {path}")
                output[i] = x
                continue
        missing.setdefault(seq, []).append(i)
    if not missing:
        return output
    model, alphabet = getattr(esm.pretrained, ENCODER)()
    model.eval().requires_grad_(False)
    if torch.device(device).type == "cuda":
        model.half()
    model.to(device)
    convert = alphabet.get_batch_converter()
    done = 0
    for seqs in _batches(missing, budget):
        _, _, tokens = convert([("", seq) for seq in seqs])
        hidden = model(tokens.to(device), repr_layers=[30])["representations"][30]
        # Each bin is a nonempty contiguous range, including for very short proteins.
        sizes = torch.tensor([len(s) for s in seqs], device=device)[:, None]
        cuts = torch.arange(SEGMENTS + 1, device=device)[None, :] * sizes // SEGMENTS
        starts = cuts[:, :-1]
        ends = torch.maximum(starts + 1, cuts[:, 1:])
        prefix = hidden[:, 1:].float().cumsum(dim=1)
        prefix = torch.nn.functional.pad(prefix, (0, 0, 1, 0))
        rows = torch.arange(len(seqs), device=device)[:, None]
        features = ((prefix[rows, ends] - prefix[rows, starts]) /
                    (ends - starts).unsqueeze(-1)).cpu().numpy()
        if not np.isfinite(features).all():
            raise ValueError("ESM produced non-finite values")
        for s, feature in zip(seqs, features):
            output[missing[s]] = feature
            if cache is not None:
                with NamedTemporaryFile(dir=directory, delete=False) as fp:
                    temp = Path(fp.name)
                    np.save(fp, feature, allow_pickle=False)
                temp.replace(paths[s])
        done += len(seqs)
        if done == len(seqs) or done % 500 < len(seqs) or done < 12:
            print(f"ESM: {done}/{len(missing)}", flush=True)
    return output
