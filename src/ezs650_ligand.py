"""Pinned EZSpecificity GROVER-Large and Morgan features from 2-D SMILES.

Store both GROVER atom branches. The released task/fingerprint.py writes
atom_from_bond twice; the calling model can reproduce that by repeating the
first 1,200 columns. Graph-level output follows fingerprint_source=both.
"""

import argparse
import ast
from collections import defaultdict
from contextlib import redirect_stdout
from functools import lru_cache
from hashlib import sha256
import io
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory
from zipfile import ZipFile

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import Fragments, rdFingerprintGenerator
import torch

from .ezs_nc_data import canonical_smiles

SOURCE = "c695e21c55ce098a9e1104baaba065bfe20fbd752a2b9040552b1349ece3afb0"
CHECKPOINT = "4b0c436fbd6ed8539fa92a0c9f890878f5e3dd8591d959315e773efb6302baaa"
PREFIX = "src/other_softwares/grover_software/"
SCHEMA = f"grover-dual-degree-v1:{SOURCE}:{CHECKPOINT}:{rdBase.rdkitVersion}"
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)


@lru_cache(maxsize=1)
def _source(resources):
    archive = Path(resources) / "src.zip"
    if sha256(archive.read_bytes()).hexdigest() != SOURCE:
        raise ValueError(f"Unexpected EZSpecificity source: {archive}")
    if "grover" in sys.modules:
        raise RuntimeError("Use a fresh process without a different GROVER import")
    with ZipFile(archive) as z, TemporaryDirectory() as tmp:
        for filename in z.namelist():
            if filename.startswith(PREFIX + "grover/") and filename.endswith(".py"):
                z.extract(filename, tmp)
        root = Path(tmp) / PREFIX
        # Avoid resolving to any globally installed namespace package.
        (root / "grover/__init__.py").touch()
        sys.path.insert(0, str(root))
        try:
            from grover.data import mol2graph
            from grover.model.models import GroverFpGeneration
        finally:
            sys.path.pop(0)
        tree = ast.parse((root / "grover/data/task_labels.py").read_text())
        names = next(ast.literal_eval(node.value) for node in tree.body
                     if isinstance(node, ast.Assign) and
                     getattr(node.targets[0], "id", "") == "RDKIT_PROPS")
        if len(names) != 85:
            raise ValueError("Expected 85 ordered RDKit groups")
        return mol2graph, GroverFpGeneration, [getattr(Fragments, n) for n in names]


def _encoder(resources, device):
    graph, cls, groups = _source(Path(resources).resolve())
    path = Path(resources) / "data/pretrain_model/grover_large.pt"
    with path.open("rb") as f:
        digest = sha256()
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
        if digest.hexdigest() != CHECKPOINT:
            raise ValueError(f"Unexpected GROVER-Large checkpoint: {path}")
        f.seek(0)
        with torch.serialization.safe_globals([argparse.Namespace]):
            payload = torch.load(f, map_location="cpu", weights_only=True)
    args = payload["args"]
    args.cuda = torch.device(device).type == "cuda"
    args.no_cache = True
    args.bond_drop_rate = 0
    args.fingerprint_source = "both"
    with torch.random.fork_rng(devices=[]):
        model = cls(args)
    # The frozen zero vector is only used by the mean readout for bondless molecules.
    params = payload["state_dict"]
    params["readout.cached_zero_vector"] = torch.zeros(args.hidden_size)
    model.load_state_dict(params, strict=True)
    return graph, model.eval().requires_grad_(False).to(device), args, groups


def _path(smiles, cache):
    return Path(cache) / (sha256(smiles.encode("utf-8")).hexdigest() + ".npz")


def _check(atoms, pooled, morgan, size):
    if size < 1 or atoms.shape != (size, 2400) or pooled.shape != (4885,) or morgan.shape != (1024,):
        raise ValueError("Incorrect 2-D feature dimensions")
    if not np.isfinite(atoms).all() or not np.isfinite(pooled).all():
        raise ValueError("Non-finite GROVER features")
    if not np.isin(morgan, [0, 1]).all() or not np.isin(pooled[-85:], [0, 1]).all():
        raise ValueError("Invalid binary ligand features")


def load_ligand(smiles, cache):
    """Read features for the canonical SMILES used by the paired dataset."""
    with np.load(_path(smiles, cache), allow_pickle=False) as data:
        if data["schema"].item() != SCHEMA or data["smiles"].item() != smiles:
            raise ValueError("Ligand cache key or encoder mismatch")
        atoms, pooled, morgan = data["atoms"], data["pooled"], data["morgan"]
        _check(atoms, pooled, morgan, int(data["n_atoms"]))
        return atoms, pooled, morgan


def _save(cache, smi, atoms, pooled, morgan, n_atoms):
    _check(atoms, pooled, morgan, n_atoms)
    with NamedTemporaryFile(dir=cache, delete=False) as f:
        tmp = Path(f.name)
        try:
            np.savez(f, schema=SCHEMA, smiles=smi, n_atoms=n_atoms,
                     atoms=atoms, pooled=pooled, morgan=morgan)
            f.close()
            tmp.replace(_path(smi, cache))
        finally:
            tmp.unlink(missing_ok=True)


@torch.inference_mode()
def ensure_ligands(smiles, cache, resources, device="cpu"):
    """Compute missing features only. Inputs must be canonical, concrete SMILES."""
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    by_degree = defaultdict(list)
    with rdBase.BlockLogs():
        for smi in dict.fromkeys(smiles):
            if _path(smi, cache).exists():
                load_ligand(smi, cache)
                continue
            if smi != canonical_smiles(smi):
                raise ValueError("Canonicalize ligand SMILES before preparing features")
            # GROVER's padding token is nonzero. Mixing graph degrees in a batch
            # changes messages, so batch only equal padding widths. This matches
            # a single-molecule call and avoids order- or cache-dependent predictions.
            mol = Chem.MolFromSmiles(smi)
            width = max(1, max(a.GetDegree() for a in mol.GetAtoms()))
            by_degree[width].append(smi)
    if not by_degree:
        return
    graph, model, args, groups = _encoder(resources, device)
    done = 0
    total = sum(map(len, by_degree.values()))
    for width, keys in sorted(by_degree.items()):
        for start in range(0, len(keys), 32):
            batch = keys[start:start+32]
            with rdBase.BlockLogs():
                mols = [Chem.MolFromSmiles(s) for s in batch]
                fg = [np.array([fn(mol) != 0 for fn in groups], np.float32) for mol in mols]
                inputs = graph(batch, {}, args).get_components()
            if inputs[2].shape[1] != width:
                raise ValueError("Inconsistent GROVER graph width")
            with redirect_stdout(io.StringIO()):
                bond, atom, pooled = model(inputs, fg)
            atoms = torch.cat([bond, atom], dim=1).cpu().numpy()
            pooled = pooled.cpu().numpy()
            for i, (offset, n) in enumerate(inputs[5].tolist()):
                mol = mols[i]
                _save(cache, batch[i], atoms[offset:offset+n], pooled[i],
                      MORGAN.GetFingerprintAsNumPy(mol), mol.GetNumAtoms())
            done += len(batch)
            if done % 512 < 32 or done == total:
                print(f"GROVER: {done}/{total}", flush=True)
