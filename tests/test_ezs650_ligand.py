"""Check cache isolation and GROVER batch invariance without external weights."""

from types import SimpleNamespace

import numpy as np
import pytest
import torch
from rdkit import Chem

from src import ezs650_ligand as ligand


def test_missing_different_degrees_and_cache_hits(tmp_path, monkeypatch):
    batches = []

    def graph(batch, *args):
        batches.append(batch)
        counts = []
        offset = 1  # GROVER has one leading padding row.
        width = 1
        for smi in batch:
            mol = Chem.MolFromSmiles(smi)
            width = max(width, max(a.GetDegree() for a in mol.GetAtoms()))
            counts.append((offset, mol.GetNumAtoms()))
            offset += mol.GetNumAtoms()
        components = (None, None, torch.zeros(offset, width), None, None, torch.tensor(counts))
        return SimpleNamespace(get_components=lambda: components)

    def model(components, fg):
        n, width = components[2].shape
        bond = torch.full((n, 1200), float(width))
        bond[0] = 0
        return bond, -bond, torch.zeros(len(fg), 4885)

    monkeypatch.setattr(ligand, "_encoder", lambda *_: (graph, model, None, []))
    ligand.ensure_ligands(["CCO", "CC(C)O", "CO", "CCO", "CCC"], tmp_path, None)
    assert batches == [["CO"], ["CCO", "CCC"], ["CC(C)O"]]
    atoms, _, _ = ligand.load_ligand("CCO", tmp_path)
    assert atoms.shape == (3, 2400)
    assert (atoms[:, :1200] == 2).all() and (atoms[:, 1200:] == -2).all()
    monkeypatch.setattr(ligand, "_encoder", lambda *_: pytest.fail("Unnecessary recomputation"))
    ligand.ensure_ligands(["CCO", "CO"], tmp_path, None)


@pytest.mark.parametrize("fault", ["smiles", "schema", "atoms", "pooled", "morgan"])
def test_rejects_stale_or_invalid_cached_features(tmp_path, fault):
    fields = dict(schema=ligand.SCHEMA, smiles="CCO", n_atoms=3,
                  atoms=np.zeros((3, 2400)), pooled=np.zeros(4885), morgan=np.zeros(1024))
    if fault in {"smiles", "schema"}:
        fields[fault] = "CCC"
    elif fault == "atoms":
        fields[fault][0, 0] = np.nan
    else:
        fields[fault][-1] = 2
    np.savez(ligand._path("CCO", tmp_path), **fields)
    with pytest.raises(ValueError):
        ligand.ensure_ligands(["CCO"], tmp_path, None)
