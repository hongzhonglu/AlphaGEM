"""Protect the content keys and prepared feature boundary without heavy model dependencies."""

from io import BytesIO
import json

import numpy as np
import pytest
from rdkit import Chem

from src import ezspecificity_batch as batch
from src.ec_specificity import content_digest


def _pair(sequence="MA", smiles="CCO"):
    values = dict(sequence=sequence, smiles=smiles)
    return dict(pair_id=content_digest(values), **values)


def test_deduplication_preserves_distinct_targets_and_stereochemistry():
    a, b = _pair(smiles="C[C@H](O)F"), _pair(smiles="C[C@@H](O)F")
    c = _pair(sequence="MT", smiles=a["smiles"])
    pairs, files = batch._inputs([a, b, c, dict(a)])
    assert pairs == [a, b, c]
    assert len(files) == 2 + 2 + 2 * 3  # Two proteins, two graphs, three distinct poses.
    with pytest.raises(ValueError, match="pair_id"):
        batch._inputs([a, dict(a, sequence="MH")])
    with pytest.raises(ValueError, match="canonical"):
        batch._inputs([_pair(smiles="OCC")])


def test_missing_or_modified_features_cannot_be_silently_reindexed(tmp_path):
    pair = _pair()
    for name in batch.feature_paths(pair).values():
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(b"first")
    manifest = batch.index_features(tmp_path, [pair])
    hashes = json.loads(manifest.read_text())["files"]
    with pytest.raises(ValueError, match="Missing EZSpecificity feature hash"):
        batch.score_pairs(tmp_path, tmp_path, [pair, _pair("CT")])
    name = batch.feature_paths(pair)["pocket"]
    (tmp_path / name).write_bytes(b"changed")
    with pytest.raises(ValueError, match="digest mismatch"):
        batch._read_feature(tmp_path, name, hashes)
    with pytest.raises(FileExistsError):
        batch.index_features(tmp_path, [pair])
    (tmp_path / name).unlink()
    with pytest.raises(FileNotFoundError):
        batch.score_pairs(tmp_path, tmp_path, [pair])


@pytest.mark.parametrize("sequence,embedding", [
    ("MT", np.ones((2, 1280))),             # Same length, different protein
    ("MA", np.ones(1280)),                  # Mean-only embedding
    ("MA", np.full((2, 1280), np.nan)),
    ("MA", np.zeros((2, 1280))),
    ("MA", np.array([object()])),
])
def test_bad_residue_vectors_rejected(sequence, embedding):
    stream = BytesIO()
    np.savez(stream, sequence=sequence, embedding=embedding)
    with pytest.raises(ValueError):
        batch._vectors(stream.getvalue(), "sequence", "MA", {"embedding": (2, 1280)})


def _block(indices):
    mol = Chem.MolFromSmiles("CCO")
    conf = Chem.Conformer(3)
    for atom, index, coords in zip(mol.GetAtoms(), indices,
                                   [(0., 0., 0.), (1., 0., 0.), (1., 1., 1.)]):
        atom.SetAtomMapNum(index)
        conf.SetAtomPosition(atom.GetIdx(), coords)
    mol.AddConformer(conf)
    return Chem.MolToMolBlock(mol).encode() + b"$$$$\n"


def test_ligand_must_match_each_atom_and_be_a_single_pose():
    valid = _block([0, 1, 2])
    assert batch._ligand(valid, "CCO").GetNumAtoms() == 3
    with pytest.raises(ValueError, match="atom order"):
        batch._ligand(_block([0, 2, 1]), "CCO")
    with pytest.raises(ValueError, match="zero-based"):
        batch._ligand(_block([0, 0, 0]), "CCO")
    with pytest.raises(ValueError, match="exactly one"):
        batch._ligand(valid + valid, "CCO")


def test_pose_requires_heavy_atom_contact_in_the_same_coordinate_frame():
    pocket = dict(element=np.array([6, 7, 1]), pos=np.array([[0., 0., 0.], [0., 2., 0.], [9., 0., 0.]]))
    ligand = dict(element=np.array([6, 8]), pos=np.array([[10., 0., 0.], [11., 0., 0.]]))
    batch._check_pose(pocket, ligand, cutoff=10)
    with pytest.raises(ValueError, match="within the model cutoff"):
        batch._check_pose(pocket, ligand, cutoff=9)  # Nearby hydrogen alone cannot qualify.
    with pytest.raises(ValueError, match="collapsed"):
        batch._check_pose(pocket, dict(ligand, pos=np.ones((2, 3))), cutoff=10)
    with pytest.raises(ValueError, match="collapsed"):
        batch._check_pose(pocket, dict(ligand, pos=ligand["pos"] - [10., 0., 0.]), cutoff=10)
