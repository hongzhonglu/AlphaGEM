"""Synthetic, offline CCD negative controls. No publisher files are required."""
from hashlib import sha256

import pytest
from rdkit import Chem

from src.agd_replay_ccd import _check_descriptors, _match, _read, _reducing_end, audit


def _descriptors(graph):
    # Exercise independent descriptors with an explicit atom and bond table.
    mol = Chem.MolFromSmiles(graph)
    key, inchi = Chem.MolToInchiKey(mol), Chem.MolToInchi(mol)
    data = {}
    fields = ("comp_id", "type", "program", "descriptor")
    for i, col in enumerate(zip(("X", "SMILES_CANONICAL", "A", graph),
                                ("X", "SMILES_CANONICAL", "B", Chem.MolToSmiles(mol)),
                                ("X", "SMILES", "A", Chem.MolToSmiles(mol, isomericSmiles=False)),
                                ("X", "InChI", "I", inchi), ("X", "InChIKey", "I", key))):
        data["_pdbx_chem_comp_descriptor." + fields[i]] = list(col)
    centres = dict(Chem.FindMolChiralCenters(mol, useLegacyImplementation=False))
    explicit = Chem.AddHs(mol)
    atoms = list(explicit.GetAtoms())
    prefix = "_chem_comp_atom."
    data[prefix + "comp_id"] = ["X"] * len(atoms)
    data[prefix + "atom_id"] = [str(a.GetIdx()) for a in atoms]
    data[prefix + "type_symbol"] = [a.GetSymbol() for a in atoms]
    data[prefix + "charge"] = [str(a.GetFormalCharge()) for a in atoms]
    data[prefix + "pdbx_stereo_config"] = [centres.get(a.GetIdx(), "N") for a in atoms]
    bonds = list(explicit.GetBonds())
    prefix = "_chem_comp_bond."
    data[prefix + "comp_id"] = ["X"] * len(bonds)
    data[prefix + "atom_id_1"] = [str(b.GetBeginAtomIdx()) for b in bonds]
    data[prefix + "atom_id_2"] = [str(b.GetEndAtomIdx()) for b in bonds]
    data[prefix + "value_order"] = ["SING" if b.GetBondTypeAsDouble() == 1 else "DOUB" for b in bonds]
    data[prefix + "pdbx_stereo_config"] = ["N"] * len(bonds)
    return data


def test_independent_descriptors_and_atomic_cip_must_agree():
    g, f = "C[C@H](O)C(=O)O", "C3H6O3"
    data = _descriptors(g)
    reason, proof = _check_descriptors(data, "X", f, 0)
    assert not reason and proof["mapping"]["cip"] == {"1": "S"}
    data["_chem_comp_atom.pdbx_stereo_config"][1] = "R"
    assert _check_descriptors(data, "X", f, 0)[0] == "atom_bond_table_conflict"
    data = _descriptors(g)
    data["_pdbx_chem_comp_descriptor.descriptor"][1] = g.replace("@", "@@")
    assert _check_descriptors(data, "X", f, 0)[1] is None
    data = _descriptors(g)
    data["_pdbx_chem_comp_descriptor.descriptor"][-1] = "AAAAAAAAAAAAAA-AAAAAAAAAA-A"
    assert _check_descriptors(data, "X", f, 0)[1] is None
    assert _check_descriptors(_descriptors(g), "X", f, 1)[1] is None


def test_repeated_phosphorus_stereotag_cannot_certify_neutral_phosphate():
    raw = "CO[P@](=O)(O)OCC"
    assert _check_descriptors(_descriptors(raw), "X", "C3H9O4P", 0)[0] == "phosphorus_stereotag_not_admissible"


def test_free_reducing_end_needs_all_other_centres_fixed_and_same_chain():
    old, graph = "OC[C@H]1OC(O)C[C@@H]1O", "OC[C@H]1O[C@@H](O)C[C@@H]1O"
    chain = "OC[C@@H](O)[C@@H](O)CC=O"
    assert _reducing_end(old, graph, chain)
    assert not _reducing_end(old, graph, chain.replace("@@", "@", 1))
    assert not _reducing_end(old.replace("[C@H]", "C"), graph, chain)
    assert not _reducing_end(old, graph.replace("[C@H]", "[C@@H]"), chain)
    assert not _reducing_end(old, graph, graph)


def test_label_and_formula_cannot_override_fixed_agd_stereo():
    g, f, name = "C[C@H](O)C(=O)O", "C3H6O3", "lactic acid"
    evidence = dict(formula=f, charge=0, graph=g)
    target = (f, 0, g.replace("@", "@@"), "rep", (), ())
    reason, result = _match(target, name, dict(names=[name]), evidence)
    assert reason == "agd_connectivity_or_stereo_conflict" and result is None


def test_obsolete_record_and_tamper_are_not_silent(tmp_path):
    record = b"data_X\n_chem_comp.id X\n_chem_comp.pdbx_release_status OBS\n#\n"
    (tmp_path / "X.cif").write_bytes(record)
    assert _read(tmp_path, "X", sha256(record).hexdigest())[0] == "obsolete_or_replaced"
    with pytest.raises(ValueError, match="Frozen input changed"):
        _read(tmp_path, "X", "0" * 64)
    (tmp_path / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="Changed public CCD receipt"):
        audit(tmp_path, None, tmp_path)
