"""Publisher corroboration must not turn an alias into an asserted isomer."""
from collections import Counter
from io import BytesIO

import pytest
from rdkit import Chem

from src.agd_reconcile_registry import _decide, _from_sdf, _review, _sdf


def _block(smiles):
    return Chem.MolToMolBlock(Chem.MolFromSmiles(smiles))


def test_sdf_frame_must_agree_even_if_mol_header_matches():
    raw = b'"CPD-X"\nM  END\n> <FRAME-ID>\nCPD-X\n\n$$$$\n'
    assert len(list(_sdf(BytesIO(raw), {"CPD-X"}))) == 1
    with pytest.raises(ValueError, match="Conflicting"):
        list(_sdf(BytesIO(raw.replace(b"\nCPD-X", b"\nCPD-Y")), {"CPD-X"}))
    with pytest.raises(ValueError, match="Incomplete"):
        list(_sdf(BytesIO(raw.split(b"$$$$")[0]), {"CPD-X"}))


def test_wedge_is_not_an_identity_and_wrong_configuration_is_rejected():
    old, new = "CC(O)C(=O)O", "C[C@H](O)C(=O)O"
    other = new.replace("@", "@@")
    args = old, "C3H6O3", 0, _block(new)
    status, evidence = _from_sdf(*args, [(old, "C3H6O3", "0")])
    assert not status and evidence["wedge_atoms"] and not evidence["same_graph"]
    assert _from_sdf(*args, [(other, "C3H6O3", "0")])[1] is None
    assert _from_sdf(other, *args[1:], [(old, "C3H6O3", "0")])[1] is None
    assert _from_sdf(*args, [(new, "C3H6O3", "-1")])[1] is None


def test_drawing_geometry_is_insufficient():
    old, new = "CC=CC", "C/C=C/C"
    args = old, "C4H8", 0, _block(new)
    assert _from_sdf(*args, [(old, "C4H8", "0")])[1] is None
    assert _from_sdf(*args, [("C/C=C\\C", "C4H8", "0")])[1] is None
    assert _from_sdf(*args, [(new, "C4H8", "0")])[1]["same_graph"]


def test_competing_or_indirect_graphs_need_independent_equation():
    raw = "CC(O)C(=O)O"
    a, b = "C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O"
    witness = dict(source="MetaCyc", accession="A", links=[{"direct": True}],
                   same_graph=True, geometry_not_in_key=False)
    def decide(results):
        return [item["proof"]["member_only"] for item in _decide("lactic acid", raw, results, Counter())]
    assert decide({a: [witness]}) == [False]
    assert decide({a: [witness], b: [dict(witness, accession="B")]}) == [True, True]
    assert decide({a: [dict(witness, links=[{"direct": False}])]}) == [True]
    assert decide({a: [dict(witness, geometry_not_in_key=True)]}) == [True]


def test_checked_cross_link_not_just_equal_formula_or_name():
    old, new = "CC(O)C(=O)O", "C[C@H](O)C(=O)O"
    mol, f = Chem.MolFromSmiles(new), "C3H6O3"
    record = dict(generalized_empirical_formula=f, charge=0, smiles_string=new,
                  inchi_string=Chem.MolToInchi(mol), inchi_key_string=Chem.MolToInchiKey(mol))
    args = (f, 0, old, "rep", set(), ()), "lactate", {"Y": [{"manual_xref": "abc"}]}, {}, {"Y": record}
    def review(smiles=new, status="CHECKED"):
        registry = {"Y": [(smiles, f, 0, "42", status)]}
        return _review(*args, registry, {}, {})[0]
    assert review()[0]["proof"]["member_only"]
    assert not review(status="SUBMITTED")
    assert not review(smiles=new.replace("@", "@@"))
    record["inchi_key_string"] = "not-the-right-key"
    assert not review()


def test_opposite_optical_rotation_is_not_a_member():
    target = ("C3H6O3", 0, "CC(O)C(=O)O", "rep", set(), ())
    args = target, "(-)-label", {}, {"X": [dict(direct=True)]}, {}, {}
    blocks = {"X": [("> <COMMON-NAME>\n(+)-label\n", "hash")]}
    hits, failures = _review(*args, blocks, {})
    assert hits == [] and failures == {"opposite_optical_rotation": 1}
