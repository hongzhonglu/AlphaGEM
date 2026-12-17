"""Regression tests for graph-backed form edits and alternate carrier equations."""

import pytest

from src.agd_formula_residual import _correct, _form, _hidden, _kind, _seed_witness


def test_amidate_resonance_is_replayed_both_ways():
    status, proof = _form("CC([O-])=N", "CC(N)=O", "C2H4NO", "-1")
    assert status == "verified_form"
    assert proof["source"] != proof["resonance"]
    assert [(e, dh) for i, j, e, dh in proof["forward"]] == [("N", 1)]
    assert [(e, dh) for i, j, e, dh in proof["reverse"]] == [("N", -1)]


@pytest.mark.parametrize("source,target,formula,charge", [
    ("[Fe+2]", "[Fe+3]", "Fe", "2"),
    ("C[C@@H](F)C(=O)O", "C[C@H](F)C(=O)[O-]", "C3H5FO2", "0"),
    ("CC(F)C(=O)O", "C[C@H](F)C(=O)[O-]", "C3H5FO2", "0"),
    ("CC(=O)O", "CC(=O)[O-]", "C2H3O2", "0"),
])
def test_no_redox_stereochemistry_or_original_composition_repair(source, target, formula, charge):
    status, proof = _form(source, target, formula, charge)
    assert status not in ("identical", "verified_form")
    assert proof is None


def test_transport_form_edit_is_local_even_if_proton_exists_on_opposite_side():
    acid = dict(source_id="acid", id="acetate", role=0, coefficient="-1", raw_formula="C2H4O2",
                raw_charge="0", smiles="CC(=O)O", formula="C2H3O2", charge=-1)
    acetate = dict(acid, source_id="base", role=1, coefficient="1", raw_formula="C2H3O2",
                   raw_charge="-1", smiles="CC(=O)[O-]")
    proton = dict(source_id="H", id="p", role=1, coefficient="1", raw_formula="H",
                  raw_charge="1", smiles="[H+]", formula="H", charge=1)
    status, adjustments, _ = _correct([acid, acetate, proton], {"H": "1", "charge": "1"},
                                      {"acetate": "CC(=O)[O-]", "p": "[H+]"}, "p", 2)
    assert status == "verified_local_proton_form"
    assert adjustments == {"0": "-1"}


def test_recovered_placeholder_is_not_counted_as_a_concrete_graph():
    left = dict(source_id="a", id="adopted", role=0, coefficient="-1", raw_formula="HOR",
                raw_charge="0", smiles="*O", formula="H2O", charge=0)
    right = dict(left, source_id="b", id="generic", coefficient="1", formula="HOR")
    hidden, adjustments, proof = _hidden([left, right], {"adopted": "O"}, "p", 1)
    assert hidden == [left] and adjustments == {} and proof == []


def test_alternative_requires_a_balanced_original_and_matching_noncarrier_ids():
    compounds = {"cpd1": ("H2O2", "0", "OO"), "cpd2": ("O2", "0", "O=O"),
                 "cpd3": ("H2O", "0", "O"), "cpd4": ("H2O2", "0", "OO")}
    missing = [dict(source_id="cpd1", coefficient="-2"), dict(source_id="cpd2", coefficient="1")]
    original = '-2:cpd1:0:"a";1:cpd2:0:"b";2:cpd3:0:"c"'
    assert _seed_witness(original, missing, compounds) == "1"
    assert _seed_witness(original.replace("2:cpd3", "1:cpd3"), missing, compounds) is None
    assert _seed_witness(original.replace("cpd1", "cpd4"), missing, compounds) is None
    assert _kind({"H": "-4", "O": "-2"}) == "water_with_possible_protons"
    assert _kind({"H": "-4", "O": "-1"}) == "other_hydrogen_oxygen_charge"
