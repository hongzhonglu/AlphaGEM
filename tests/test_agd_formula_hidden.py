"""Recovery is scoped to source slots; a known alias cannot erase an R group."""

from copy import deepcopy

import pytest

from src.agd_formula_hidden import _resolve, _slots


def test_explicit_substituent_or_unknown_stereo_never_replaces_a_template():
    source = dict(smiles="*C(=O)O", formula="CHO2R", charge="0")
    assert _resolve(source, "CC(=O)O", "C2H4O2", 0) == ("specific_target_conflict", None)
    assert _resolve(source, "*CC(=O)O", "C2H3O2", 0) == ("different_generic_core", None)
    stereo = dict(smiles="*C(O)C", formula="C2H5OR", charge="0")
    assert _resolve(stereo, "*C(O)C", "C2H5O", 0) == ("unresolved_stereo", None)


def test_two_way_proton_edit_keeps_legacy_template_and_full_evidence():
    source = dict(smiles="*C(=O)O", formula="CHO2R", charge="0")
    original = deepcopy(source)
    reason, proof = _resolve(source, "*C(=O)[O-]", "CO2", -1)
    assert source == original and reason == "verified_proton_form"
    assert proof["edit"]["forward"][0][-1] == -1
    assert proof["edit"]["reverse"][0][-1] == 1


def test_replay_only_documented_proton_corrections_per_site():
    source = {
        "source_stoichiometry": '-1:cpd1:2:"x";1:cpd1:5:"x"',
        "roles": ["2", "5"], "compound_links": {"cpd1": "x"},
        "normalized_terms": [["x", 0, "-1"], ["x", 1, "1"], ["h", 0, "1"]],
        "per_role_proton_correction": {"0": "1"}, "target": "p",
    }
    terms = [(0, "x", 0, "-1"), (1, "x", 1, "1"), (2, "h", 0, "1")]
    slots = _slots(source, terms, "h")
    assert slots["x", 1] == [("cpd1", "5", "1")]
    source["per_role_proton_correction"] = {"1": "1"}
    with pytest.raises(ValueError, match="coefficient or role"):
        _slots(source, terms, "h")
