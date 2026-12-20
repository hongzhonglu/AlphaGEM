"""R8 ionization is a reversible representation change, never stereo inference."""

from fractions import Fraction

import pytest

from src.agd_variant_phosphate import _ionize, _compare, _project, _combinations


def test_only_terminal_oxygen_changes_and_remaining_stereo_is_preserved():
    acid = "C[C@H](O)COP(=O)(O)OC"
    ion = _ionize(acid, "C4H11O5P", 0)
    assert ion["forward"] == [[7, 7, "O", -1]]
    assert ion["reverse"] == [[7, 7, "O", 1]]
    assert ion["original_atom_sites"][0]["hydroxyl"] == 7
    assert _compare(ion, "COP(=O)([O-])OC[C@H](C)O", "C4H10O5P", -1)
    assert not _compare(ion, "COP(=O)([O-])OC[C@@H](C)O", "C4H10O5P", -1)


@pytest.mark.parametrize("smiles,formula,charge", [
    ("CC(O)COP(=O)(O)OC", "C4H11O5P", 0),     # unresolved carbon
    ("CC=CCOP(=O)(O)OC", "C5H11O4P", 0),     # unresolved E/Z
    ("CCO[P@](=O)(O)OC", "C3H9O4P", 0),      # explicitly specified phosphorus
    ("CCOP(=S)(O)OC", "C3H9O3PS", 0),        # no interchangeable =O
    ("C[S+](CC)CCC", "C6H15S", 1),           # real sulfonium stereo
    ("CCOP(=O)(O)OC", "C3H8O4P", 0),         # inconsistent source
    ("CCOP(=O)(O)OC", "C3H9O4P", -1),
])
def test_no_form_edit_for_other_kinds_of_uncertainty(smiles, formula, charge):
    assert _ionize(smiles, formula, charge) is None


def test_internal_proton_transfer_is_not_an_extra_proton():
    ion = _ionize("NCCOP(=O)(O)OC", "C3H10NO4P", 0)
    proof = _compare(ion, "COP(=O)([O-])OCC[NH3+]", "C3H10NO4P", 0)
    assert proof["secondary_edits"]["forward"][0][2:] == ["N", 1]
    assert proof["secondary_edits"]["reverse"][0][2:] == ["N", -1]


def test_compensation_does_not_cancel_across_membrane_or_change_water():
    acid, ion = "CCOP(=O)(O)OC", "CCOP(=O)([O-])OC"
    compounds = {"a": ("C3H9O4P", 0, acid), "i": ("C3H8O4P", -1, ion),
                 "p": ("H", 1, "[H+]"), "w": ("H2O", 0, "O")}
    terms = [("a", 0, Fraction(-1, 2)), ("a", 1, Fraction(1, 2)),
             ("p", 0, Fraction(1, 2)), ("p", 1, Fraction(-1, 2)),
             ("w", 0, Fraction(-1)), ("w", 1, Fraction(1))]
    result = _project(terms, {"a": {"mid": "i"}}, compounds, "p")
    assert result["terms"] == [["i", 0, "-1/2"], ["i", 1, "1/2"], ["w", 0, "-1"], ["w", 1, "1"]]
    assert result["proof"]["local_protons"] == {"0": "-1/2", "1": "1/2"}
    assert _project(terms[:-1], {"a": {"mid": "i"}}, compounds, "p") is None


def test_distinct_proton_forms_are_not_joint_stereo_ambiguity():
    compounds = {m: ("unused", 0, m[0]) for m in ("a", "a2", "b", "c")}
    ions = {m: [{"mid": "ionic1"}, {"mid": "ionic2"}] for m in ("a", "a2")}
    members = {m: [{"mid": m + "1"}, {"mid": m + "2"}] for m in ("b", "c")}
    variants = list(_combinations(set(compounds), compounds, ions, members, {"b", "c"}))
    assert len(variants) == 8
    assert all(multiple and v["a"]["mid"] == v["a2"]["mid"] for v, multiple in variants)
    one = list(_combinations({"a", "a2", "b"}, compounds, ions, members, {"b", "c"}))
    assert len(one) == 4 and not any(multiple for v, multiple in one)
