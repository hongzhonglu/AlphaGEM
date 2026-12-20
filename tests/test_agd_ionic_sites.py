"""R10 single-molecule controls. No archived database or generated isomers."""
import json

import pytest

from src.agd_ionic_sites import prove


ACID = ("CC(O)C(=O)O", "C3H6O3", 0)
R_ACID = ("C[C@@H](O)C(=O)O", "C3H6O3", 0)
R_ION = ("[O-]C(=O)[C@H](O)C", "C3H5O3", -1)
S_ION = ("[O-]C(=O)[C@@H](O)C", "C3H5O3", -1)


def test_partial_stereo_and_proton_change_have_independent_site_witnesses():
    proof = prove("lactic acid", ACID, R_ION)
    assert json.loads(json.dumps(proof)) == proof
    assert proof["projected"] == R_ACID[0]
    assert proof["mapping"] == [5, 3, 4, 1, 2, 0]
    assert proof["forward"] == [[5, 0, "O", -1]] and proof["reverse"] == [[0, 5, "O", 1]]
    assert proof["stereo"] == [{"source": [1], "target": [3]}]
    assert proof["delta"] == -1
    # A real alternative remains distinguishable. No isomer is selected by name.
    assert prove("lactic acid", ACID, S_ION)["projected"] != proof["projected"]
    assert prove("lactic acid", R_ACID, S_ION) is None
    assert prove("lactic acid", R_ACID, R_ION)["stereo"] == []
    assert prove("lactic acid", R_ION, R_ACID)["forward"] == proof["reverse"]


def test_empty_ledger_stereo_only_and_zero_net_zwitterion_are_different():
    same = prove("lactic acid", R_ACID, R_ACID)
    assert same["forward"] == same["reverse"] == same["ionic"] == same["stereo"] == []
    stereo = prove("lactic acid", ACID, R_ACID)
    assert stereo["stereo"] and not stereo["forward"]
    glycine = prove("glycine", ("NCC(=O)O", "C2H5NO2", 0), ("[O-]C(=O)C[NH3+]", "C2H5NO2", 0))
    assert glycine["delta"] == 0 and not glycine["stereo"]
    assert glycine["forward"] == [[0, 4, "N", 1], [4, 0, "O", -1]]
    assert glycine["reverse"] == [[0, 4, "O", 1], [4, 0, "N", -1]]


def test_a_name_can_veto_but_never_resolve_structure():
    assert prove("(R)-lactic acid", ACID, R_ION)
    assert prove("(S)-lactic acid", ACID, R_ION) is None
    assert prove("DL-lactic acid", ACID, R_ION) is None
    assert prove("(R)-lactic acid", ACID, ACID) is None
    assert prove("(S)-lactic acid", R_ACID, S_ION) is None


def test_phosphate_hydroxyl_and_adjacent_stereocentre_are_separate():
    neutral = ("COP(=O)(O)OC(C)C(=O)O", "C4H9O6P", 0)
    strict = ("COP(=O)([O-])O[C@H](C)C(=O)[O-]", "C4H7O6P", -2)
    proof = prove("phosphate diester", neutral, strict)
    assert proof["ionic"] == [{"center": 2, "hydroxyl": [4]}]
    assert proof["forward"] == [[4, 4, "O", -1], [10, 10, "O", -1]]
    assert proof["stereo"] == [{"source": [6], "target": [6]}]
    assert proof["projected"] == "COP(=O)(O)O[C@H](C)C(=O)O"
    wrong = ("COP(=O)(O)O[C@@H](C)C(=O)O", "C4H9O6P", 0)
    assert prove("phosphate diester", wrong, strict) is None
    # Even an explicit P configuration may not silently disappear.
    specified = ("CO[P@](=O)(O)OCC", "C3H9O4P", 0)
    assert prove("", specified, ("COP(=O)([O-])OCC", "C3H8O4P", -1)) is None
    assert prove("", specified, ("CO[P@@](=O)(O)OCC", "C3H9O4P", 0)) is None


def test_one_alkene_can_be_completed_without_reversing_its_neighbour():
    source = ("CC=C/C=C/C(=O)O", "C6H8O2", 0)
    end = ("C/C=C/C=C/C(=O)[O-]", "C6H7O2", -1)
    proof = prove("hexadienoic acid", source, end)
    assert proof["stereo"] == [{"source": [1, 2], "target": [1, 2]}]
    changed = (r"C/C=C/C=C\C(=O)[O-]", "C6H7O2", -1)
    assert prove("hexadienoic acid", source, changed) is None
    assert prove("(Z)-hexadienoic acid", source, end) is None


@pytest.mark.parametrize("original,target", [
    (("CC=O", "C2H4O", 0), ("C=CO", "C2H4O", 0)),  # tautomers
    (("COC", "C2H6O", 0), ("CCO", "C2H6O", 0)),  # connectivity
    (("C", "CH4", 0), ("[CH3-]", "CH3", -1)),  # not a heteroatom
    (("CO", "CH4O", 0), ("C[O]", "CH3O", 0)),  # radical
    (("[13CH3]O", "CH4O", 0), ("CO", "CH4O", 0)),
    (("[CH3:1]O", "CH4O", 0), ("CO", "CH4O", 0)),
    (("CO.Cl", "CH5OCl", 0), ("CO.Cl", "CH5OCl", 0)),
    (ACID, (R_ION[0], "C3H6O3", -1)),  # incorrect formula
    ((ACID[0], ACID[1], -1), R_ION),  # incorrect charge
    (R_ACID, ACID),  # unresolved target
])
def test_non_proton_edits_and_unvalidated_inputs_are_rejected(original, target):
    assert prove("", original, target) is None
