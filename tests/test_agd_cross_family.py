"""Positive and negative controls for cross-source family associations."""
from fractions import Fraction

from src.agd_cross_family import _category, _maps


def test_count_entire_acid_not_just_the_substituent():
    label = "Long-Chain-Fatty-Acids"
    ok, detail = _category(label, "C" * 16 + "(=O)[O-]", "*CCC", -1)
    assert not ok and detail["carbons"] == 16
    bad, detail = _category(label, "C" * 26 + "(=O)[O-]", "*" + "C" * 13, -1)
    assert bad == "chain_length_conflict" and detail["carbons"] == 26


def test_acyl_class_preserves_double_bond_position_and_geometry():
    tail = "O[C@H](CC(=O)[O-])C[N+](C)(C)C"
    for bond, expected in (("/", "9E"), ("\\", "9Z")):
        graph = "CCCCCCCC/C=C" + bond + "CCCCCCCC(=O)" + tail
        issue, proof = _category("O-Acyl-L-Carnitines", graph, "", 0)
        assert not issue and proof["positions"] == expected and proof["carbons"] == 18
    assert _category("O-Acyl-L-Carnitines", graph.replace("@H", "@@H"), "", 0)[0]


def test_scaffold_alone_does_not_certify_class():
    assert _category("Acids", "NCC(=O)O", "*CN", 0)[0]
    assert _category("Acids", "CCC(=O)[O-]", "*CC", 0)[0] == "member_charge_conflict"
    assert _category("Acetic ester", "CC(=O)OCCN", "*CCN", 0)[0]
    assert _category("Acetic ester", "CC(=O)OCC(C)C", "*CC(C)C", 0)[0] == ""


def test_matching_protects_antiport_and_proton_coupling():
    acid = "CCC(=O)[O-]"
    specs = {"proton": ("", "", 1, "[H+]"), "concrete": ("", "", -1, acid)}
    wild = {"acid": {"core": "*C(=O)[O-]"}}
    terms = [("acid", 0, Fraction(-1)), ("acid", 1, Fraction(1)),
             ("proton", 1, Fraction(-1)), ("proton", 0, Fraction(1))]
    child = [("concrete", 1, -1), ("concrete", 0, 1), ("proton", 0, -1), ("proton", 1, 1)]
    assert list(_maps(terms, child, wild, wild, specs))
    child[2:] = [("proton", 0, 1), ("proton", 1, -1)]
    assert not list(_maps(terms, child, wild, wild, specs))
    child[2:] = [("proton", 0, -2), ("proton", 1, 2)]
    assert not list(_maps(terms, child, wild, wild, specs))
