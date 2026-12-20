"""Negative controls for whole-column chemical classes."""
from copy import deepcopy

import pytest

from src import agd_primary_classes as classes


def _term(mid, smiles, q=1, formula="", charge=0):
    return dict(mid=mid, smiles=smiles, q=q, formula=formula, charge=charge)


def test_signed_class_path_requires_unique_slot_and_same_formula():
    parent = [_term("x", None, -1), _term("y", None, 1, "C2H4")]
    child = [_term("u", "C", -1, "CH4"), _term("v", "C=C", 1, "C2H4")]
    paths = {"u": {"w"}, "w": {"x", "u"}, "v": {"y"}}
    assert classes._paths(parent, child, paths)["slots"][0]["path"] == ["u", "w", "x"]
    assert not classes._paths(parent, child, {"u": {"w"}, "w": {"u"}, "v": {"y"}})
    assert not classes._paths(parent, [child[0], dict(child[1], charge=-1)], paths)
    assert not classes._paths(parent, [child[0], dict(child[1], q=-1)], paths)
    ambiguous = {"u": {"x", "y"}, "v": {"x", "y"}}
    assert not classes._paths([dict(p, q=1, formula="") for p in parent],
                              [dict(c, q=1) for c in child], ambiguous)


def test_nonintegral_participant_does_not_truncate():
    with pytest.raises(ValueError, match="Non-integral"):
        classes._partition(None, {"participants": [{"signed_coefficient": "1/2"}]}, {}, 1)


def test_peroxide_requires_complete_bond_migration_and_unbranched_chain():
    original = dict(smiles="O=C([O-])C/C=C/C=C/[C@@H](OO)C")
    product = dict(smiles="O=C([O-])C[C@H](O)/C=C/[C@H]1O[C@@H]1C")
    assert classes._peroxide_change(original, product)["changed"] == [5, 4, 3]
    assert not classes._peroxide_change(original, dict(smiles="O=C([O-])CC(O)CC[C@H]1O[C@@H]1C"))
    assert not classes._peroxide_change(original, dict(smiles="O=C([O-])CC(O)C(C)C1OC1C"))
    ketone = dict(smiles="O=C([O-])C/C=C/C=C/C(=O)C")
    assert classes._peroxide_change(original, ketone)["method"] == "peroxide_to_carbonyl"
    assert not classes._peroxide_change(original, dict(smiles="O=C([O-])C/C=C/C=C\\C(=O)C"))


def test_two_sites_allow_unordered_tails_only_for_symmetric_positions():
    template = _term("a", "*c1cc(O)cc(*)c1")
    actual = _term("b", "Cc1cc(O)cc(OC)c1")
    assert set(classes._two_site(template, actual)) == {("*C", "*OC")}
    assert not classes._two_site(_term("a", "*c1ccc(O)c(*)c1"), _term("b", "Cc1ccc(O)c(OC)c1"))
    assert not classes._two_site(template, dict(actual, charge=1))


def test_two_oxidations_preserve_unmodified_stereochemistry_and_scale():
    cofactors = [_term(m, "", q) for m, q in (("a", -1), ("b", 1), ("h", 1))]
    parent = cofactors + [_term("x", "*C(*)O", -1), _term("y", "*C(*)=O")]
    child = [dict(m, q=m["q"]*2) for m in cofactors] + [
        _term("u", "C[C@@H](O)[C@@H](F)C[C@H](O)C", -1), _term("v", "CC(=O)[C@@H](F)CC(=O)C")]
    assert classes._carbonyls([], parent, child)["multiplicity"] == "2"
    assert not classes._carbonyls([], parent, [*child[:-1], dict(child[-1], smiles="CC(=O)[C@H](F)CC(=O)C")])
    assert not classes._carbonyls([], parent, [dict(child[0], q=-1), *child[1:]])


def test_negative_carrier_clause_never_excuses_an_excluded_isomer():
    proof = dict(method="dual_direct_carrier_edge", terminal_acceptor_inferred=False,
                 ledger=dict(pair="FAD", fixed=["x", "y"], oxidized="a"),
                 child_terms={"a": dict(q=-1), "x": dict(q=-1, graph="C[C@@H](O)C(=O)[O-]"), "y": dict(q=1)})
    block = "It has lower activity with a, b and c, and no activity with the (S) isomers."
    assert classes._comment(block, None, proof)
    other = deepcopy(proof)
    other["child_terms"]["x"]["graph"] = "C[C@H](O)C(=O)[O-]"
    assert classes._comment(block, None, other) is None
    assert classes._comment(block + " No activity with FAD.", None, proof) is None
