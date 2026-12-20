"""Counterexamples for direct EC rescue and ionic de-duplication."""
from src.agd_direct_scope import (
    _class_basis, _expand, _guanidinium, _ion, _negative_scope, _repeat_match, _unique_pairs,
)


def test_same_repeat_counter_and_signed_roles_are_necessary():
    data = [dict(repeat=True, q=-1), dict(repeat=True, q=1)]
    a = dict(mode="repeat", unit="CH2", n=3)
    b = dict(a)
    proof = dict(slots=[dict(evidence=a), dict(evidence=b)])
    assert _class_basis(proof, data) == "polymer_member"
    assert not _class_basis(proof, [data[0], data[0]])
    b.update(n=4)
    assert not _class_basis(proof, data)
    b.update(n=3, unit="C5H8")
    assert not _class_basis(proof, data)


def test_equal_formula_does_not_admit_an_opposite_double_bond_or_branch():
    model = dict(base="C4H8NOS2", unit="CH2", charge=-1, graph="CSCCC/C([S-])=N/O")
    query = dict(formula="C6H12NOS2", graph="CSCCCC/C([S-])=N/O")
    assert _repeat_match(model, query)["n"] == 2
    assert not _repeat_match(model, dict(query, graph="CSCCCC/C([S-])=N\\O"))
    assert not _repeat_match(model, dict(query, graph="CSCC(C)C/C([S-])=N/O"))
    assert not _expand("CCCC(O)CCCCC", "CH2", 2)


def test_only_terminal_amine_protonation_may_remove_imine_ambiguity():
    assert _ion("N=C(N)NC", "[NH2+]=C(N)NC", archived=True)
    assert not _ion("N=C(N)NC", "[NH2+]=C(N)NC")
    assert not _ion("CC(O)C(=O)O", "C[C@H](O)C(=O)[O-]", archived=True)
    assert not _ion("C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)[O-]", archived=True)


def test_opposite_orientation_is_allowed_but_partial_reversal_is_not():
    items = [dict(mid="a", q=-1), dict(mid="b", q=1)]

    def identity(a, b):
        return dict(mode="identical") if a["mid"] == b["mid"] else None

    reverse = [dict(a, q=-a["q"]) for a in items]
    assert _unique_pairs(items, reverse, identity)["scale"] == -1
    assert not _unique_pairs(items, [items[0], reverse[1]], identity)
    assert not _unique_pairs(items, items[:1], identity)


def test_negative_non_specificity_is_not_an_override_for_a_denied_substrate():
    note = ("The enzyme does not have any specificity concerning the length of the "
            "polyprenyl tail, and accepts tails of various lengths with similar efficiency.")
    assert not _negative_scope(note)
    assert _negative_scope(note + " It cannot transport X.")
    assert _negative_scope(note + " -!- It does not act on Y.")


def test_charged_resonance_collision_keeps_neutral_geometry_and_all_carbon_centres():
    left = "N/C(=N\\CCC[C@H](N)C(=O)O)N[C@@H](CC(=O)O)C(=O)O"
    right = "[NH2+]=C(NCCC[C@H]([NH3+])C(=O)[O-])N[C@@H](CC(=O)[O-])C(=O)[O-]"
    proof = _guanidinium(left, right)
    assert proof["duplicate_screen_only"] and proof["original_stereo"] == "STEREOE"
    assert sum(x[-1] for x in proof["reversible"]["forward"]) == -1
    assert sum(x[-1] for x in proof["reversible"]["reverse"]) == 1
    assert not _guanidinium(left, right.replace("[C@H]", "[C@@H]"))
    assert not _guanidinium(left.replace("/", "").replace("\\", ""), right)


def test_ribose_anomers_are_not_duplicate_ionic_drawings():
    alpha = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H]1O"
    beta = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O"
    assert not _ion(alpha, beta)
