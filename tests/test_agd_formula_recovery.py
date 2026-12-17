"""Regression boundaries for R3-only resolvers."""
from fractions import Fraction

from rdkit import Chem

from src.agd_formula_graph import _concrete, unresolved_stereo
from src.agd_formula_join import _site_group
from src.agd_formula_recovery import _move_protons, _optional_forms


def test_resonance_pair_is_not_a_free_pass_for_unspecified_stereo():
    assert _concrete("CCOP(=O)([O-])OC") == "ok"
    assert _concrete("CCOP(=O)([O-])OC(F)C") == "unspecified_stereo"
    assert _concrete("CCOP(=O)(O)OC") == "unspecified_stereo"
    assert _concrete("C[S+](CC)CCC") == "unspecified_stereo"
    assert unresolved_stereo(Chem.MolFromSmiles("CCOP(=O)([18O-])OC"))


def test_optional_phosphate_requires_both_counterparts_and_preserves_relative_role():
    free = Chem.MolToSmiles(Chem.MolFromSmiles("OC[C@H](N)C"))
    ester = Chem.MolToSmiles(Chem.MolFromSmiles("[O-]P(=O)([O-])OC[C@H](N)C"))
    graph = Chem.MolToSmiles(Chem.MolFromSmiles("*OC[C@H]([NH3+])C"))
    assert _optional_forms(graph, frozenset([ester])) is None
    other = Chem.MolToSmiles(Chem.MolFromSmiles("*OC[C@@H]([NH3+])C"))
    assert _optional_forms(other, frozenset([free, ester])) is None
    core, delta, choices = _optional_forms(graph, frozenset([free, ester]))
    assert "[NH3+]" not in core and delta == -1
    assert {smiles for smiles, _ in choices} == {free, ester}
    before = [("h", 0, Fraction(-1, 2)), ("a", 0, -1), ("b", 1, 1)]
    assert _move_protons(before, "h", {0: Fraction(1, 2), 1: -1}) == [
        ("a", 0, -1), ("b", 1, 1), ("h", 1, -1)]


def test_symmetric_ring_redox_keeps_all_inter_site_distances():
    first = [["*C", 6, "*c", [[3, "*N", 6]]], ["*N", 6, "*c", [[3, "*C", 6]]]]
    redox = [[f, a, "*C", d] for f, a, _, d in first]
    assert _site_group(first) == _site_group(redox)
    redox[1][3] = [[4, "*C", 6]]
    assert _site_group(first) != _site_group(redox)
