"""The R17 conflict review concerns an explicitly stated site, not enzyme activity."""
import pytest
from rdkit import Chem

from src.agd_original_locants import _fucose, _inositol, _requirements, _retention, _review
from src.agd_position_rules import Unclear


_ALPHA = "C[C@H]1O[C@H](OC)[C@H](O)[C@@H](O)[C@H]1O"
_BETA = "C[C@H]1O[C@@H](OC)[C@H](O)[C@@H](O)[C@H]1O"
_PYR = "O[C@H]2OC[C@H](O)[C@H](O)[C@H]2O"
_GLYCOSIDE = "O[C@@H]1[C@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@H]1" + _PYR
_FIVE = "O[C@@H]1[C@H](O)[C@@H](O)[C@H](" + _PYR + ")[C@@H](O)[C@@H]1O"


def _reverse(graph):
    mol = Chem.MolFromSmiles(graph)
    reversed_mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    return Chem.MolToSmiles(reversed_mol, canonical=False)


@pytest.mark.parametrize("graph,positions", [(_GLYCOSIDE, [4, 6]), (_FIVE, [5])])
def test_ring_numbering_is_independent_of_atom_order_and_acylation(graph, positions):
    for rendered in [graph, _reverse(graph), "CC(=O)" + graph]:
        assert _inositol(rendered)["possible_positions"] == positions


def test_ca_rule_ignores_substituent_numbers_and_missing_positions():
    terms = _requirements({
        "a": {"A = myo-inositol 2-amino-2-deoxy-alpha-D-glucopyranoside"},
        "b": {"A = 5-O-acyl-myo-inositol D-galactoside"},
        "c": {"A = myo-inositol 3-L-arabinoside", "B = myo-inositol L-arabinoside"},
    })
    assert set(terms) == {"c"} and not terms["c"]["explicit"]
    duplicated = _GLYCOSIDE.replace("[C@H](O)", "[C@H](" + _PYR + ")", 1)
    with pytest.raises(Unclear):
        _inositol(duplicated)


def test_locant_restrictions_do_not_follow_the_molecule_to_another_ec():
    rules = _requirements({"transferase": {"A = myo-inositol 3-L-arabinoside"}})
    graph = _GLYCOSIDE
    sites = {graph: _inositol(graph)}
    args = ([["a", 0, "1"]], rules, sites, {}, {"a": graph}, {graph: {"a"}})
    assert _review("transferase", *args)[1]
    assert not _review("hydrolase", *args)[1]
    rules["transferase"]["positions"].append(4)
    assert not _review("transferase", *args)[1]


def test_sugar_end_not_a_steroid_descriptor():
    assert _fucose("(R-3beta-yl)-alpha-D-fucopyranoside", _ALPHA)["state"] == "match"
    assert _fucose("(R-3beta-yl)-D-fucopyranoside", _ALPHA)["state"] == "unverified"
    assert _fucose("(R-3α-yl)-β-D-fucopyranoside", _reverse(_BETA))["state"] == "match"
    assert _fucose("beta-D-fucopyranoside", _ALPHA)["actual"] == "alpha-D"
    mirror = _ALPHA.replace("@@", "X").replace("@", "@@").replace("X", "@")
    assert _fucose("alpha-L-fucopyranoside", mirror)["state"] == "match"


@pytest.mark.parametrize("ambiguous", [
    _ALPHA.replace("[C@H](OC)", "C(OC)"),
    _ALPHA + "." + _BETA,
    _ALPHA.replace("OC)", "OC" + _BETA + ")"),
])
def test_multiple_or_unknown_stereocentres_do_not_prove_a_conflict(ambiguous):
    assert _fucose("beta-D-fucopyranoside", ambiguous)["state"] == "unverified"


def test_wrong_name_on_a_retained_product_is_not_counterevidence_to_enzyme():
    proof = _fucose("beta-D-fucopyranoside", _ALPHA)
    terms = [["p", 0, "1"], ["s", 0, "-1"]]
    graphs = {"p": _ALPHA, "s": _ALPHA + "C"}
    result = _retention("p", proof, terms, graphs)
    assert result["observation"] == "fucosidic_c1_link_retained"
    assert not result["enzyme_counterevidence"]
    graphs["s"] = _BETA + "C"
    assert _retention("p", proof, terms, graphs) is None
