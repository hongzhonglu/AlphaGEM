"""Terminal and graph-symmetry proofs are not blanket stereo exceptions."""
from fractions import Fraction

import pytest
from rdkit import Chem

from src.agd_domain_terminals import _classify, _molecule, _originals, _transpose
from src.agd_formula_join import signature
from src.agd_union_mnx import _mnx_record


@pytest.mark.parametrize("graph,formula,kind", [
    ("CN=C=S", "C2H3NS", "terminal_chalcogen"),
    ("CN=C=O", "C2H3NO", "terminal_chalcogen"),
    ("[N-]=[N+]=CC=O", "C2H2N2O", "diazo"),
    ("CN=[N+]=[N-]", "CH3N3", "azide"),
])
def test_only_one_unsubstituted_terminal_on_a_linear_cumulene(graph, formula, kind):
    decision, proof = _classify(graph, formula, 0)
    assert decision == "verified"
    assert len(proof) == 1 and proof[0]["kind"] == kind
    assert _classify(graph, formula, -1)[0] == "invalid_drawing_or_composition"
    assert _classify(graph, "CH4", 0)[0] == "invalid_drawing_or_composition"


@pytest.mark.parametrize("graph,formula,reason", [
    ("CC=C=CC", "C5H8", "allene_axis_not_excluded"),
    ("CC(=S=O)N(C)C", "C4H9NOS", "sulfine_geometry_not_excluded"),
    ("CS(=O)CCCCN=C=S", "C6H11NOS2", "unresolved_tetrahedral_site"),
    ("CC(O)CN=C=S", "C4H7NOS", "unresolved_tetrahedral_site"),
    ("CC=CC", "C4H8", "unresolved_double_bond"),
    ("[13CH3]N=C=S", "C2H3NS", "invalid_drawing_or_composition"),
    ("CN=C=S.O", "C2H5NOS", "invalid_drawing_or_composition"),
])
def test_unrelated_centres_and_real_isomers_remain_unresolved(graph, formula, reason):
    assert _classify(graph, formula, 0)[0] == reason


def test_full_graph_automorphism_must_preserve_all_distal_stereo_and_substituents():
    mirror = Chem.MolFromSmiles("C[C@H](O)CC(O)C[C@@H](O)C")
    different = Chem.MolFromSmiles("C[C@H](O)CC(O)C[C@H](O)C")
    modified = Chem.MolFromSmiles("C[C@H](O)CC(O)C[C@@H](O)CC")
    swap = _transpose(mirror, 4)
    assert set(swap["swapped"]) == {3, 6}
    assert not _transpose(different, 4)
    assert not _transpose(modified, 4)


def test_terminal_proof_requires_the_same_original_graph_and_accession():
    spec = ("methyl isocyanate", "C2H3NO", 0, "CN=C=O")
    bank = {"x": (("COC#N", "C2H3NO", 0), {"name": "methyl cyanate"}, "inchi")}
    assert _molecule(spec, [], bank)[0] == "missing_unique_source"
    assert _molecule(spec, ["x"], bank)[0] == "different_source_graph"


def test_source_requires_both_sides_exact_signed_amounts_and_chemical_role():
    grams = {"m1": ("CN=C=S", "C2H3NS", 0), "m2": ("CSC#N", "C2H3NS", 0)}
    bank = {m: (data, {"id": m}, "") for m, data in grams.items()}
    key = signature([("CN=C=S", 0, Fraction(-1)), ("CSC#N", 0, Fraction(1))])

    def run(equation, needed, flag=""):
        packet = _mnx_record("rxn", equation, "", "", "B", flag, set())
        return _originals(key, "metabolic", ["rxn"], bank, {"rxn": packet}, needed)

    valid = "1 m1@a = 1 m2@a"
    assert run(valid, {"m1"})[0][0]["packet"]["equation"] == valid
    assert not run("1 m1@a = 2 m2@a", {"m1"})[0]
    assert not run("1 m1@a = 1 m2@b", {"m1"}, "T")[0]
    assert not run(valid, {"other"})[0]
    assert not run("1 m1@a + 1 MNXM01@a = 1 m2@a", {"m1"})[0]
