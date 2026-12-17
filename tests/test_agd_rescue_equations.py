"""Protect source-column checks against false matches from generous cross-references."""

from fractions import Fraction

from src.agd_rescue_equations import _amine_pair, _column, _core, _other_form, _project


def test_small_mnx_coefficients_are_exact_and_not_omitted():
    assert _column("5.28e-05 A@s1 + 1 B@s1 = 1/3 C@s2") == [
        ("A", "s1", -Fraction(528, 10_000_000)), ("B", "s1", -1), ("C", "s2", Fraction(1, 3))]
    assert not _column("1 A@s1 = 1/0 C@s2")


def test_archive_requires_stereo_charge_and_a_balanced_signed_column():
    compounds = {
        "l": ("C[C@H](O)C(=O)[O-]", "C3H5O3", "-1"),
        "d": ("C[C@@H](O)C(=O)[O-]", "C3H5O3", "-1"),
        "u": ("CC(O)C(=O)[O-]", "C3H5O3", "-1"),
        "wrong": ("C[C@@H](O)C(=O)[O-]", "C3H5O3", "0"),
    }
    equations = dict(original=("", "1 l@a --> 1 d@a"), reversed=("", "2 d@z <-- 2 l@z"),
                     stereo=("", "1 l@a = 1 u@a"), charge=("", "1 l@a = 1 wrong@a"),
                     role=("", "1 l@a = 1 d@b"), missing=("", "1 l@a = 1 blank@a"))
    keys, states, _ = _project(equations, compounds)
    assert keys["original"] == keys["reversed"]
    assert keys["original"] != keys["role"]
    assert states["stereo"] == "unverified_graph"
    assert states["charge"] == "unbalanced_equation"
    assert states["missing"] == "missing_or_generic_compound"


def test_neutral_archive_form_cannot_be_inferred_from_element_delta():
    graphs = {"product": "[NH3+][C@H]1CCOC1=O"}
    formulas = {"product": ("C4H8NO2", 1)}
    records = {"keggC:wrong": ("N[C@@H]1CCOC1=O", "C4H7NO2", "0"),
               "keggC:unspecified": ("NC1CCOC1=O", "C4H7NO2", "0")}
    assert not _other_form("product", -1, graphs, formulas, records)
    records["keggC:verified"] = ("N[C@H]1CCOC1=O", "C4H7NO2", "0")
    original = _other_form("product", -1, graphs, formulas, records)
    assert set(original) == {"keggC:verified"}
    assert original["keggC:verified"]["reverse"]


def test_amine_pair_conserves_side_chain():
    alanine = "C[C@H]([NH3+])C(=O)[O-]"
    assert _amine_pair(alanine, "CC(=O)C(=O)[O-]")
    assert not _amine_pair(alanine, "CCC(=O)C(=O)[O-]")


def test_oxidized_and_reduced_roles_must_reproduce_the_fixed_redox_net():
    graphs = dict(alcohol="CCO", aldehyde="CC=O", oxygen="O=O", peroxide="OO")
    formulas = dict(alcohol=("C2H6O", 0), aldehyde=("C2H4O", 0),
                    oxygen=("O2", 0), peroxide=("H2O2", 0),
                    unknown_ox=(None, 0), unknown_red=(None, 0))
    compounds = {m: (g, *formulas[m]) for m, g in graphs.items()}
    parent = [(0, "alcohol", 0, "-1"), (1, "aldehyde", 0, "1"),
              (2, "unknown_ox", 0, "-1"), (3, "unknown_red", 0, "1")]
    child = [(0, "alcohol", 0, "2"), (1, "aldehyde", 0, "-2"),
             (2, "oxygen", 0, "2"), (3, "peroxide", 0, "-2")]
    raw = {(m, 0): [(cid, 0, q)] for (_, m, _, q), cid in zip(
        parent, ("alcohol", "aldehyde", "cpd22290", "cpd26978"))}
    status, proof = _core(raw, parent, child, graphs, formulas, compounds, set(), {})
    assert status == "independent_equation" and Fraction(proof["signed_scale"]) == -2
    assert proof["assignments"] == {"cpd22290": "oxygen", "cpd26978": "peroxide"}
    raw["unknown_ox", 0], raw["unknown_red", 0] = raw["unknown_red", 0], raw["unknown_ox", 0]
    reason, _ = _core(raw, parent, child, graphs, formulas, compounds, set(), {})
    assert reason == "not_two_electron_pair"
