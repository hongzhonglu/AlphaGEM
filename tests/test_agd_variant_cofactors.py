"""R8 enzyme activity: guard inherited ECs independently from structure coverage."""
from fractions import Fraction as F

from src.agd_variant_cofactors import _clauses, _compare, _evaluate, _project_carriers


def test_current_catalytic_activities_remain_separate_and_rejoin_wrapped_names():
    text = """ID   1.2.3.4
DE   synthetic activity.
CA   (1) alpha-
CA   glucose + NAD(+) = product + NADH.
CA   (2) B + FAD = C + FADH2.
//
ID   1.2.3.5
DE   Transferred entry: 1.2.3.4.
CA   old + X = Y + Z.
//
"""
    assert _clauses(text) == {"1.2.3.4": {"alpha-glucose + NAD(+) = product + NADH", "B + FAD = C + FADH2"}}


def test_frozen_relabel_transport_and_missing_ca_do_not_authorize_transfer():
    labels = [("frozen", "1.1.1.2", "current"), ("own", "1.1.1.1", "transferred")]
    valid = [("own", "1.1.1.2", "current")]

    def check(rows, part="metabolic"):
        return _evaluate("1.1.1.2", part, rows, [], {}, {}, {}, {})[0]

    assert check(labels) == "no_current_direct_parent_ec"
    assert check(valid, "transport") == "transport_requires_direct_evidence"
    assert check(valid) == "no_current_catalytic_activity"


def test_cofactor_edits_preserve_structure_and_signed_proton_budget():
    # Real ChEBI:57692. Protonating the imide changes the InChI skeleton
    # block but does not change the bond graph or any stereocentre.
    fad = ("Cc1cc2nc3c(=O)[n-]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])"
           "OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)c2cc1C")
    charged = {"CHEBI:57692": (fad, "C27H30N9O15P2", -3)}
    neutral = {"f": (fad.replace("[n-]", "[nH]"), "C27H31N9O15P2", -2)}
    source = [("CHEBI:57692", 0, F(1)), ("f", 0, F(-1)), ("CHEBI:15378", 0, F(1))]
    structures = {**charged, **neutral, "CHEBI:15378": ("[H+]", "H", 1)}
    target = [("f", 0, F(1))]
    projected, _, edits = _project_carriers(source, target, structures, neutral)
    assert projected == source[:-1]
    assert edits["CHEBI:57692"]["forward"] == [[8, 8, "N", 1]]
    assert edits["CHEBI:57692"]["reverse"] == [[8, 8, "N", -1]]
    other = {"f": (neutral["f"][0].replace("[C@H]", "[C@@H]", 1), *neutral["f"][1:])}
    assert not _project_carriers(source, target, structures, other)
    assert not _project_carriers(source[:-1], target, structures, neutral)


def test_complete_signed_equation_requires_carrier_and_correct_isomer():
    raw = {"CHEBI:15379": ("O=O", "O2", 0), "CHEBI:16240": ("OO", "H2O2", 0),
           "a": ("C[C@H](O)C(=O)O", "C3H6O3", 0), "b": ("CC(=O)C(=O)O", "C3H4O3", 0)}
    source = [(m, 0, F(q)) for m, q in zip(raw, (-1, 1, -1, 1))]
    reverse = [(m, k, -2*q) for m, k, q in source]
    decision, proof = _compare(source, reverse, raw, raw)
    assert decision == "allow" and proof["comparison"]["scale"] == "-2"
    assert _compare(source, reverse[2:], raw, raw)[0] == "cofactor_mismatch"
    other = dict(raw, a=("C[C@@H](O)C(=O)O", "C3H6O3", 0))
    assert _compare(source, reverse, raw, other)[0] == "ca_equation_mismatch"
    assert _compare(source, reverse[:2] + source[2:], raw, raw)[0] == "ca_equation_mismatch"
