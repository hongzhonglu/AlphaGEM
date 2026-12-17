"""Challenge whole-column identity independently of bulk coverage counts."""
from fractions import Fraction

import pytest

from src.agd_fatty_instances import _acceptor, _assemble, _compatible, _component, _context_ok
from src.agd_retention_report import _check_terms


def test_form_adjustment_requires_the_same_tail_and_a_complete_equation():
    compounds = {
        "ester": _component("ester", "methyl butyrate", "CCCC(=O)OC", "C5H10O2", 0, []),
        "acid": _component("acid", "butyrate", "CCCC(=O)[O-]", "C4H7O2", -1, []),
        "other": _component("other", "isobutyrate", "CC(C)C(=O)[O-]", "C4H7O2", -1, []),
        "water": _component("water", "water", "O", "H2O", 0, []),
        "alcohol": _component("alcohol", "methanol", "CO", "CH4O", 0, []),
        "h": _component("h", "proton", "[H+]", "H", 1, []),
    }
    heads = [dict(family=f, graph=g, head=g, cid=f, charge=0, role=0, length=1, coefficient=q)
             for f, g, q in [("methyl_ester", "*C(=O)OC", -1), ("acid", "*C(=O)O", 1)]]
    template = dict(fixed=[("alcohol", 0, 1, 0), ("water", 0, -1, 0)], heads=heads,
                    methylene_shift="0", fixed_edits={}, acceptors={})
    reason, (_, terms, proof) = _assemble(template, ("ester", "acid"), "*CCC", compounds, "h")
    assert not reason and ("h", 0, 1) in terms and proof["local_protons"] == {0: "1"}
    assert _assemble(template, ("ester", "other"), "*CCC", compounds, "h")[0] == "unverified_head"
    template["fixed"].pop()
    assert _assemble(template, ("ester", "acid"), "*CCC", compounds, "h")[0] == "whole_equation_difference"
    heads[1]["role"] = 1
    assert _assemble(template, ("ester", "acid"), "*CCC", compounds, "h")[0] == "transport_form_change"


def test_amide_hydrolysis_cannot_flip_the_stereocentre():
    h = dict(head="*C(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]", role=0, coefficient="-1")
    neutral = "N[C@@H](CCC(=O)[O-])C(=O)[O-]"
    glutamate = _component("glutamate", "", neutral, "C5H7NO4", -2, [])
    fixed = [("glutamate", 0, 1, 0)]
    assert _acceptor(h, fixed, {"glutamate": glutamate})
    glutamate["smiles"] = neutral.replace("@@", "@")
    assert not _acceptor(h, fixed, {"glutamate": glutamate})


def test_explicit_chain_and_class_limits_stop_generic_carboxylates():
    assert _compatible("long-chain fatty acid", 18, (9,))
    assert not _compatible("saturated fatty acid", 18, (9,))
    assert not _compatible("very-long-chain fatty acid", 18, ())
    assert not _compatible("long-chain fatty acid", 26, ())
    assert not _compatible("aromatic carboxylic acid", 18, ())
    assert not _compatible("C26-CoA", 16, ())
    assert not _context_ok("", [{"name": "N-acyl-D-glutamate"}], {"1": "L-glutamate"}, 18, ())


def test_missing_water_or_same_site_duplicate_cannot_pass_readback():
    spec = {"a": ("C=O", "CH2O", 0), "b": ("O", "H2O", 0), "c": ("OCO", "CH4O2", 0)}
    terms = [("a", 0, "-1"), ("b", 0, "-1"), ("c", 0, "1")]
    assert _check_terms(terms, spec) == _check_terms([(m, k, Fraction(n) * -2) for m, k, n in terms], spec)
    with pytest.raises(ValueError):
        _check_terms(terms[1:], spec)
    with pytest.raises(ValueError):
        _check_terms(terms + [("a", 0, 1), ("a", 0, -1)], spec)
