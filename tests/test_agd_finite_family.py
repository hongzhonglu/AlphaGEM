"""Controls for independent class, compartment and substituent evidence."""
from fractions import Fraction

import pytest

from src.agd_finite_family import _class_link, _coupled, _replacements, _routes


def test_reaction_path_composes_signed_directions_and_rejects_cycles():
    tree = {"p": {"class": -1}, "class": {"member": -1}}
    assert list(_routes(tree, "p"))[-1] == (["p", "class", "member"], 1)
    tree["member"] = {"p": 1}
    with pytest.raises(ValueError, match="Cycle"):
        list(_routes(tree, "p"))


def test_signed_raw_roles_do_not_permit_cancelling_a_changed_cotransported_ion():
    raw = [["class", "In", "-1"], ["class", "Out", "1"], ["ion", "In", "-1"], ["ion", "Out", "1"]]
    parent = dict(terms=raw, molecules={"class": {"graph": "*C=O"}, "ion": {"graph": "[Na+]"}})
    child = dict(terms=[["member", "In", "1"], ["member", "Out", "-1"],
                        ["ion", "In", "1"], ["ion", "Out", "-1"]])
    assert _replacements(parent, child, -1) == {"class": "member"}
    assert not _replacements(parent, child, 1)
    child["terms"][2:] = raw[2:]
    assert not _replacements(parent, child, -1)


def test_a_common_core_does_not_authorize_two_different_tails():
    wild = {"acid": dict(core="*C(=O)[O-]", name="carboxylate"),
            "ester": dict(core="*C(=O)OC", name="methyl ester")}
    terms = [("acid", 0, Fraction(-1)), ("ester", 0, Fraction(1))]
    sub = {"acid": "CCC(=O)[O-]", "ester": "CCC(=O)OC"}
    assert _coupled(terms, wild, sub) == ("", "*CC")
    sub["ester"] = "CCCC(=O)OC"
    assert _coupled(terms, wild, sub)[0] == "different_substituents"


def test_registry_path_alone_does_not_prove_a_structural_member():
    old = dict(name="aldehyde", graph="*C=O", formula="CHOR", charge=0)
    new = dict(name="ethanal", graph="CC=O", formula="C2H4O", charge=0, key="example")
    assert _class_link("p", "s", old, new, {}, {})[0] == "no_chebi_subclass"
    routes = {"p": {"intermediate"}, "intermediate": {"s"}}
    assert _class_link("p", "s", old, new, {}, routes)[0] == "registry_disagreement"
