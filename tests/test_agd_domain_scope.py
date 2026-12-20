"""Scope cannot be inferred from an EC label, synonym, or a partial equation."""
from fractions import Fraction

import pytest
from rdkit import Chem

from src.agd_domain_scope import _alternate, _decision, _identity, _review
from src.agd_formula_join import signature


def test_exception_requires_both_full_key_and_previously_verified_graph():
    graph = "CN=C=S"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(graph))
    row = dict(smiles=graph, formula="C2H3NS", charge=0, inchikey=key)
    issue = "graph_formula_charge_or_stereo"
    assert _identity(row, "", issue, {graph}) == ("terminal", (graph, "C2H3NS", 0))
    assert _identity(row, "", issue, {"CSC#N"})[1] is None
    assert _identity(dict(row, inchikey=key[:-1] + "X"), "", issue, {graph})[1] is None
    assert _identity(dict(row, charge=1), "", issue, {graph})[1] is None
    assert _identity(row, "", "missing_or_generic_structure", {graph})[1] is None


def _record():
    return dict(source="Rhea", id="demo", status="Approved", transport=False, issue="",
                classification=["example"], ec=["example"], equation="reactant = product",
                terms=[["a", "0", "-1"], ["b", "0", "1"]])


_NODES = {"a": {"packet": {"name": "reactant"}}, "b": {"packet": {"name": "product"}}}
_GRAPHS = {"a": ("CN=C=S", "C2H3NS", 0), "b": ("CSC#N", "C2H3NS", 0)}
_SENTENCE = "The enzyme is also active with reactant."


def _run(record, clause, cc="", reverse=False, graphs=None):
    a = Fraction(1 if reverse else -1)
    key = signature([("CN=C=S", 0, a), ("CSC#N", 0, -a)])
    return _review(record, "example", key, {"example": "test enzyme"},
                   {"example": {clause}}, {"example": cc}, _NODES,
                   _GRAPHS if graphs is None else graphs)


def test_reversal_is_allowed_but_missing_or_inexact_source_is_not():
    row = _record()
    assert _run(row, row["equation"], reverse=True)[0] == "main_clause"
    assert _run(dict(row, classification=[]), row["equation"])[0] == "no_primary_classification"
    assert _run(dict(row, status="Obsolete"), row["equation"])[0] == "no_current_primary"
    assert _run(row, row["equation"], graphs={"a": _GRAPHS["a"]})[0] == "unverified_source_participant"
    unbalanced = dict(row, terms=[["a", 0, "-1"], ["b", 0, "2"]])
    assert _run(unbalanced, row["equation"])[0] == "unbalanced_source"
    assert _run(row, "other = product", _SENTENCE, graphs={})[0] == "unverified_source_participant"


def test_alternate_requires_the_positive_current_comment_and_the_single_named_reactant():
    row = _record()
    status, proof = _run(row, "other = product", "-!- First block. -!- " + _SENTENCE, reverse=True)
    assert status == "alternate_explicit"
    assert proof["alternate"] == dict(comment=_SENTENCE, reactant="a", name="reactant")
    assert _run(row, "other = product", "-!- Inactive. -!- " + _SENTENCE)[0] == "negative_publisher_note"
    assert _alternate(dict(row, equation="other = product"), _SENTENCE, _NODES) is None
    assert _alternate(dict(row, terms=[["a", 0, "-2"], ["b", 0, "2"]]), _SENTENCE, _NODES) is None
    assert _alternate(dict(row, terms=row["terms"] + [["x", 0, "-1"]]), _SENTENCE, _NODES) is None


@pytest.mark.parametrize("cc", [
    "The enzyme is also active with reactant derivative.",
    "The enzyme is also active with Reactant.",
    "It is unclear if the enzyme is also active with reactant.",
    "The enzyme is also active with reactant. The assignment remains uncertain.",
])
def test_nonverbatim_alternatives_are_rejected(cc):
    assert _run(_record(), "other = product", cc)[0] == "not_current_main_clause"


def test_topology_and_opposed_evidence_cannot_be_overridden_by_a_clause():
    trials = [{"decision": "main_clause"}]
    assert _decision(trials, "transport", []) == "requires_topology_review"
    assert _decision(trials, "metabolic", ["disputed_primary"]) == "prior_counterevidence"
