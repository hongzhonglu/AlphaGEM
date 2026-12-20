"""Regress shared graphs, ambiguous issuers and incomplete source audits."""
import pytest

from src.agd_primary_evidence import _merge


def _batch(hits, failures=()):
    return hits, dict(confirmed_slots=len(hits), reviewed=len(hits) + len(failures), failures=failures)


def test_single_repeat_drawing_cannot_bypass_a_polymer_veto():
    acid = dict(source="ChEBI", accession="CHEBI:1", form="acid", graph="CO")
    hits = {("p", "polymer"): [acid], ("q", "fixed"): [acid]}
    issue = dict(parent="p", mid="polymer", reason="variable_or_missing_formula")
    decisions, _ = _merge(set(hits), {"ChEBI": _batch(hits), "KEGG": _batch({}, [issue])})
    assert decisions["p", "polymer"][0] == "variable_structure"
    assert decisions["p", "polymer"][1]["evidence"] == [acid]
    assert decisions["q", "fixed"][0] == "verified"


def test_independent_receipts_are_attached_only_to_the_original_slot():
    k, missing = ("p", "a"), ("q", "a")
    h = dict(source="ChEBI", accession="CHEBI:2", form="acid")
    x = dict(source="KEGG", accession="C00001", form="acid")
    issue = dict(parent="q", mid="a", reason="no_direct_or_manual_link", preferred="keggC:C00001")
    receipts = {"ChEBI": _batch({k: [h, h]}, [issue]), "KEGG": _batch({k: [x]})}
    results, _ = _merge({k, missing}, receipts)
    assert results[k][1]["evidence"] == [h, x]
    assert results[missing][0] == "missing_primary_graph"
    assert results[missing][1]["evidence"] == []


def test_changing_the_primary_polymer_to_a_fixed_graph_is_not_a_repair():
    issue = dict(parent="p", mid="a", reason="nonfinite_or_conflicting_composition",
                 preferred="chebi:1", chebi={"CHEBI:1": {"generalized_empirical_formula": "(CH2)n.H2"}})
    result, _ = _merge({("p", "a")}, {"ChEBI": _batch({}, [issue])})
    assert result["p", "a"][0] == "variable_structure"


def test_conflicting_same_accession_and_incomplete_review_fail_closed():
    k = ("p", "a")
    h = dict(source="ChEBI", accession="CHEBI:2", form="acid", graph="CO")
    with pytest.raises(ValueError, match="Conflicting issuer"):
        _merge({k}, {"ChEBI": _batch({k: [h, dict(h, graph="OC=O")]})})
    with pytest.raises(ValueError, match="foreign slots"):
        _merge({k, ("p", "b")}, {"ChEBI": _batch({k: [h]})})
    with pytest.raises(ValueError, match="foreign slots"):
        _merge({k}, {"KEGG": _batch({("q", "a"): [h]})})
    with pytest.raises(ValueError, match="Missing slot"):
        _merge({k}, {})
