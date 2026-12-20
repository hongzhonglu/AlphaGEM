"""Source-only tests: signed orientation and full molecular identity."""
from rdkit import Chem
import pytest

from src.agd_union_models import _bigg_terms, _graph, _issue, _resolve, _seed_terms


def test_signed_slots_and_relative_compartments():
    assert _bigg_terms("0.5 glc__D_c <-> 0.5 glc__D_e") == [
        ("glc__D_c", "c", "-1/2"), ("glc__D_e", "e", "1/2")]
    assert _issue(_bigg_terms("x_c <-> ")) == "one_sided"
    assert _issue(_bigg_terms("x_c <-> x_c")) == "repeated_compound_site"
    equation = "(1) cpd01[0] <= (1) cpd01[1]"
    signed = '-1:cpd01:0:"3"-a;b";1:cpd01:1:"b"'
    assert _seed_terms(equation, signed) == [("cpd01", "0", "-1"), ("cpd01", "1", "1")]
    with pytest.raises(ValueError, match="disagrees"):
        _seed_terms(equation, signed.replace("cpd01:1", "cpd01:0"))


def test_full_key_and_stereo_required():
    a, b = "N[C@H](C)C(=O)O", "N[C@@H](C)C(=O)O"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(a))
    assert _graph(a, "C3H7NO2", 0, key)
    assert not _graph(b, "C3H7NO2", 0, key)
    assert not _graph(a, "C3H6NO2", 0, key)
    assert not _graph(a, "C3H7NO2", 1, key)
    assert not _graph("*C", "CH3", 0)


def test_identifier_without_key_needs_matching_graphs_and_reciprocal_links():
    water = _graph("O", "H2O", 0)
    record = ("water", "H2O", 0, {"metanetx.chemical": {"MNXM2"}})
    agd = {"h2o": {(water, "AGD:ref")}}
    mnx = {"MNXM2": {(water, "MNX:MNXM2")}}
    reverse = {"h2o": {"MNXM2"}}
    for links in [({}, {}, mnx, reverse), ({}, agd, mnx, {}), ({}, agd, {}, reverse)]:
        assert not _resolve("h2o_c", record, links)["smiles"]
    result = _resolve("h2o_c", record, ({}, agd, mnx, reverse))
    assert result["smiles"] == "O"
    assert result["structure_source"] == "reciprocal_mnx_agd_graph"


def test_same_inchikey_cannot_arbitrate_between_tautomers():
    a, b = _graph("Oc1ccccn1", "C5H5NO", 0), _graph("O=c1cccc[nH]1", "C5H5NO", 0)
    assert a[3] == b[3] and a[0] != b[0]
    keyed = {a[3]: {(a, "MNX:A"), (b, "AGD:B")}}
    record = ("compound", "C5H5NO", 0, {"inchikey": {a[3]}})
    assert _resolve("x_c", record, (keyed, {}, {}, {}))["structure_issue"] == "competing_graphs"
