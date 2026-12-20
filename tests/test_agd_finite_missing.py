"""Identity, source independence and signed-column controls for R18."""
from collections import defaultdict

import pytest

from src.agd_finite_missing import _identity, _independent, _inspect, _replay, _signed_terms


def _inventory():
    old = dict(name="ethyl alcohol", formula="C2H6O", charge="0", smiles="", inchikey="",
               is_obsolete="0", aliases="null")
    new = dict(old, name="ethanol", smiles="CCO", inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
               aliases="Name: ethanol; ethyl alcohol|KEGG: C00001")
    link = {"MS ID": "new", "Old MS ID": "old", "Source": "KEGG", "External ID": "C00001"}
    proof = dict(graph="CCO", formula="C2H6O", charge="0", inchikey=new["inchikey"])
    drawings = defaultdict(list, new=[dict(proof, source=s) for s in ("KEGG", "MetaCyc")])
    return {"old": old, "new": new}, {}, {"old": [link]}, drawings, defaultdict(list), {"old"}


def _decide(inv):
    return _inspect("old", ("ethyl alcohol", "C2H6O", 0, ""), inv)


def test_archive_mapping_and_matching_name_do_not_substitute_for_independent_graphs():
    data = _inventory()
    assert _decide(data)[0] == "supported_redirect"
    data[3]["new"][1]["source"] = "KEGG"
    assert _decide(data)[0] == "insufficient_archive_sources"
    data[2]["old"].append({"MS ID": "split"})
    assert _decide(data)[0] == "ambiguous_redirect"


@pytest.mark.parametrize("field,value,reason", [
    ("charge", "1", "composition_mismatch"),
    ("smiles", "COC", "incomplete_target_or_key"),
    ("aliases", "Name: ethyl alcohol|KEGG: C00002", "external_id_not_retained"),
    ("is_obsolete", "1", "retired_or_empty_target"),
])
def test_stale_accession_or_isomer_is_not_a_repair(field, value, reason):
    data = _inventory()
    data[0]["new"][field] = value
    assert _decide(data)[0] == reason


def test_repeating_unit_name_conflict_is_not_cancelled_by_an_alias():
    old = {"name": "3-Octaprenyl compound"}
    new = {"name": "3-Hexaprenyl compound", "aliases": "Name: 3-Octaprenyl compound|KEGG: A"}
    links = [{"MS ID": "new", "Source": "KEGG", "External ID": "A"}]
    assert _identity(old, new, links, []) == "named_prenyl_length_conflict"


def test_signed_equation_preserves_roles_and_hydrogens():
    old = dict(terms=[["missing", "0", "-1"], ["proton", "1", "2"]])
    new = dict(terms=[["proton", "1", "2"], ["replacement", "0", "-1"]])
    signed = _signed_terms(old, {"missing": "replacement"})
    assert signed == _signed_terms(new, {})
    new["terms"][0][2] = "1"
    assert signed != _signed_terms(new, {})
    new["terms"][0] = ["proton", "0", "2"]
    assert signed != _signed_terms(new, {})


def test_unverified_parent_equation_stops_before_mapping():
    packet = dict(source="ModelSEED", id="rxn1", equation="(1) cpd00001[0] => (1) cpd00002[0]",
                  issue="", status="OK", terms=[["cpd00001", "0", "-1"], ["cpd00002", "0", "2"]])
    assert _replay(packet, [], {}, {}, ({}, {}))[0] == "unconfirmed_parent_original"


def test_mnx_preferred_seed_or_unreciprocated_crosslink_is_not_independent():
    relay = dict(source="MNX", accession="MNXR1", preferred="seedR:S")
    witness = dict(accession="R1", packet=dict(refs=dict(MNX=["MNXR1"])))
    assert not _independent([relay], [witness])
    relay["preferred"] = "keggR:R1"
    assert not _independent([relay], [])
    assert _independent([relay], [witness])
    witness["packet"]["refs"]["MNX"] = ["MNXR2"]
    assert not _independent([relay], [witness])
