"""Unit checks for Rhea parent/child evidence without external databases."""

from io import BytesIO

import pytest

from src import agd_ec_evidence as evidence


def _term(mid, coefficient, variable=False):
    return dict(accession=f"CHEBI:{mid}", inchikey=None if variable else str(mid),
                formula="C2H3OR" if variable else "C2H6O", charge="0",
                signed_coefficient=str(coefficient))


def _record(mid, generic, *terms):
    return dict(master_id=str(mid), direction_aliases=[str(mid + n) for n in range(4)],
                ec=["3.1.1.5"] if generic else [], rhea_status="Approved", source_balance=True,
                source_parse_issues=[], chemistry_issues=[], source_transport=False,
                known_source_locations=[], complete_structure=not generic, participants=terms)


@pytest.fixture
def pair():
    parent = _record(100, True, _term(1, -1, True), _term(2, 1, True), _term(3, 1))
    child = _record(200, False, _term(4, 1), _term(5, -1), _term(3, -1))
    return parent, child


def test_reversed_links_are_deduplicated_and_checked(pair):
    xml = """<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
                      xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#">
    """ + "".join(f"""
        <rdf:Description rdf:about="http://rdf.rhea-db.org/{c}">
        <rdfs:subClassOf rdf:resource="http://rdf.rhea-db.org/Reaction"/>
        <rdfs:subClassOf rdf:resource="http://rdf.rhea-db.org/{p}"/>
        </rdf:Description>""" for p, c in ((100, 200), (101, 202), (102, 201), (103, 203))) + "</rdf:RDF>"
    index = {alias: node for node in pair for alias in node["direction_aliases"]}
    edges = list(evidence._links(BytesIO(xml.encode())))
    assert list(evidence._normalize(edges, index)) == [(*pair, -1)]
    assert evidence._compatible(*pair, -1, "3.1.1.5") == "ok"
    assert evidence._compatible(*pair, 1, "3.1.1.5") != "ok"
    with pytest.raises(ValueError, match="directions"):
        list(evidence._normalize(edges + [("101", "201")], index))


@pytest.mark.parametrize("mutation,reason", [
    ("other_ec", "child_ec_conflict"),
    ("transport", "topology_required"),
    ("location", "topology_required"),
    ("unverified", "unapproved_source"),
    ("symbolic", "nonconcrete_child"),
    ("no_fixed", "no_fixed_participant"),
    ("structure", "fixed_participant_mismatch"),
    ("reordered", "fixed_participant_mismatch"),
    ("ratio", "coefficient_mismatch"),
    ("missing_structure", "no_explicit_variable"),
])
def test_fixed_chemistry_and_topology_cannot_be_overridden(pair, mutation, reason):
    parent, child = pair
    if mutation == "other_ec":
        child["ec"] = ["3.1.1.5", "3.1.1.4"]
    elif mutation == "transport":
        child["source_transport"] = True
    elif mutation == "location":
        parent["known_source_locations"] = ["in"]
    elif mutation == "unverified":
        child["rhea_status"] = "Preliminary"
    elif mutation == "symbolic":
        child["complete_structure"] = False
    elif mutation == "no_fixed":
        parent["participants"][2].update(_term(3, 1, True))
    elif mutation == "structure":
        child["participants"][2]["inchikey"] = "other"
    elif mutation == "reordered":
        child["participants"][2]["signed_coefficient"] = "1"
        child["participants"][0]["signed_coefficient"] = "-1"
    elif mutation == "ratio":
        child["participants"][1]["signed_coefficient"] = "-2"
    elif mutation == "missing_structure":
        parent["participants"][1]["formula"] = ""
    assert evidence._compatible(parent, child, -1, "3.1.1.5") == reason


def test_no_inheritance_from_non_unique_or_unapproved_parent(pair, monkeypatch):
    parent, child = pair
    monkeypatch.setattr(evidence, "_edges", lambda _: [(parent, child, -1)])
    parent["ec"] = ["3.1.1.6", "3.1.1.5"]
    row, = evidence.evidence(".", None)
    assert row["parent_ecs"] == ["3.1.1.5", "3.1.1.6"]
    assert row["ec"] == row["reaction_id"] == ""
    parent.update(rhea_status="Obsolete", ec=["3.1.1.5"])
    row, = evidence.evidence(".", None)
    assert row["parent_ecs"] == [] and row["reason"] == "unapproved_source"


def test_verified_catalogue_equation_required(pair, monkeypatch):
    monkeypatch.setattr(evidence, "_edges", lambda _: [(*pair, -1)])
    result = dict(status="resolved", equation_check="not_checked", reaction_id="AGDr_1")
    monkeypatch.setattr(evidence, "resolve_rhea", lambda *args, **kwargs: result)
    row, = evidence.evidence(".", None)
    assert row["reason"] == "unverified_child_equation" and not row["reaction_id"]
    result["equation_check"] = "verified"
    row, = evidence.evidence(".", None)
    assert row["reason"] == "ok" and row["reaction_id"] == "AGDr_1"
    result.update(status="rejected", reason="closed_reaction")
    row, = evidence.evidence(".", None)
    assert row["reason"] == "closed_reaction" and not row["reaction_id"]


def test_modified_source_does_not_produce_edges(tmp_path):
    path = tmp_path / evidence._RDF_FILE
    path.parent.mkdir(parents=True)
    path.write_bytes(b"other release")
    with pytest.raises(ValueError, match="SHA-256"):
        list(evidence.evidence(tmp_path, None))
