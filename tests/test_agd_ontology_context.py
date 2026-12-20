"""Controls for contextual GO co-references. No molecular class is granted."""
import json
import sqlite3

import pytest

from src import agd_ontology_context as context


def _record(**changes):
    fields = dict(id="GO:0000001", name="reference", aspect="molecular_function",
                  isObsolete=False, definition=dict(text="A = B", xrefs=[dict(dbCode="EC", dbId="1.2.3.4")]))
    return {**fields, **changes}


def _info(**changes):
    clear = dict(issues=[], unverified_drawings=[])
    fields = dict(source="x", parent="y", source_ec=[], eligibility="", nodes=dict(x=clear, y=clear),
                  prior_link=False, adverse={}, prior_vetoes=[], represented_by=[], identity_issue="",
                  go_evidence=[_record()], note_review=[])
    return {**fields, **changes}


def test_master_only_not_a_link_through_a_direction_or_substring():
    uri = "http://purl.obolibrary.org/obo/GO_0000001"
    assert context._master_terms("x", {"x": ["other:" + uri, uri + "0"], "xl": [uri]}) == []
    assert context._master_terms("x", {"x": [uri, uri]}) == ["GO:0000001"]


def test_reply_validates_requested_ids_not_only_hit_count():
    meta = dict(url=context._ENDPOINT + "GO:0000001", status=200)
    response = dict(numberOfHits=1, results=[_record()])
    assert context._reply(meta, response) == response["results"]
    for r in (_record(id="GO:0000002"), _record(isObsolete=True), _record(aspect="biological_process")):
        with pytest.raises(ValueError):
            context._reply(meta, dict(numberOfHits=1, results=[r]))
    with pytest.raises(ValueError):
        context._reply(meta, dict(numberOfHits=2, results=[_record(), _record()]))


def test_same_go_and_go_definition_ec_never_authorize_a_label():
    assert context._state(_info()) == "needs_chemistry"
    assert context._state(_info(source="y")) == "self_reference"
    assert context._state(_info(source_ec=["1.2.3.n7"])) == "explicit_child_ec"
    assert context._state(_info(represented_by=["sibling"])) == "represented_ion"
    assert context._state(_info(adverse={"id": ["negative_publisher_note"]})) == "prior_counterevidence"
    assert context._state(_info(note_review=None)) == "unresolved_negative_clause"
    assert context._state(_info(nodes=dict(x=dict(issues=["requires_topology"])))) == "requires_topology"
    assert context._state(_info(identity_issue="missing")) == "unverified_registered_child"


def test_side_comparison_retains_duplicate_location_and_multiplicity():
    a = dict(mid="X", role="outer", q="-1")
    b = dict(mid="X", role="inner", q="1")
    source = [a, a, b]
    master = [dict(a, q="1"), dict(b, q="-2")]
    forward = context._deltas(source, master, 1)
    reverse = context._deltas(source, master, -1)
    assert forward["identical"] == [] and forward["source_only"].count(a) == 2
    assert reverse["identical"] == [dict(a, q="1")]
    assert reverse["parent_only"] == [dict(b, q="-2")]
    assert source[0]["q"] == "-1"


def test_path_counterevidence_survives_explicit_context():
    db = sqlite3.connect(":memory:")
    try:
        db.execute("CREATE TABLE class_review(equation_id, accession, parent, ec, decision, detail)")
        db.execute("CREATE TABLE supplement_review(equation_id, accession, parent, ec, decision, detail, release)")
        path = dict(chain=["x", "mid", "main"], sign=1, state="unverified_intermediate")
        db.execute("INSERT INTO class_review VALUES('a','x','main','1','direction_conflict','{}')")
        for parent, row in (("b", dict(paths=[path])),
                            ("c", dict(paths=[path], intermediate_conflicts={"mid": ["2.1.9.n2"]})),
                            ("d", dict(paths=[dict(path, issues={"x": ["requires_topology"]})]))):
            db.execute("INSERT INTO supplement_review VALUES('a','x',?,'1','unverified_intermediate',?,'r34')",
                       (parent, json.dumps(row)))
        old = context._old_reviews(db)["a", "x"]
        decisions = {row["parent"]: context._veto(row) for row in old}
        assert decisions == {"main": True, "b": False, "c": True, "d": True}
        assert context._state(_info(prior_vetoes=[old[0]])) == "prior_counterevidence"
    finally:
        db.close()
