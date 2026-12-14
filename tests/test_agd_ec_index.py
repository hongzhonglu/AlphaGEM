"""Scope, conflicts and provenance of the AGD EC lookup extension."""

from contextlib import closing
from pathlib import Path
import sqlite3

import pytest

from src import agd_ec_index as idx
from src import agd_specificity as audit
from src.agd_ez_index import _SCHEMA


EC = "1.2.3.4"
OTHER = "1.2.3.5"


def edge(**values):
    return dict(dict(parent="100", child="200", ec=EC, reaction_id="r", reason="ok",
                     basis="rhea_subclass", parent_ecs=[EC]), **values)


@pytest.fixture
def db():
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript(_SCHEMA + """
            INSERT INTO catalogue VALUES('r','metabolic',0,10,0,'metabolic');
            INSERT INTO compound VALUES ('a','a','CCO','CCO','ok','C2H6O',0),
                                        ('b','b','COC','COC','ok','C2H6O',0);
            INSERT INTO term VALUES ('r',1,'a',0,'-1/2'),('r',2,'b',0,'1/2');
        """)
        yield db


@pytest.mark.parametrize("change", [
    "UPDATE catalogue SET status='closed',upper_bound=0",
    "UPDATE catalogue SET annotation_only=1",
    "UPDATE term SET role=1 WHERE slot=1",
    "UPDATE term SET coefficient='1' WHERE slot=2",
    "UPDATE compound SET charge=-1 WHERE metabolite_id='a'",
    "UPDATE compound SET smiles='CCO'",
    "UPDATE compound SET status='disconnected',smiles=NULL WHERE metabolite_id='b'",
])
def test_do_not_inherit_onto_unusable_chemistry(db, change):
    assert idx._eligible(db) == {"r"}
    db.execute(change)
    assert idx._eligible(db) == set()


def test_ec_conflict_is_not_hidden_by_rejection_of_another_parent():
    broad = edge(parent="101", reason="no_unique_complete_parent_ec", ec="", reaction_id="",
                 parent_ecs=[EC, OTHER])
    assert list(idx._decide([edge(), broad], {}, {"r"}))[0]["reason"] == "conflicting_parent_ec"
    assert list(idx._decide([edge()], {"r": {OTHER}}, {"r"}))[0]["reason"] == "conflicting_agd_ec"


def test_weaker_evidence_cannot_displace_explicit_relationship():
    other = edge(parent="101", ec=OTHER, basis="structure_substitution", parent_ecs=[])
    result = list(idx._decide([edge(), other], {}, {"r"}))
    assert [v["reason"] for v in result] == ["ok", "conflicting_parent_ec"]
    both = [edge(basis="structure_substitution", parent_ecs=[]), other]
    assert all(r["reason"] == "conflicting_parent_ec" for r in idx._decide(both, {}, {"r"}))


def test_preserve_direct_ec_and_multiple_paths_without_duplicate_votes(db):
    rows = [edge(), edge(parent="101"), edge(parent="102", reason="fixed_participant_mismatch")]
    original = {"r": {EC, OTHER}}
    idx._project(db, idx._decide(rows, original, {"r"}), original, {"r"})
    match, = idx.lookup(db, EC)
    assert match["basis"] == "agd" and len(match["paths"]) == 2
    assert [t["coefficient"] for t in match["terms"]] == ["-1/2", "1/2"]
    assert idx.lookup(db, EC, "101")[0]["paths"] == [match["paths"][1]]
    assert not idx.lookup(db, EC, "102") and not idx.lookup(db, OTHER, "100")
    assert len(idx.lookup(db, OTHER)) == 1
    with pytest.raises(ValueError):
        idx.lookup(db, "1.2.3.-")


def test_audit_uses_inherited_equation_and_rejects_tampered_trace(db, monkeypatch):
    idx._project(db, [edge()], {}, {"r"})
    monkeypatch.setattr(idx, "_EC_RELEASE", idx.projection_digest(db))
    monkeypatch.setattr(audit, "_work_inputs", lambda *_: (
        {}, {"g": "ACD"}, {("g", EC): {"clean", "deepec"}}))
    monkeypatch.setattr(audit, "_features", lambda *a, **kw: ())
    report = audit.target_check(db, None, Path("archive"))
    assert report["status"] == "blocked" and report["counts"]["matched_pairs"] == 0
    row, = report["rows"]
    assert row["equations"]["r"]["ec_basis"] == "rhea_subclass"
    assert row["sources"] == ["clean", "deepec"]
    assert len(row["equations"]["r"]["terms"]) == 2
    db.execute("UPDATE ec_trace SET child='300'")
    with pytest.raises(ValueError, match="verified EC"):
        audit.target_check(db, None, Path("archive"))
