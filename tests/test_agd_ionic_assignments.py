"""Indexing hypotheses must be lossless and strictly separate from reaction evidence."""
import json
import sqlite3

import pytest

from src.agd_ionic_assignments import _SCHEMA, _admissible, _collect, _signature, build
from src.agd_union_prepare import digest, dump


def _fixture():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE annotation_equation(id TEXT PRIMARY KEY,terms TEXT);
        CREATE TABLE reconcile_decision(equation_id TEXT,decision TEXT);
        CREATE TABLE reconcile_trial(parent TEXT,decision TEXT,changes TEXT,detail TEXT,child TEXT,method TEXT);
        CREATE TABLE variant_assignment(parent TEXT,ordinal INTEGER,decision TEXT,chemical_key TEXT,terms TEXT);
        CREATE TABLE variant_space(parent TEXT,mode TEXT,size TEXT);
        PRAGMA foreign_keys=ON;
    """)
    for statement in _SCHEMA:
        db.execute(statement)
    compounds = {"a": ("alcohol", "C2H6O", 0, "CCO"), "b": ("ether", "C2H6O", 0, "COC")}
    parents = {"fwd": [["a", 0, "-1"], ["b", 0, "1"]], "rev": [["b", 1, "-2"], ["a", 1, "2"]]}
    for parent, terms in parents.items():
        db.execute("INSERT INTO annotation_equation VALUES(?,?)", (parent, dump(terms)))
        db.execute("INSERT INTO reconcile_decision VALUES(?,?)", (parent, "no_joint_identity"))
    terms = [[m, k, q, compounds[m][-1]] for m, k, q in parents["fwd"]]
    _, key, _ = _signature(terms)
    for ordinal, decision in enumerate(["unconfirmed_stereo", "rejected:absolute_configuration_conflict"]):
        db.execute("INSERT INTO variant_assignment VALUES(?,?,?,?,?)", ("fwd", ordinal, decision, key, dump(terms)))
    changes = {"b": "COC"}
    trial = dict(assignment_id="A9_" + digest(["rev", changes])[:24],
                 terms=[["COC", 1, "-2"], ["CCO", 1, "2"]])
    db.execute("INSERT INTO reconcile_trial VALUES(?,?,?,?,NULL,'structure')",
               ("rev", "requires_joint_evidence", dump(changes), dump(trial)))
    return db, parents, compounds


def test_opposite_scaled_columns_keep_both_origins_and_skip_rejected_addresses():
    db, parents, compounds = _fixture()
    stats = _collect(db, parents, compounds, {})
    assert stats["unique"] == 1 and stats["cross_source_overlap"] == 1
    assert stats["rejected"] == {"r8_rejected": 1}
    rows = list(db.execute("SELECT assignment_id,parent,terms FROM ionic_assignment_origin ORDER BY parent"))
    assert len(rows) == 2 and rows[0][0] == rows[1][0]
    for _, parent, terms in rows:
        assert [r[:3] for r in json.loads(terms)] == parents[parent]
    assert db.execute("SELECT count(*) FROM annotation_equation").fetchone()[0] == 2


def test_unresolved_only_and_site_sensitive_identity():
    db, parents, compounds = _fixture()
    db.execute("UPDATE reconcile_decision SET decision='linked' WHERE equation_id='rev'")
    assert _collect(db, parents, compounds, {})["origins"] == {"R8": 1}
    terms = [["a", 0, "-1", "CCO"], ["b", 0, "1", "COC"]]
    original = _signature(terms)
    terms[1][1] = 1
    assert _signature(terms) != original
    terms[1][1], terms[1][-1] = 0, "CCO"
    assert _signature(terms) is None


def test_stale_assignments_and_conflicting_labels_are_excluded():
    a, b = "C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O"
    compound = "lactate", "C3H6O3", 0, "CC(O)C(=O)O"
    terms = [["a", 0, "-1", a]]
    assert _admissible(terms, {"a": compound}, {"a": {b}}) == "superseded_by_r9"
    assert _admissible(terms, {"a": (*compound[:3], b)}, {}) == "original_connectivity_or_stereo_conflict"
    assert _admissible(terms, {"a": ("(2R)-lactate", *compound[1:])}, {}) == "absolute_configuration_conflict"
    compound = "(2Z)-but-2-ene", "C4H8", 0, "CC=CC"
    assert _admissible([["a", 0, "1", "C/C=C/C"]], {"a": compound}, {}) == "named_double_bond_conflict"
    assert _admissible([["a", 0, "1", r"C/C=C\C"]], {"a": compound}, {}) == ""


def test_invalid_replay_fails_instead_of_gaining_an_origin():
    db, parents, compounds = _fixture()
    db.execute("UPDATE reconcile_trial SET detail=json_set(detail,'$.terms[0][2]','-7')")
    with pytest.raises(ValueError, match="reproduce original terms"):
        _collect(db, parents, compounds, {})
    db.execute("DELETE FROM reconcile_decision")
    with pytest.raises(ValueError, match="11,218"):
        build(db)
