"""Equivalent original forms are distinct from exact matches, even when EC labels agree."""
import json
import sqlite3

import pytest

from src.agd_original_outcomes import attach


def _db():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE original_form(parent,ordinal,decision,child,detail);
        CREATE TABLE replay_active_instance(parent,child,relation);
        CREATE TABLE replay_equation(id,strict_structure,chemical_key);
        INSERT INTO replay_equation VALUES('other',1,'ionic');
        INSERT INTO replay_active_instance VALUES('p','other','r17_source_form');
    """)
    info = dict(forms={"other": {"key": "ionic"}}, previous="no_complete_molecular_evidence",
                assignment_id="IA10_parent", chemical_key="parent")
    db.execute("INSERT INTO original_form VALUES('p',1,'registered','other',?)", (json.dumps(info),))
    db.execute("INSERT INTO original_form VALUES('x',1,'different_column',NULL,?)", (json.dumps(info),))
    return db


def _item():
    return dict(decision="structural_hypothesis", resolution="no_complete_molecular_evidence",
                assignment_id="IA10_parent", chemical_key="parent")


def test_form_does_not_authorize_another_parent_or_change_the_graph():
    db = _db()
    item = _item()
    attach(db, "p", 1, item)
    assert item["registered_form_child"] == "other" and "verified_child" not in item
    assert item["chemical_key"] == "parent"
    for key in (("p", 0), ("x", 1)):
        item = _item()
        attach(db, *key, item)
        assert item["resolution"] == "no_complete_molecular_evidence"
        assert "registered_form_child" not in item


@pytest.mark.parametrize("edit", [
    "UPDATE replay_equation SET chemical_key='different'",
    "UPDATE replay_equation SET strict_structure=0",
    "DELETE FROM replay_active_instance",
])
def test_stale_registrations_do_not_replay(edit):
    db = _db()
    db.execute(edit)
    with pytest.raises(ValueError, match="Inconsistent source-form registration"):
        attach(db, "p", 1, _item())
