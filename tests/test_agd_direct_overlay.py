"""Prevent reuse of a chemistry key to claim a different source or charge form."""
import json
import sqlite3
from contextlib import closing

import pytest

from src.agd_direct_overlay import attach


def test_registered_zwitterion_is_not_the_replayed_ion():
    with closing(sqlite3.connect(":memory:")) as db:
        db.execute("CREATE TABLE direct_receipt(parent,ordinal,chemical_key,detail)")
        terms = [["m", 0, "-1", "NCC(=O)[O-]"]]
        proof = dict(replay_key="ion", replay_terms=terms, originals=["a"])
        db.execute("INSERT INTO direct_receipt VALUES('p',1,'zwitterion',?)", (json.dumps(proof),))
        item = dict(ordinal=1, assignment_id="IA10_ion", terms=terms, decision="hypothesis")
        attach(db, "p", item)
        assert item["decision"] == "hypothesis" and "verified_equation" not in item
        assert item["verified_ionic_equation"] == "p" and item["registered_key"] == "zwitterion"
        with pytest.raises(ValueError, match="Inconsistent verified origin"):
            attach(db, "p", dict(item, terms=[["m", 0, "-1", "[NH3+]CC(=O)[O-]"]]))


def test_projected_child_requires_its_active_chemical_key():
    with closing(sqlite3.connect(":memory:")) as db:
        db.execute("CREATE TABLE direct_receipt(parent,ordinal,chemical_key,detail)")
        db.execute("CREATE TABLE direct_added(parent,child,proof)")
        db.execute("CREATE TABLE replay_active_instance(parent,child)")
        db.execute("CREATE TABLE replay_equation(id,strict_structure,chemical_key)")
        terms = [["m", 0, "-1", "O"]]
        proof = dict(ordinal=2, chemical_key="new", terms=terms, originals=["a"])
        db.execute("INSERT INTO direct_added VALUES('p','c',?)", (json.dumps(proof),))
        db.execute("INSERT INTO replay_active_instance VALUES('p','c')")
        db.execute("INSERT INTO replay_equation VALUES('c',1,'old')")
        item = dict(ordinal=2, assignment_id="IA10_new", terms=terms, decision="hypothesis")
        with pytest.raises(ValueError, match="Unverified child origin"):
            attach(db, "p", item)
        db.execute("UPDATE replay_equation SET chemical_key='new'")
        attach(db, "p", item)
        assert item["verified_child"] == "c" and item["decision"] == "registered"
