"""An original identifier must never silently borrow a target's EC or source claim."""
import json
import sqlite3

import pytest

from src.agd_finite_original import source_recovery


def test_recovery_requires_an_approved_trial_and_the_same_verified_origin_and_signature():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE annotation_origin(source,accession,prior_id);
        CREATE TABLE finite_missing_trial(parent,child,decision,substitutions,detail);
        CREATE TABLE replay_equation(id,chemical_key,strict_structure);
        CREATE TABLE finite_added(parent,child,relation);
        INSERT INTO annotation_origin VALUES('seed','a','p'),('seed','b','p'),('other','a','p');
        INSERT INTO replay_equation VALUES('c','signed',1);
        INSERT INTO finite_added VALUES('p','c','r18_missing_form');
    """)
    data = dict(parent_originals=[dict(decision="verified_column", accession="a",
                                       packet=dict(source="seed", id="a"))],
                chemical_key="signed", terms=[["m", 0, "1", "O"]], target="c")
    db.execute("INSERT INTO finite_missing_trial VALUES('p','c','rejected','{}',?)", (json.dumps(data),))
    assert source_recovery(db, "seed", "a") is None
    db.execute("UPDATE finite_missing_trial SET decision='registered'")
    assert source_recovery(db, "seed", "b") is None
    assert source_recovery(db, "other", "a") is None
    receipt = source_recovery(db, "seed", "a")
    assert (receipt["parent"], receipt["child"]) == ("p", "c")
    db.execute("UPDATE replay_equation SET chemical_key='different'")
    with pytest.raises(ValueError, match="signature"):
        source_recovery(db, "seed", "a")
    db.close()
