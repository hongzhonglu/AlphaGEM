"""Address precision and membership, including isomers beyond 64-bit ordinal range."""
import json
import sqlite3
from contextlib import closing

import pytest

from src.agd_broad_overlay import attach, read_broad
from src.agd_ionic_assignments import _signature


def test_arbitrary_size_address_does_not_promote_other_isomers():
    with closing(sqlite3.connect(":memory:")) as db:
        db.execute("CREATE TABLE broad_receipt(parent,ordinal TEXT,chemical_key,detail)")
        db.execute("CREATE TABLE broad_added(parent,child,relation,proof)")
        db.execute("CREATE TABLE replay_equation(id,strict_structure,chemical_key)")
        db.execute("CREATE TABLE broad_sample(parent,ordinal TEXT,assignment_id,chemical_key,"
                   "canonical,decision,terms,evidence)")
        i = 2 ** 296 - 1
        terms = [["a", 0, "-1", "C[C@H](O)C(=O)O"], ["b", 0, "1", "C[C@@H](O)C(=O)O"]]
        uid, key, canonical = _signature(terms)
        for ordinal in (i, i - 1):
            db.execute("INSERT INTO broad_sample VALUES(?,?,?,?,?,?,?,?)",
                       ("p", str(ordinal), uid, key, canonical, "structural_hypothesis", json.dumps(terms), "{}"))
        db.execute("INSERT INTO broad_receipt VALUES(?,?,?,?)",
                   ("p", str(i), key, json.dumps(dict(terms=terms, originals=["A", "B"]))))
        result = read_broad(db, uid, None)
        assert result["origin_count"] == 2 and result["verified_count"] == 1
        lower, exact = result["origins"]
        assert lower["ordinal"] == i - 1 and "verified_equation" not in lower
        assert exact["ordinal"] == i and exact["verified_equation"] == "p"
        with pytest.raises(ValueError, match="Changed indexed receipt"):
            attach(db, "p", dict(lower, ordinal=i, assignment_id="IA10_wrong"))


def test_unregistered_normalized_drawing_does_not_shrink_to_an_origin():
    with closing(sqlite3.connect(":memory:")) as db:
        db.execute("CREATE TABLE broad_sample(parent,ordinal TEXT,assignment_id,chemical_key,"
                   "canonical,decision,terms,evidence)")
        assert read_broad(db, "IA10_unknown", None) is None
