"""A real stereoisomer does not prove a parent identity or joint reaction."""
from contextlib import closing
from fractions import Fraction
import json
import sqlite3

import pytest

from src.agd_expand_instances import Children, _choices, _options, _assignments, initialize, inherit
from src.agd_expand_stereo import refines
from src.agd_union_catalogue import _SCHEMA


def _db(db):
    db.executescript("CREATE TABLE reaction(id TEXT PRIMARY KEY);" + _SCHEMA)
    initialize(db)
    db.executemany("INSERT INTO annotation_compound VALUES(?,?,?,?,?)", [
        ("acid", "hydroxy acid", "C3H6O3", 0, "CC(O)C(=O)O"),
        ("ether", "co-isomer", "C3H6O3", 0, "COCC(=O)O"),
    ])


def test_one_graph_per_side_and_no_unbacked_stereo_promotions():
    with closing(sqlite3.connect(":memory:")) as db:
        _db(db)
        states = {"acid": "unspecified_stereo"}
        a, b = "C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O"
        rows = [dict(smiles=a, proof=dict(relation="publisher")),
                dict(smiles=b, proof=dict(method="stereo_refinement"))]
        choices, _ = _options(db, states, {"acid": rows})
        assert choices["acid"] == [a]
        assert db.execute("SELECT reason FROM expansion_molecule WHERE smiles=?", (b,)).fetchone() == (
            "skeleton_without_identity",)
        children = Children(db, states)
        raw = json.dumps([["acid", 0, "-1"], ["ether", 0, "1"]])
        status, _, entries = children.generate("test", raw, choices, "structure")
        assert status == "expanded" and len(entries) == 1
        target = entries[0][0]
        assert db.execute("SELECT kind,flux_id FROM annotation_equation").fetchall() == [("derived", None)]
        flipped = json.dumps([["acid", 0, "1/2"], ["ether", 0, "-1/2"]])
        assert children.generate("test2", flipped, choices, "compartment")[2][0][:2] == (target, "identical")
        assert not refines(a, b) and not refines("CCO", "COC")
        assert not refines("C/C=C/C", "C/C=C\\C")


def test_solute_must_not_morph_across_transport_sites():
    groups, values = _choices({"u", "v"}, {"u": ("", "", 0, "x"), "v": ("", "", 0, "x")},
                              {"u": ["a", "b"], "v": ["a", "b"]})
    assert list(_assignments(groups, values)) == [{"u": "a", "v": "a"}, {"u": "b", "v": "b"}]


def test_inheritance_uses_common_parent_labels_not_superset_or_cascade():
    with closing(sqlite3.connect(":memory:")) as db:
        _db(db)
        for rid in ("broad", "narrow", "new", "inherited", "next"):
            db.execute("""INSERT INTO annotation_equation
                    VALUES(?,?,'metabolic','derived','[]',1,1,NULL,?)""", (rid, rid, rid))
        for parent, child in (("broad", "new"), ("narrow", "new"), ("inherited", "next")):
            db.execute("INSERT INTO expansion_instance VALUES(?,?,'identical','{}','{}')", (parent, child))
        for rid, label, basis in (("broad", "3.2.1.20", "own"), ("broad", "3.2.1.22", "own"),
                                  ("narrow", "3.2.1.22", "own"), ("inherited", "1.1.1.1", "family")):
            db.execute("INSERT INTO annotation_ec VALUES(?,?,?,'a',?,'current')", (rid, label, basis, label))
        assert inherit(db) == dict(inherited=2, parent_scope_conflict=1, no_cascade=1)
        assert db.execute("""SELECT equation_id,ec,inherited_only FROM annotation_lookup
            WHERE equation_id IN ('new','next')""").fetchall() == [("new", "3.2.1.22", 1)]


def test_two_ambiguous_classes_do_not_assert_a_new_equation():
    with closing(sqlite3.connect(":memory:")) as db:
        _db(db)
        c = Children(db, {"acid": "unspecified_stereo"})
        mid = c._member("acid", "C[C@H](O)C(=O)O")
        relation, target, _ = c._resolve([(mid, 0, Fraction(-1)), ("ether", 0, Fraction(1))], True, "n")
        assert relation == "requires_joint_evidence" and target is None
        with pytest.raises(ValueError, match="No source"):
            db.execute("UPDATE annotation_compound SET smiles='' WHERE id='acid'")
            _options(db, {"acid": "missing_smiles"},
                     {"acid": [dict(smiles="C[C@H](O)C(=O)O", proof={})]})
