"""Chemical equivalence and reaction-specific authorization are separate decisions."""
import json
import sqlite3

import pytest
from rdkit import Chem

from src.agd_witness_register import _member
from src.agd_witness_registry import _decision, read_assignment


def test_equal_graph_does_not_authorize_different_parent_or_topology():
    assert _decision("structural_hypothesis", {}, "a", None, {})[:2] == ("unconfirmed_origin", None)
    assert _decision("structural_hypothesis", {}, "a", "a", {})[:2] == ("registered", "a")
    assert _decision("coupling_changed", {}, "a", "a", {})[:2] == ("coupling_changed", None)
    assert _decision("position_conflict", ["m"], "a", "a", {})[:2] == ("position_conflict", None)
    with pytest.raises(ValueError):
        _decision("rejected", {}, None, None, {})


def test_corrupt_drawing_origin_count_fails_closed():
    with sqlite3.connect(":memory:") as db:
        db.executescript("""
            CREATE TABLE witness_variant(id,same_graph,origin_count,verified_count);
            CREATE TABLE replay_assignment(id,chemical_key,terms);
            CREATE TABLE witness_extra(id,chemical_key,terms);
            CREATE TABLE witness_origin(parent,ordinal,decision,child,detail,assignment_id);
            CREATE TABLE witness_retry(parent,ordinal,terms,evidence);
            CREATE TABLE replay_origin(parent,ordinal,terms,evidence);
            INSERT INTO witness_variant VALUES('a',NULL,2,0);
            INSERT INTO witness_extra VALUES('a','k','[]');
            INSERT INTO witness_origin VALUES('p',0,'no_joint_confirmation',NULL,'{}','a');
            INSERT INTO witness_retry VALUES('p',0,'[]','{}');
        """)
        with pytest.raises(ValueError, match="Broken assignment origins"):
            read_assignment(db, "a")
        with pytest.raises(KeyError):
            read_assignment(db, "other")


def test_member_requires_whole_column_and_original_stereochemistry():
    original, child = "CC(O)C(=O)O", "C[C@H](O)C(=O)O"
    specs = {"m": ("acid", "C3H6O3", 0, original), "p": ("oxo", "C3H4O3", 0, "CC(=O)C(=O)O"),
             "h": ("hydrogen", "H2", 0, "[H][H]")}
    terms = [("m", 0, "-1"), ("p", 0, "1"), ("h", 0, "1")]
    column = [[m, k, q, child if m == "m" else specs[m][-1]] for m, k, q in terms]
    with sqlite3.connect(":memory:") as db:
        db.execute("CREATE TABLE annotation_molecule(source,accession,graph,issue,packet)")
        for mid, (_, formula, charge, g) in specs.items():
            raw = dict(id=mid, source="Rhea", formula=formula, charge=charge, smiles=g,
                       inchikey=Chem.MolToInchiKey(Chem.MolFromSmiles(g)))
            db.execute("INSERT INTO annotation_molecule VALUES('Rhea',?,?,?,?)",
                       (mid, "" if mid == "m" else g, "graph_formula_charge_or_stereo" if mid == "m" else "",
                        json.dumps(raw)))
        assert _member(db, terms, specs, column, {"m": child})["member"] == child
        assert not _member(db, terms[:-1], specs, column, {"m": child})
        assert not _member(db, terms, specs, column, {"m": "C[C@@H](O)C(=O)O"})
        assert not _member(db, terms, specs, column, {"m": child, "p": child})
