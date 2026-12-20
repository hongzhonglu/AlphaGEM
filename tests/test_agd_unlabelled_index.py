"""Reject cross-reaction leakage and missing stereochemical repairs."""
from contextlib import closing
from fractions import Fraction
import sqlite3

import pytest

from src import agd_unlabelled_index as index
from src.agd_reaction_database import AGDReactionDatabase


def test_strict_child_context_and_transport_roles_are_not_merged():
    with closing(sqlite3.connect(":memory:")) as db:
        for stmt in index._SCHEMA:
            db.execute(stmt)
        db.execute("CREATE TABLE acid_outcome(id,structure)")
        db.executemany("INSERT INTO acid_outcome VALUES(?,?)", [
            ("p", "registered_instances"), ("t", "strict_column"), ("x", "hypotheses_only")])
        db.executemany("INSERT INTO unlabelled_route VALUES(?,?,?,?)", [
            ("p", "s", "metabolic", "verified_instance"), ("t", "t", "transport", "original"),
            ("x", "", "metabolic", "no_verified_structure")])
        db.executemany("INSERT INTO unlabelled_term VALUES(?,?,?,?,?)", [
            ("s", "a", 0, "-1", "CCO"), ("s", "b", 0, "1", "COC"),
            ("t", "a", 1, "-1", "CCO"), ("t", "a", 2, "1", "CCO")])
        api = object.__new__(AGDReactionDatabase)
        api.db = db
        assert len(api.find_unlabelled_equations(smiles="CCO")) == 2
        assert not api.find_unlabelled_equations(metabolite_id="a", smiles="COC")
        route, = api.find_unlabelled_equations(metabolite_id="a", partition="metabolic")
        assert route["origin"] == "p" and route["member"] == "s" and not route["ec_transfer"]
        unresolved, = api.find_unlabelled_equations(equation_id="x")
        assert unresolved["member"] is None and not unresolved["classes"]
        with pytest.raises(ValueError):
            api.find_unlabelled_equations()


def test_wrong_enantiomer_cannot_use_the_original_equation_key():
    with closing(sqlite3.connect(":memory:")) as db:
        for stmt in index._SCHEMA:
            db.execute(stmt)
        db.execute("CREATE TABLE replay_equation(id, chemical_key, strict_structure)")
        graphs = [("C[C@H](O)C(=O)[O-]", 0, Fraction(-1)), ("C[C@@H](O)C(=O)[O-]", 0, Fraction(1))]
        digest = index.direct._encode_key(index.direct.signature(graphs))
        db.execute("INSERT INTO replay_equation VALUES('r',?,1)", (digest,))
        db.execute("INSERT INTO unlabelled_route VALUES('r','r','metabolic','original')")
        db.executemany("INSERT INTO unlabelled_term VALUES('r',?,?,?,?)",
                       [(str(i), role, str(q), g) for i, (g, role, q) in enumerate(graphs)])
        index.verify_columns(db)
        db.execute("UPDATE unlabelled_term SET smiles='CC(O)C(=O)[O-]' WHERE mid='0'")
        with pytest.raises(ValueError, match="Unverified structural"):
            index.verify_columns(db)
