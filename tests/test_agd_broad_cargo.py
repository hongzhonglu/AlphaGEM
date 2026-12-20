"""Regression tests for representation-only links to independently recorded transfers."""
from contextlib import closing
import json
import sqlite3

import pytest

from src.agd_broad_cargo import _column, _compare, _shape
from src.agd_ionic_assignments import _signature


def test_reversible_resonance_is_stricter_than_identical_inchi():
    a = "NC(=O)N[C@@H](CCC(=O)[O-])C(=O)[O-]"
    b = "[NH2+]=C([O-])N[C@@H](CCC(=O)[O-])C(=O)[O-]"
    state, info = _compare(a, b)
    assert state == "registered" and info["forward"] and info["reverse"]
    assert _compare(a, b.replace("@@", "@"))[0] == "different_cargo_identity"
    assert _compare("CC(N)=O", "CC(=N)O")[0] == "no_resonance"
    state, info = _compare("Cc1ncc(C[n+]2csc(CCOP(=O)([O-])[O-])c2C)c(N)n1",
                           "Cc1ncc(C[n+]2csc(CCOP(=O)([O-])[O-])c2C)c(=[NH2+])[n-]1")
    assert state == "one_way_resonance" and info["forward"] and not info["reverse"]


def test_signed_ratio_and_absolute_amounts_must_both_match():
    def shape(carrier, x, y):
        return _shape([("a", 0, -x), (carrier, 0, -y), ("a", 1, x), (carrier, 1, y)], carrier)

    assert shape("PMF", 1, 2) == shape("p", 1, 2)
    assert shape("PMF", 1, 2) != shape("p", 2, 4)
    assert shape("PMF", 1, 2) != shape("p", -1, 2)
    assert shape("PMF", 1, 2) != shape("p", 2, 1)


def test_pmf_and_free_proton_are_never_interchangeable_in_column_keys():
    terms = [["x", 0, "-1"], ["m", 0, "-1"], ["x", 1, "1"], ["n", 1, "1"]]
    graphs = [[m, k, q, "NC(N)=S" if m == "x" else "PMF"] for m, k, q in terms]
    key = _signature(graphs)[1]
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE annotation_compound(id,name,formula,charge,smiles);
            CREATE VIEW finite_compound AS SELECT * FROM annotation_compound;
            INSERT INTO annotation_compound VALUES('x','thiourea','CH4N2S',0,'NC(N)=S'),
                ('m','PMF','H',1,'[H+]'), ('n','PMF','H',1,'[H+]');
            CREATE TABLE annotation_term(equation_id,slot,mid,role,q);
            CREATE VIEW reaction_term AS SELECT equation_id AS reaction_id,slot,mid AS metabolite_id,
                role,q AS coefficient FROM annotation_term;
            CREATE TABLE annotation_equation(id,terms,partition,strict_structure,chemical_key);
            CREATE VIEW replay_equation AS SELECT * FROM annotation_equation;
        """)
        db.executemany("INSERT INTO annotation_term VALUES('p',?,?,?,?)", [(i, *t) for i, t in enumerate(terms)])
        db.execute("INSERT INTO annotation_equation VALUES('p',?,'transport',0,?)", (json.dumps(terms), key))
        assert _column(db, "p", False, {"m", "n"}, {})[1] == graphs
        with pytest.raises(ValueError, match="Changed participant"):
            _column(db, "p", False, set(), {})
        wrong = _signature([[m, k, q, "[H+]" if g == "PMF" else g] for m, k, q, g in graphs])[1]
        db.execute("UPDATE annotation_equation SET chemical_key=?", (wrong,))
        with pytest.raises(ValueError, match="transfer key"):
            _column(db, "p", False, {"m", "n"}, {})
