"""Whole-source reconstruction may not conceal an unverified structural edit."""
import json
import sqlite3

import pytest

from src.agd_ionic_assignments import _signature
from src.agd_recovery_inverse import _check
from src.agd_recovery_register import RecoveryCatalogue


def _example():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE annotation_compound(id PRIMARY KEY,name,formula,charge,smiles);
        CREATE TABLE annotation_equation(id PRIMARY KEY,name,partition,kind,terms,strict_structure,
            ez_ready,flux_id,chemical_key UNIQUE);
        CREATE TABLE annotation_term(equation_id,slot,mid,role,q);
        CREATE TABLE recovery_missing_member(mid PRIMARY KEY,graph);
        INSERT INTO annotation_compound VALUES('a','alcohol','C2H6O',0,NULL);
        INSERT INTO annotation_compound VALUES('b','ether','C2H6O',0,'COC');
        INSERT INTO recovery_missing_member VALUES('a','CCO');
    """)
    terms = [["a", 0, "-1"], ["b", 0, "1"]]
    db.execute("INSERT INTO annotation_equation VALUES('p','source','metabolic','closed',?,0,0,NULL,'p')",
               (json.dumps(terms),))
    _, key, encoded = _signature([terms[0] + ["CCO"], terms[1] + ["COC"]])
    return RecoveryCatalogue(db, {"a": "missing_smiles"}), dict(
        terms=terms, substitutions={"a": "CCO"}, remaining={}, chemical_key=key,
        proof=dict(signature=json.loads(encoded), equation="a = b"))


def test_primary_repair_is_closed_and_idempotent():
    catalogue, detail = _example()
    status, child, _ = catalogue.add("p", detail)
    assert status == "new_instance"
    assert catalogue.add("p", detail)[:2] == ("identical", child)
    assert catalogue.db.execute("""SELECT kind,flux_id,strict_structure FROM annotation_equation
        WHERE id=?""", (child,)).fetchone() == ("derived", None, 1)
    assert catalogue.db.execute("SELECT count(*) FROM annotation_equation").fetchone() == (2,)


def test_modified_source_terms_or_not_registered_graph_stop_registration():
    catalogue, detail = _example()
    with pytest.raises(ValueError, match="Missing primary molecule"):
        catalogue.add("p", dict(detail, substitutions={"a": "COC"}))
    with pytest.raises(ValueError, match="Changed primary signature"):
        catalogue.add("p", dict(detail, chemical_key="wrong"))
    detail["terms"][0][2] = "-2"
    with pytest.raises(ValueError, match="Changed or incomplete"):
        catalogue.add("p", detail)
    assert catalogue.db.execute("SELECT count(*) FROM annotation_equation").fetchone() == (1,)


def test_projected_identity_may_not_overrule_prior_member_or_stereo():
    names = {"a": "alcohol", "b": "alcohol"}
    graphs = {"a": ("CCC(C)O", "C4H10O", 0), "b": ("CC[C@H](C)O", "C4H10O", 0)}
    proof = dict(stereo=[1], projected=graphs["b"][0])
    assert _check("a", "b", proof, names, graphs, {}, {})[0] == "fixed_stereo"
    assert _check("a", "b", proof, names, graphs, {"a": "stereo"},
                  {"a": {"CC[C@@H](C)O"}})[0] == "outside_members"
