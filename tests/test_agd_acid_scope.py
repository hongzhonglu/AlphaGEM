"""R22: evidence for a class member must survive on both sides of ionization."""
from collections import defaultdict
import json
import sqlite3

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_acid_scope as scope


def _molecule(mid, text, q="-1"):
    mol = Chem.MolFromSmiles(text)
    return dict(mid=mid, graph=Chem.MolToSmiles(mol), charge=Chem.GetFormalCharge(mol),
                formula=CalcMolFormula(mol).rstrip("-"), q=q)


def _entry(row):
    mol = Chem.MolFromSmiles(row["graph"])
    return dict(smiles_string=row["graph"], generalized_empirical_formula=row["formula"],
                charge=str(row["charge"]), inchi_key_string=Chem.MolToInchiKey(mol),
                inchi_string=Chem.MolToInchi(mol))


@pytest.fixture
def example():
    base = "O=P(O)(OC)OC[C@H]1OC(O)[C@H](O)[C@@H]1O"
    defined = base.replace("OC(O)", "O[C@@H](O)")
    ion = base.replace("P(O)", "P([O-])")
    member = defined.replace("P(O)", "P([O-])")
    acid = _molecule("child", defined)
    source, dest = _molecule("parent", ion), _molecule("instance", member)
    product = _molecule("product", member.replace("C@@H]1", "C@H]1"), "1")
    records = {"child": _entry(acid), "family": _entry(_molecule("family", base))}
    relations = records, {"family": {"child"}}, {"parent": {"family"}}
    acids = {dest["graph"]: ({"family", "child"}, {"child"}, acid["graph"], acid["formula"], 0)}
    return source, dest, product, acids, relations


def test_unverified_member_or_missing_relation_cannot_be_rescued_by_formula(example):
    a, b, _, acids, relations = example
    proof = scope._anomer(a, b, acids, relations)
    assert proof["child"] == "child" and proof["family"] == "family"
    owl, children, conjugates = relations
    assert not scope._anomer(a, b, acids, (owl, {}, conjugates))
    assert not scope._anomer(a, b, acids, (owl, children, {}))
    acids[b["graph"]][1].clear()
    assert not scope._anomer(a, b, acids, relations)


def test_only_the_free_anomeric_site_and_terminal_phosphate_may_change(example):
    a, b, c, _, _ = example
    assert scope._one_anomer(a["graph"], b["graph"])
    assert not scope._one_anomer(a["graph"], c["graph"])
    assert not scope._one_anomer("CC(O)F", "C[C@H](O)F")
    assert not scope._one_anomer("OC1OCCC1", "OC1OCCC1")
    assert not scope._terminal_edits("CC(=O)O", "CC(=O)[O-]")


def test_bridge_checks_whole_column_signs_counts_and_net_protons(example):
    a, b, c, acids, relations = example
    assert scope._bridge([a, c], [b, c], acids, relations)["scale"] == 1
    assert scope._bridge([a, c], [dict(b, q="1"), dict(c, q="-1")], acids, relations)["scale"] == -1
    for invalid in ([b], [b, dict(c, q="2")], [b, dict(c, q="-1")],
                    [b, c, dict(mid="h", graph="[H+]", q="1", formula="H", charge=1)],
                    [b, dict(c, formula="H2O")]):
        assert not scope._bridge([a, c], invalid, acids, relations)


def test_negative_evidence_and_unsubstantiated_parent_label_never_propagate(monkeypatch, example):
    a, b, c, acids, relations = example
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE original_locant(equation_id, ec, decision, withheld);
        INSERT INTO original_locant VALUES('p','blocked','different_position',1);
        CREATE TABLE annotation_lookup(equation_id, ec, scope_conflict);
    """)
    parents = {"r": {"p": ["blocked", "legacy"]}}
    source = {"source_terms": [a, c], "ready": False}
    records = {("r", ec, "code"): (state, dict(source)) for ec, state in [
        ("blocked", "different_complete_column"), ("negative", "negative_scope_note"),
        ("new", "different_complete_column")]}
    monkeypatch.setattr(scope.broad, "_adverse", lambda db: defaultdict(set))
    monkeypatch.setattr(scope.broad, "_review", lambda *args: records)
    checks = scope._checks(db, [], {}, {"r": dict(terms=[b, c])}, parents, {"r": acids}, relations, (), {})
    assert checks["r", "blocked", "code"][0] == "prior_counterevidence"
    assert checks["r", "negative", "code"][0] == "negative_scope_note"
    assert checks["r", "new", "code"][0] == "registered"
    scope._save(db, parents, checks)
    row = json.loads(db.execute("SELECT detail FROM acid_gap").fetchone()[0])
    assert row["labels"] == ["new"] and row["unsupported_parent_labels"] == ["blocked", "legacy"]
