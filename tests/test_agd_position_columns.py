"""Source-class filtering and whole-column guards for R12."""
import json
import sqlite3

import pytest

from src.agd_ionic_assignments import _signature
from src.agd_position_columns import _review_match
from src import agd_position_scope as scope


def test_partial_compatibility_does_not_cover_unchecked_sites_or_a_different_equation():
    specs = {"a": ("alcohol", "C2H6O", 0, "CCO"), "b": ("ether", "C2H6O", 0, "COC"),
             "x": ("", "C2H6O", 0, ""), "y": ("", "C2H6O", 0, "")}
    column = [["x", 0, "-1", "CCO"], ["y", 0, "1", "COC"]]
    uid, key, _ = _signature(column)
    info = dict(id=uid, address=5, unresolved={"x": "position", "y": "position"},
                prior="structure_or_sign", conflicts={})
    eq = [["a", 0, "2"], ["b", 0, "-2"]]
    trial = ["child", "unresolved_label", json.dumps({"x": "CCO", "y": "COC"}),
             json.dumps(info), json.dumps(eq), key, "metabolic", "metabolic"]
    for tag, status in [("compatible", "registered"), ("conflict", "position_conflict"),
                        ("unresolved", "unresolved")]:
        evidence = {"x": ("compatible", {}), "y": (tag, {})}
        assert _review_match("parent", 5, trial, evidence, column, specs)[0] == status
    eq[0][2] = "1"
    trial[4] = json.dumps(eq)
    with pytest.raises(ValueError, match="Inconsistent"):
        _review_match("parent", 5, trial, evidence, column, specs)


def test_legacy_only_cargo_veto_respects_other_current_labels_and_broad_scope(monkeypatch):
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE annotation_compound(id,formula,charge,smiles);
        CREATE TABLE annotation_ec(equation_id,ec,normalization,source_id);
        CREATE TABLE annotation_lookup(equation_id,ec,strict_structure,terms,partition,scope_conflict,unverified_only);
        INSERT INTO annotation_compound VALUES('a','C2H6O',0,'CCO');
    """)
    refs = {}
    for i, name in enumerate(("D-allose", "D-maltose", "D-allose"), 1):
        ec = "7.5.2." + str(i)
        refs[ec] = [dict(chebi="ref", graph="O=CC(O)C(O)C(O)C(O)CO", formula="C6H12O6",
                         charge=0, clause=f"{name}(out) + ATP + H2O = {name}(in) + ADP + phosphate + H(+)",
                         comments=f"uptake of {name}" + (" and oligosaccharides" if i == 2 else ""))]
        db.execute("INSERT INTO annotation_ec VALUES('r',?,?,'original')", (ec, "current" if i == 3 else "transferred"))
        db.execute("INSERT INTO annotation_lookup VALUES('r',?,1,?,'transport',0,0)",
                   (ec, json.dumps([["a", 0, -1], ["a", 1, 1]])))
    monkeypatch.setattr(scope, "_references", lambda *args: refs)
    scope.audit(None, db)
    assert dict(db.execute("SELECT ec,withheld FROM position_scope")) == {"7.5.2.1": 1, "7.5.2.2": 0, "7.5.2.3": 0}
