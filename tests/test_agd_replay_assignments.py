"""R11 integration controls independent of local release assets."""
from collections import Counter
from fractions import Fraction
import sqlite3

import pytest

from src.agd_replay_assignments import _SCHEMA, _store, _unsupported, page
from src.agd_replay_forms import _acid, check_form, evaluate, space, sites
from src.agd_union_prepare import dump


def _transport():
    molecule = ("diester", "C5H13O4P", 0, "CCC(C)OP(=O)(O)OC")
    specs = {"a": molecule, "b": molecule, "h": ("H+", "H", 1, "[H+]")}
    ionic, proof = _acid(molecule)
    axes, blockers = sites(ionic[3])
    assert not blockers and len(axes) == 1
    drawings = {k: dict(spec=ionic, axes=axes, edits=proof, records={}, reason="") for k in "ab"}
    desc = space([("a", 0, Fraction(-1)), ("b", 1, Fraction(1))], specs, drawings, "h")
    return desc, specs, drawings


def test_missing_carbon_stereo_and_acid_site_are_independent():
    desc, specs, drawings = _transport()
    assert desc["size"] == "2" and desc["coupling"]
    assert desc["protons"] == {0: ["0", "-1"], 1: ["0", "1"]}
    check_form(desc, specs, drawings)
    seen = set()
    for i in range(2):
        terms, record, issues, _ = evaluate(desc, specs, drawings, i)
        assert record and not issues and terms[0][-1] == terms[1][-1]
        seen.add(record[0])
    assert len(seen) == 2
    assert not _acid(drawings["a"]["spec"])
    assert not _acid(("wrong", "C5H12O4P", 0, specs["a"][3]))
    assert not _acid(("monoester", "C2H7O4P", 0, "CCOP(=O)(O)O"))
    desc["column"].pop()
    with pytest.raises(ValueError, match="Unbalanced"):
        check_form(desc, specs, drawings)


def test_external_ligand_is_not_unique_and_does_not_resolve_optical_sign():
    desc, specs, drawings = _transport()
    terms = evaluate(desc, specs, drawings, 0)[0]
    g = terms[0][3]
    drawings["a"]["records"] = {g: ["CCD"]}
    changed = space([("a", 0, -1), ("b", 1, 1)], specs, drawings, "h")
    assert changed["size"] == "2"
    compound = {"a": ("(+)-alcohol", "C4H10O", 0, "CCC(C)O")}
    trial = [["a", 0, "1", "CC[C@H](C)O"]]
    assert _unsupported(compound, trial, {"a": ["CCD"]}) == {"a": "optical_rotation_unverified"}
    assert not _unsupported(compound, trial, {"a": ["R9"]})


def test_pages_replay_terms_and_reject_inconsistent_evidence():
    desc, specs, drawings = _transport()
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE annotation_equation(id PRIMARY KEY,chemical_key);
        CREATE TABLE annotation_compound(id PRIMARY KEY,name,formula,charge,smiles);
        CREATE TABLE replay_active_instance(parent,child);
        INSERT INTO annotation_equation VALUES('test',NULL);
        PRAGMA foreign_keys=ON;
    """ + _SCHEMA)
    db.executemany("INSERT INTO annotation_compound VALUES(?,?,?,?,?)", [(m, *s) for m, s in specs.items()])
    db.executemany("INSERT INTO replay_form VALUES(?,?)", [(m, dump(d)) for m, d in drawings.items()])
    db.execute("INSERT INTO replay_space VALUES('test','explicit','2',?,'profile','lane','sha')", (dump(desc),))
    _store(db, "test", desc, specs, drawings, {}, Counter())
    first = page(db, "test", 0, 1)
    last = page(db, "test", first["next"], 1)
    assert last["next"] is None
    a, b = first["items"][0], last["items"][0]
    assert a["assignment_id"] != b["assignment_id"]
    assert a["decision"] == b["decision"] == "coupling_changed" and "verified_child" not in a
    assert page(db, "test", 2)["items"] == []
    for args in ((-1, 1), (0, 0), (True, 1)):
        with pytest.raises(ValueError):
            page(db, "test", *args)
    db.execute("UPDATE replay_origin SET terms='[]' WHERE ordinal=1")
    with pytest.raises(ValueError, match="Changed R11 assignment"):
        page(db, "test", 1, 1)
