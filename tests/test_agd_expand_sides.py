"""No direction or flux assignment from equation-side availability."""
from contextlib import closing
import json
import sqlite3

import pytest

from src.agd_expand_sides import build_sides, get_sides


@pytest.fixture
def db():
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            PRAGMA foreign_keys=ON;
            CREATE TABLE annotation_equation(id PRIMARY KEY,partition,terms,strict_structure,ez_ready);
            CREATE TABLE annotation_term(equation_id,slot,mid,role,q);
            CREATE TABLE annotation_lookup(equation_id,partition,scope_conflict,unverified_only);
            CREATE TABLE annotation_molecule(source,accession,packet,graph,issue);
            CREATE TABLE annotation_compound(id PRIMARY KEY,smiles,formula,charge);
            CREATE TABLE metabolite(id PRIMARY KEY,annotations);
            INSERT INTO annotation_molecule VALUES
              ('Rhea','CHEBI:15377','{"id":"CHEBI:15377","source":"Rhea","formula":"H2O","charge":0}','O',''),
              ('Rhea','CHEBI:15378','{"id":"CHEBI:15378","source":"Rhea","formula":"H","charge":1}','[H+]','');
            INSERT INTO metabolite VALUES ('force','{"cross_references":{"metanetx.chemical":["MNXM01"]}}');
            INSERT INTO annotation_compound VALUES
              ('w','O','H2O',0),('v','CCO','C2H6O',0),('opt','CC(O)C(=O)O','C3H6O3',0),
              ('bad','','C2H6O',0),('c','[Cl-]','Cl',-1),('force','[H+]','H',1);
        """)
        for rid, part, terms in [
            ("A", "metabolic", [["bad", 0, "-1"], ["v", 0, "1"]]),
            ("B", "metabolic", [["w", 0, "-1"], ["opt", 0, "1"]]),
            ("C", "metabolic", [["v", 0, "-1/2"], ["w", 0, "-1"], ["c", 0, "1"]]),
            ("D", "transport", [["v", 0, "-1"], ["v", 1, "1"]]),
            ("E", "metabolic", [["force", 0, "-1"], ["opt", 0, "-1"], ["v", 0, "1"]]),
        ]:
            db.execute("INSERT INTO annotation_equation VALUES (?,?,?,0,0)", (rid, part, json.dumps(terms)))
            db.executemany("INSERT INTO annotation_term VALUES(?,?,?,?,?)",
                           ((rid, i, *t) for i, t in enumerate(terms)))
            db.execute("INSERT INTO annotation_lookup VALUES (?,?,?,0)", (rid, part, rid == "C"))
        yield db


def test_materials_do_not_select_an_assay_direction(db):
    stats = build_sides(db)
    assert stats["rows"] == 10 and stats["verified_scope"]["equations"] == 3
    a, b = get_sides(db, "A")
    assert a["status"] == "missing_structure" and b["status"] == "materials_ready"
    assert b["side"] == "positive" and b["detail"]["graphs"] == {"v": "CCO"}
    assert a["detail"]["assay_direction"] is b["detail"]["assay_direction"] is None
    assert db.execute("SELECT sum(ez_ready) FROM annotation_equation").fetchone()[0] == 0
    assert all(row["status"] == "transport" for row in get_sides(db, "D"))
    with pytest.raises(KeyError):
        get_sides(db, "X")


def test_only_explicit_verified_currency_graphs_are_excluded(db):
    build_sides(db)
    a, b = get_sides(db, "B")
    assert a["status"] == "no_non_currency" and a["detail"]["excluded"] == {"w": "CHEBI:15377"}
    assert b["detail"]["missing"] == {"opt": "unspecified_stereo"}
    a, b = get_sides(db, "C")
    assert a["status"] == "materials_ready" and a["detail"]["terms"][0][-1] == "-1/2"
    assert b["status"] == "unsupported_ligand"
    assert get_sides(db, "E")[0]["detail"]["missing"]["force"] == "proton_motive_force"


def test_missing_slot_rolls_back_side_table(db):
    db.execute("DELETE FROM annotation_term WHERE equation_id='E' AND slot=1")
    with pytest.raises(ValueError, match="signed slots"):
        build_sides(db)
    assert not db.execute("SELECT 1 FROM sqlite_master WHERE name='expansion_side'").fetchone()
