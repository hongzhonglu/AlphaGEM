"""Cross-source admission should be independent of evidence routing."""
from collections import defaultdict
from contextlib import closing
from fractions import Fraction
import sqlite3

from src.agd_union_catalogue import Catalogue, _SCHEMA, _tautomer
from src.agd_union_prepare import _molecule
from src.agd_union_projection import _parse
from src.agd_union_route import _LANES


def _fixture(db):
    db.execute("CREATE TABLE reaction(id TEXT PRIMARY KEY)")
    db.executescript(_SCHEMA)
    catalogue = Catalogue.__new__(Catalogue)
    catalogue.db = db
    catalogue.compounds = {
        "acid": ("acid", "C2H4O2", 0, "CC(=O)O"),
        "ester": ("ester", "C3H6O2", 0, "COC(C)=O"),
        "alcohol": ("alcohol", "CH4O", 0, "CO"),
        "water": ("water", "H2O", 0, "O"),
    }
    catalogue.used, catalogue.special = set(), set()
    catalogue.lookup, catalogue.old = {}, {}
    catalogue._forms()
    return catalogue


def test_projection_and_maintenance_cannot_manufacture_equations():
    with closing(sqlite3.connect(":memory:")) as db:
        c = _fixture(db)
        row = dict(source="BiGG", name="ester hydrolysis", id="sample", issue="",
                   terms=[("ester", "c", "-1"), ("water", "c", "-1"),
                          ("acid", "c", "1"), ("alcohol", "c", "1")])
        mapping = {("BiGG", m): m for m in c.compounds}

        def assess(item, lane="structure"):
            return c._assess(item, mapping, defaultdict(str), lane)

        for lane in _LANES:
            assert assess(dict(row, selected="xref"), lane)[0] == "unconfirmed_projection"
            assert assess(dict(row, id="ATPM_h"), lane)[0] == "boundary_or_maintenance"
            assert assess(dict(row, terms=row["terms"][1:]), lane)[0] == "unbalanced"
            assert assess(dict(row, terms=row["terms"] * 2), lane)[0] == "repeated_source_slot"
        status, rid, _ = assess(row)
        assert status == "new_closed"
        reverse = [(m, "outside", str(Fraction(q) / -2)) for m, k, q in row["terms"]]
        assert assess(dict(row, terms=reverse, projection="archive"))[:2] == ("exact", rid)
        assert db.execute("SELECT kind,flux_id FROM annotation_equation").fetchall() == [("imported", None)]
        db.execute("INSERT INTO annotation_ec VALUES(?, '7.1.1.1', 'family', 'p','7.1.1.1','active')", (rid,))
        assert db.execute("SELECT inherited_only,scope_conflict FROM annotation_lookup").fetchone() == (1, 1)
        db.execute("INSERT INTO annotation_ec VALUES(?, '7.1.1.1', 'own', 'x','7.1.1.1','active')", (rid,))
        assert db.execute("SELECT inherited_only,scope_conflict FROM annotation_lookup").fetchall() == [(0, 1)]


def test_only_reversible_tautomers_not_opposite_stereo_or_similar_formulas():
    assert _tautomer("O=c1cccc[nH]1", "Oc1ccccn1")
    assert not _tautomer("C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O")
    assert not _tautomer("CCO", "COC")


def test_structure_identity_and_signed_mnx_roles():
    row = dict(id="water", source="test", formula="H2O", charge=0, smiles="O")
    assert _molecule(row)[2:] == ["O", ""]
    assert _molecule(dict(row, inchikey=["unrelated"]))[-1] == "source_key_disagreement"
    assert _molecule(dict(row, smiles="[18OH2]"))[-1] == "graph_formula_charge_or_stereo"
    assert _parse("1 a@left <-- 2 b@right") == ([["a", "left", "1"], ["b", "right", "-2"]], "")
    assert _parse("n a@left = 1 b@right")[-1] == "variable_stoichiometry"
