"""Signed assignments cannot silently turn into verified evidence."""
from contextlib import closing
import json
import sqlite3

import pytest
from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

from src.agd_expand_instances import initialize as init_r7, inherit
from src.agd_union_catalogue import _SCHEMA
from src.agd_variant_instances import initialize
from src.agd_variant_space import assign, axis, materialize, sites, variants


def _prepare(db):
    db.executescript("CREATE TABLE reaction(id TEXT PRIMARY KEY);" + _SCHEMA)
    init_r7(db)
    initialize(db)
    compounds = {m: ("hydroxy acid", "C3H6O3", 0, "CC(O)C(=O)O") for m in ("a", "b")}
    for m, info in compounds.items():
        db.execute("INSERT INTO annotation_compound VALUES(?,?,?,?,?)", (m, *info))
    db.execute("""INSERT INTO annotation_equation VALUES(
        'p','transport','transport','derived',?,0,0,NULL,'p')""",
               (json.dumps([["a", 0, "-1/3"], ["b", 1, "1/3"]]),))
    return compounds


def test_membrane_shared_axis_with_different_ids_and_no_ec_leak():
    with closing(sqlite3.connect(":memory:")) as db:
        cp = _prepare(db)
        opts = {"a": set(), "b": set()}
        materialize(db, cp, opts, {m: "unspecified_stereo" for m in cp})
        db.row_factory = sqlite3.Row
        first = variants(db, "p", limit=1)
        second = variants(db, "p", start=first["next"])
        assert first["assignments"] == "2" and second["next"] is None
        a, b = first["items"][0], second["items"][0]
        assert a["terms"][0][-1] == a["terms"][1][-1] != b["terms"][0][-1]
        assert a["decision"] == b["decision"] == "unconfirmed_stereo"
        assert a["terms"][0][2] == "-1/3"
        assert not list(db.execute("SELECT * FROM annotation_ec"))
        with pytest.raises(ValueError):
            variants(db, "p", start=-1)
        db.execute("DELETE FROM variant_assignment WHERE ordinal=0")
        with pytest.raises(ValueError, match="Changed assignment"):
            variants(db, "p")


def test_mixed_binary_centres_and_fixed_stereo_match_independent_enumeration():
    original = "C[C@H](O)C=CC(Cl)Br"
    compound = ("unspecified", "C5H8BrClO", 0, original)
    axes, blockers = sites(original)
    assert len(axes) == 2 and not blockers
    graphs = [assign(compound, axes, i) for i in range(4)]
    assert {s for g, s in graphs} == {"unconfirmed_stereo"}
    assert {g for g, s in graphs} == {Chem.MolToSmiles(m) for m in
                                      EnumerateStereoisomers(Chem.MolFromSmiles(original))}
    assert sites("COP(=O)(O)OCC")[1] == ["requires_ionic_replay"]


@pytest.mark.parametrize("transport", [True, False])
def test_only_exact_metabolic_parent_identifications_may_inherit(transport):
    with closing(sqlite3.connect(":memory:")) as db:
        _prepare(db)
        ec = "7.1.1.1" if transport else "1.1.1.1"
        db.execute("INSERT INTO annotation_ec VALUES('p',?,'own','x',?,'current')", (ec, ec))
        db.execute("CREATE TABLE variant_transfer_check(parent,child,ec,decision)")
        db.execute("INSERT INTO variant_transfer_check VALUES('p','direct',?,'allow')", (ec,))
        for child, transfer in [("subclass", 0), ("direct", 1)]:
            db.execute("""INSERT INTO annotation_equation VALUES(
                ?,?,'transport','derived','[]',1,0,NULL,?)""", (child, child, child))
            db.execute("INSERT INTO expansion_instance VALUES('p',?,'new','{}','{}')", (child,))
            db.execute("""INSERT INTO variant_trial VALUES('p','ion',?,?,'new','[]','{}',?)""",
                       (child, child, transfer))
        if transport:
            assert inherit(db, variants=True) == {"requires_direct_transport_evidence": 2}
            assert not list(db.execute("SELECT * FROM annotation_ec WHERE basis='r8_structure'"))
            return
        db.execute("UPDATE annotation_equation SET partition='metabolic'")
        assert inherit(db, variants=True) == {"inherited": 1, "no_direct_identity": 1}
        assert list(db.execute("SELECT equation_id,inherited_only FROM annotation_lookup ORDER BY 1")) == [
            ("direct", 1), ("p", 0)]
