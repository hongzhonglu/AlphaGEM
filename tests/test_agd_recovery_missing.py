"""R13 negative controls: authority can disambiguate ring nitrogen, never invent a centre."""
from contextlib import closing
import json
import sqlite3

import pytest
from rdkit import Chem

from src.agd_recovery_missing import _anchor, _aromatic, _atomic, _reverse
from src.agd_variant_phosphate import _formula


def _example(text, proper):
    mol = Chem.MolFromSmiles(proper)
    f, z = _formula(mol), Chem.GetFormalCharge(mol)
    old = dict(smiles=text, formula=f, charge=z, inchikey=Chem.MolToInchiKey(mol),
               inchi=Chem.MolToInchi(mol))
    return ("", f, z, ""), old, [(proper, f, z, "s", "CHECKED")]


def test_registry_selects_the_explicit_tautomer_only():
    good = "CO[C@@H]1[C@H](O)[C@@H](CO)O[C@H]1n1cnc2c(=O)[nH]cnc21"
    missing = good.replace("[nH]", "n")
    spec, old, records = _example(missing, good)
    # InChI alone can convert the keto oxygen to a hydroxyl.
    assert not _reverse(spec, old, [])["inchi_check"]["compatible"]
    assert _aromatic(spec, old, [])[0] == "no_unique_registry_edit"
    state, proof = _aromatic(spec, old, records)
    assert state == "verified_graph" and proof["repaired"] == good
    assert _aromatic(spec, dict(old, inchikey="other"), records)[0] == "invalid_source"
    assert _aromatic(spec, dict(old, charge=1), records)[0] == "invalid_source"


def test_missing_stereochemistry_is_not_repaired_by_inchi():
    proper = "CCC1=NC(Cc2c[nH]c3ccccc23)C(=O)O1"
    spec, old, registry = _example(proper.replace("[nH]", "n"), proper)
    assert _aromatic(spec, old, registry)[0] == "edit_incomplete_graph"


def test_whole_column_requires_every_source_coefficient_and_compartment():
    specs = {"a": ("ethanol", "C2H6O", 0, "CCO"), "b": ("dimethyl ether", "C2H6O", 0, "COC")}
    terms = [("a", 0, "-1"), ("b", 0, "1")]
    with closing(sqlite3.connect(":memory:")) as db:
        db.execute("CREATE TABLE annotation_source(source,accession,packet)")
        db.execute("CREATE TABLE annotation_origin(source,accession,prior_id)")
        db.execute("INSERT INTO annotation_origin VALUES('Rhea','s','p')")
        db.execute("CREATE TABLE annotation_molecule(source,accession,packet,graph,issue)")
        for m, (n, f, z, graph) in specs.items():
            rec = dict(id=m, source="Rhea", formula=f, charge=z, smiles=graph,
                       inchikey=Chem.MolToInchiKey(Chem.MolFromSmiles(graph)))
            db.execute("INSERT INTO annotation_molecule VALUES('Rhea',?,?,?,'')", (m, json.dumps(rec), graph))

        def replay(role, q):
            packet = dict(id="s", source="Rhea", status="Approved", transport=False, equation="a=b",
                          terms=[["a", "0", "2"], ["b", role, q]])
            db.execute("DELETE FROM annotation_source")
            db.execute("INSERT INTO annotation_source VALUES('Rhea','s',?)", (json.dumps(packet),))
            return _anchor(db, "p", terms, specs, {}, {})[0]

        assert replay("0", "-2") == "source_verified"
        assert replay("0", "-1") == "changed_column"
        assert replay("1", "-2") == "source_slot_missing"


def test_failed_audit_preserves_callers_transaction():
    with closing(sqlite3.connect(":memory:")) as db:
        db.execute("CREATE TABLE prior(v)")
        db.execute("INSERT INTO prior VALUES(1)")
        with pytest.raises(ValueError):
            with _atomic(db):
                db.execute("INSERT INTO prior VALUES(2)")
                raise ValueError("bad source")
        assert db.in_transaction and db.execute("SELECT * FROM prior").fetchall() == [(1,)]
