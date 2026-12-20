"""Chemical safeguards for terminal acyl wildcard projections."""
from fractions import Fraction
import json
import sqlite3

from rdkit import Chem

from src.agd_variant_wildcards import _in_scope, _members, _project, _source


def test_class_and_tail_must_agree_including_carbonyl_and_double_bonds():
    head = "*C(=O)[O-]"
    assert _in_scope("CHEBI:57560", head, "*" + "C" * 15)
    assert not _in_scope("CHEBI:29067", head, "*" + "C" * 15)
    assert not _in_scope("CHEBI:59558", head, "*" + "C" * 15)
    assert not _in_scope("CHEBI:78049", head, "*" + "C" * 17)
    assert _in_scope("CHEBI:78049", head, "*CCCCCCC/C=C\\CCCCCCCC")
    assert not _in_scope("CHEBI:78049", head, "*CCCCCCCC=CCCCCCCCC")
    assert not _in_scope("CHEBI:57560", head, "*CCCCCCCCCC(C)CCCC")
    assert not _in_scope("acyl", "*C(=O)OC", "*CCCCCCC/C=C\\CCCCCCCC", "3-alkanoyloxy")
    assert _in_scope("acyl", "*C(=O)OC", "*CCCCCCC/C=C\\CCCCCCCC", "3-acyloxy")


def test_direct_child_requires_matching_core_formula_and_inchi():
    p, c, head = "CHEBI:59558", "demo", "*C(=O)[O-]"
    meta = dict(chebi=p, core=head, name="medium-chain fatty acid", formula="CO2R", charge=-1)
    mol = Chem.MolFromSmiles("CCCCCCCC(=O)[O-]")
    records = {
        p: dict(smiles_string=head, charge="-1", generalized_empirical_formula="CO2R"),
        c: dict(smiles_string=Chem.MolToSmiles(mol), charge="-1", generalized_empirical_formula="C8H15O2",
                inchi_string=Chem.MolToInchi(mol), inchi_key_string=Chem.MolToInchiKey(mol)),
    }
    assert not _members(meta, records, {})[1]
    hit, = _members(meta, records, {p: {c}})[1].values()
    assert hit["fragment"] == "*CCCCCCC"
    records[c]["inchi_string"] += "/wrong"
    assert not _members(meta, records, {p: {c}})[1]


def test_replay_requires_fixed_terms_in_the_right_compartments():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE reaction(id,annotations);
        CREATE TABLE annotation_source(source,accession,packet);
        CREATE TABLE annotation_origin(source,accession,prior_id);
        CREATE TABLE annotation_molecule(source,accession,packet,graph,issue);
        INSERT INTO annotation_origin VALUES ('MNX','MNXR1','r');
        INSERT INTO reaction VALUES ('r','{"representative_legacy_id":"mnxr1_c"}');
        INSERT INTO annotation_molecule VALUES ('MNX','X','{}','[Na+]','');
    """)
    packet = dict(issue="", balance_flag="B", terms=[
        ["A", "L", "-1"], ["X", "L", "-1"], ["A", "R", "1"], ["X", "R", "1"]
    ])
    db.execute("INSERT INTO annotation_source VALUES ('MNX','MNXR1',?)", (json.dumps(packet),))
    meta = {"a": dict(mnx="A", core="*C(=O)[O-]")}
    raw = dict(smiles=meta["a"]["core"], charge=-1, formula="CO2*")
    db.execute("INSERT INTO annotation_molecule VALUES ('MNX','A',?,'','generic')", (json.dumps(raw),))
    terms = [("a", 0, -1), ("a", 1, 1), ("x", 0, -1), ("x", 1, 1)]
    forms = {"x": ("Na", 1, "[Na+]")}
    assert _source(db, "r", terms, meta, forms)["roles"] == {"L": 0, "R": 1}
    assert not _source(db, "r", terms[:2], meta, forms)
    assert not _source(db, "r", terms[:2] + [("x", 1, -1), ("x", 0, 1)], meta, forms)
    db.close()


def test_require_same_tail_and_full_column_balance():
    meta = {m: dict(mnx=m, chebi=m, core="*C(=O)O" if m == "a" else "*C(=O)OC") for m in "ab"}
    left = dict(child=["x"], fragment="*CCC", formula="C4H8O2", charge=0)
    right = dict(child=["y"], fragment="*CCC", formula="C5H10O2", charge=0)
    hits = {"a": {"CCCC(=O)O": left}, "b": {"CCCC(=O)OC": right}}
    terms = [("a", 0, Fraction(-1)), ("b", 0, Fraction(1)),
             ("water", 0, Fraction(1)), ("alcohol", 0, Fraction(-1))]
    forms = {"alcohol": ("CH4O", 0, "CO"), "water": ("H2O", 0, "O")}
    assert len(_project(terms, meta, hits, forms, {})) == 1
    assert not _project(terms[:2], meta, hits, forms, {})
    right["fragment"] = "*C(C)C"
    assert not _project(terms, meta, hits, forms, {})


def test_named_subclasses_have_replayable_paths_without_loops():
    from src.agd_variant_wildcards import _paths

    edges = {"acid": {"18:1"}, "18:1": {"9Z", "9E"}, "9Z": {"18:1"}}
    assert dict(_paths("acid", edges)) == {
        "18:1": ["acid", "18:1"], "9Z": ["acid", "18:1", "9Z"], "9E": ["acid", "18:1", "9E"]}
