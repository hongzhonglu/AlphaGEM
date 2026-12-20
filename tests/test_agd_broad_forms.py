"""R21 form witnesses must survive molecular, slot and provenance vetoes."""
from contextlib import closing
import json
import sqlite3

from src.agd_broad_forms import _evidence, _form, _pair


_OLD = "CN1CC(=O)NC1=N"
_NEW = "CN1CC([O-])=NC1=[NH2+]"
_F = "C4H7N3O"
_KEY = "DDRJAANPRJIHGJ-UHFFFAOYSA-N"


def test_only_reversible_edits_and_no_implicit_counterion():
    result = _form((_OLD, _F, 0), (_NEW, _F, 0))
    assert result["resonance"] and result["tautomer"]["reverse"] == _OLD
    assert result["inchikey"] == _KEY and result["intermediate"] != _NEW
    assert not _form((_OLD, _F, 0), (_NEW, _F, 1))
    assert not _form((_OLD, _F, 0), ("CN1CC(=O)NC1=N.O=S(=O)(O)O", "C4H9N3O5S", 0))
    assert not _form(("N=C(O)CCc1ccccc1", "C9H11NO", 0), ("NC(=O)C(C)c1ccccc1", "C9H11NO", 0))


def test_global_reversal_is_not_an_edit_to_one_slot():
    specs = {"a": ("creatinine", _F, 0, _OLD), "b": ("creatinine", _F, 0, _NEW),
             "x": ("water", "H2O", 0, "O"), "y": ("creatine", "C4H9N3O2", 0, "CN(CC(=O)[O-])C(N)=[NH2+]")}
    left = [["a", 0, "-1"], ["x", 0, "-1"], ["y", 0, "1"]]
    reversed_slots = [["b", 0, "1"], ["x", 0, "1"], ["y", 0, "-1"]]
    result = _pair(left, reversed_slots, {"a"}, specs)
    assert result["substitutions"] == {"a": _NEW} and result["scale"] == -1
    for slot in (["x", 0, "-1"], ["x", 1, "1"], ["x", 0, "2"]):
        reversed_slots[1] = slot
        assert not _pair(left, reversed_slots, {"a"}, specs)


def _material(db):
    name = "Creatinine"
    seed = {"sid": (name, _F, "0", _NEW, _KEY, "ChEBI: 1|KEGG: K|MetaCyc: M", "0")}
    refs = {"seed.compound": ["sid"], "chebi": ["CHEBI:1"], "kegg.compound": ["K"], "metacyc": ["M"]}
    parent = {"mid": dict(cross_references=refs, original_names=[name, name + " sulfate salt"])}
    owl = {"CHEBI:1": dict(names={name}, generalized_empirical_formula=_F, charge="0", smiles_string=_OLD,
                           inchi_key_string=_KEY,
                           inchi_string="InChI=1S/C4H7N3O/c1-7-2-3(8)6-4(7)5/h2H2,1H3,(H2,5,6,8)")}
    db.execute("CREATE TABLE annotation_molecule(source,accession,packet)")
    for ns, code in [("KEGG", "K"), ("MetaCyc", "M")]:
        data = dict(name=name, source=ns, id=code, charge=0, formula=_F, historical_inchikey=_KEY,
                    smiles=_OLD, origin="structure_archive")
        db.execute("INSERT INTO annotation_molecule VALUES(?,?,?)", (ns, code, json.dumps(data)))
    return seed, {}, parent, owl


def test_a_salt_name_is_retained_as_a_conflict_not_a_verified_salt():
    with closing(sqlite3.connect(":memory:")) as db:
        material = _material(db)
        form = _form((_OLD, _F, 0), (_NEW, _F, 0))
        name = "Creatinine sulfate salt"
        check = _evidence(db, "mid", name, form, material)
        assert check["name_formula_conflict"] and not check["source_salt_verified"]
        assert check["original_name"] == name and check["name"] == "Creatinine"
        assert not _evidence(db, "mid", "Creatinine phosphate", form, material)
        db.execute("DELETE FROM annotation_molecule WHERE source='MetaCyc'")
        assert not _evidence(db, "mid", name, form, material)
