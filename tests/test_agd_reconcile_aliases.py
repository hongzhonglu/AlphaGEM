"""Negative controls for the frozen chemistry alias audit."""
from collections import defaultdict
import sqlite3

import pytest
from rdkit import Chem

from src.agd_reconcile_aliases import (
    _bigg_check, _chebi_check, _name_recheck, _numbered_chain, _paired_acyl,
    _paths, _publisher, _review, audit,
)


def test_split_and_cycles_keep_both_structural_routes():
    graph = {"old": {"left", "right"}, "left": {"old"}, "right": {"later"}}
    paths = _paths(graph, {"old", "left"})
    assert paths["later"] == [("left", "old", "right", "later"), ("old", "right", "later")]
    assert paths["left"] == [("left",), ("old", "left")]


def test_bigg_alias_cannot_override_key_formula_or_model():
    smiles = "O=C([O-])C[C@@H](O)[C@H](O)C(=O)CO"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))
    d = dict(name="DKH", formula="C6H9O6", charge=-1, original=dict(smiles=""))
    links = defaultdict(set, inchikey={key})
    packet = dict(graph_inchikey=key, inchikey=[key], formula="C6H9O6", charge=-1,
                  structure_source="publisher_key", structure_evidence=["MNX:x"], smiles=smiles)
    source = {"x": (smiles, "C6H9O6", -1, key, ("ChEBI", "test"))}
    xml = ("keto acid", "C6H9O6", -1, links)
    record = ("keto acid", links, ["author"], xml, (packet, smiles, ""))

    def verify(props=source, models=()):
        return _bigg_check(d, "acid_c", record, [["BiGG", "acid"]], models, props)

    result, hit = verify()
    assert result == "member" and hit["proof"]["member_only"]
    assert verify({})[1] is None
    assert verify({"x": (smiles.replace("@@", "@"), "C6H9O6", -1, key, None)})[1] is None
    assert verify(models=[dict(model="author", id="acid_c", keys=["other"])])[1] is None
    d["charge"] = 0
    assert verify()[1] is None
    d["charge"] = -1
    links["inchikey"].add("another key")
    assert verify()[1] is None


def test_named_isomer_needs_live_registry_and_full_synonym():
    raw = "NCC(=O)N[C@H](CC(=O)O)C(=O)O"
    f = "C6H10N2O5"
    mol = Chem.MolFromSmiles(raw)
    key = Chem.MolToInchiKey(mol)
    d = dict(name="Glycyl-D-aspartic acid", formula=f, charge=0, original=dict(smiles=""))
    entry = dict(names={d["name"].lower()}, inchi_key_string=key, inchi_string=Chem.MolToInchi(mol),
                 smiles_string=raw, generalized_empirical_formula=f, charge=0)
    rec = raw, f, 0, key, ("ChEBI", "CHEBI:73893")
    args = d, "new", [("old", "new")], rec, entry
    data = [(raw, f, 0, "registry", "CHECKED")]
    assert _chebi_check(*args, data)[1]["proof"]["member_only"]
    assert _chebi_check(*args, [("NCC(=O)N[C@@H](CC(=O)O)C(=O)O", f, 0, "x", "CHECKED")])[1] is None
    entry["names"] = {"glycyl-L-aspartic acid"}
    assert _chebi_check(*args, data)[1] is None


def test_forward_alias_cannot_override_published_reverse_id():
    mol = "CC(=O)OCC[C@H]([NH3+])C(=O)[O-]"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(mol))
    fields = dict(formula="C6H11NO4", charge=0)
    name = "O-Acetylhomoserine"
    d = dict(fields, name=name, reason="source_missing_smiles", source="ModelSEED",
             accession="cpd03399", additional_accessions={},
             original=dict(fields, smiles="", name=name, inchikey="", is_obsolete="0"))
    refs = defaultdict(set, inchikey={key})
    refs["seed.compound"].add("cpd00790")
    p = dict(fields, smiles=mol, graph_inchikey=key, inchikey=[key],
             structure_source="publisher_key", structure_evidence=["MNX:X"])
    bigg = {"achms_c": (name, refs, [], (name, "", None, refs), (p, mol, ""))}
    index = {("mid", "cpd03399"): ({"achms_c": [["BiGG", "achms"]]}, [], {})}
    args = "mid", d, bigg, index, {"X": (mol, fields["formula"], 0, key, None)}, {}, {}, {}
    hits, review = _review(*args)
    assert not hits
    evidence = review["cpd03399"]["bigg"]["achms_c"]
    assert evidence["reason"] == "reverse_identifier_conflict"
    assert evidence["reverse"] == ["cpd00790"]
    refs["seed.compound"].add("cpd03399")
    assert _review(*args)[0][0]["proof"]["member_only"]


def test_locant_exception_requires_second_full_graph():
    raw = "CSC[C@H]([NH3+])C(=O)[O-]"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(raw))
    fields = dict(formula="C4H9NO2S", charge=0, smiles=raw, inchikey=key)
    name = "Cysteine, S-methyl-"
    d = dict(original=dict(fields, name=name, is_obsolete="0"), source="ModelSEED", accession="cpd28135",
             name=name, charge=0, formula=fields["formula"], reason="name_or_stereo_veto", cross_checks=[])
    assert not _publisher(d)
    d["cross_checks"] = [dict(r7_packet=dict(fields, source="MetaCyc", id="S-METHYL-L-CYSTEINE"))]
    assert not _publisher(d)["proof"]["member_only"]
    d["cross_checks"][0]["r7_packet"]["smiles"] = raw.replace("@", "@@")
    assert not _publisher(d)
    assert not _name_recheck("D2 labelled test", raw)
    assert not _name_recheck("protectin D1", "[2H]C")


def test_acyl_positions_and_configuration_independently_required():
    name = "(S,S)-3-(9Z-octadecenoyl)-sn-glycero-1-phospho-(2'-(9Z-octadecenoyl)-1'-sn-glycerol)"
    graph = r"CCCCCCCC/C=C\CCCCCCCC(=O)OC[C@H](O)COP(=O)([O-])OC[C@H](CO)OC(=O)CCCCCCC/C=C\CCCCCCCC"
    assert _paired_acyl(name, graph)
    assert not _paired_acyl(name, graph.replace("@", "@@", 1))
    assert not _paired_acyl(name, graph.replace("C=C\\", "C=C/", 1))
    assert not _paired_acyl(name.replace("9Z", "8Z"), graph)
    mol = Chem.MolFromSmiles(r"CC/C=C\C[C@@H](/C=C/C=C\C/C=C\C/C=C\C/C=C\CCC(=O)[O-])OO")
    title = "(4Z,7Z,10Z,13Z,15E,17S,19Z)-hydroperoxydocosahexaenoate"
    assert _numbered_chain(title, mol)
    assert not _numbered_chain(title.replace("15E", "15Z"), mol)
    assert not _numbered_chain(title.replace("17S", "17R"), mol)


def test_partial_r8_cohort_stops_without_writing(tmp_path):
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE variant_gap(mid,reason,detail)")
    with pytest.raises(ValueError, match="948"):
        audit(tmp_path, db)
    assert db.execute("SELECT name FROM sqlite_master").fetchall() == [("variant_gap",)]
