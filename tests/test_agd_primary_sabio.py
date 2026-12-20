"""R23: a standard InChI is not a certificate of the published tautomer."""
from hashlib import sha256
import json

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_primary_sabio as sabio


def _sample(smiles="Oc1ccccn1"):
    mol = Chem.MolFromSmiles(smiles)
    key = Chem.MolToInchiKey(mol)
    record = dict(id=17, redirect_id=None, name="test", date_modified="date", synonyms=[],
                  external_links=[dict(ext_name="metanetx_compound", ext_id="source")],
                  inchi=[Chem.MolToInchi(mol)], smiles=[smiles], inchi_key=[key])
    slot = dict(preferred="sabiorkM:17", source_id="source", graph=Chem.MolToSmiles(mol),
                inchikey=key, formula=CalcMolFormula(mol), charge=0)
    refs = {"metanetx.chemical": ["source"], "sabiork.compound": ["17"]}
    return "17", (record, {}), slot, refs


def test_tautomer_rejected_even_when_full_standard_keys_match():
    args = _sample()
    record, _ = args[1]
    assert sabio._compare(*args)[1]["form"] == "acid"
    other = "O=c1cccc[nH]1"
    assert Chem.MolToInchi(Chem.MolFromSmiles(other)) == record["inchi"][0]
    record["smiles"] = [other]
    assert sabio._compare(*args) == ("different_published_drawing", None)
    record["smiles"] = []
    assert sabio._compare(*args) == ("standard_inchi_without_source_drawing", None)


def test_direct_ids_key_and_backlink_cannot_contradict_the_record():
    args = _sample()
    record, _ = args[1]
    record["inchi_key"] = []
    assert sabio._compare(*args)[1]["published_inchikey"] is None
    record["inchi_key"] = ["wrong"]
    assert sabio._compare(*args)[1] is None
    record["inchi_key"] = []
    record["external_links"][0]["ext_id"] = "other"
    assert sabio._compare(*args)[1] is None
    record["external_links"] = []
    args[3]["sabiork.compound"] = ["18"]
    assert sabio._compare(*args)[1] is None


@pytest.mark.parametrize("smiles", ["C[C@@H](O)F", "CC(O)F"])
def test_stereochemical_change_in_published_smiles_is_rejected(smiles):
    args = _sample("C[C@H](O)F")
    args[1][0]["smiles"] = [smiles]
    assert sabio._compare(*args)[1] is None


def test_redirected_or_substituted_compound_cannot_be_an_original(tmp_path, monkeypatch):
    folder = tmp_path / sabio._FOLDER
    folder.mkdir(parents=True)
    file, manifest = folder / "17.json", folder / "manifest.json"
    url = sabio._URL.format("17")
    for cid, redirect in [(17, 20), (19, None)]:
        file.write_text(json.dumps(dict(data=dict(id=cid, redirect_id=redirect))))
        receipt = dict(url=url, final=url, date="time", utc="time", status=200,
                       content_type="application/json", sha256=sha256(file.read_bytes()).hexdigest())
        manifest.write_text(json.dumps({"17": receipt}))
        monkeypatch.setattr(sabio, "_PIN", sha256(manifest.read_bytes()).hexdigest())
        with pytest.raises(ValueError, match="identity"):
            sabio._load(tmp_path, {"17"})


def _pubchem(tmp_path, stereo="C[C@H](O)F", duplicate=False, conflicting=False):
    args = _sample("C[C@H](O)F")
    item, _ = args[1]
    smiles = item["smiles"].pop()
    record = dict(CID=31, InChIKey=item["inchi_key"][0], Title=item["name"],
                  MolecularFormula=args[2]["formula"], SMILES=smiles)
    folder = tmp_path / sabio._PUB
    folder.mkdir(parents=True)
    manifest = {}

    def save(filename, query, content, mime):
        (folder / filename).write_bytes(content)
        url = sabio._PUG + query
        manifest[filename] = dict(status=200, url=url, final=url, content_type=mime, utc="test", date="test",
                                  sha256=sha256(content).hexdigest())

    for mode, key in [("name", record["Title"]), ("inchikey", record["InChIKey"])]:
        address = mode + "/" + key + "/property/InChIKey,MolecularFormula,SMILES,Title/JSON"
        hits = [dict(record, CID=32 if mode == "inchikey" and conflicting else 31)]
        if mode == "name" and duplicate:
            hits.append(dict(record, CID=30))
        save("17-" + mode + ".json", address, json.dumps({"PropertyTable": {"Properties": hits}}).encode(),
             "application/json")
    fields = dict(COMPOUND_CID="31", IUPAC_INCHIKEY=record["InChIKey"], IUPAC_INCHI=item["inchi"][0],
                  MOLECULAR_FORMULA=record["MolecularFormula"], TOTAL_CHARGE="0", SMILES=smiles,
                  COMPONENT_COUNT="1", ATOM_UDEF_STEREO_COUNT="0", BOND_UDEF_STEREO_COUNT="0")
    mol = Chem.MolFromSmiles(stereo)
    mol.SetProp("_Name", "31")
    for k, v in fields.items():
        mol.SetProp("PUBCHEM_" + k, v)
    save("17-original.sdf", "cid/31/record/SDF?record_type=2d", Chem.SDWriter.GetText(mol).encode(),
         "chemical/x-mdl-sdfile")
    return sabio._compare(*args, supplemental=(tmp_path, manifest))


def test_pubchem_requires_single_concordant_lookup_and_fixed_sdf(tmp_path):
    state, evidence = _pubchem(tmp_path)
    assert state == "exact_acid_pubchem"
    assert not evidence["published_smiles"] and evidence["pubchem"]["cid"] == "31"


@pytest.mark.parametrize("kw", [{"stereo": "C[C@@H](O)F"}, {"duplicate": True}, {"conflicting": True}])
def test_conflicting_pubchem_results_do_not_authorize_an_inchi_only_source(tmp_path, kw):
    assert _pubchem(tmp_path, **kw)[1] is None
