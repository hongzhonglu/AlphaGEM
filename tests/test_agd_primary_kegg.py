"""R23 KEGG drawing and publication controls; no network required."""
from hashlib import sha256

import pytest
from rdkit import Chem

from src import agd_primary_kegg as kegg


def _inputs(smiles="C[C@H](O)F"):
    mol = Chem.MolFromSmiles("C[C@H](O)F")
    raw = Chem.MolToMolBlock(Chem.MolFromSmiles(smiles)) + "\n> <ENTRY>\ncpd:C00001\n\n$$$$\n"
    data = dict(FORMULA="C2H5FO", NAME="publication", REACTION="R00001")
    slot = dict(preferred="keggC:C00001", source_id="mnx", graph=Chem.MolToSmiles(mol),
                inchikey=Chem.MolToInchiKey(mol), formula="C2H5FO", charge=0)
    refs = {"kegg.compound": ["C00001"], "metanetx.chemical": ["mnx"]}
    return "C00001", (data, raw, {}), slot, refs, "keggR:R00001"


def test_publication_identifier_and_reverse_links_are_required():
    cid, (row, raw, files), slot, refs, origin = _inputs()
    assert kegg._compare(*_inputs())[1]["accession"] == cid
    changed = row, raw.replace(cid, "C00002"), files
    assert kegg._compare(cid, changed, slot, refs, origin)[1] is None
    assert kegg._compare(cid, (row, raw, files), slot, refs, "keggR:R00002")[1] is None
    assert kegg._compare(cid, (row, raw, files), slot, {}, origin)[1] is None


def test_graph_match_does_not_establish_a_published_length():
    args = _inputs()
    args[1][0]["FORMULA"] = "CH3(CHO)nF"
    assert kegg._compare(*args) == ("variable_or_missing_formula", None)
    mol = Chem.MolFromSmiles("CCCC")
    group = Chem.CreateMolSubstanceGroup(mol, "SRU")
    group.SetAtoms([1, 2])
    assert kegg._multipliers(mol) is None


def test_explicit_multiplier_requires_all_copies():
    mol = Chem.MolFromSmiles("CCCC")
    group = Chem.CreateMolSubstanceGroup(mol, "MUL")
    group.SetAtoms([0, 1, 2, 3])
    group.SetParentAtoms([0, 1])
    group.SetIntProp("MULT", 2)
    assert kegg._multipliers(mol) == [2]
    group.SetIntProp("MULT", 3)
    assert kegg._multipliers(mol) is None


@pytest.mark.parametrize("graph,accepted", [
    ("CC/C=C/C/C=C/C", True),
    (r"CC/C=C/C/C=C\C", False),  # opposite alkene configuration
    ("CC[C@@H](F)OCC[C@@H](F)OCC", True),
    ("CC[C@@H](F)OCC[C@H](F)OCC", False),  # inverted stereocentre
    ("CC[C@@H](F)OCCC(F)OCC", False),  # unspecified stereocentre
    ("CCCC(C)CC(C)CC", False),  # same composition, different attachment placement
    ("CCCCCOCC", False),  # unequal atoms
])
def test_multiplier_requires_the_actual_isomeric_copies(graph, accepted):
    mol = Chem.MolFromSmiles(graph)
    group = Chem.CreateMolSubstanceGroup(mol, "MUL")
    n = mol.GetNumAtoms()
    group.SetAtoms(list(range(1, n - 1)))
    group.SetParentAtoms(list(range(1, n // 2)))
    group.SetIntProp("MULT", 2)
    assert kegg._multipliers(mol) == ([2] if accepted else None)


def test_disconnected_or_ambiguous_copy_partition_is_rejected():
    mol = Chem.MolFromSmiles("CCCC")
    group = Chem.CreateMolSubstanceGroup(mol, "MUL")
    group.SetIntProp("MULT", 2)
    for atoms, parents in [([0, 2, 1, 3], [0, 2]), ([0, 1, 2, 3], [1, 2]), ([0, 1, 1, 3], [0, 1])]:
        group.SetAtoms(atoms)
        group.SetParentAtoms(parents)
        assert kegg._multipliers(mol) is None


@pytest.mark.parametrize("graph", ["C[C@@H](O)F", "CC(O)F"])
def test_matching_formula_is_not_a_stereo_witness(graph):
    assert kegg._compare(*_inputs(graph)) == ("different_primary_graph", None)


def test_original_response_must_match_identifier_and_digest(tmp_path):
    out = tmp_path / kegg._FOLDER
    out.mkdir(parents=True)
    path = out / "C00001.mol"
    content = b"frozen original"
    path.write_bytes(content)
    query = "cpd:C00001/mol"
    url = kegg._BASE + query
    receipt = dict(url=url, final=url, date="date", utc="time", status=200,
                   content_type="text/plain", sha256=sha256(content).hexdigest())
    manifest = {path.name: receipt}
    assert kegg._file(tmp_path, manifest, path.name, query)[0] == content.decode()
    with pytest.raises(ValueError):
        kegg._file(tmp_path, manifest, path.name, "cpd:C00002/mol")
    path.write_bytes(b"other")
    with pytest.raises(ValueError):
        kegg._file(tmp_path, manifest, path.name, query)
