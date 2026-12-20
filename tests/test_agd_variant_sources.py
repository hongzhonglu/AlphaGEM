"""Source-level checks for exact graph recovery and explicit class membership."""
from collections import defaultdict
import gzip

from rdkit import Chem

from src import agd_variant_sources as sources
from src.agd_variant_sources import (
    _admissible, _checked_registry, _direct_seed, _ontology, _resolve, _search,
)


def _record(graph, f, z, original):
    mol = Chem.MolFromSmiles(graph)
    entry = dict(smiles_string=original, inchi_string=Chem.MolToInchi(mol),
                 inchi_key_string=Chem.MolToInchiKey(mol), generalized_empirical_formula=f,
                 charge=str(z), names=set())
    return entry, (graph, f, str(z), "321", "SUBMITTED")


def test_new_registry_record_must_reproduce_the_entire_old_inchi():
    graph, f = "C[C@H](O)CC", "C4H10O"
    entry, record = _record(graph, f, 0, "CC(O)CC")
    assert _checked_registry(entry, record, f, 0)
    assert not _checked_registry(entry, record, "C4H9O", 0)
    assert not _checked_registry(entry, record, f, 1)
    assert not _checked_registry(dict(entry, inchi_string="InChI=1S/other"), record, f, 0)
    assert not _checked_registry(dict(entry, inchi_key_string=""), record, f, 0)
    assert not _checked_registry(dict(entry, smiles_string="C[C@@H](O)CC"), record, f, 0)


def test_authority_chiral_sulfur_takes_precedence_over_generic_sam_children():
    parent = "C[S+](CC[C@H]([NH3+])C(=O)[O-])C[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O"
    token, direct = ("ChEBI", "CHEBI:59789"), ("MetaCyc", "S-ADENOSYLMETHIONINE")
    f, z = "C15H23N6O5S", 1
    ontology = {token[1]: {"smiles_string": parent}}
    children = defaultdict(set)
    registry = defaultdict(list)
    for cid, stereo in (("CHEBI:142093", "[S@+]"), ("CHEBI:142094", "[S@@+]")):
        graph = parent.replace("[S+]", stereo)
        entry, record = _record(graph, f, z, graph)
        children[token[1]].add(cid)
        registry[cid].append(record)
        ontology[cid] = entry
    target = (f, z, "", "rep", {token, direct}, [])
    args = (target, "S-adenosyl-L-methionine", {token: {token[1]: "original"}},
            {}, {}, ontology, children, registry)
    edges = _search(*args, {})
    assert {r["accession"] for r in edges} == children[token[1]]
    assert all(r["proof"]["relation"] == "chebi_subclass" for r in edges)
    specific, = [r["smiles"] for r in edges if r["accession"] == "CHEBI:142094"]
    accepted = _search(*args, {direct: {specific}})
    assert [r["accession"] for r in accepted] == ["CHEBI:142094"]


def test_literal_title_never_overrides_a_conflicting_absolute_center_or_bad_key():
    assert not _admissible("(S)-butan-2-ol", "C[C@@H](O)CC", "", ["(S)-butan-2-ol"])
    rec = ("C[C@@H](O)CC", "C4H10O", "0", "wrong", "butan-2-ol")
    assert not _direct_seed(("ModelSEED", "cpd12345"), rec, "C4H10O", 0, rec[-1])


def test_source_graph_cannot_validate_its_own_contradictory_local_stereo_label():
    token = ("ModelSEED", "cpd12345")
    raw = "C[C@H](O)C(=O)[O-]"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(raw))
    rec = (raw, "C3H5O3", "-1", key, "L-lactate")
    assert _direct_seed(token, rec, "C3H5O3", -1, "L-lactate")
    assert not _direct_seed(token, rec, "C3H5O3", -1, "D-lactate")


def test_no_preference_between_conflicting_direct_assignments():
    inconsistent = [dict(smiles=g, proof={"relation": "publisher"})
                    for g in ("C[C@H](O)CC", "C[C@@H](O)CC")]
    assert not _resolve(inconsistent)


def test_ontology_omits_unqualified_edges_and_obsolete_classes(tmp_path):
    owl = tmp_path / "chebi.owl.gz"
    with gzip.open(owl, "wt") as stream:
        for i in (1, 2, 3):
            stream.write(f'<rdf:Description rdf:about="http://purl.obolibrary.org/obo/CHEBI_{i}">\n')
            if i == 1:
                stream.write('<rdfs:subClassOf rdf:nodeID="bn5"/>\n')
            else:
                stream.write('<rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/CHEBI_5"/>\n')
            if i == 3:
                stream.write('<owl:deprecated>true</owl:deprecated>\n')
            stream.write('</rdf:Description>\n')
    entries, edges = _ontology(owl, {"CHEBI:5"})
    assert set(entries) == {"CHEBI:2"} and edges["CHEBI:5"] == {"CHEBI:2"}


def test_reciprocal_owner_must_confirm_the_exact_stereoisomer(tmp_path, monkeypatch):
    token = ("ModelSEED", "cpd01000")
    graph = "C[C@@H](O)CC"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(graph))
    monkeypatch.setattr(sources, "_seed", lambda *_: [
        (token, "", "C4H10O", "0", "", ("MNXM10", set()))])
    monkeypatch.setattr(sources, "_properties", lambda *_: [
        ("MNXM10", graph, "C4H10O", "0", key, ("MetaCyc", "TEST"))])
    monkeypatch.setattr(sources, "_check", lambda path, _: path)
    row = dict(external_id="TEST", formula="C4H10O", charge="0", smiles="C[C@H](O)CC")
    monkeypatch.setattr(sources, "_rows", lambda path, _: [row] if path.parent.name == "MetaCyc" else [])
    assert not sources._reciprocal(tmp_path, tmp_path, {token[1]})
    row["smiles"] = graph
    result = sources._reciprocal(tmp_path, tmp_path, {token[1]})
    assert result[token]["proof"]["preferred"] == ["MetaCyc", "TEST"]
