"""A matching formula or a single alias cannot silently add a stereoisomer."""
from rdkit import Chem

from src.agd_variant_gaps import _graph_checks, _members, _mnx


def _entry(graph):
    mol = Chem.MolFromSmiles(graph)
    return dict(smiles_string=graph, generalized_empirical_formula="C4H8", charge="0",
                inchi_string=Chem.MolToInchi(mol), inchi_key_string=Chem.MolToInchiKey(mol),
                names={"but-2-ene"})


def test_class_members_need_a_direct_edge_and_must_keep_the_parent_graph():
    parent = "CHEBI:0"
    entries = {parent: _entry("CC=CC"), "A": _entry("C/C=C/C"),
               "B": _entry("C/C=C\\C"), "C": _entry("C=CCC")}
    registry = {cid: [(entry["smiles_string"], "C4H8", 0, cid, "CHECKED")]
                for cid, entry in entries.items()}
    record = dict(name="but-2-ene", formula="C4H8", charge=0)
    args = (record, "C4H8", 0, record["name"], parent, entries)
    assert {c for c, _, _ in _members(*args, {parent: {"A", "B", "C"}}, registry)} == {"A", "B"}
    assert not list(_members(*args, {parent: set()}, registry))
    record["name"] = "but-1-ene"
    assert not list(_members(*args, {parent: {"A", "B"}}, registry))


def test_no_record_blank_field_and_insufficient_stereo_are_distinct():
    assert _graph_checks(None, "C4H8", 0)["status"] == "source_record_not_found"
    r = dict(smiles="", inchikey="", formula="C4H8", charge=0)
    assert _graph_checks(r, "C4H8", 0)["status"] == "source_missing_smiles"
    assert _graph_checks(dict(r, smiles="CC=CC"), "C4H8", 0)["status"] == "unspecified_stereo"


def test_hydrogen_difference_does_not_resolve_a_missing_stereocenter():
    row = dict(smiles="CC(O)C(=O)O", inchikey="", formula="C3H6O3", charge="0")
    item, = _mnx({"M1"}, {"M1"}, {"M1": row}, "C3H5O3", -1)
    assert item["checks"]["only_h_plus_difference"]
    assert item["checks"]["limitation"] == "proton_adjustment_does_not_resolve_unknown_stereochemistry"
