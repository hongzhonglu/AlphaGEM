"""Protect the boundary between a source receipt, a structural graph and a duplicate."""
import json
import sqlite3

import pytest
from rdkit import Chem

from src.agd_boundary_identity import _bridge, _classify, _deduplicate, _originals
from src.agd_formula_join import signature
from src.agd_reconcile_inorganic import _kind


def test_atomic_flags_are_not_generic_radical_assignments():
    for graph, expected in (("[Cu+2]", "divalent_cation"), ("[Fe+3]", "monatomic_ion"),
                            ("[OH]", "monoradical"), ("[S]", "neutral_atomic_state"),
                            ("[18OH]", "isotope_identity_required"),
                            ("C[CH:4](F)Cl", "mapped_missing_stereo"),
                            ("C[C@H:4](F)Cl", "mapped_only"), ("[OH:4]", "mapped_special_atoms")):
        mol = Chem.MolFromSmiles(graph)
        original = Chem.MolToSmiles(mol)
        assert _classify(mol, _kind(mol)) == expected
        assert Chem.MolToSmiles(mol) == original


def test_source_link_requires_the_same_complete_registered_identity():
    publisher = dict(source="ModelSEED", reason="nonstandard_graph", publisher=True, graph="[OH]",
                     formula="HO", charge=0, verified_key="k", inchi="i", accession="s")
    archive = dict(source="MNX", reason="source_graph_conflict", formula="OH", charge=0, keys=["k"],
                   accession="m")
    entry = dict(inchikey="k", inchi="i", kind="monoradical", chebi="c", mid="original")
    registry = {"[OH]": entry}
    assert _bridge([publisher, archive], registry)["corroborated_by"] == "original"
    assert not _bridge([publisher], registry)
    assert not _bridge([publisher, archive, dict(publisher, accession="other")], registry)
    assert not _bridge([publisher, dict(archive, charge=-1)], registry)
    assert not _bridge([dict(publisher, publisher=False), archive], registry)
    assert not _bridge([publisher, archive], {"[OH]": dict(entry, inchi="other")})
    assert not _bridge([publisher, archive], {"[OH]": dict(entry, kind="neutral_atomic_state")})


def test_full_column_still_needs_the_same_publisher_accession_and_role():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_origin(source,accession,prior_id)")
    db.execute("CREATE TABLE annotation_source(source,accession,packet)")
    db.execute("INSERT INTO annotation_origin VALUES('ModelSEED','R','parent')")
    record = dict(source="ModelSEED", status="OK", id="R", issue="",
                  terms=[["x", "a", "-1"], ["x", "b", "1"]])
    db.execute("INSERT INTO annotation_source VALUES('ModelSEED','R',?)", (json.dumps(record),))
    item = dict(source="ModelSEED", accession="x", graph="[OH]")
    column = signature([("[OH]", 0, -1), ("[OH]", 1, 1)])

    def run(bridge):
        def read(src, code):
            return "[OH]", "HO", 0
        return _originals(db, "parent", column, read, {"m": bridge})

    assert run(item)["originals"][0]["accession"] == "R"
    assert run(dict(item, accession="alternate"))["rejected"][0]["reason"] == "missing_publisher_link"
    record["terms"][1][1] = "a"
    db.execute("UPDATE annotation_source SET packet=?", (json.dumps(record),))
    assert not run(item)["originals"]
    db.close()


def test_repeated_equation_is_credited_once_and_never_ranked_arbitrarily():
    parents = {"alias": ("chemical_only", dict(graph_key="same", prior="unverified_member")),
               "primary": ("chemical_only", dict(graph_key="same", prior="confirmed_annotation"))}
    _deduplicate(parents)
    assert parents["primary"][0] == "chemical_only"
    assert parents["alias"][0] == "duplicate_chemical_column"
    assert parents["alias"][1]["canonical_parent"] == "primary"
    parents["alias"] = "chemical_only", dict(graph_key="same", prior="confirmed_annotation")
    with pytest.raises(ValueError, match="No unique original"):
        _deduplicate(parents)
