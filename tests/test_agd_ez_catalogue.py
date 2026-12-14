"""Catalogue tests use abstract identifiers and local synthetic SQL rows."""

from contextlib import closing
import sqlite3
from types import SimpleNamespace

import pytest

from src.agd_ez_catalogue import Catalogue


@pytest.fixture
def catalogue():
    cat = Catalogue.__new__(Catalogue)
    cat._cache = {}
    with closing(sqlite3.connect(":memory:")) as db:
        cat.index = db
        cat.database = SimpleNamespace(db=db)
        db.executescript("""
            CREATE TABLE term (reaction_id, metabolite_id, coefficient);
            CREATE TABLE ec_trace (ec, parent, child, reaction_id, basis, reason, detail);
            CREATE TABLE ec_specific (ec, reaction_id, basis);
            CREATE TABLE reaction_accession (namespace, accession, reaction_id);
            INSERT INTO ec_specific VALUES ('1.2.3.4', 'first', 'agd'),
                                           ('1.2.3.4', 'second', 'agd');
            INSERT INTO ec_trace VALUES ('1.2.3.4','1','5','first','rhea_subclass','ok','{}');
        """)
        cat.ledger = {
            "1": dict(master_id="1", direction_aliases=["1", "2", "3", "4"], ec=["1.2.3.4"],
                      complete_structure=False, rhea_status="Approved"),
            "5": dict(master_id="5", direction_aliases=["5", "6", "7", "8"], ec=[],
                      complete_structure=True, rhea_status="Approved"),
        }
        for entry in list(cat.ledger.values()):
            for alias in entry["direction_aliases"]:
                cat.ledger[alias] = entry
        cat.verified = {
            "5": dict(status="resolved", equation_check="verified", reaction_id="first",
                      scale_agd_vs_source="-1", source_terms=[
                          dict(chebi="123", coefficient="-2", metabolite_id="a"),
                          dict(chebi="15377", coefficient="-1", metabolite_id="water"),
                          dict(chebi="456", coefficient="1", metabolite_id="b"),
                      ])
        }
        for alias in ("6", "7", "8"):
            cat.verified[alias] = cat.verified["5"]
        cat.signs = {("1", "5"): -1}
        cat.kegg = {"K": {"5"}}
        cat.eligible = {"first", "second"}
        cat.masters = {"first": {"5"}}
        cat.graphs = {"a": "CO", "water": "O", "b": "CC"}
        cat.directions = {"5": {"LR"}}
        yield cat


def test_ec_keeps_unscorable_competitors_while_family_is_scoped(catalogue):
    a, b = catalogue.resolve("ec", "1.2.3.4")["candidates"]
    assert a["reason"] == "ok"
    assert b["reason"] == "no_rhea_equation" and not b["substrates"]
    family = catalogue.resolve("rhea", "1")
    assert family["candidates"] == [a]
    catalogue.index.execute("DELETE FROM ec_trace")
    catalogue._cache.clear()
    assert catalogue.resolve("rhea", "1")["reason"] == "no_verified_child"


def test_unscorable_equation_cannot_make_a_shared_ligand_discriminative(catalogue):
    catalogue.index.execute("INSERT INTO term VALUES ('second', 'a', '1')")
    ec = catalogue.resolve("ec", "1.2.3.4")
    assert ec["candidates"][0]["overlapping_reactions"] == ["second"]
    # The narrower Rhea assertion has a different comparison scope.
    assert "overlapping_reactions" not in catalogue.resolve("rhea", "1")["candidates"][0]


def test_reference_side_not_catalogue_sign_and_water_is_not_a_test(catalogue):
    a, = catalogue.resolve("rhea", "5")["candidates"]
    assert a["assay_direction"] == "LR"
    assert a["substrates"] == [dict(metabolite_id="a", chebi="123", smiles="CO")]
    assert a["excluded_chebi"] == ["15377"]
    catalogue.verified["5"]["source_terms"][0]["chebi"] = "30616"
    catalogue._cache.clear()
    a, = catalogue.resolve("rhea", "5")["candidates"]
    assert a["reason"] == "no_non_currency_substrate" and not a["substrates"]


@pytest.mark.parametrize("key,directions,reason", [
    ("5", set(), "no_assay_direction"),
    ("5", {"LR", "RL"}, "bidirectional_evidence"),
    ("8", {"LR"}, "bidirectional_evidence"),
    ("7", {"LR"}, "direction_conflict"),
])
def test_missing_or_conflicting_direction_never_yields_a_pair(catalogue, key, directions, reason):
    catalogue.directions["5"] = directions
    option, = catalogue.resolve("rhea", key)["candidates"]
    assert not option["substrates"] and option["reason"] == reason


@pytest.mark.parametrize("explicit", [True, False])
def test_reverse_family_direction_translates_to_child(catalogue, explicit):
    if not explicit:
        catalogue.index.execute(
            "UPDATE ec_trace SET basis='structure_substitution', detail=?", ('{"orientation":-1}',))
    catalogue.directions.clear()
    option, = catalogue.resolve("rhea", "2")["candidates"]
    assert option["assay_direction"] == "RL"
    assert [s["metabolite_id"] for s in option["substrates"]] == ["b"]


def test_kegg_requires_one_authority_link_and_no_conflicting_catalogue_id(catalogue):
    result = catalogue.resolve("kegg.reaction", "K")
    assert result["identifier"] == "K" and result["rhea"] == "5"
    assert result["candidates"][0]["reaction_id"] == "first"
    catalogue.database.db.execute("INSERT INTO reaction_accession VALUES ('kegg','K','second')")
    catalogue._cache.clear()
    assert catalogue.resolve("kegg.reaction", "K")["reason"] == "kegg_catalogue_conflict"
    catalogue.kegg["K"].add("1")
    catalogue._cache.clear()
    assert catalogue.resolve("kegg.reaction", "K")["reason"] == "ambiguous_rhea_xref"
    assert catalogue.resolve("kegg.reaction", "missing")["reason"] == "no_rhea_xref"


@pytest.mark.parametrize("graph,issue", [
    ("[Cl-]", "atom_count"), ("C" * 281, "atom_count"), ("[2H]C", "hydrogen"),
    ("C[Se]C", "element"), ("CO.C", "disconnected"), ("C*", "wildcard"),
])
def test_unsupported_second_substrate_blocks_only_its_equation(catalogue, graph, issue):
    catalogue.graphs["extra"] = graph
    catalogue.verified["5"]["source_terms"].append(
        dict(chebi="789", coefficient="-1", metabolite_id="extra"))
    item, = catalogue.resolve("rhea", "5")["candidates"]
    assert item["reason"] == "unsupported_substrate_" + issue
    assert item["substrates"] == [] and item["unsupported"][0]["metabolite_id"] == "extra"
