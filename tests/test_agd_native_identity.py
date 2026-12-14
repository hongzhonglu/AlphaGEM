"""Negative cases at the boundary between native IDs and AGD molecular graphs."""

from contextlib import closing
import sqlite3
from types import SimpleNamespace

import cobra
import pytest

from src.agd_native_identity import native_graph, resolve_native_identity, _resolve_collision


def _node(mid, formula, charge, annotation):
    node = cobra.Metabolite(mid, formula=formula, charge=charge, compartment="c")
    node.annotation = annotation
    return node


def _native():
    return _node("s_0981", "C3H7NO2S", 0, {
        "chebi": "CHEBI:17561", "metanetx.chemical": "MNXM55",
        "bigg.metabolite": "cys__L", "kegg.compound": "C00097",
    })


@pytest.fixture
def session():
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE reference_metabolite(model,source_id,metabolite_id,level);
            INSERT INTO reference_metabolite VALUES
              ('yeast-GEM','s_0981','AGDm_0006429','named_crossref_and_composition');
        """)
        yield db


def _resolve(db, target=None, graph="[NH3+][C@@H](CS)C(=O)[O-]"):
    probe = _node("AGDm_0006429_c", "C3H7NO2S", 0, {"smiles": graph})
    template = SimpleNamespace(metabolites=cobra.DictList([_native()]))
    return resolve_native_identity(db, "yeast-GEM", {("AGDm_0006429", "c"): probe},
                                   {"s_0981": target or _native()}, template)


def test_requires_both_verified_native_witness_and_reference_link(session):
    assert _resolve(session) == ({"s_0981": "AGDm_0006429"}, ())
    session.execute("DELETE FROM reference_metabolite")
    assert _resolve(session) == ({}, ())
    assert native_graph("human-GEM", _native()) is None


@pytest.mark.parametrize("alternate", [
    "[NH3+][C@H](CS)C(=O)[O-]",  # opposite stereo
    "[NH3+]C(CS)C(=O)[O-]",     # unknown stereo
    "N[C@@H](CS)C(=O)O",        # same overall charge, different microstate
    "[NH3+][C@@H](C[34SH])C(=O)[O-]",
])
def test_same_formula_does_not_establish_graph_identity(session, alternate):
    assert _resolve(session, graph=alternate) == ({}, ("native_identity_conflict:s_0981",))


def test_changed_template_node_cannot_retain_mapping(session):
    target = _native()
    target.annotation["metanetx.chemical"] = "MNXM1"
    assert not _resolve(session, target)[0]
    target = _native()
    target.compartment = "m"
    assert not _resolve(session, target)[0]


@pytest.mark.parametrize("key, value", [
    ("inchikey", "XLYOFNOQVPJJNP-UHFFFAOYSA-N"),
    ("InChIKey", ["XPPKVPWEQAFLFU-UHFFFAOYSA-K", "XLYOFNOQVPJJNP-UHFFFAOYSA-N"]),
    ("inchi_key", "XPPKVPWEQAFLFU-UHFFFAOYSA-N"),
    ("InChI", "InChI=1S/H2O/h1H2"),
    ("smiles", ["O=P([O-])([O-])OP(=O)([O-])O", "O"]),
    ("alphagem.compound", "AGDm_0002889"),
])
def test_extra_structure_claims_must_agree(key, value):
    node = _node("s_0633", "HO7P2", -3, {
        "chebi": "CHEBI:33019", "metanetx.chemical": "MNXM11",
        "bigg.metabolite": "ppi", "kegg.compound": "C00013",
        "inchikey": "XPPKVPWEQAFLFU-UHFFFAOYSA-K",
    })
    assert native_graph("yeast-GEM", node)
    node.annotation[key] = value
    assert native_graph("yeast-GEM", node) is None


def test_signed_ratios_not_accessions_break_graph_ties(session):
    session.executescript("""
        CREATE TABLE reference_reaction(model,source_id,reaction_id,level);
        CREATE TABLE reaction(id,role_count);
        CREATE TABLE reaction_term(reaction_id,role,metabolite_id,coefficient);
        INSERT INTO reference_reaction VALUES ('test','r','a','previous_accepted_reference_link');
        INSERT INTO reaction VALUES ('a',1);
        INSERT INTO reaction_term VALUES ('a',0,'x','-2'),('a',0,'y','2');
    """)
    left, right = _native(), _node("other", "H2O", 0, {})
    rxn = cobra.Reaction("r")
    rxn.add_metabolites({left: 1, right: -1})
    links = {left.id: {"x": ("graph", []), "z": ("graph", [])}, right.id: {"y": ("other", [])}}
    assert _resolve_collision(session, "test", left, links) == {"x": ("graph", ["r:a"])}
    session.execute("UPDATE reaction_term SET coefficient='-1' WHERE metabolite_id='x'")
    assert not _resolve_collision(session, "test", left, links)
