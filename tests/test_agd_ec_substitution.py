"""Negative controls for structural EC retrieval, independent of the release files."""

from contextlib import closing
import sqlite3

import pytest

from src import agd_ec_substitution as sub


def _part(cid, q, formula="C", generic=False):
    return dict(accession="CHEBI:" + cid, signed_coefficient=str(q),
                inchikey=None if generic else "key:" + cid, formula=formula, charge="0")


def _row(terms, generic=False):
    return dict(rhea_status="Approved", source_transport=False, known_source_locations=[],
                complete_structure=not generic, participants=terms, ec=["3.1.1.5"] if generic else [],
                source_balance=True, source_parse_issues=[], chemistry_issues=[])


@pytest.fixture
def case():
    fixed = [_part("3", -1), _part("4", 1), _part("5", 1)]
    parent = _row([_part("1", -1, "C9H19NO7PR", True), _part("2", 1, "CO2R", True),
                   *fixed], generic=True)
    child = _row([_part("6", -1), _part("7", 1), *[dict(x) for x in fixed]])
    smiles = {
        "CHEBI:1": "*C(=O)OC[C@@H](O)COP(=O)([O-])OCC[N+](C)(C)C",
        "CHEBI:2": "[O-]C(*)=O",
        "CHEBI:6": "CCCCC(=O)OC[C@@H](O)COP(=O)([O-])OCC[N+](C)(C)C",
        "CHEBI:7": "CCCCC(=O)[O-]",
    }
    parents = {"CHEBI:6": {"CHEBI:1"}, "CHEBI:7": {"CHEBI:8"}, "CHEBI:8": {"CHEBI:2"}}
    return parent, child, parents, smiles


def _match(case):
    p, c, ancestry, smiles = case
    return sub._substitution(p, c, sub._family(p, smiles), ancestry, smiles, p["ec"][0])


def test_same_substitution_with_reversed_equation(case):
    proof = _match(case)
    assert proof["fragment"] == "*CCCC" and proof["orientation"] == 1
    for term in case[1]["participants"]:
        term["signed_coefficient"] = str(-int(term["signed_coefficient"]))
    assert _match(case) == dict(proof, orientation=-1)


@pytest.mark.parametrize("change", ["regio", "enantiomer", "unspecified", "different_chain",
                                    "coefficient", "fixed", "topology", "ec", "class"])
def test_no_transfer_through_similar_or_unsupported_structures(case, change):
    _, child, ancestry, smiles = case
    if change == "regio":
        smiles["CHEBI:6"] = "CCCCC(=O)O[C@H](CO)COP(=O)([O-])OCC[N+](C)(C)C"
    elif change == "enantiomer":
        smiles["CHEBI:6"] = smiles["CHEBI:6"].replace("@@", "@")
    elif change == "unspecified":
        smiles["CHEBI:6"] = smiles["CHEBI:6"].replace("[C@@H]", "C")
    elif change == "different_chain":
        smiles["CHEBI:7"] = "CCC(C)C(=O)[O-]"
    elif change == "coefficient":
        child["participants"][0]["signed_coefficient"] = "-2"
    elif change == "fixed":
        child["participants"][2]["inchikey"] = "conflict"
    elif change == "topology":
        child["source_transport"] = True
    elif change == "ec":
        child["ec"] = ["1.1.1.1"]
    else:
        ancestry["CHEBI:8"] = {"CHEBI:7"}  # A cycle cannot establish ancestry.
    assert _match(case) is None


@pytest.mark.parametrize("graph", ["*C(=O)O*", "C*C", "CCC", "*C(=O)O.C"])
def test_unsupported_variable_pattern(graph):
    assert sub._pattern(graph) is None


def test_projected_terms_must_agree_with_verified_equation(monkeypatch, tmp_path):
    monkeypatch.setattr(sub, "resolve_rhea", lambda *_args, **_kw: {
        "status": "resolved", "equation_check": "verified", "reaction_id": "r",
        "source_terms": [dict(chebi="1", coefficient="-1", metabolite_id="m1"),
                         dict(chebi="2", coefficient="1", metabolite_id="m2")],
        "scale_agd_vs_source": "-2",
    })
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE catalogue(reaction_id, status);
            CREATE TABLE term(reaction_id, metabolite_id, coefficient, role);
            CREATE TABLE compound(metabolite_id, status, smiles);
            INSERT INTO catalogue VALUES ('r','metabolic');
            INSERT INTO term VALUES ('r','m1','2',0), ('r','m2','-2',0);
            INSERT INTO compound VALUES ('m1','ok','CCO'),('m2','ok','COC');
        """)
        def check():
            return sub._verified_id(tmp_path, None, db, {"master_id": "1"},
                                    {"CHEBI:1": "CCO", "CHEBI:2": "COC"})

        assert check() == "r"
        db.execute("UPDATE compound SET smiles='CCO' WHERE metabolite_id='m2'")
        assert check() is None
        db.execute("UPDATE compound SET smiles='COC' WHERE metabolite_id='m2'")
        db.execute("UPDATE term SET coefficient='2' WHERE metabolite_id='m2'")
        assert check() is None


def test_no_unapproved_or_recursive_seeds(tmp_path):
    rows = [dict(parent="1", child="2", reason="blocked", basis="rhea_subclass"),
            dict(parent="2", child="3", reason="ok", basis="structure_substitution")]
    assert not list(sub.evidence(tmp_path, None, None, seeded=rows))
