"""Regression guards for partial EC coverage and separation of route materials."""

from contextlib import closing
import csv
import json
import sqlite3

import pytest

from src.agd_routes import ReactionRoutes, write_routes
from src.ec_handoff import _map
from src.agd_union_interface import _APP_ID, _UNLABELLED


@pytest.fixture
def r36():
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript(f"""
            PRAGMA application_id={_APP_ID};
            CREATE TABLE meta(key,value);
            INSERT INTO meta VALUES('release','{_UNLABELLED}');
            CREATE TABLE annotation_pair(ec,reaction_id,basis,result);
            INSERT INTO annotation_pair VALUES
              ('1.1.1.1','parent','own','non_strict_structure'),
              ('1.1.1.2','parent','own','non_strict_structure'),
              ('1.1.1.1','left','direct','retrieved'),
              ('1.1.1.1','right','own','retrieved'),
              ('1.1.1.2','left','disputed','scope_conflict'),
              ('1.1.1.2','partial','own','non_strict_structure'),
              ('1.1.1.2','empty','own','non_strict_structure');
            CREATE TABLE term(reaction_id,slot,metabolite_id,role,coefficient);
            INSERT INTO term VALUES ('left',0,'a',0,'-1'),('left',1,'b',0,'1'),
                                    ('right',0,'a',0,'-1'),('right',1,'b',0,'1');
            CREATE TABLE compound(metabolite_id,smiles);
            INSERT INTO compound VALUES ('a','CCO'),('b','COC');
            ATTACH DATABASE ':memory:' AS agd;
            CREATE TABLE agd.replay_equation(id,flux_id);
            INSERT INTO agd.replay_equation VALUES ('parent','P'),('left',NULL),
                                                     ('right','R'),('partial',NULL),('empty',NULL);
            CREATE TABLE agd.replay_active_instance(parent,child);
            INSERT INTO agd.replay_active_instance VALUES
              ('parent','left'),('parent','right'),('parent','left');
            CREATE TABLE agd.acid_active_compound(id,smiles);
            INSERT INTO agd.acid_active_compound SELECT * FROM compound;
            CREATE TABLE agd.broad_active_repair(equation_id,mid,graph);
            INSERT INTO agd.broad_active_repair VALUES('parent','a','COC');
            CREATE TABLE agd.acid_active_side(equation_id,side,status,detail);
        """)
        for rid in ("parent", "left", "right", "partial", "empty"):
            for side in ("negative", "positive"):
                good = rid in {"left", "right"} or (rid == "parent" and side == "positive")
                ligands = ["a"] if good or rid == "partial" else []
                detail = dict(assay_direction=None, ligands=ligands,
                              missing={} if good else {"other": "unspecified_stereo"})
                db.execute("INSERT INTO agd.acid_active_side VALUES(?,?,?,?)",
                           (rid, side, "materials_ready" if good else "missing_structure", json.dumps(detail)))
        yield db


def _passed(gene, ec):
    return dict(gene_id=gene, ec=ec, score=0.4, sources=["eggnog", "plmsearch"])


def test_cross_ec_member_never_inherits_parent_flux_or_generates_a_request(r36, tmp_path):
    calls = [_passed("g", "1.1.1.1"), _passed("h", "1.1.1.2"), _passed("i", "1.1.1.3")]
    sequences = {"g": "MGT", "h": "MAT", "i": "MCT", "unscored": "TGH"}
    strict, _, _ = _map(r36, calls, sequences, tmp_path)
    info = write_routes(r36, calls, sequences, tmp_path)
    assert {(r["gene_id"], r["reaction_id"]) for r in strict} == {("g", "left"), ("g", "right")}
    assert json.loads((tmp_path / "route_sequences.json").read_text()) == {"g": "MGT", "h": "MAT", "i": "MCT"}
    with (tmp_path / "reaction_routes.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert {r["route"] for r in rows if r["gene_id"] == "h"} == {
        "one_side", "scope_conflict", "ligand_only", "no_ligand"}
    assert not any(r["member_id"] for r in rows if r["gene_id"] != "g")
    assert {r["route"] for r in rows if r["gene_id"] == "i"} == {"no_specific_equation"}
    children = [(r["member_id"], r["member_flux_id"]) for r in rows if r["route"] == "same_ec_child"]
    assert children == [("left", ""), ("right", "R")]
    assert info["by_gene_ec_origin"]["same_ec_child"] == 1
    assert all(r["direction_source"] == "none" for r in rows)
    sides = {r["reaction_id"]: r["sides"] for r in map(json.loads,
             (tmp_path / "reaction_materials.jsonl").read_text().splitlines())}
    assert sides["parent"]["positive"]["detail"]["graphs"] == {"a": "COC"}
    assert sides["left"]["positive"]["detail"]["graphs"] == {"a": "CCO"}


def test_broken_ledger_cannot_fall_back_to_one_side(r36):
    r36.execute("DELETE FROM agd.acid_active_side WHERE equation_id='parent' AND side='negative'")
    with pytest.raises(ValueError, match="Incomplete"):
        ReactionRoutes(r36)


def test_routes_reject_duplicate_or_unscored_calls(r36, tmp_path):
    call = _passed("g", "1.1.1.1")
    for calls in [[call, call], [dict(call, score=0.3)], [dict(call, gene_id="missing")]]:
        with pytest.raises(ValueError, match="Invalid or repeated"):
            write_routes(r36, calls, {"g": "MGT"}, tmp_path)
    assert not list(tmp_path.iterdir())
