"""R6 API and handoff controls on a standalone, mixed-scope fixture."""

from contextlib import closing
import csv
from fractions import Fraction
import json
import sqlite3

import pytest

from src import agd_union_interface as union
from src.agd_reaction_database import AGDReactionDatabase
from src.ec_handoff import _map
from src.ec_specificity import content_digest, file_digest


def _publish(path):
    files = {name: file_digest(path / name) for name in ("ec.sqlite", "alphagem_master.sqlite")}
    (path / "summary.json").write_text(json.dumps(dict(release="AGD v2.7-R6", output_sha256=files)))


@pytest.fixture
def small_union(tmp_path, monkeypatch):
    master = tmp_path / "alphagem_master.sqlite"
    with closing(sqlite3.connect(master)) as db:
        db.executescript("""
            PRAGMA user_version=2;
            CREATE TABLE reaction(id,annotations,lower_bound,upper_bound);
            CREATE TABLE reaction_term(reaction_id,slot,metabolite_id,role,coefficient);
            INSERT INTO reaction VALUES ('C','{}',0,0), ('D','{"annotation_only":true}',0,0);
            CREATE TABLE annotation_alias(old_id PRIMARY KEY,equation_id);
            INSERT INTO annotation_alias VALUES ('old','C');
            CREATE TABLE annotation_compound(id PRIMARY KEY,name,formula,charge,smiles);
            INSERT INTO annotation_compound VALUES ('a','ethanol','C2H6O',0,'CCO'),('b','ether','C2H6O',0,'COC');
            CREATE TABLE annotation_equation(id PRIMARY KEY,name,partition,kind,strict_structure,ez_ready,flux_id);
            INSERT INTO annotation_equation VALUES
                ('C','closed','metabolic','closed',1,1,NULL),
                ('D','derivative','metabolic','derived',1,1,NULL),
                ('W','weak','metabolic','open',0,0,'W'),
                ('T','transfer','transport','open',1,0,'T');
            CREATE TABLE annotation_term(equation_id,slot,mid,role,q);
            INSERT INTO annotation_term SELECT id,0,'a',0,'-1/2' FROM annotation_equation;
            INSERT INTO annotation_term SELECT id,1,'b',id='T','1/2' FROM annotation_equation;
            CREATE TABLE evidence(ec,equation_id,evidence,inherited_only,unverified_only,scope_conflict);
            INSERT INTO evidence VALUES ('1.1.1.1','C','own',0,0,0),('1.1.1.1','D','family',1,0,0),
                ('1.1.1.1','T','source',0,0,0),('1.1.1.1','W','frozen',0,0,0),
                ('2.1.1.1','C','source',0,0,0),('7.1.1.1','C','own',0,0,1),
                ('4.1.4.3','C','frozen',0,1,0),('3.1.1.1','W','frozen',0,0,0);
            CREATE VIEW annotation_lookup AS SELECT * FROM evidence JOIN annotation_equation ON id=equation_id;
        """)
    frozen = tmp_path / "fixture.sqlite"
    with closing(sqlite3.connect(frozen)) as db:
        db.executescript("""
            CREATE TABLE ec_alias(ec,canonical_ec,reason,definition);
            INSERT INTO ec_alias VALUES ('1.1.1.1','1.1.1.1','current','authoritative');
        """)
        monkeypatch.setattr(union, "_ALIAS_DIGEST", content_digest(list(db.execute(union._ALIASES))))
    with monkeypatch.context() as patch:
        patch.setattr(union, "open_coverage", lambda p: closing(sqlite3.connect(p)))
        index = tmp_path / "ec.sqlite"
        result = union.build_index(master, frozen, index)
    assert (result["eligible_pairs"], result["eligible_equations"]) == (3, 2)
    _publish(tmp_path)
    return master, index


def test_metadata_does_not_open_closed_or_derived_rows(small_union):
    master, _ = small_union
    with AGDReactionDatabase(master) as db:
        assert len(db.find_annotation_equations("1.1.1.1")) == 4
        assert [r["id"] for r in db.find_annotation_equations("1.1.1.1", partition="transport")] == ["T"]
        c, d = db.find_annotation_equations("1.1.1.1", ez_only=True)
        assert c["id"] == "C" and d["inherited_only"]
        assert db.get_annotation_equation("old")["terms"][0]["coefficient"] == Fraction(-1, 2)
        assert not db.find_annotation_equations("7.1.1.1", ez_only=True)
        assert db.find_annotation_equations("4.1.4.3")[0]["unverified_only"]
        assert db.prepare_for_model("C", None, {}).reason == "closed_catalogue_reaction"
        assert db.prepare_for_model("D", None, {}).reason == "reaction_is_for_annotation_only"
        with pytest.raises(KeyError):
            db.get_annotation_equation("missing")
        with pytest.raises(ValueError):
            db.find_annotation_equations("1.1.1.-")


def test_strict_handoff_preserves_pair_flags_and_all_ec_origins(tmp_path, small_union):
    _, index = small_union
    passed = [dict(gene_id="x", ec=ec, score=0.4, sources=["clean", "deepec"])
              for ec in ("1.1.1.1", "2.1.1.1", "3.1.1.1", "7.1.1.1", "4.1.4.3")]
    with union.open_handoff_index(index) as db:
        links, equations, reasons = _map(db, passed, {"x": "AAA"}, tmp_path)
        assert db.execute("SELECT count(*) FROM ec_specific").fetchone()[0] == 3
    assert set(equations) == {"C", "D"}
    assert [x["ecs"] for x in links] == [["1.1.1.1", "2.1.1.1"], ["1.1.1.1"]]
    assert reasons == {"non_strict_structure": 1, "scope_conflict": 1, "unverified_ec": 1}
    with (tmp_path / "ec_reaction_mapping.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) == 8 and any(r["result"] == "transport" for r in rows)


@pytest.mark.parametrize("file", ["master", "index"])
def test_inconsistent_release_never_silently_falls_back(tmp_path, small_union, file):
    master, index = small_union
    with closing(sqlite3.connect(master if file == "master" else index)) as db:
        db.executescript("UPDATE annotation_term SET q='-2' WHERE slot=0" if file == "master"
                         else "UPDATE annotation_pair SET result='retrieved' WHERE result='scope_conflict'")
    with pytest.raises(ValueError, match="published release"):
        with union.open_handoff_index(index):
            pass
    # Even regenerated file checksums cannot legitimize a stale index.
    _publish(tmp_path)
    with pytest.raises(ValueError, match="metadata mismatch|differs from master"):
        with union.open_handoff_index(index):
            pass


def test_locally_republished_r36_cannot_bypass_registration(tmp_path, small_union):
    _, index = small_union
    manifest = tmp_path / "summary.json"
    record = json.loads(manifest.read_text())
    record["release"] = union._UNLABELLED
    manifest.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="Unregistered R36 master"):
        with union.open_handoff_index(index):
            pass


def test_plain_unverified_index_still_rejected(tmp_path):
    old = tmp_path / "ec.sqlite"
    with closing(sqlite3.connect(old)) as db:
        db.executescript("CREATE TABLE meta(key,value);")
    with pytest.raises(ValueError, match="verified AGD v2.7"):
        with union.open_handoff_index(old):
            pass
