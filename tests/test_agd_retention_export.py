"""Open native catalogue: no spurious genes, rearranged columns or reopened records."""
from contextlib import closing
import json
import sqlite3

from cobra.io import load_json_model
import pytest

from src.agd_rescue_export import _solver
from src.agd_retention_export import export


@pytest.fixture
def master(tmp_path):
    path = tmp_path / "master.sqlite"
    with closing(sqlite3.connect(path)) as db:
        db.executescript("""
            CREATE TABLE retention(reaction_id, decision);
            CREATE TABLE pool_alias(alias_id PRIMARY KEY, representative_id);
            CREATE TABLE reaction(id, name, partition, role_count, lower_bound, upper_bound, annotations);
            CREATE TABLE reaction_term(reaction_id, slot, metabolite_id, role, coefficient);
            CREATE TABLE metabolite(id, name, formula, charge, annotations);
            INSERT INTO retention VALUES ('AGDr_1','open'),('AGDr_2','open'),('AGDr_3','hold'),('AGDr_4','open');
            INSERT INTO pool_alias VALUES ('AGDr_4','AGDr_1');
            INSERT INTO reaction VALUES
                ('AGDr_1','water','metabolic',1,0.0,31.0,'{"cross_references":{"ec-code":["a","b"]}}'),
                ('AGDr_4','alias','metabolic',1,0.0,31.0,'{"cross_references":{"ec-code":["b","c"]}}'),
                ('AGDr_2','water transfer','transport',2,-2.0,0.0,'{}'),
                ('AGDr_3','closed','metabolic',1,0.0,0.0,'{"annotation_only":true}');
            INSERT INTO reaction_term VALUES
                ('AGDr_1',0,'AGDm_1',0,'-1/2'),
                ('AGDr_1',1,'AGDm_2',0,'1/2'),
                ('AGDr_1',2,'AGDm_3',0,'1/2'),
                ('AGDr_2',0,'AGDm_1',1,'-1'),
                ('AGDr_2',1,'AGDm_1',0,'1');
            INSERT INTO reaction_term SELECT 'AGDr_4',2-slot,metabolite_id,role,coefficient
                FROM reaction_term WHERE reaction_id='AGDr_1';
        """)
        for mid, formula, q, graph in [(1, "H2O", 0, "O"), (2, "H", 1, "[H+]"), (3, "HO", -1, "[OH-]")]:
            ref = dict(representative_legacy_id="src",
                       source_members=dict(src=dict(cross_references=dict(smiles=[graph]))))
            db.execute("INSERT INTO metabolite VALUES(?,?,?,?,?)",
                       (f"AGDm_{mid}", None, formula, q, json.dumps(ref)))
        db.commit()
    return path


def test_retention_roundtrip(master, tmp_path):
    out = tmp_path / "pool"
    result = export(master, out)
    assert result["metabolic"]["reaction"] == result["transport"]["reaction"] == 1
    assert result["metabolic"]["open_records"] == 2 and result["metabolic"]["aliases"] == 1
    assert result["transport"]["open_records"] == 1 and result["transport"]["aliases"] == 0
    with _solver():
        metabolic = load_json_model(str(out / "metabolic_reactions.cobra.json"))
        transfer = load_json_model(str(out / "transport_reactions.cobra.json"))
    assert not metabolic.genes and not transfer.genes
    a, b = metabolic.reactions[0], transfer.reactions[0]
    assert a.bounds == (0, 31) and a.annotation["ec-code"] == ["a", "b"]
    assert a.annotation["alphagem.same_column"] == ["AGDr_4"]
    assert json.loads(a.annotation["alphagem.same_column_ec"]) == {"AGDr_4": ["b", "c"]}
    assert b.bounds == (-2, 0) and b.get_coefficient("AGDm_1_role1") == -1
    assert b.get_coefficient("AGDm_1_role0") == 1
    assert a.get_coefficient("AGDm_1_role0") == -0.5
    with pytest.raises(FileExistsError):
        export(master, out)


@pytest.mark.parametrize("mutation", [
    "UPDATE reaction SET lower_bound=0 WHERE id='AGDr_2'",
    """UPDATE reaction SET annotations='{"annotation_only":true}' WHERE id='AGDr_1'""",
    """UPDATE reaction SET annotations='{"generic_derived":true}' WHERE id='AGDr_1'""",
    "UPDATE reaction_term SET role=0 WHERE reaction_id='AGDr_2'",
    "UPDATE reaction_term SET coefficient='1' WHERE metabolite_id='AGDm_3'",
    "UPDATE metabolite SET charge=0 WHERE id='AGDm_3'",
    "UPDATE metabolite SET formula='R' WHERE id='AGDm_1'",
    "INSERT INTO retention VALUES ('AGDr_5','open')",
    "INSERT INTO retention VALUES ('AGDr_1','open')",
    "UPDATE reaction SET upper_bound=30 WHERE id='AGDr_4'",
    "UPDATE reaction_term SET coefficient='-1' WHERE reaction_id='AGDr_4' AND slot=2",
    "UPDATE retention SET decision='hold' WHERE reaction_id='AGDr_4'",
    "DELETE FROM pool_alias",
    "INSERT INTO pool_alias VALUES ('AGDr_1','AGDr_4')",
    """INSERT INTO metabolite SELECT 'AGDm_4',name,formula,charge,annotations FROM metabolite WHERE id='AGDm_1';
       INSERT INTO reaction_term VALUES('AGDr_1',3,'AGDm_4',0,'1/2'),('AGDr_4',3,'AGDm_4',0,'1/2');
       UPDATE reaction_term SET coefficient='-1' WHERE metabolite_id='AGDm_1' AND reaction_id!='AGDr_2'""",
])
def test_open_gate_or_readback_failure_is_atomic(master, tmp_path, mutation):
    with closing(sqlite3.connect(master)) as db:
        db.executescript(mutation)
    out = tmp_path / "pool"
    with pytest.raises(ValueError):
        export(master, out)
    assert not out.exists()
