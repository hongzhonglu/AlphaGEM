"""Regression tests for annotation-only R6 COBRA export."""
from contextlib import closing
import csv
import json
import sqlite3

from cobra.io import load_json_model
import pytest

from src.agd_rescue_export import _solver
from src.agd_union_export import export


@pytest.fixture
def master(tmp_path):
    path = tmp_path / "source.sqlite"
    with closing(sqlite3.connect(path)) as db:
        db.executescript("""
            CREATE TABLE annotation_equation(id,name,partition,kind,terms);
            CREATE TABLE annotation_compound(id,name,formula,charge,smiles);
            CREATE TABLE annotation_ec(equation_id,ec);
            CREATE VIEW annotation_lookup AS SELECT DISTINCT equation_id,ec,
                0 AS scope_conflict,0 AS unverified_only FROM annotation_ec;
            INSERT INTO annotation_compound VALUES
                ('AGDm_1','water','H2O',0,'O'),
                ('FAm_aaa','proton','H',1,'[H+]'),
                ('U6m_bbb','hydroxide','HO',-1,'');
            INSERT INTO annotation_equation VALUES
                ('AGDr_1','open','metabolic','open','[]'),
                ('FAr_aa1','dissociation','metabolic','closed',
                 '[["AGDm_1",0,"-1/3"],["FAm_aaa",0,"1/3"],["U6m_bbb",0,"1/3"]]'),
                ('U6r_aa2','transfer','transport','structural_only',
                 '[["AGDm_1",0,"-1"],["AGDm_1",1,"1/2"],["AGDm_1",2,"1/2"]]');
            INSERT INTO annotation_ec VALUES
                ('FAr_aa1','1.1.1.2'), ('FAr_aa1','1.1.1.1'), ('FAr_aa1','1.1.1.2');
        """)
    return path


def test_annotation_roundtrip_preserves_fractional_columns_without_enzyme_claim(master, tmp_path):
    out = tmp_path / "union"
    result = export(master, out)
    assert result["metabolic"]["reaction"] == result["transport"]["reaction"] == 1
    with _solver():
        metabolic = load_json_model(str(out / "metabolic_reactions.cobra.json"))
        transport = load_json_model(str(out / "transport_reactions.cobra.json"))
    a, b = metabolic.reactions[0], transport.reactions[0]
    assert a.bounds == b.bounds == (0, 0) and not metabolic.genes and not transport.genes
    assert a.id == "FAr_aa1_role0" and a.annotation["alphagem.coefficient_scale"] == "3"
    assert a.annotation["alphagem.lookup_ec"] == ["1.1.1.1", "1.1.1.2"]
    assert "ec-code" not in a.annotation and "ec-code" not in b.annotation
    assert a.get_coefficient("AGDm_1_role0") == -1
    assert "smiles" not in metabolic.metabolites.get_by_id("U6m_bbb_role0").annotation
    assert b.compartments == {"role0", "role1", "role2"}
    assert b.get_coefficient("AGDm_1_role2") == 0.5
    with (out / "metabolic_reactions.txt").open(encoding="utf-8") as stream:
        text = next(csv.DictReader(stream, delimiter="\t"))
    assert json.loads(text["原向计量（相对区室）"])["AGDm_1_role0"] == "-1/3"
    with pytest.raises(FileExistsError):
        export(master, out)


@pytest.mark.parametrize("fault", [
    "UPDATE annotation_compound SET formula='R' WHERE id='AGDm_1'",
    "UPDATE annotation_compound SET charge=0 WHERE id='U6m_bbb'",
    "DELETE FROM annotation_compound WHERE id='FAm_aaa'",
    "UPDATE annotation_equation SET partition='metabolic' WHERE id='U6r_aa2'",
    "UPDATE annotation_equation SET partition='unknown' WHERE id='U6r_aa2'",
    """UPDATE annotation_equation SET terms=replace(terms, '2,"1/2"', '1,"1/2"') WHERE id='U6r_aa2'""",
    "UPDATE annotation_equation SET kind=NULL WHERE id='U6r_aa2'",
])
def test_never_publish_an_incomplete_partition_pair(master, tmp_path, fault):
    with closing(sqlite3.connect(master)) as db:
        db.executescript(fault)
    out = tmp_path / "union"
    with pytest.raises(ValueError):
        export(master, out)
    assert not out.exists()
