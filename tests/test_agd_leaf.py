import csv
import sqlite3
from types import SimpleNamespace

import pytest

from scripts.ezs_leaf_evaluate import evaluate
from src.agd_leaf import LeafPolicy


@pytest.fixture
def policy():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        ATTACH DATABASE ':memory:' AS agd;
        CREATE TABLE agd.replay_equation(id);
        INSERT INTO agd.replay_equation VALUES ('root'),('middle'),('terminal'),('sibling'),
            ('fatty'),('variable'),('family'),('source'),('withdrawn');
        CREATE TABLE agd.annotation_alias(old_id,equation_id);
        INSERT INTO agd.annotation_alias VALUES ('old','root'),('dup','terminal');
        CREATE TABLE agd.replay_active_instance(parent,child);
        INSERT INTO agd.replay_active_instance VALUES ('old','middle'),('terminal','dup');
        CREATE TABLE agd.fatty_instance(parent_id,equation_id);
        INSERT INTO agd.fatty_instance VALUES ('fatty','sibling');
        CREATE TABLE agd.generic_instance(parent_id,child_id);
        INSERT INTO agd.generic_instance VALUES ('middle','dup'),('withdrawn','terminal');
        CREATE TABLE agd.generic_retraction(parent_id,child_id);
        INSERT INTO agd.generic_retraction VALUES ('withdrawn','terminal');
        CREATE TABLE agd.reaction(id,annotations);
        INSERT INTO agd.reaction VALUES ('variable','{"generic_parent":true}'),
            ('terminal','{"generic_derived":true}');
    """)
    source = dict(parents=["12"], generic=["34"], master_sha256="test",
                  verified={"source": ["12"], "family": ["34"]})
    result = LeafPolicy(db, source)
    db.close()
    return result


def test_global_hierarchy_and_explicit_generics(policy):
    assert policy.reason("old") == policy.reason("root") == "agd_parent"
    assert policy.reason("middle") == policy.reason("fatty") == "agd_parent"
    assert policy.reason("variable") == "agd_generic"
    assert policy.reason("source") == "rhea_parent"
    assert policy.reason("family") == policy.reason("", "34") == "rhea_generic"
    assert policy.reason("") == "unmapped"
    assert not any(policy.reason(k) for k in ("sibling", "terminal", "dup", "withdrawn"))
    with pytest.raises(ValueError, match="Unknown"):
        policy.reason("outside")


def test_coverage_neither_inherits_parent_nor_credits_unmapped(tmp_path, policy):
    args = SimpleNamespace(gaps=None)
    for name, rows in {
        "candidates": ["a,g,old,,", "a,g,terminal,,", "a,h,middle,,"],
        "references": ["a,g,root,,1", "a,g,sibling,,2", "a,h,,34,3", "a,h,,,4"],
        "legacy": ["a,g,dup,,", "a,h,middle,,"],
    }.items():
        file = tmp_path / (name + ".csv")
        file.write_text("archive,gene,reaction,master,experimental_pmids\n" + "\n".join(rows))
        setattr(args, name, file)
    out = tmp_path / "out"
    out.mkdir()
    summary = evaluate(args, out, policy)
    assert summary["legacy"] == {"found": 1, "total": 1}
    assert summary["cited"] == summary["references"] == {"found": 0, "total": 1}
    assert summary["candidates"] == 1
    with (out / "excluded.csv").open() as f:
        assert len(list(csv.DictReader(f))) == 6
