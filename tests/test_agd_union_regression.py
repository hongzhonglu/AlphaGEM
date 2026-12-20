"""Independent controls for old-ID projection, scope, threshold and deduplication."""
from contextlib import closing
import sqlite3

import pytest

from src.agd_union_regression import _archive, _case, _index, _pilot_summary


def _fixture():
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE pool_matrix(id, partition, strict_structure);
            CREATE TABLE retention_pool(id, indexed_ec);
            CREATE TABLE pool_alias(alias_id, representative_id);
            CREATE TABLE annotation_alias(old_id, equation_id);
            CREATE TABLE annotation_equation(id, partition, ez_ready);
            CREATE TABLE annotation_ec(ec, equation_id);
            CREATE VIEW annotation_lookup AS
                SELECT DISTINCT ec,equation_id,partition,ez_ready,0 AS scope_conflict,0 AS unverified_only
                FROM annotation_ec JOIN annotation_equation ON id=equation_id;
            INSERT INTO pool_matrix VALUES ('a','metabolic',1), ('b','metabolic',0), ('t','transport',1);
            INSERT INTO retention_pool VALUES ('a','x;y'), ('alias','x'), ('b','y'), ('t','');
            INSERT INTO pool_alias VALUES ('alias','a');
            INSERT INTO annotation_alias VALUES ('a','A'), ('alias','A'), ('b','B'), ('t','T');
            INSERT INTO annotation_equation VALUES ('A','metabolic',1), ('B','metabolic',1),
                ('C','metabolic',0), ('D','metabolic',1), ('T','transport',0);
            INSERT INTO annotation_ec VALUES ('x','A'),('x','A'),('x','T'),('y','A'),('y','C'),
                ('z','C'),('n','D');
        """)
        frozen = {"x": {"a", "alias"}, "y": {"a", "b"}}
        yield db, frozen


def test_projection_checks_identity_and_separates_unready_hits():
    for db, frozen in _fixture():
        indexes, bridge, links, stats = _index(db, db, frozen)
        assert len(links) == 4 and stats["alias_pairs"] == 1
        assert stats["lost_ec"] == 1  # y→C does not cover the equally numerous y→B
        assert indexes["r6"]["x"] == {"A"}  # exclude transport and duplicate evidence
        pairs = [("g", "x"), ("g", "y"), ("g", "z"), ("g2", "n")]
        row = {"archive": "a", "mapped_gene_ec": "2", "mapped_genes": "1", "passed_genes": "2"}
        counts, detail = _archive(row, pairs, indexes, bridge)
        assert counts["r5_gene_equations"] == 2 and counts["r5_gene_ec_equations"] == 3
        assert counts["r6_gene_equations"] == 3 and counts["r6_ez_gene_equations"] == 2
        assert counts["r6_gene_ec"] == 4 and counts["r6_ez_gene_ec"] == 3
        assert counts["lost_gene_equations"] == 1 and counts["strict_lost_ez_gene_equations"] == 0
        unresolved, = [entry for entry in detail if entry["ec"] == "z"]
        assert unresolved["r6"] == 1 and unresolved["r6_ez"] == 0
        empty_row = dict(row, mapped_gene_ec="0", mapped_genes="0", passed_genes="0")
        empty_counts, empty_detail = _archive(empty_row, [], indexes, bridge)
        assert empty_counts.keys() == counts.keys() and empty_counts["r6_gene_ec"] == 0 and not empty_detail
        db.execute("UPDATE annotation_alias SET equation_id='B' WHERE old_id='alias'")
        with pytest.raises(ValueError, match="inconsistent"):
            _index(db, db, frozen)


def test_pilot_gates_each_mode_on_target_ec_not_other_calls():
    for db, frozen in _fixture():
        indexes, bridge, _, _ = _index(db, db, frozen)
        row = dict(case="001", archive="b", gene_id="G", parent="P", target_ec="x",
                   all_passed="True", all_score="0.4", all_passed_ec="x;y", all_equations="2",
                   exclude_passed="False", exclude_score="0.3", exclude_passed_ec="y", exclude_equations="0")
        result = _case(row, frozen, indexes, bridge)
        assert result["all_r5"] == result["all_r6_ez"] == 1
        assert result["exclude_r6"] == result["exclude_r5"] == 0
        assert _pilot_summary([result], "exclude")["r6_cases"] == 0
        with pytest.raises(ValueError, match="pilot"):
            _case(dict(row, all_passed_ec="y"), frozen, indexes, bridge)
