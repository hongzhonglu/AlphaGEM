import csv
import sqlite3

import pytest

from src.ec_handoff import _map, _targets


def test_lookup_includes_every_equation_and_deduplicates_shared_reactions(tmp_path):
    with sqlite3.connect(":memory:") as db:
        db.executescript("""
            create table ec_specific(ec, reaction_id, basis);
            create table ec_gap(ec, reason);
            create table term(reaction_id, slot, metabolite_id, role, coefficient);
            create table compound(metabolite_id, smiles);
            insert into ec_specific values
                ('1.1.1.1','r1','agd'), ('1.1.1.1','r2','agd'), ('2.1.1.1','r2','agd');
            insert into ec_gap values ('3.1.1.1','transport');
            insert into compound values ('a','C'), ('b','C');
            insert into term values ('r1',1,'a',0,'-1/2'), ('r1',2,'b',0,'1/2'),
                                    ('r2',1,'a',0,'2'), ('r2',2,'b',0,'-2');
        """)
        passed = [dict(gene_id="x", ec=ec, score=0.4, sources=["clean", "deepec"])
                  for ec in ("1.1.1.1", "2.1.1.1", "3.1.1.1", "4.1.1.1")]
        rows, equations, rejected = _map(db, passed, {"x": "AAC"}, tmp_path)
        assert [r["ecs"] for r in rows] == [["1.1.1.1"], ["1.1.1.1", "2.1.1.1"]]
        assert rejected == {"transport": 1, "no_specific_equation": 1}
        assert equations["r1"][0]["coefficient"] == "-1/2"
        assert set(equations) == {"r1", "r2"}
        with (tmp_path / "ec_reaction_mapping.tsv").open() as f:
            assert len(list(csv.DictReader(f, delimiter="\t"))) == 5


def test_archive_rejects_dropped_targets_without_a_matrix(tmp_path):
    work = tmp_path / "test"
    work.mkdir()
    (work / "test.fasta").write_text(">sp|x|x\nAAA\n>y\nGIC\n")
    (work / "test_homoleft.fasta").write_text(">x\nAAA\n")
    with pytest.raises(ValueError, match="matrix"):
        _targets(work)
    (work / "test_homoleft.fasta").write_text(">x\nAAA\n>y\nGGC\n")
    with pytest.raises(ValueError, match="mismatched"):
        _targets(work)
