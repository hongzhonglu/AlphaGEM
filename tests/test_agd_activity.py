import csv
from hashlib import sha256
import sqlite3

import pytest

from src.agd_activity_build import clauses, lookup_key, _SCHEMA
from src.agd_activity import _select, verified_ec_aliases
from src.ec_handoff import _map


def test_evidence_is_local_and_direction_does_not_supply_activity():
    text = ("CATALYTIC ACTIVITY: Reaction=one; Xref=Rhea:RHEA:31; EC=1.1.1.1; "
            "PhysiologicalDirection=left-to-right; Evidence={ECO:0000269|PubMed:42}; "
            "CATALYTIC ACTIVITY: Reaction=two; Xref=Rhea:RHEA:43; Evidence={ECO:0000250|UniProtKB:P}; "
            "CATALYTIC ACTIVITY: Reaction=three; Xref=Rhea:RHEA:55; Evidence={ECO:0000269|PubMed:82};")
    assert list(clauses(text)) == [("55", [], {"82"})]
    assert lookup_key({"1.1.1.1", "2.2.2.2"}, [])[0] == ""
    assert lookup_key({"1.1.1.1", "3.1.1.-"}, [])[0] == ""
    assert lookup_key({"1.1.1.1", "1.1.1.-"}, [])[0] == "1.1.1.1"
    assert lookup_key({"1.1.1.1", "1.1.1.n2"}, [])[0] == ""
    assert lookup_key({"1.1.1.1", "2.2.2.2"}, ["2.2.2.2"])[0] == "2.2.2.2"
    assert lookup_key({"1.1.1.1"}, ["2.2.2.2"])[0] == ""


def test_same_ec_does_not_share_activities_or_skip_prescore(tmp_path):
    db = sqlite3.connect(":memory:")
    db.executescript(_SCHEMA)
    db.execute("INSERT INTO activity VALUES(?,?,?,?,?,?,?,?,?)",
               ("A", sha256(b"MG").hexdigest(), "11", "r", "34", "1.1.1.1", "1.1.1.1",
                "single_protein_ec", "retrieved"))
    path = tmp_path / "hits.tsv"
    path.write_text("gene_id\tec\treference_id\tscore\tidentical\tsame_accession\tsame_model_input\n"
                    "g\t1.1.1.1\tA\t1\t1\t0\t1\n"
                    "h\t1.1.1.1\tB\t.98\t0\t0\t0\n"
                    "h\t1.1.1.1\tA\t.96\t0\t0\t0\n"
                    "i\t1.1.1.1\tA\t.96\t0\t0\t0\n"
                    "j\t1.1.1.1\tA\t.97\t0\t0\t0\n")
    seq = dict(g="MG", h="MA", i="MC", j="MD")
    calls = [dict(gene_id=g, ec="1.1.1.1", score=.3 if g=="i" else .4) for g in seq]
    rows = list(_select(db, calls, seq, path, False))
    assert [(r[0], r[3]) for r in rows] == [("g", "sequence_match"), ("j", "reference_transfer")]
    assert list(_select(db, calls, seq, path, True)) == rows[1:]
    with pytest.raises(ValueError, match="identities"):
        list(_select(db, calls, dict(seq, g="MC"), path, False))


def test_scope_is_per_gene_in_mapping_cache(tmp_path):
    db = sqlite3.connect(":memory:")
    db.executescript("""
        ATTACH DATABASE ':memory:' AS agd;
        CREATE TABLE agd.acid_active_term(equation_id,slot,mid,role,q);
        CREATE TABLE agd.acid_active_compound(id,smiles);
        INSERT INTO agd.acid_active_term VALUES ('r',0,'a',0,'-1'),('r',1,'b',0,'1');
        INSERT INTO agd.acid_active_compound VALUES ('a','C'),('b','CO');
        CREATE TABLE ec_specific(ec, reaction_id, basis);
        CREATE TABLE ec_gap(ec, reason);
    """)
    ec = "1.1.1.1"
    passed = [dict(gene_id=g, ec=ec, score=.4, sources=["clean","deepec"]) for g in "gh"]
    rows, terms, missing = _map(db, passed, dict(g="MA", h="MG"), tmp_path,
                                additions={("g", ec): [("r", "sequence_match", "retrieved")]})
    assert rows == [dict(gene_id="g", reaction_id="r", ecs=[ec])]
    assert terms["r"][0]["coefficient"] == "-1"
    assert missing == {"no_specific_equation": 1}
    with (tmp_path / "ec_reaction_mapping.tsv").open() as f:
        assert list(csv.DictReader(f, delimiter="\t"))[-1]["reaction_id"] == ""


def test_activity_aliases_join_before_choosing_the_best_hit(tmp_path):
    db = sqlite3.connect(":memory:")
    db.executescript(_SCHEMA)
    db.executescript("""
        CREATE TABLE ec_alias(ec,canonical_ec,reason);
        INSERT INTO ec_alias VALUES ('1.1.1.1','1.1.1.1','current'),
                                    ('1.1.1.9','1.1.1.1','transferred'),
                                    ('1.1.1.8',NULL,'split');
    """)
    db.execute("INSERT INTO activity VALUES(?,?,?,?,?,?,?,?,?)",
               ("A", sha256(b"MG").hexdigest(), "11", "r", "34", "1.1.1.9", "1.1.1.1",
                "activity_ec", "retrieved"))
    path = tmp_path / "hits.tsv"
    path.write_text("gene_id\tec\treference_id\tscore\tidentical\tsame_accession\tsame_model_input\n"
                    "g\t1.1.1.1\tB\t.92\t0\t0\t0\n"
                    "g\t1.1.1.9\tA\t.96\t0\t0\t0\n"
                    "g\t1.1.1.8\tC\t.99\t0\t0\t0\n")
    args = (db, [dict(gene_id="g", ec="1.1.1.1", score=.4)], {"g": "MA"}, path, False)
    aliases = verified_ec_aliases(db)
    result = list(_select(*args, aliases=aliases))
    assert [(r[1], r[4]) for r in result] == [("1.1.1.1", "A")]
    path.write_text(path.read_text() + "g\t1.1.1.1\tA\t.96\t0\t0\t0\n")
    assert list(_select(*args, aliases=aliases)) == result
    path.write_text(path.read_text().replace("A\t.96", "A\t.97", 1))
    with pytest.raises(ValueError, match="Conflicting PLMSearch"):
        list(_select(*args, aliases=aliases))
