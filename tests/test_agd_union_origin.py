"""Historical source registration is not transitive chemical equivalence."""
import json
import sqlite3

import pytest

from src.agd_union_origin import build_origins


@pytest.fixture
def db():
    con = sqlite3.connect(":memory:")
    con.executescript("""
        PRAGMA foreign_keys=ON;
        CREATE TABLE annotation_source(source,accession,decision,equation_id,packet,
                                       PRIMARY KEY(source,accession));
        CREATE TABLE reaction(id PRIMARY KEY,annotations);
        CREATE TABLE annotation_alias(old_id PRIMARY KEY,equation_id);
        CREATE TABLE reaction_accession(namespace,accession,reaction_id);
        CREATE TABLE source_reaction(source,source_id,reaction_id);
        CREATE TABLE modelseed_annotation_intake(source_id,reaction_id);
        INSERT INTO reaction VALUES
          ('old1','{"source_records":[{"database":"VMH","accession":"vmhreaction:R_rx"}],
                    "cross_references":{"sabiork.reaction":["900"],"bigg.reaction":["R_R_real"]}}'),
          ('old2','{}');
        INSERT INTO annotation_alias VALUES ('old1','rep');
        INSERT INTO annotation_source VALUES
          ('BiGG','R_real','exact','rep','{"prior_targets":["old1"]}'),
          ('VMH','rx','new_closed','new1','{}'),
          ('SABIO-RK','900','exact','new1','{}'),
          ('Rhea','100','exact','rep','{"direction_aliases":["100","101","102","103"]}'),
          ('ModelSEED','rxn7','unbalanced',NULL,'{"prior_targets":["old2"]}'),
          ('KEGG','R00001','new_closed','new2','{"refs":{"Rhea":["100"]}}'),
          ('MNX','MNXR7','exact','rep','{}'),
          ('MetaCyc','RD','exact','rep','{}');
        INSERT INTO reaction_accession VALUES
          ('biGG','R_real','old1'), ('rhea','100','old1'), ('rhea','102','old1'),
          ('seed','rxn7','old1'), ('mnx','MNXR7','old1'), ('metacyc','RD','old1');
        INSERT INTO source_reaction VALUES ('modelseed','rxn7','old2'), ('rhea','103','old1');
        INSERT INTO modelseed_annotation_intake VALUES ('rxn7','old2');
    """)
    try:
        yield con
    finally:
        con.close()


def test_original_links_are_named_and_unique_without_changing_the_match(db):
    before = list(db.execute("SELECT * FROM annotation_source"))
    stats = build_origins(db)
    assert list(db.execute("SELECT * FROM annotation_source")) == before
    assert not db.execute("PRAGMA foreign_key_check").fetchall()
    assert (stats["registered"], stats["links"], stats["prior_ids"]) == (7, 8, 2)
    assert stats["imported_multiple_sources"] == 1
    assert stats["sources"]["ModelSEED"]["multiple_prior_ids"] == 1
    assert stats["sources"]["Rhea"]["matched_same_prior"] == 1
    assert stats["sources"]["KEGG"]["new_without_prior"] == 1
    assert stats["sources"]["VMH"]["new_with_prior"] == 1
    basis, = db.execute("SELECT basis FROM annotation_origin WHERE source='BiGG'").fetchone()
    assert set(json.loads(basis)) == {"prior_targets", "cross_references", "reaction_accession"}


def test_foreign_or_ambiguous_targets_stop_before_publication(db):
    db.execute("UPDATE annotation_source SET packet=? WHERE source='BiGG'",
               (json.dumps({"prior_targets": ["absent"]}),))
    with pytest.raises(ValueError, match="prior target"):
        build_origins(db)
    db.execute("INSERT INTO annotation_source VALUES ('Rhea','101','exact','old1',?)",
               (json.dumps({"direction_aliases": ["101", "102"]}),))
    with pytest.raises(ValueError, match="Rhea alias"):
        build_origins(db)
