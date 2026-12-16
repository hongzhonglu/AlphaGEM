"""Small independent ledgers for the post hoc MetaCyc cross-check."""

from contextlib import closing
import csv
import json
import sqlite3

import pytest

from scripts.audit_ec_metacyc import _export, _source, _TREE, _PATH, compare


def test_comparison_separates_alias_reuse_identity_and_ec_disagreement(tmp_path):
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE ec_gap(ec,canonical_ec,normalization,outcome);
            CREATE TABLE ec_alias(ec,canonical_ec,reason);
            CREATE TABLE reaction_accession(namespace,accession,reaction_id);
            CREATE TABLE reaction_ec_evidence(ec,reaction_id,evidence_source);
            CREATE TABLE ec_specific(ec,reaction_id);
            INSERT INTO ec_alias VALUES ('1.1.1.1',NULL,'split'),
                ('1.1.1.2','1.1.1.3','transferred');
            INSERT INTO ec_gap VALUES ('1.1.1.1',NULL,'split','split'),
                ('1.1.1.2','1.1.1.3','transferred','retrieved_by_normalization'),
                ('1.1.1.3','1.1.1.3','current','verified_equation'),
                ('1.1.1.4','1.1.1.4','current','no_verified_equation'),
                ('1.1.1.5','1.1.1.5','current','no_verified_equation');
            INSERT INTO reaction_accession VALUES ('metacyc','M1','A'),('metacyc','M2','B'),
                ('other','M3','C');
            INSERT INTO reaction_ec_evidence VALUES ('1.1.1.2','A','other'),
                ('1.1.1.4','A','other'), ('1.1.1.3','C','metacyc:M1'),
                ('1.1.1.4','B','other'), ('1.1.1.4','D','metacyc:M3');
            INSERT INTO ec_specific VALUES ('1.1.1.3','A'),('1.1.1.6','B');
        """)
        gaps, matches = compare(db, db, {"M1": {"1.1.1.1", "1.1.1.2", "1.1.1.3"},
                                        "M2": {"1.1.1.2"}, "M3": {"1.1.1.4", "1.1.1.-"}})
    assert len(gaps) == 5 and len(matches) == 5
    assert [r["normalized_ids"] for r in gaps] == [0, 2, 2, 1, 0]
    assert [r["exact_raw_ids"] for r in gaps] == [1, 2, 1, 1, 0]
    assert [r["comparison"] for r in gaps] == [
        "unusable_ec", "direct_xref", "direct_xref", "citation_only", "no_source_match"]
    assert gaps[1]["master_agrees"] == gaps[1]["master_other_ec_only"] == 1
    assert gaps[1]["index_agrees"] == gaps[1]["index_other_ec_only"] == 1
    assert gaps[1]["disjoint_target_sets"] == 1
    assert not any(row["added"] for row in gaps)
    _export(tmp_path / "gaps.tsv", gaps)
    with (tmp_path / "gaps.tsv").open() as fh:
        assert all(all(row.values()) or not row["canonical_ec"] for row in csv.DictReader(fh, delimiter="\t"))


def test_modified_publisher_copy_is_rejected(tmp_path):
    tree = tmp_path / "modelseed-2026/raw/github-tree.json"
    tree.parent.mkdir(parents=True)
    tree.write_text(json.dumps({"sha": _TREE, "tree": [{"path": _PATH, "size": 1, "sha": "changed"}]}))
    copy = tmp_path / "full/modelseed-metacyc-independent-review/MetaCyc_reactions.tsv"
    copy.parent.mkdir(parents=True)
    copy.write_bytes(b"x")
    with pytest.raises(ValueError, match="snapshot"):
        _source(tmp_path)
