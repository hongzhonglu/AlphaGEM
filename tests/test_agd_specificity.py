"""Regression checks at the chemistry, feature and target identity boundaries."""

from contextlib import closing
import json
from pathlib import Path
import sqlite3

import pytest

from src import agd_specificity as check
from src import ezspecificity_runtime as runtime
from src.agd_ez_index import _compound, canonical_smiles


def test_structures_are_not_folded_by_formula_or_names():
    assert canonical_smiles("C[C@H](O)C(=O)O") != canonical_smiles("C[C@@H](O)C(=O)O")
    assert canonical_smiles("OCC") == canonical_smiles("CCO")
    for value in ("N.CC", "C*", "O ethanol", ""):
        assert canonical_smiles(value) is None
    # "S" has implicit hydrogens in SMILES, unlike elemental sulfur.
    info = json.dumps({"representative_legacy_id": "original",
                       "source_members": {"original": {"cross_references": {"smiles": "S"}}},
                       "cross_references": {"smiles": ["[S]"]}})
    _, _, raw, graph, status, *_ = _compound("sulfur", "S", 0, info)
    assert (raw, graph, status) == ("S", None, "formula_mismatch")


def test_a_valid_feature_cannot_be_relabeled_as_a_different_target(monkeypatch, tmp_path):
    feature = dict(enzyme=9, reaction=6, structure_index=7, label=0,
                   pair_id="real:7", pair_key="real")
    monkeypatch.setattr(runtime, "_features", lambda *a, **k: [("A", "O", "", feature)])
    with pytest.raises(ValueError, match="Not a registered"):
        runtime._validate_rows([dict(feature, pair_id="other:7", pair_key="other")], tmp_path)


def test_target_overlap_is_sequence_specific_and_does_not_require_scoring_protons(monkeypatch):
    monkeypatch.setattr(check, "_work_inputs", lambda *_: (
        {}, {"a": "ACD", "b": "ACE"}, {("a", "1.2.3.4"): {"clean"}, ("b", "1.2.3.4"): {"clean"}}))
    monkeypatch.setattr(check, "_features", lambda *a, **k: [
        ("ACD", "CCO", "", {"pair_id": "one:1", "pair_key": "one"})])
    monkeypatch.setattr(check, "_ligand_check", lambda *a: "exact")
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript("""
            CREATE TABLE ec_link(ec, reaction_id);
            CREATE TABLE catalogue(reaction_id, status);
            CREATE TABLE term(reaction_id, slot, metabolite_id);
            CREATE TABLE compound(metabolite_id, smiles, status);
            INSERT INTO ec_link VALUES ('1.2.3.4', 'r'), ('1.2.3.4', 'x');
            INSERT INTO catalogue VALUES ('r','metabolic'), ('x','closed');
            INSERT INTO term VALUES ('r', 0, 'm'), ('r', 1, 'h'), ('r', 2, 'p');
            INSERT INTO compound VALUES ('m','CCO','ok'), ('h','[H+]','ok'), ('p','CC=O','ok');
        """)
        report = check.target_check(db, None, Path("archived"))
    first, other = report["rows"]
    assert report["counts"]["matched_pairs"] == 1
    assert first["reason"] == "pair_overlap"
    assert other["reason"] == "no_target_sequence_in_features"
    assert len(first["equations"]["r"]["terms"]) == 3
    assert first["equations"]["x"]["scope"] == "closed"
    assert "scores" not in report
