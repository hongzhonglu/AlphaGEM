"""Within-EC ranks are external evidence only; do not force single winners."""
from types import SimpleNamespace

import pytest

from src import ezs650_stage
from src.ec_refresh import _input_digest
from src.reaction_ranking import _FIELDS, external_references, rank_group, rank_scope

EC = "1.1.1.1"
OTHER = "1.1.1.2"
OLD = "1.1.1.9"


def test_nearest_eligible_hit_and_frequency_fallback_do_not_force_top_one():
    refs = {"rare": ["a", "b", "a"], "common1": ["c"], "common2": ["c"]}
    ranks = rank_group({"a", "b", "c", "d"}, refs, {"rare": 0.97, "common1": 0.95})
    assert ranks["a"] == ranks["b"] == (1, 2, "nearest_plm", 0.97, 1, ("rare",))
    assert ranks["c"][:3] == (3, 2, "nearest_plm")
    assert ranks["d"][:3] == (None, 2, "no_reference")
    # Exactly 0.9 is not a hit. Multiple assertions for the same sequence do not vote twice.
    prior = rank_group({"a", "c"}, refs, {"rare": 0.9})
    assert prior["c"] == (1, 1, "frequency_only", 0.0, 2, ())
    assert prior["a"][0] == 2
    assert rank_group({"d"}, refs, {})["d"][:3] == (None, 0, "no_reference")


def catalogue():
    def evidence(seq, ec=EC, rid="r1", basis="activity_ec"):
        return dict(sequence_sha256=seq, ec=ec, reaction_id=rid, basis=basis, pmids="12;34")
    by_id = {"a": [evidence("sa"), evidence("sa", OTHER, "r2")],
             "b": [evidence("sb", rid="r3")],
             "c": [evidence("sc", basis="single_protein_ec")],
             "d": [evidence("sd", rid="r4")]}
    return SimpleNamespace(
        ec_alias={OLD: EC, EC: EC, OTHER: OTHER}, by_id=by_id,
        by_sequence={"s" + k: rows for k, rows in by_id.items()},
        accessions={"s" + k: {k, k + "_alias"} for k in by_id},
        prefix={"s" + k: "prefix_" + k for k in by_id},
        pairs={(EC, "r1"): (False, "open", "retrieved"),
               (OTHER, "r2"): (False, "open", "retrieved"),
               (EC, "r3"): (True, "open", "retrieved"),
               (EC, "r4"): (False, "closed", "retrieved")})


def test_only_external_sequence_with_explicit_verified_ec_survives():
    cat = catalogue()
    assert external_references(cat, set(), set()) == {EC: {"sa": {"r1"}}, OTHER: {"sa": {"r2"}}}
    assert not external_references(cat, {"a_alias"}, set())
    assert not external_references(cat, set(), {"prefix_a"})
    assert not external_references(cat, set(), set(), {"34"})


def test_ec_transfer_applies_only_to_canonical_path():
    cat = catalogue()
    fields = ("gene_id", "ec", "reaction_id", "inherited", "egg", "diamond", "reason")
    scope = [("g", EC, "r1", False, False, 0, "transfer_only"),
             ("g", OTHER, "r2", False, True, 0, "transfer_only")]
    hit = dict(gene_id="g", ec=OLD, reference_id="a", release="2026_04", score="0.95")
    def rank(hits):
        return {r[1]: dict(zip(_FIELDS, r, strict=True))
                for r in rank_scope(cat, {"g": "MG"}, hits, scope, fields)}
    rows = rank([hit, dict(hit, ec=EC)])
    assert rows[EC]["basis"] == "nearest_plm" and rows[EC]["n_reference_sequences"] == 1
    assert rows[OTHER]["basis"] == "frequency_only" and rows[OTHER]["best_plm"] == 0
    assert all(r["annotation_reason"] == "transfer_only" for r in rows.values())
    with pytest.raises(ValueError, match="Conflicting"):
        rank([hit, dict(hit, score="0.99")])
    with pytest.raises(ValueError, match="release or similarity"):
        rank([dict(hit, score="nan")])


def test_preloaded_references_can_narrow_but_never_bypass_eligibility():
    cat = catalogue()
    fields = ("gene_id", "ec", "reaction_id", "inherited", "egg", "diamond", "reason")
    scope = [("g", EC, "r1", False, False, 0, "no_target_activity")]
    refs = {EC: {"sa": {"r1"}}}

    def rank(targets, cache):
        return list(rank_scope(cat, targets, [], scope, fields, references=cache))

    assert rank({"g": "MG"}, refs)[0][3] == 1
    assert rank({"g": "MG"}, {})[0][3] is None
    with pytest.raises(ValueError, match="Ineligible cached"):
        rank({"g": "MG", "a_alias": "MW"}, refs)
    with pytest.raises(ValueError, match="Ineligible cached"):
        rank({"g": "MG"}, {EC: {"sa": {"r2"}}})
    cat.prefix["sa"] = _input_digest("M" * 1022 + "A")
    with pytest.raises(ValueError, match="Ineligible cached"):
        rank({"g": "M" * 1022 + "B"}, refs)


def test_rank_is_only_available_in_standalone_audit(tmp_path, capsys):
    out = tmp_path / "out"
    with pytest.raises(SystemExit) as exc:
        ezs650_stage.main(["--annotation-backend", "agd", "--ez-stage", "--ez-model",
                           "nc650-research", "--fasta", "in.faa", "--output-dir", str(out),
                           "--rank-activities"])
    assert exc.value.code == 2 and not out.exists()
    assert "python -m src.reaction_decisions" in capsys.readouterr().err
