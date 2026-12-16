"""Exercise the direct evidence boundary without relying on a species or an external GPU."""

import json
import math

import pandas as pd
import pytest

from src import agd_ez_stage as stage
from src import ezspecificity_batch as runtime
from src.ezspecificity_runtime import _CHECKPOINTS, _CONFIGS


def _option(rid, *graphs):
    return dict(reaction_id=rid, reason="ok", substrates=[{"smiles": graph} for graph in graphs])


class _Catalogue:
    def resolve(self, namespace, identifier):
        if namespace == "ec":
            return dict(reason="ok", candidates=[_option("r1", "CC"), _option("r2", "CO")])
        return dict(reason="ok", candidates=[_option("r1", "CC")])


def _request(root):
    work = root / "example"
    work.mkdir()
    (work / "example.fasta").write_text(">sp|a|a\nMNA\n>sp|b|b\nMNA\n")
    (work / "example_homoleft_maxsep.csv").write_text("a,EC:1.1.1.1/0.93\nb,EC:1.1.1.1/0.91\n")
    (work / "example_deepec_result").mkdir()
    (work / "example_deepec_result/DeepECv2_result.txt").write_text("sequence_ID\tEC\na\t1.1.1.1\n")
    pd.DataFrame([["a", "1.1.1.1", "R00001"]], columns=["gene", "EC", "Rec"]).to_excel(
        work / "eggec2example.xlsx", index=False)
    pd.DataFrame([["a", "12;13"]], columns=["Query", "Rhea_id"]).to_excel(
        work / "example_rheaid_plmsearch.xlsx", index=False)
    return stage.prepare(work, _Catalogue(), {})


def _read(path):
    return json.loads(path.read_text())


def _scores(request):
    return dict(fold=0, checkpoint_sha256=_CHECKPOINTS[0], config_sha256=_CONFIGS[0],
                features_sha256="a"*64, request_sha256=request["request_sha256"],
                scores=[dict(pair_id=p["pair_id"], logit=math.log(4), probability=0.8)
                        for p in request["pairs"]])


def test_four_sources_share_one_batch_without_collapsing_genes_or_multiple_hits(tmp_path, monkeypatch):
    request = _request(tmp_path)
    assert {g["identifier"] for g in request["groups"]} == {"1.1.1.1", "12", "13", "R00001"}
    calls = []

    def score(root, features, pairs, **kwargs):
        calls.append(len(pairs))
        return _scores(request)

    monkeypatch.setattr(runtime, "score_pairs", score)
    first, second = tmp_path / "first", tmp_path / "second"
    args = dict(ez_root=tmp_path, features=tmp_path)
    report = stage.run_stage(request, first, **args)
    assert report["status"] == "scored" and report["supported_gene_reactions"] == 2
    rows = _read(first / "evidence.json")
    assert [(r["gene_id"], r["reaction_id"], r["score"]) for r in rows] == [
        ("a", "r1", 0.8), ("a", "r2", 0.7), ("b", "r1", 0.2), ("b", "r2", 0.2)]
    assert _read(first / "report.json")["counts"]["pair_occurrences"] == 11
    replay = stage.run_stage(request, second, threshold=0.81, reuse=first, **args)
    assert replay["supported_gene_reactions"] == 0 and replay["scored_pairs"] == 2
    assert calls == [2]
    (first / "scores.json").write_text("{}")
    bad = stage.run_stage(request, tmp_path / "bad", reuse=first, **args)
    assert bad["status"] == "blocked" and not (tmp_path / "bad/evidence.json").exists()


def test_default_threshold_replays_old_scores_and_includes_exact_cutoff(tmp_path, monkeypatch):
    request = _request(tmp_path)
    batch = _scores(request)
    for row, probability in zip(batch["scores"], (0.44, math.nextafter(0.44, 0.0))):
        row.update(probability=probability, logit=math.log(probability / (1 - probability)))
    monkeypatch.setattr(runtime, "score_pairs", lambda *args, **kwargs: batch)
    old, new = tmp_path / "old", tmp_path / "new"
    args = dict(ez_root=tmp_path, features=tmp_path)
    baseline = stage.run_stage(request, old, threshold=0.8, **args)
    assert baseline["threshold"] == 0.8 and baseline["supported_gene_reactions"] == 0

    monkeypatch.setattr(runtime, "score_pairs", lambda *args, **kwargs: pytest.fail("rescored"))
    replay = stage.run_stage(request, new, reuse=old, **args)
    assert replay["reused"] and replay["scores_sha256"] == baseline["scores_sha256"]
    assert replay["threshold"] == 0.44 and replay["supported_gene_reactions"] == 1
    assert {(row["specificity_score"], row["reason"]) for row in _read(new / "decisions.json")} == {
        (0.44, "specificity_passed"),
        (math.nextafter(0.44, 0.0), "below_specificity_threshold"),
    }


def test_missing_target_features_stop_before_decisions(tmp_path):
    out = tmp_path / "new"
    report = stage.run_stage(_request(tmp_path), out, ez_root=tmp_path, features=tmp_path / "missing")
    assert report["status"] == "blocked" and not report["scored_pairs"]
    assert {p.name for p in out.iterdir()} == {"request.json", "report.json"}
    with pytest.raises(FileExistsError):
        stage.run_stage({}, out, ez_root=tmp_path, features=tmp_path)


@pytest.mark.parametrize("damage", ["missing", "duplicate", "invalid", "fold", "features", "config", "binding"])
def test_partial_or_unbound_scores_never_vote(tmp_path, damage):
    req = _request(tmp_path)
    batch = _scores(req)
    if damage == "missing":
        batch["scores"].pop()
    elif damage == "duplicate":
        batch["scores"][0] = batch["scores"][1]
    elif damage == "invalid":
        batch["scores"][0]["probability"] = 0.2
    elif damage == "fold":
        batch["fold"] = 1
    elif damage == "features":
        batch.pop("features_sha256")
    elif damage == "config":
        batch["config_sha256"] = "a"*64
    else:
        batch["request_sha256"] = "a"*64
    with pytest.raises(ValueError):
        stage._validate_scores(req, batch, 0)


def test_minimum_across_non_currency_substrates_and_shared_substrate_rejection():
    opts = [dict(reaction_id=f"r{i}", pair_ids=pairs, reason="ok")
            for i, pairs in enumerate([["x"], ["x"], ["y", "z"], ["w"]])]
    opts[-1]["overlapping_reactions"] = ["unoriented"]
    group = dict(gene_id="a", namespace="ec", sources=["clean", "deepec"],
                 identifier="1.2.3.4", reactions=opts)
    rows, accepted = stage.decide([group], dict(x=0.95, y=0.99, z=0.7, w=0.92), 0.8, 0.4)
    assert not accepted
    assert rows[2]["specificity_score"] == 0.7
    assert [r["reason"] for r in rows].count("same_substrates_different_equations") == 3
