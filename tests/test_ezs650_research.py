"""Research evidence must retain origin and structural uncertainty."""
import csv
from types import SimpleNamespace

import numpy as np
import pytest

from src import ezs650_protein as encoder
from src import ezs650_research as research
from src.ezs650_pairs import score_csv


def test_full_length_coverage_preserves_ends_and_means(monkeypatch):
    sequence = "A" * 1022 + "C" * 511 + "G" * 767
    starts = encoder.window_starts(len(sequence))
    assert starts[0] == 0 and starts[-1] + 1022 == len(sequence)
    assert max(np.diff(starts)) <= 768
    fragments = [sequence[i:i+1022] for i in starts]
    monkeypatch.setattr(encoder, "WIDTH", 1)
    monkeypatch.setattr(encoder, "read", lambda _, s: np.full((len(s), 1), fragments.index(s)))
    values = encoder.read_windows(None, sequence)[:, 0]
    assert values.shape == (2300,)
    assert values[0] == 0 and values[-1] == 2
    assert values[starts[1]] == .5 and values[starts[2]] == 1.5
    assert encoder.window_starts(1022) == [0]
    assert encoder.window_starts(1023) == [0, 1]


def side(graphs=None, missing=None, excluded=None):
    return dict(status="missing_structure" if missing else "materials_ready",
                detail=dict(graphs=graphs or {}, missing=missing or {}, excluded=excluded or {}))


def test_molecular_rescue_is_not_an_identity_claim():
    sides = {"negative": side(missing={"a": "unspecified_stereo"}),
             "positive": side(excluded={"h": "CHEBI:15378"})}
    drawings, complete = research._drawings(sides, {}, {"a": "CC(O)C=O"}, None)
    assert not complete and drawings["negative", "a"][1] == "drawing_only"
    sides["positive"] = side(missing={"unknown": "wildcard"}, graphs={"b": "CO"})
    drawings, complete = research._drawings(sides, {}, {"a": "CC(O)C=O"}, None)
    assert not complete and set(drawings) == {("positive", "b")}
    sides["negative"] = side(excluded={"pi": "pi", "water": "CHEBI:15377"})
    drawings, complete = research._drawings(sides, {"pi": "OP(=O)(O)O"}, {}, None)
    assert complete == {"negative"} and drawings["negative", "pi"][1] == "currency"
    assert ("negative", "water") not in drawings


def test_research_preserves_parent_and_deduplicates_by_input(tmp_path, monkeypatch):
    routes = []
    for rid, route in [("parent", "same_ec_child"), ("child", "retrieved"),
                       ("blocked", "scope_conflict"), ("empty", "no_ligand")]:
        routes.append(dict.fromkeys(research._FIELDS, "") | dict(
            gene_id="g", ec="1.2.3.4", reaction_id=rid, route=route, member_id="child"))
    materials = {
        "parent": dict(negative=side({"a": "CO"}, {"x": "missing_smiles"}),
                       positive=side(missing={"x": "missing_smiles"})),
        "child": dict(negative=side({"b": "OC"}), positive=side({"c": "CC", "d": "CO"})),
        "empty": dict(negative=side(missing={"x": "wildcard"}), positive=side()),
    }
    seq = "M" * 1023
    mock = lambda _: (routes, {"g": seq}, materials, {})
    monkeypatch.setattr(research, "read_inputs", mock)
    def catalogue(index, wanted, prepared, audit):
        assert wanted == set(materials)
        policy = SimpleNamespace(metadata={}, reason=lambda rid: "agd_parent" if rid == "parent" else "")
        return materials, {k: research._drawings(v, {}, {}, None)
                           for k, v in materials.items()}, {}, policy
    monkeypatch.setattr(research, "_catalogue", catalogue)

    class Heads:
        metadata = {}
        thresholds = (.1, .2, .3, .4)

        def score(self, frame, cache, resources, *, windowed):
            assert windowed and set(frame.sequence) == {seq}
            return np.array([[.25 if s == "CO" else .75] * 4 for s in frame.smiles])

    report = research.score_research("bundle", tmp_path, Heads(), None, None, None)
    assert report["unique_pairs"] == 2 and report["status"] == "incomplete"
    assert report["route_counts"]["excluded_scope_conflict"] == 1
    with (tmp_path / "nc650_reactions.tsv").open() as stream:
        rows = {r["reaction_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert set(rows) == {"child", "empty"}
    assert report["leaf_gene_reactions"] == 2 and report["leaf_gene_reactions_scored"] == 1
    with (tmp_path / "nc650_excluded.tsv").open() as stream:
        parent, = csv.DictReader(stream, delimiter="\t")
    assert parent["reaction_id"] == "parent" and parent["reason"] == "agd_parent"
    assert parent["readout"] == "partial_only" and float(parent["pair_mean"]) == .25
    assert float(rows["child"]["pair_mean"]) == .50
    assert rows["empty"]["pair_mean"] == ""
    assert "blocked" not in rows


def test_explicit_replay_rejects_mixed_sequence_or_silent_truncation(tmp_path):
    table = tmp_path / "targets.tsv"
    table.write_text("gene_id\tsequence\treaction_id\ng\tMG\tr1\ng\tMF\tr2\n")
    with pytest.raises(ValueError, match="Conflicting sequences"):
        research._explicit(table)
    with pytest.raises(ValueError):
        research.research_sequence("A" * 1021 + "*" + "A")


@pytest.mark.parametrize("fasta", [False, True])
def test_standalone_pair_round_trip_and_failure(tmp_path, fasta):
    class Heads:
        metadata = {}
        thresholds = (.1, .3, .7, .9)

        def score(self, frame, cache, resources, *, windowed):
            assert windowed and len(frame) == 1
            assert tuple(frame.iloc[0]) == ("MG", "CCO")
            return np.array([[.1, .2, .3, .4]])

    path = tmp_path / "inputs.csv"
    proteins = tmp_path / "input.fa" if fasta else None
    if fasta:
        proteins.write_text(">a\nMG\n>b\nMG*\n")
        path.write_text("gene,smiles,ref\nb,OCC,u\na,CCO,v\n")
    else:
        path.write_text("sequence,smiles,ref\nmg*,OCC,u\nMG,CCO,v\n")
    output = tmp_path / "out"
    report = score_csv(path, proteins, output, Heads(), tmp_path / "cache", None)
    assert report["unique_pairs"] == 1 and report["rows"] == 2
    with (output / "scores.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert [r["ref"] for r in rows] == ["u", "v"]
    assert rows[0]["pair_id"] == rows[1]["pair_id"]
    assert float(rows[0]["mean_score"]) == .25
    path.write_text(path.read_text().replace("OCC", "*C"))
    with pytest.raises(ValueError, match="Unresolved"):
        score_csv(path, proteins, tmp_path / "bad", Heads(), tmp_path / "cache", None)
    assert not (tmp_path / "bad").exists()
