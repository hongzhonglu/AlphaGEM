"""NC650 scoring must preserve EC provenance without inventing direction or votes."""
import csv
import json
import sys

import numpy as np
import pytest

import AlphaGEM
from src import ezs650_stage as stage
from src import ezs650_ensemble as ensemble


def _record(gene, ec, rid, route="retrieved", member=None):
    return dict.fromkeys(stage._FIELDS, "") | dict(
        gene_id=gene, ec=ec, reaction_id=rid, route=route, member_id=member or rid,
        direction_source="none", sources="eggnog;plmsearch", score="0.4")


def _side(graphs, ready=True):
    return dict(status="materials_ready" if ready else "missing_structure",
                detail=dict(graphs=graphs))


def _read(directory, name):
    with (directory / f"nc650_{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Heads:
    metadata = {}
    thresholds = (.1, .3, .7, .9)

    def score(self, frame, cache, resources):
        assert set(frame.itertuples(index=False, name=None)) == {("MG", "CO"), ("MG", "N")}
        return np.array([[.2, .4, .6, .8] if s == "CO" else [.01]*4 for s in frame.smiles])


def test_shared_inputs_multifunction_and_no_direction(tmp_path, monkeypatch):
    records = [_record("g", "1.1.1.1", "r1"), _record("g", "2.1.1.1", "r1"),
               _record("g", "1.1.1.1", "r2", "one_side"), _record("alias", "1.1.1.1", "r1"),
               _record("g", "1.1.1.1", "parent", "same_ec_child", "r1"),
               _record("long", "1.1.1.1", "r1"), _record("long", "1.1.1.1", "r3")]
    seqs = {"g": "mg*", "alias": "MG", "long": "A"*1023}
    partial = _side({"unsupported": "C"}, False)
    materials = {
        "r1": dict(negative=_side({"x": "OC"}), positive=_side({"x": "CO", "y": "N"})),
        "r2": dict(positive=_side({"isomer": "CO"}), negative=partial),
        "r3": dict(positive=partial, negative=partial),
    }
    monkeypatch.setattr(stage, "read_inputs", lambda _: (records, seqs, materials, {}))
    report = stage.score_prepared(None, tmp_path, Heads(), None, None)
    pairs = {r["smiles"]: r for r in _read(tmp_path, "pairs")}
    assert set(pairs) == {"CO", "N"}
    assert pairs["CO"]["folds_above_cutoff"] == "2"
    assert report["direction_inferred"] is False and report["model_write"] is False
    assert report["unique_pairs"] == 2 and report["genes_scored"] == 2
    rows = {(r["gene_id"], r["reaction_id"], r["side"]): r for r in _read(tmp_path, "sides")}
    assert rows["g", "r1", "negative"]["ecs"] == "1.1.1.1;2.1.1.1"
    assert rows["g", "r1", "negative"]["shared_with"] == "r2"
    assert rows["alias", "r1", "negative"]["shared_with"] == ""
    assert json.loads(rows["g", "r2", "positive"]["ligand_pairs"]) == {"isomer": pairs["CO"]["pair_id"]}
    assert float(rows["g", "r1", "positive"]["min_pair_mean"]) == pytest.approx(.01)
    assert rows["g", "r2", "negative"]["min_pair_mean"] == ""
    assert [r["nc650_result"] for r in _read(tmp_path, "routes")][-3:] == [
        "see_strict_member", "sequence_too_long", "no_ready_side"]


def _cli(monkeypatch, out, *options):
    monkeypatch.setattr(sys, "argv", ["AlphaGEM.py", "--annotation-backend", "agd", "--ez-stage",
                                     "--ez-model", "nc650", "--output-dir", str(out), *options])
    with pytest.raises(SystemExit) as exc:
        AlphaGEM.main()
    return exc.value.code


def test_no_partial_output_on_missing_predictions_or_wrong_flags(tmp_path, monkeypatch):
    monkeypatch.setattr(ensemble, "load_ensemble", lambda *_: Heads())
    record = _record("g", "1.1.1.1", "r")
    sides = dict(negative=_side({"x": "N"}), positive=_side({"y": "CO"}))
    monkeypatch.setattr(stage, "read_inputs", lambda _: ([record], {"g": "MG"}, {"r": sides}, {}))
    monkeypatch.setattr(Heads, "score", lambda *_: np.ones((1, 4)))
    out = tmp_path / "result"
    for flags in ([], ["--prepare-only"], ["--decisions", "decisions.csv"], ["--exclude-self"]):
        assert _cli(monkeypatch, out, "--prepared-dir", "prepared", *flags) == 2
        assert not out.exists()


def test_empty_handoff_is_explicit_and_output_cannot_be_reused(tmp_path, monkeypatch):
    out = tmp_path / "empty"
    monkeypatch.setattr(ensemble, "load_ensemble", lambda *_: Heads())
    monkeypatch.setattr(stage, "read_inputs", lambda _: ([], {}, {}, {}))
    assert _cli(monkeypatch, out, "--prepared-dir", "inputs") == 0
    assert _read(out, "pairs") == []
    result = json.loads((out / "nc650_report.json").read_text())
    assert result["status"] == "nothing_to_score" and result["inference_run"] is False
    assert _cli(monkeypatch, out, "--prepared-dir", "inputs") == 2


@pytest.mark.parametrize("model", ["nc650", "nc650-research"])
def test_legacy_preparation_rejected_before_model_loading(tmp_path, monkeypatch, capsys, model):
    monkeypatch.setattr(ensemble, "load_ensemble", lambda *_: pytest.fail("loaded weights"))
    (tmp_path / "activity_evidence.tsv").write_text("gene_id\tec\n")
    out = tmp_path / "result"
    with pytest.raises(SystemExit) as exc:
        stage.main(["--annotation-backend", "agd", "--ez-stage", "--ez-model", model,
                    "--prepared-dir", str(tmp_path), "--output-dir", str(out)])
    assert exc.value.code == 2 and "offline audit" in capsys.readouterr().err
    assert not out.exists()
