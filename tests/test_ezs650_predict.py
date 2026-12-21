"""Verify NC650 dispatch without loading model weights or using the GPU."""

import csv
import sys
from types import SimpleNamespace

import pytest

from src.ezs650_predict import main


def test_routes_assets_to_nc650_and_uses_its_cutoff(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "pairs.csv").write_text("gene,smiles,label\ng1,OCC,1\n")
    (tmp_path / "genes.fa").write_text(">g1\nMT\n")

    def score(frame, checkpoint, device, cache, resources):
        assert frame.to_dict("list") == {"sequence": ["MT"], "smiles": ["CCO"]}
        assert device == "cpu"
        assert (checkpoint.resolve(), cache.resolve(), resources.resolve()) == (
            tmp_path / "model.pt", tmp_path / "nc650", tmp_path / "zenodo-17981381")
        return [0.72], 0.85

    monkeypatch.setitem(sys.modules, "src.ezs650_runtime", SimpleNamespace(predict_pairs=score))
    main(["--checkpoint", "model.pt", "--pairs", "pairs.csv", "--fasta", "genes.fa",
          "--cache", "nc650", "--resources", "zenodo-17981381", "--output", "out.csv"])
    with (tmp_path / "out.csv").open() as fp:
        row = next(csv.DictReader(fp))
    assert (row["nc_score"], row["nc_pass"]) == ("0.72", "False")


def test_rejects_incompatible_model_without_fallback(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "pairs.csv").write_text("sequence,smiles\nMT,CO\n")

    def reject(*args):
        raise ValueError("Expected NC650 checkpoint")

    monkeypatch.setitem(sys.modules, "src.ezs650_runtime", SimpleNamespace(predict_pairs=reject))
    with pytest.raises(SystemExit) as failure:
        main(["--checkpoint", "150m.pt", "--pairs", "pairs.csv", "--cache", "nc650",
              "--resources", "zenodo-17981381", "--output", "out.csv"])
    assert failure.value.code == 2
    assert "Expected NC650 checkpoint" in capsys.readouterr().err
    assert not (tmp_path / "out.csv").exists()
