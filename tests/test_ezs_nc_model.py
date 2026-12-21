"""Exercise the trained head and the conditional ranking metric without downloading ESM."""

import numpy as np
import pandas as pd
import pytest
import torch

from src import ezs_nc_model
from src.ezs_nc_eval import concordance
from src.ezs_nc_train import fit, select_threshold


def test_checkpoint_replays_without_docking_and_handles_reordered_pairs(tmp_path, monkeypatch):
    def encode(seqs, device, cache):
        # Fixed stand-ins for independently cached sequence embeddings.
        return np.stack([np.random.default_rng(ord(s[0])).normal(size=(8, 640))
                         for s in seqs]).astype("float32")

    monkeypatch.setattr(ezs_nc_model, "encode", encode)
    df = pd.DataFrame({"sequence": ["A", "D", "D", "A", "E", "F"],
                       "smiles": ["CO", "CO", "CC", "CC", "CCO", "CN"]})
    x = ezs_nc_model.Inputs(df, "cpu", None)
    with torch.random.fork_rng(devices=[]):
        torch.manual_seed(43)
        checkpoint, _ = fit(x, x.rows[:4], x.rows[4:], np.array([1, 0, 1, 0]),
                            np.array([0, 1]), epochs=1, batch_size=4)
    path = tmp_path / "head.pt"
    torch.save(checkpoint, path)
    pred, cutoff = ezs_nc_model.predict_pairs(df, path)
    order = [5, 3, 0, 2, 5]
    other, _ = ezs_nc_model.predict_pairs(df.iloc[order], path)
    np.testing.assert_allclose(other, pred[order], atol=1e-6)
    assert cutoff == pytest.approx(select_threshold(np.array([0, 1]), pred[4:]), abs=1e-6)
    checkpoint["features"]["bits"] = 128
    torch.save(checkpoint, path)
    with pytest.raises(ValueError, match="Incompatible"):
        ezs_nc_model.load_model(path, "cpu")


def test_comparisons_require_same_enzyme_and_same_ec():
    frame = pd.DataFrame({
        "sequence_sha256": ["a", "a", "a", "a", "b", "b", "c"],
        "ecnumber": ["x", "x", "x", "y", "x", "x", "x"],
        "label": [1, 0, 0, 1, 0, 1, 0],
        "nc_score": [.7, .7, .3, .9, .8, .4, .4],
    })
    # a/x wins once and ties once; b/x loses; other groups lack comparisons.
    assert concordance(frame) == dict(groups=2, comparisons=3, concordance=.5, group_mean=.375)
