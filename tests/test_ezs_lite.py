"""Offline checks without downloading encoder weights or using real test labels."""

import numpy as np
import pandas as pd
import pytest
import torch

from src import ezs_lite_features
from src.ezs_binary_audit import validation_cutoff
from src.ezs_lite_replay import load_model, predict_pairs, save_model
from src.ezs_lite_train import Tables, fit, group_weights, predict


@pytest.fixture
def inputs(monkeypatch):
    def encode(sequences, device, cache):
        return np.stack([np.random.default_rng(ord(s[0])).normal(size=(8, 640))
                         for s in sequences])

    monkeypatch.setattr(ezs_lite_features, "encode", encode)
    proteins = np.array(["AAAA", "DF", "QE"])
    molecules = np.array(["CO", "CCO", "CS"])
    features = ezs_lite_features.feature_tables(proteins, molecules, "cpu")
    train = np.array([[0, 0, 1], [0, 1, 0], [1, 1, 1], [1, 0, 0]])
    val = np.array([[2, 2, 1], [2, 0, 0]])
    return Tables(features, "cpu"), train, val


@pytest.mark.parametrize("variant", ["global", "region", "lite"])
def test_replay_preserves_frozen_cutoff_and_normalized_pair_order(inputs, tmp_path, variant):
    tables, train, val = inputs
    with torch.random.fork_rng(devices=[]):
        model, chosen, _ = fit(tables, train, val, variant, epochs=10, batch_size=4)
    torch.testing.assert_close(model.mean, tables.protein[:2].float().mean((0, 1)))
    reference = predict(model, tables, val[:, :2])
    path = tmp_path / "head.pt"
    save_model(path, model, chosen)
    panel = pd.DataFrame({"sequence": ["QE*", "qe", "QE"], "smiles": ["OC", "CS", "CO"]})
    result, cutoff = predict_pairs(panel, path, batch_size=1)
    np.testing.assert_allclose(result, reference[[1, 0, 1]], atol=1e-6)
    assert cutoff == validation_cutoff(val[:, 2], reference)
    broken = torch.load(path, weights_only=True)
    broken["schema"] = ("other-encoder",)
    torch.save(broken, path)
    with pytest.raises(ValueError, match="Incompatible"):
        load_model(path)


def test_reject_invalid_or_leaked_training_examples(inputs):
    tables, train, val = inputs
    with pytest.raises(ValueError, match="Repeated pair"):
        fit(tables, train, np.vstack([val, [0, 0, 0]]), "lite")
    with pytest.raises(ValueError, match="outside"):
        fit(tables, train, np.vstack([val, [-1, 0, 1]]), "lite")
    with pytest.raises(ValueError, match="group ID"):
        fit(tables, train, val, "lite", training_groups=[1, 0])
    with pytest.raises(ValueError, match="unique registry"):
        ezs_lite_features.feature_tables(["AD", "ad*"], ["CO"], "cpu")


def test_weighting_reduces_imbalance_without_changing_within_source_ratios(inputs):
    tables, train, val = inputs
    groups = [0, 0, 0, 1]
    w = group_weights(groups, len(train))
    assert w.mean() == pytest.approx(1)
    assert w[0] == w[1] == w[2] < w[3] < w[:3].sum()
    with torch.random.fork_rng(devices=[]):
        model, chosen, _ = fit(tables, train, val, "lite", training_groups=groups, epochs=2)
    assert chosen["cutoff"] == validation_cutoff(val[:, 2], predict(model, tables, val[:, :2]))
