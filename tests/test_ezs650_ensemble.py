"""CPU-only release integrity and row alignment checks, using tiny test weights."""

from hashlib import sha256
import json

import numpy as np
import pandas as pd
import pytest
import torch

from src import ezs650_ensemble as ensemble
from src import ezs650_runtime as runtime


class TinyHead(torch.nn.Module):
    def __init__(self, variant):
        super().__init__()
        self.register_buffer("offset", torch.zeros(()))

    def forward(self, x, *_):
        return x + self.offset


@pytest.fixture
def release(tmp_path, monkeypatch):
    monkeypatch.setattr(runtime, "ResidueAtom", TinyHead)
    paths = []
    for fold in range(4):
        path = tmp_path / f"fold{fold}/enhanced/model.pt"
        path.parent.mkdir(parents=True)
        torch.save(dict(schema=runtime.SCHEMA, variant="enhanced", cohort="cold-seven",
                        fold=fold, parent_sha256=None, seed=3407, inference_precision="fp32",
                        threshold=(fold+1)/10, state_dict=dict(offset=torch.tensor(float(fold)))), path)
        paths.append(path)
    monkeypatch.setattr(ensemble, "CHECKPOINT_SHA256", tuple(sha256(p.read_bytes()).hexdigest() for p in paths))
    return paths


def test_four_folds_preserve_pair_order_and_share_features(tmp_path, release, monkeypatch):
    banks = []

    class Bank:
        def __init__(self, frame, device, cache, resources):
            self.device = torch.device(device)
            self.size = len(frame)
            banks.append(self)

        def batches(self, indices, batch_size):
            # The real bank uses length buckets, not input order.
            for positions in ([2, 0], [1]):
                ids = torch.tensor(positions)
                yield ids, (ids.float(),) * 6

    monkeypatch.setattr(runtime, "PairBank", Bank)
    heads = ensemble.load_ensemble(tmp_path, "cpu")
    frame = pd.DataFrame({"sequence": ["MA", "M", "GL"], "smiles": ["O", "C", "CC"]},
                         index=[100, 19, 8])
    result = heads.score(frame, tmp_path, tmp_path)
    expected = (torch.arange(3)[:, None] + torch.arange(4)).float().sigmoid().numpy()
    np.testing.assert_allclose(result, expected)
    assert heads.thresholds == (0.1, 0.2, 0.3, 0.4)
    folds = json.loads(json.dumps(heads.metadata))["folds"]
    assert [x["fold"] for x in folds] == list(range(4))
    assert [x["threshold"] for x in folds] == list(heads.thresholds)
    assert heads.score(frame.iloc[:0], tmp_path, tmp_path).shape == (0, 4)
    assert len(banks) == 1


def test_missing_or_replaced_fold_never_uses_a_partial_ensemble(tmp_path, release):
    release[2].unlink()
    with pytest.raises(FileNotFoundError, match="fold2"):
        ensemble.load_ensemble(tmp_path, "cpu")
    release[2].write_bytes(release[1].read_bytes())
    with pytest.raises(ValueError, match="SHA-256 mismatch for fold 2"):
        ensemble.load_ensemble(tmp_path, "cpu")


@pytest.mark.parametrize(("field", "wrong", "message"), [
    ("fold", 1, "fold"),
    ("cohort", "paper-all", "cohort"),
    ("schema", ("wrong",), "feature version"),
    ("threshold", float("nan"), "threshold"),
])
def test_internal_metadata_must_match_even_with_a_new_digest(tmp_path, release, monkeypatch,
                                                           field, wrong, message):
    record = torch.load(release[0], weights_only=True)
    record[field] = wrong
    torch.save(record, release[0])
    monkeypatch.setattr(ensemble, "CHECKPOINT_SHA256", tuple(sha256(p.read_bytes()).hexdigest() for p in release))
    with pytest.raises(ValueError, match=message):
        ensemble.load_ensemble(tmp_path, "cpu")
