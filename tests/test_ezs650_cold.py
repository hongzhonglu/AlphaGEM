"""Double-cold controls use tiny local CSVs and a single CPU parameter."""
from hashlib import sha256
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import torch

from src import ezs650_cold as cold
from src import ezs650_train as train
from src.ezs650_eval import align, by_source, verify_checkpoint
from src.ezs_nc_eval import evaluate


def _source(root, sequences, smiles, *, training, val, testing):
    (root / "all_split").mkdir(parents=True)
    pd.DataFrame({"sequences": sequences}).to_csv(root / "enzymes.csv", index=False)
    names = ["reaction_smiles"] if root.name == "brenda" else ["reactions", "substrates"]
    for name in names:
        pd.DataFrame({"substrates": smiles}).to_csv(root / f"{name}.csv", index=False)
    for split, rows in (("training", training), ("val", val), ("testing", testing)):
        frame = pd.DataFrame(rows, columns=["enzyme", "reaction", "label", "structure_index"])
        # One excluded record has the same pair but a different EC.
        ec = np.where(frame.structure_index >= 0, "1.1.1.1", "1.1.1.2")
        frame.assign(ecnumber=ec, fake_ecnumber=ec).to_csv(
            root / "all_split" / f"{split}_datas_2.csv", index=False)


def test_canonical_cross_source_overlap_and_family_with_one_class(tmp_path, monkeypatch):
    monkeypatch.setattr(cold, "SOURCES", ("brenda", "Duf"))
    _source(tmp_path / "brenda", ["MA", "MC", "MD", "ME"], ["CO", "N", "C", "O", "CN"],
            training=[(1, 1, 0, 0), (3, 4, 1, 1)], val=[(2, 2, 1, 2)],
            testing=[(0, 0, 1, 3), (0, 3, 0, 4), (0, 3, 0, -1)])
    _source(tmp_path / "small_family/Duf", ["me", "ma*", "MY", "ML", "MP", "MQ"],
            ["NC", "OC", "CCC", "CCCC", "CS", "CCN"],
            training=[(0, 0, 1, 0), (1, 3, 1, 1), (3, 1, 0, 2),
                      (4, 3, 0, 3), (2, 3, 1, 4), (3, 3, 1, 5)],
            val=[(4, 4, 0, 6), (2, 1, 0, 7)], testing=[(5, 5, 0, 8)])
    parts, audit = cold.ColdTables(tmp_path).prepare(2)
    # The validation pair MY/OC overlaps test MA/CO. Its other endpoint MY
    # remains protected from training even though the validation row was dropped.
    expected = {"test": {("MA", "CO"), ("MA", "O"), ("MQ", "CCN")},
                "val": {("MD", "C"), ("MP", "CS")},
                "train": {("MC", "N"), ("ME", "CN"), ("ML", "CCCC")}}
    for split, wanted in expected.items():
        assert set(zip(parts[split].sequence, parts[split].smiles)) == wanted
    assert audit["splits"]["train"]["duplicates"] == 1
    assert audit["splits"]["train"]["excluded_overlap"] == 4

    run = tmp_path / "run"
    run.mkdir()
    (run / "data_audit.json").write_text(json.dumps(audit))
    test = parts["test"]
    out = test.assign(sequence_sha256=test.sequence.map(lambda s: sha256(s.encode()).hexdigest()),
                      nc_score=np.where(test.label, .9, .2))
    out.drop(columns="sequence").to_csv(run / "test.csv", index=False)
    aligned = align(run / "test.csv", test)
    by_group = by_source(aligned, 0.5)
    assert by_group["brenda"]["auroc"] == 1.0
    assert by_group["Duf"]["auroc"] is None and by_group["Duf"]["n"] == 1
    assert evaluate(tmp_path, run) == dict(fold=2, matched_rows=2, groups=1, comparisons=1,
                                           concordance=1., group_mean=1.)
    # A permutation can preserve both row and class counts while mislabelling pairs.
    out["label"] = np.roll(out.label, 1)
    out.drop(columns="sequence").to_csv(run / "test.csv", index=False)
    with pytest.raises(ValueError, match="identities or labels"):
        evaluate(tmp_path, run)
    with pytest.raises(ValueError, match="mismatched identities"):
        align(run / "test.csv", test)


def test_rehashed_wrong_fold_is_not_a_valid_checkpoint(tmp_path):
    path = tmp_path / "model.pt"
    audit = dict(fold=2, sha256={"test": "abc"})
    torch.save(dict(cohort=cold.COHORT, seed=17, fold=1, data_sha256=audit["sha256"],
                    epoch=3, threshold=0.25, features={}), path)
    report = dict(checkpoint_sha256=sha256(path.read_bytes()).hexdigest(), features={},
                  seed=17, selected_epoch=3, threshold=0.25)
    with pytest.raises(ValueError, match="fold mismatch"):
        verify_checkpoint(path, report, audit)


def test_invalid_and_conflicting_holdouts_still_shelter_each_endpoint():
    def rows(*items):
        return pd.DataFrame(items, columns=["sequence", "smiles", "label"]).assign(family="brenda")

    pool = {"test": rows(("MA", "C", 0), ("MC", "N", 1), ("MD", "O", 1), ("MD", "O", 0),
                         (None, "CO", 0), ("ME", None, 1)),
            "val": rows(("MF", "CC", 0), ("MG", "CCC", 1)),
            "train": rows(("MD", "CN", 1), ("MH", "O", 1), ("ME", "CCN", 0), ("MI", "CO", 0),
                          ("MK", "CCCC", 0), ("ML", "CCO", 1))}
    parts, audit = cold.hold_out(pool)
    assert audit["test"]["invalid"] == audit["test"]["conflicts"] == 2
    assert set(parts["train"].sequence) == {"MK", "ML"}
    # A one-class family is fine above, a whole split losing one class is not.
    pool["train"] = pool["train"].iloc[:-1]
    with pytest.raises(ValueError, match="both classes in train"):
        cold.hold_out(pool)


def test_double_cold_rejects_any_initial_checkpoint_before_loading(tmp_path):
    args = SimpleNamespace(init=tmp_path / "prior.pt", cohort=cold.COHORT, variant="enhanced",
                           batch_size=2, epochs=1, out=tmp_path)
    with pytest.raises(ValueError, match="double-cold"):
        train.run(args)
    with pytest.raises(ValueError, match="fresh classifier"):
        train.fit("enhanced", None, {}, {}, args, {})


def test_plateau_uses_logit_ap_with_published_warmup_and_early_stop(tmp_path, monkeypatch):
    class TinyHead(torch.nn.Module):
        def __init__(self, variant):
            super().__init__()
            self.bias = torch.nn.Parameter(torch.zeros(()))

        def forward(self, x, *_):
            return x + self.bias

    class Bank:
        device = torch.device("cpu")
        size = 4

        def batches(self, indices, batch_size, rng=None):
            ids = torch.as_tensor(indices)
            # Validation logits rank correctly but saturate to identical FP32 probabilities.
            x = torch.tensor([0., 1., 20., 21.])[ids]
            yield ids, (x,) * 6

    monkeypatch.setattr(train, "ResidueAtom", TinyHead)
    args = SimpleNamespace(seed=3407, out=tmp_path, device="cpu", cohort=cold.COHORT,
                           fold=0, epochs=80, batch_size=2)
    with torch.random.fork_rng(devices=[]):
        report = train.fit("enhanced", Bank(), {"train": np.array([0, 1]), "val": np.array([2, 3])},
                           {"train": np.array([0, 1]), "val": np.array([0, 1])}, args, {"sha256": {}})
    history = report["history"]
    assert history[0]["val_ap"] == 1.0
    assert report["selected_epoch"] == 1 and len(history) == 61
    # After the first best score, 11 unsuccessful checks lower the LR for epoch 13.
    assert [history[i]["lr"] for i in (0, 4, 8, 11, 12, 23)] == pytest.approx(
        [5e-6, 1.525e-4, 3e-4, 3e-4, 1.5e-4, 7.5e-5])
