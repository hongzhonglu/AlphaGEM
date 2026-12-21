"""CPU checks of NC650 with synthetic, cached token features and a real head."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import torch

from src import ezs650_runtime as runtime
from src.ezs650_model import ResidueAtom
from src.ezs650_train import finalize, fit
from src.ezs_nc_train import select_threshold


@pytest.fixture(autouse=True)
def seeded_cpu():
    threads = torch.get_num_threads()
    try:
        torch.set_num_threads(1)
        with torch.random.fork_rng(devices=[]):
            torch.random.default_generator.manual_seed(37)
            yield
    finally:
        torch.set_num_threads(threads)


@pytest.mark.parametrize("variant", ["restore", "enhanced"])
def test_variable_length_padding_and_bidirectional_gradients(variant):
    model = ResidueAtom(variant).eval()
    p = torch.randn(2, 71, 1280, requires_grad=True)
    a = torch.randn(2, 13, 2400, requires_grad=True)
    pooled, bits = torch.randn(2, 4885), torch.randint(2, (2, 1024)).float()
    pm = torch.arange(71) < torch.tensor([[71], [27]])
    am = torch.arange(13) < torch.tensor([[5], [13]])
    logits = model(p, a, pooled, bits, pm, am)
    with torch.no_grad():
        perturbed = model(p.masked_fill(~pm[..., None], -99),
                          a.masked_fill(~am[..., None], 87), pooled, bits, pm, am)
        torch.testing.assert_close(logits, perturbed)
        for i in range(2):
            row = slice(i, i + 1)
            single = model(p[row, pm[i]], a[row, am[i]], pooled[row], bits[row],
                           pm[row, pm[i]], am[row, am[i]])
            torch.testing.assert_close(logits[row], single)

    logits.sum().backward()
    for attention in (model.enzyme_attention, model.substrate_attention):
        for grad in attention.in_proj_weight.grad.chunk(3):
            assert torch.isfinite(grad).all() and grad.abs().sum() > 0
    assert not p.grad[~pm].any() and not a.grad[~am].any()
    assert p.grad[pm].abs().sum() > 0
    assert a.grad[..., :1200].abs().sum() > 0
    if variant == "restore":
        assert not a.grad[..., 1200:].any()
        # A duplicate branch receives the identical weight update on both halves.
        left, right = model.atom[0].weight.grad.chunk(2, dim=1)
        torch.testing.assert_close(left, right)
    else:
        assert a.grad[..., 1200:].abs().sum() > 0
        for branch in (model.residue_interaction, model.atom_interaction):
            assert branch.gate.weight.grad.abs().sum() > 0


def test_shuffled_slabs_training_and_checkpoint_replay(tmp_path):
    rng = np.random.default_rng(37)
    seqs, ligands = ("MDA", "E" * 97, "F" * 11), ("C", "CC", "CCO")
    frame = pd.DataFrame([(s, m) for m in ligands for s in seqs], columns=["sequence", "smiles"])
    # Include shared entities, non-monotonic lengths and slabs smaller than a long protein.
    cache = tmp_path / "cache"
    (cache / "ligand").mkdir(parents=True)
    for i, seq in enumerate(seqs):
        path = runtime.protein.path_for(cache, seq)
        path.parent.mkdir(parents=True, exist_ok=True)
        x = rng.normal(size=(len(seq), 1280)).astype(np.float16)
        x[:, 0] = i + 1
        np.save(path, x)
    for i, smi in enumerate(ligands):
        a = rng.normal(size=(len(smi), 2400)).astype(np.float32)
        a[:, 0] = i + 1
        g = np.zeros(4885, dtype=np.float32)
        g[0] = i + 1
        bits = np.zeros(1024, dtype=np.uint8)
        bits[i] = 1
        runtime.ligand._save(cache / "ligand", smi, a, g, bits, len(smi))
    bank = runtime.PairBank(frame, "cpu", cache, tmp_path, slab_tokens=10)
    indices = {"train": np.arange(6), "val": np.array([8, 6, 7])}
    labels = {"train": np.array([0, 1, 1, 1, 0, 0]), "val": np.array([1, 0, 1])}
    seen = []
    for ids, (p, a, g, bits, pm, am) in bank.batches(indices["train"], 3, rng):
        for j, row_id in enumerate(ids.tolist()):
            seen.append(row_id)
            seq, smi = frame.iloc[row_id]
            assert pm[j].sum() == len(seq) and am[j].sum() == len(smi)
            assert (p[j, pm[j], 0] == seqs.index(seq) + 1).all()
            assert (a[j, am[j], 0] == ligands.index(smi) + 1).all()
            assert g[j, 0] == ligands.index(smi) + 1 and bits[j, ligands.index(smi)] == 1
    assert sorted(seen) == indices["train"].tolist()
    args = SimpleNamespace(out=tmp_path, seed=43, device="cpu", batch_size=3, epochs=1,
                           fold=0, cohort="paper-all")
    fit("enhanced", bank, indices, labels, args, {"sha256": {}})
    path = tmp_path / "enhanced/model.pt"
    model, threshold = runtime.load_model(path, "cpu")
    assert not model.training and model.variant == "enhanced"
    val = runtime.predict(model, bank, indices["val"], args.batch_size)
    assert threshold == select_threshold(labels["val"], val)
    reordered = [2, 0, 2, 1]
    replay, cutoff = runtime.predict_pairs(frame.iloc[indices["val"][reordered]], path,
                                           "cpu", cache, tmp_path)
    np.testing.assert_allclose(replay, val[reordered], atol=1e-6)
    assert cutoff == threshold
    args.init = path
    args.out = tmp_path / "second"
    args.out.mkdir()
    with pytest.raises(ValueError, match="data_sha256"):
        fit("enhanced", bank, indices, labels, args, {"sha256": {"train": "different"}})
    with pytest.raises(ValueError, match="variant"):
        fit("restore", bank, indices, labels, args, {"sha256": {}})
    info = fit("enhanced", bank, indices, labels, args, {"sha256": {}})
    held = {"val": indices["val"], "test": indices["train"][:2]}
    parts = {"val": frame.iloc[held["val"]].assign(label=labels["val"]),
             "test": frame.iloc[held["test"]].assign(label=[0, 1])}
    finalize(args.out / "enhanced", info, bank, held, parts)
    assert info["test"]["n"] == 2 and info["inference_precision"] == "fp32"
    refined, cut = runtime.load_model(args.out / "enhanced/model.pt", "cpu")
    updated = runtime.predict(refined, bank, indices["val"], args.batch_size)
    assert not np.array_equal(updated, val)
    assert info["parent_sha256"] and cut == select_threshold(labels["val"], updated)
    torch.save(dict(schema=("wrong-encoder",)), path)
    with pytest.raises(ValueError, match="feature version"):
        runtime.load_model(path, "cpu")
    torch.save(dict(schema=runtime.SCHEMA, threshold=float("nan")), path)
    with pytest.raises(ValueError, match="threshold"):
        runtime.load_model(path, "cpu")
