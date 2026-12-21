"""Validation of the ESIBank controls on small, disjoint local ID spaces."""

import pandas as pd
import pytest

from src import ezs_nc_esibank as bank


def _family(path, sequences, smiles, sets):
    (path / "random_split").mkdir(parents=True)
    pd.DataFrame({"sequences": sequences}).to_csv(path / "enzymes.csv", index=False)
    ligands = pd.DataFrame({"substrates": smiles})
    if path.name == "brenda":
        ligands.to_csv(path / "reaction_smiles.csv", index=False)
    else:
        for name in ("reactions", "substrates"):
            ligands.to_csv(path / (name + ".csv"), index=False)
    for key, rows in zip(("training", "val", "testing"), sets):
        df = pd.DataFrame(rows, columns=["enzyme", "reaction", "label", "structure_index"])
        df.to_csv(path / "random_split" / f"{key}_datas_0.csv", index=False)


def test_common_holdouts_local_indices_and_reserved_pairs(tmp_path, monkeypatch):
    monkeypatch.setattr(bank, "S2", {"brenda": (2, 3, 2, 1), "halogenase": (2, 2, 2, 2)})
    _family(tmp_path / "brenda", ["MA", "MC"], ["CO", "CN", "C"],
            [[(0, 0, 1, 0), (1, 0, 1, -1)], [(1, 1, 0, 1)], [(0, 2, 1, 2)]])
    _family(tmp_path / "small_family" / "halogenase", ["MT", "MA"], ["OC", "N"],
            [[(0, 0, 1, 0)], [(1, 0, 0, 1)], [(0, 1, 1, 2), (0, 0, 0, 3)]])
    reference, _ = bank.prepare_esibank(tmp_path, "paper-brenda")
    full, audit = bank.prepare_esibank(tmp_path, "paper-all")
    assert list(reference["train"].sequence) == ["MA"]
    assert list(full["train"].sequence) == ["MA", "MT"]
    assert audit["exclusions"]["val"]["reserved"] == 1
    assert audit["exclusions"]["test"]["reserved"] == 1
    for part in ("val", "test"):
        pd.testing.assert_frame_equal(full[part], reference[part])
    with pytest.raises(ValueError, match="fold 0"):
        bank.prepare_esibank(tmp_path, "paper-all", 1)


def test_cold_augmentation_excludes_either_entity_and_preserves_benchmark(tmp_path, monkeypatch):
    monkeypatch.setattr(bank, "S2", {"halogenase": (3, 3, 3, 2)})
    _family(tmp_path / "small_family" / "halogenase", ["MC", "MD", "ME"], ["CC", "OC", "N"],
            [[(0, 0, 1, 0), (1, 1, 0, 1), (2, 2, 1, 2)], [(1, 2, 0, 3)], [(2, 1, 1, 4)]])
    root = tmp_path / "brenda"
    (root / "all_split").mkdir(parents=True)
    (root / "enzymes.csv").write_text("sequences\nMA\nMC\nMT\n")
    (root / "reaction_smiles.csv").write_text("substrates\nO\nCN\nCO\n")
    for i, key in enumerate(("training", "val", "testing")):
        (root / "all_split" / f"{key}_datas_2.csv").write_text(
            f"enzyme,reaction,label\n{i},{i},{int(i == 1)}\n")
    before, _ = bank.prepare(root, 2)
    after, audit = bank.prepare_esibank(tmp_path, "cold-augmented", 2)
    for part in ("val", "test"):
        pd.testing.assert_frame_equal(before[part], after[part])
    assert audit["exclusions"]["protected_extra_rows"] == 2
    assert list(after["train"].sequence) == ["MA", "ME"]
