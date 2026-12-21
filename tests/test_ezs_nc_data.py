"""Protect the held-out split by identity, not just by published numeric IDs."""

import json
from itertools import combinations

import pandas as pd
import pytest

from src.ezs_nc_data import canonical_smiles, normalize_sequence, prepare


def _write_pairs(root, name, rows):
    pd.DataFrame(rows, columns=["enzyme", "reaction", "label"]).to_csv(
        root / "all_split" / f"{name}_datas_0.csv", index=False,
    )


@pytest.fixture
def bank(tmp_path):
    (tmp_path / "all_split").mkdir()
    (tmp_path / "enzymes.csv").write_text(
        "sequences\nMA\nma*\nMC\nMD\nME\nMF\nMG\nMH\nMI\nMP\nMT\n\nMN\n"
    )
    (tmp_path / "reaction_smiles.csv").write_text(
        "substrates\nCO\nOC\nCN\nNC\nCC\nCCC\nCCO\nOCC\nC[C@H](O)F\nC[C@@H](O)F\nNCC\n*\n"
    )
    _write_pairs(tmp_path, "testing", [(0, 0, 1), (1, 1, 1), (2, 2, 0), (2, 3, 1)])
    _write_pairs(tmp_path, "val", [(3, 1, 0), (1, 4, 1), (4, 5, 1), (5, 9, 0)])
    _write_pairs(tmp_path, "training", [
        (2, 6, 1), (6, 3, 1), (4, 6, 1), (6, 5, 1),  # Held-out identity on one side.
        (7, 6, 0), (7, 7, 0), (8, 8, 1),            # Equivalent spellings; stereoisomer.
        (9, 10, 0), (9, 10, 1), (10, 11, 1), (11, 4, 1),
        (12, 10, 1),  # Index after blank row.
    ])
    return tmp_path


def test_reserve_entities_even_if_held_out_labels_conflict(bank):
    splits, audit = prepare(bank)
    json.dumps(audit, allow_nan=False)
    for left, right in combinations(splits.values(), 2):
        for key in ("sequence", "smiles"):
            assert set(left[key]).isdisjoint(right[key])
    assert list(splits["train"].itertuples(index=False, name=None)) == [
        ("MH", "CCO", 0), ("MI", "C[C@H](O)F", 1), ("MN", "CCN", 1),
    ]
    assert audit["splits"]["val"]["overlap_rows"] == 2
    train = audit["splits"]["train"]
    assert train["invalid_rows"] == 2
    assert train["conflicting_pairs"] == 1
    assert train["duplicate_rows"] == 1
    assert train["overlap_rows"] == 4
    for s in audit["splits"].values():
        assert sum(s[k] for k in ("invalid_rows", "conflicting_rows", "duplicate_rows",
                                  "overlap_rows", "rows")) == s["raw_rows"]

    # Change labels (including whether MC is conflicted) without changing inputs.
    _write_pairs(bank, "testing", [(0, 0, 0), (1, 1, 0), (2, 2, 1), (2, 3, 1)])
    altered, second = prepare(bank)
    assert audit["sha256"] != second["sha256"]
    for key in ("train", "val"):
        pd.testing.assert_frame_equal(splits[key], altered[key])


def test_malformed_indices_or_label_cannot_become_valid_pairs(bank):
    for row in [(-1, 1, 1), (4, 99, 0), (1, 1, 2)]:
        _write_pairs(bank, "training", [row, (7, 6, 0)])
        with pytest.raises(ValueError):
            prepare(bank)
    (bank / "reaction.csv").write_text("substrates\nO\n")
    with pytest.raises(ValueError, match="row order"):
        prepare(bank)


def test_inference_input_normalization():
    assert normalize_sequence("mUBXZ*") == "MUBXZ"
    for s in ("", "A" * 1023, "AG*P", "M--T", "AJ"):
        with pytest.raises(ValueError):
            normalize_sequence(s)
    assert canonical_smiles("[CH3:1]O.[Na+]") == canonical_smiles("[Na+].OC")
    for s in ("", "C*", "CCO ethanol", "C1"):
        with pytest.raises(ValueError):
            canonical_smiles(s)
