"""Read one public ESIBank BRENDA all_split fold for sequence–substrate scoring.

The CSV columns enzyme and reaction are zero-based *row indices*. Multiple
rows can resolve to the same sequence or the same substrate. A split by ID
alone is therefore insufficient for a double-cold evaluation.
"""

from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re

import pandas as pd
from rdkit import Chem, rdBase


def normalize_sequence(s: str) -> str:
    """Keep ESM's special residues; never truncate a protein to fit."""
    if not isinstance(s, str) or not s.isascii():
        raise ValueError("Expected a protein sequence")
    sequence = s.strip().upper().removesuffix("*")
    if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYBXZOU]{1,1022}", sequence):
        raise ValueError("Expected 1–1022 ESM residues without gaps or internal stops")
    return sequence


def canonical_smiles(s: str) -> str:
    """Use the whole substrate, preserving stereochemistry, charge and fragments."""
    if not isinstance(s, str) or not s.strip() or re.search(r"\s", s.strip()):
        raise ValueError("Expected a single substrate SMILES without a name")
    mol = Chem.MolFromSmiles(s.strip())
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Invalid substrate SMILES")
    for atom in mol.GetAtoms():
        if not atom.GetAtomicNum():
            raise ValueError("Unresolved substrate atom")
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def _normalize_lookup(values, normalize):
    # Normalize distinct values only. Keep the original table's row numbering.
    lookup = {}
    for value in values.unique():
        try:
            lookup[value] = normalize(value)
        except ValueError:
            lookup[value] = None
    return values.map(lookup)


def _indices(values, size, column):
    if not values.str.fullmatch("[0-9]+").all():
        raise ValueError(f"Expected nonnegative integer {column} indices")
    indices = values.astype("int64")
    if (indices >= size).any():
        raise ValueError(f"Out-of-range {column} index")
    return indices


def prepare(root: Path, fold: int = 0) -> tuple[dict[str, pd.DataFrame], dict]:
    """Reserve test identities before validation and both before training.

    Exclusion keys depend only on the held-out inputs, never their labels.
    Conflicting labels within a split invalidate the whole pair; otherwise
    retain one observation. No EC, difficulty, pose index or row ID is a feature.
    """
    if type(fold) is not int or fold not in range(4):
        raise ValueError("Expected an ESIBank fold in 0..3")
    root = Path(root)
    hashes = {}

    def read(name, columns):
        raw = (root / name).read_bytes()
        hashes[name] = sha256(raw).hexdigest()
        # Blank lookup rows are invalid entries, not permission to renumber IDs.
        return pd.read_csv(BytesIO(raw), dtype=str, keep_default_na=False,
                           skip_blank_lines=False, usecols=columns)

    sequences = read("enzymes.csv", ["sequences"])["sequences"]
    substrates = read("reaction_smiles.csv", ["substrates"])["substrates"]
    if (root / "reaction.csv").exists():
        if not read("reaction.csv", ["substrates"])["substrates"].equals(substrates):
            raise ValueError("reaction.csv substrate row order disagrees with reaction_smiles.csv")
    sequences = _normalize_lookup(sequences, normalize_sequence)
    substrates = _normalize_lookup(substrates, canonical_smiles)

    reserved_seq, reserved_sub = set(), set()
    splits, counts = {}, {}
    pair = ["sequence", "smiles"]
    for split, source in (("test", "testing"), ("val", "val"), ("train", "training")):
        raw = read(f"all_split/{source}_datas_{fold}.csv", ["enzyme", "reaction", "label"])
        if not raw.label.isin(["0", "1"]).all():
            raise ValueError(f"Invalid binary label in {split}")
        frame = pd.DataFrame({
            "sequence": _indices(raw.enzyme, len(sequences), "enzyme").map(sequences),
            "smiles": _indices(raw.reaction, len(substrates), "reaction").map(substrates),
            "label": raw.label.astype("int64"),
        })
        # Reserve even the usable half of a malformed or contradictory pair:
        # no training choice should depend on held-out label consistency.
        seq_keys = set(frame.sequence.dropna())
        sub_keys = set(frame.smiles.dropna())
        valid = frame.dropna()
        by_pair = valid.groupby(pair, sort=False).label
        conflict = by_pair.transform("nunique").gt(1)
        unique = valid.loc[~conflict].drop_duplicates(pair)
        seen_seq = unique.sequence.isin(reserved_seq)
        seen_sub = unique.smiles.isin(reserved_sub)
        result = unique.loc[~(seen_seq | seen_sub)].reset_index(drop=True)
        if result.empty:
            raise ValueError(f"No usable independent pairs left in {split}")
        reserved_seq.update(seq_keys)
        reserved_sub.update(sub_keys)
        splits[split] = result
        counts[split] = {
            "raw_rows": len(raw),
            "invalid_sequence_rows": int(frame.sequence.isna().sum()),
            "invalid_smiles_rows": int(frame.smiles.isna().sum()),
            "invalid_rows": len(frame) - len(valid),
            "conflicting_pairs": len(valid.loc[conflict].drop_duplicates(pair)),
            "conflicting_rows": int(conflict.sum()),
            "duplicate_rows": len(valid) - int(conflict.sum()) - len(unique),
            "overlap_sequence_rows": int(seen_seq.sum()),
            "overlap_smiles_rows": int(seen_sub.sum()),
            "overlap_rows": len(unique) - len(result),
            "rows": len(result),
            "positives": int(result.label.sum()),
            "negatives": int(result.label.eq(0).sum()),
            "sequences": result.sequence.nunique(),
            "substrates": result.smiles.nunique(),
        }

    return {s: splits[s] for s in ("train", "val", "test")}, {
        "fold": fold, "rdkit_version": rdBase.rdkitVersion, "sha256": hashes, "splits": counts,
    }
