"""ESIBank Table S2 cohort and controlled comparisons for the no-complex baseline."""

from hashlib import sha256
from io import BytesIO
from pathlib import Path

import pandas as pd
from rdkit import rdBase

from .ezs_nc_data import (_indices, _normalize_lookup, canonical_smiles,
                          normalize_sequence, prepare)

# Supplementary Table S2: used enzyme IDs, used reaction IDs, positives, negatives.
# These are input checks, NOT counts of unique sequences or molecular structures.
S2 = {
    "brenda": (7070, 33265, 24545, 233516),
    "Duf": (161, 17, 274, 2463),
    "Esterase": (146, 96, 3076, 10940),
    "Gt_acceptor": (55, 104, 1019, 3995),
    "Nitrilase": (18, 38, 85, 599),
    "Phosphatase": (218, 165, 5424, 30546),
    "Thiolase": (73, 15, 550, 545),
    "halogenase": (383, 717, 1285, 4921),
}
COHORTS = ("paper-brenda", "paper-six", "paper-all", "cold-augmented")
PAIR = ["sequence", "smiles"]


def _read_family(root, family, hashes):
    directory = root / "brenda" if family == "brenda" else root / "small_family" / family

    def read(name, cols):
        path = directory / name
        raw = path.read_bytes()
        hashes[str(path.relative_to(root))] = sha256(raw).hexdigest()
        return pd.read_csv(BytesIO(raw), usecols=cols, keep_default_na=False, dtype=str,
                           skip_blank_lines=False)

    enzymes = read("enzymes.csv", ["sequences"]).sequences
    if family == "brenda":
        ligands = read("reaction_smiles.csv", ["substrates"]).substrates
    else:
        ligands = read("substrates.csv", ["substrates"]).substrates
        if not ligands.equals(read("reactions.csv", ["substrates"]).substrates):
            raise ValueError(f"Substrate lookup mismatch for {family}")
    cols = ["enzyme", "reaction", "label", "structure_index"]
    rows = pd.concat([
        read(f"random_split/{prefix}_datas_0.csv", cols).assign(split=name)
        for name, prefix in (("train", "training"), ("val", "val"), ("test", "testing"))
    ], ignore_index=True)
    if not rows.label.isin(["0", "1"]).all() or not rows.structure_index.str.fullmatch(
        r"-?\d+"
    ).all():
        raise ValueError(f"Invalid label or index in {family}")
    rows["enzyme"] = _indices(rows.enzyme, len(enzymes), "enzyme")
    rows["reaction"] = _indices(rows.reaction, len(ligands), "reaction")
    rows["label"] = rows.label.astype(int)
    # Cohort filter only. Do not pass the index, EC or positive_reactions to the head.
    selected = rows.loc[rows.structure_index.astype(int) >= 0].copy()
    n_pos = int(selected.label.sum())
    observed = (selected.enzyme.nunique(), selected.reaction.nunique(),
                n_pos, len(selected) - n_pos)
    if observed != S2[family]:
        raise ValueError(f"{family} does not match Table S2: {observed}")
    selected["sequence"] = selected.enzyme.map(_normalize_lookup(enzymes, normalize_sequence))
    selected["smiles"] = selected.reaction.map(_normalize_lookup(ligands, canonical_smiles))
    selected["family"] = family
    counts = dict(raw=len(rows), selected=len(selected), positives=n_pos,
                  invalid=int(selected[PAIR].isna().any(axis=1).sum()))
    return selected[PAIR + ["label", "family", "split"]].dropna(), counts


def _disjoint_pairs(pool):
    """Freeze one evaluation set for all arms, independent of which training sources are used."""
    reserved = set()
    result, audit = {}, {}
    for split in ("train", "val", "test"):
        raw = pool.loc[pool.split == split].drop(columns="split")
        conflicts = raw.groupby(PAIR, sort=False).label.transform("nunique").gt(1)
        unique = raw.loc[~conflicts].drop_duplicates(PAIR)
        keys = pd.MultiIndex.from_frame(unique[PAIR])
        seen = keys.isin(reserved) if reserved else [False] * len(keys)
        kept = unique.loc[~pd.Series(seen, index=unique.index)].reset_index(drop=True)
        # Even a conflicting training pair must not re-enter validation or test.
        reserved.update(raw[PAIR].itertuples(index=False, name=None))
        audit[split] = dict(valid=len(raw), conflicts=int(conflicts.sum()),
                            duplicates=len(raw) - int(conflicts.sum()) - len(unique),
                            reserved=int(sum(seen)), kept=len(kept))
        result[split] = kept
    return result, audit


def prepare_esibank(root, cohort, fold=0):
    if cohort not in COHORTS or type(fold) is not int or fold not in range(4):
        raise ValueError("Unknown ESIBank cohort or fold")
    if fold and cohort != "cold-augmented":
        raise ValueError("Table S2 random-split controls use fold 0 only")
    root = Path(root)
    hashes, counts, frames = {}, {}, []
    for name in S2:
        if cohort == "cold-augmented" and name == "brenda":
            continue
        frame, counts[name] = _read_family(root, name, hashes)
        frames.append(frame)
    splits, exclusions = _disjoint_pairs(pd.concat(frames, ignore_index=True))
    if cohort == "cold-augmented":
        # Keep the original BRENDA double-cold validation and test intact.
        # Across all four BRENDA folds the same extra pool (family random
        # fold 0 training only) is used before excluding either held-out entity.
        extra = splits["train"]
        splits, base = prepare(root / "brenda", fold)
        hashes.update({f"brenda/{k}": v for k, v in base["sha256"].items()})
        # Avoid reusing either entity in *any* raw BRENDA holdout, including conflicts.
        protected = pd.concat([pd.read_csv(root / "brenda" / "all_split" / f"{s}_datas_{fold}.csv",
                                           usecols=["enzyme", "reaction"])
                               for s in ("testing", "val")])
        seq = pd.read_csv(root / "brenda/enzymes.csv", keep_default_na=False, skip_blank_lines=False)
        sub = pd.read_csv(root / "brenda/reaction_smiles.csv", keep_default_na=False,
                          skip_blank_lines=False)
        seen_seq = _normalize_lookup(seq.sequences, normalize_sequence).iloc[protected.enzyme.unique()]
        seen_sub = _normalize_lookup(sub.substrates, canonical_smiles).iloc[protected.reaction.unique()]
        keep = ~(extra.sequence.isin(seen_seq) | extra.smiles.isin(seen_sub))
        counts["brenda_all_split"] = base["splits"]
        exclusions["protected_extra_rows"] = int((~keep).sum())
        train = pd.concat([splits["train"].assign(family="brenda"), extra.loc[keep]],
                          ignore_index=True)
        conflict = train.groupby(PAIR, sort=False).label.transform("nunique").gt(1)
        exclusions["combined_train_conflicts"] = int(conflict.sum())
        splits["train"] = train.loc[~conflict].drop_duplicates(PAIR).reset_index(drop=True)
    elif cohort == "paper-brenda":
        splits["train"] = splits["train"].loc[splits["train"].family == "brenda"]
    elif cohort == "paper-six":
        splits["train"] = splits["train"].loc[splits["train"].family != "halogenase"]
    sizes = {}
    for key, frame in splits.items():
        sizes[key] = dict(rows=len(frame), positives=int(frame.label.sum()),
                          sources=frame.family.value_counts().to_dict() if "family" in frame
                          else {"brenda": len(frame)})
    return splits, dict(fold=fold, cohort=cohort, rdkit_version=rdBase.rdkitVersion,
                        sha256=hashes, source_counts=counts, exclusions=exclusions, splits=sizes)
