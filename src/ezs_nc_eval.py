"""Check post-training rankings within fixed enzymes and ECs, without refitting."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .ezs_nc_data import canonical_smiles, normalize_sequence


def concordance(pairs):
    """Probability of ranking a positive above a negative for the same enzyme and EC."""
    group_means = []
    wins = comparisons = 0
    for _, group in pairs.groupby(["sequence_sha256", "ecnumber"]):
        pos = group.loc[group.label.eq(1), "nc_score"].to_numpy()
        neg = group.loc[group.label.eq(0), "nc_score"].to_numpy()
        if not len(pos) or not len(neg):
            continue
        neg.sort()
        # Each tie counts half; do not materialize a quadratic matrix.
        points = 0.5 * (np.searchsorted(neg, pos, side="left").sum() +
                        np.searchsorted(neg, pos, side="right").sum())
        n = len(pos) * len(neg)
        group_means.append(float(points / n))
        comparisons += n
        wins += float(points)
    if comparisons == 0:
        raise ValueError("No evaluated enzyme–EC group has both labels")
    return dict(groups=len(group_means), comparisons=comparisons,
                concordance=wins / comparisons, group_mean=float(np.mean(group_means)))


def evaluate(data, run):
    audit = json.loads((run / "data_audit.json").read_text())
    fold = audit["fold"]
    cohort = audit.get("cohort", "brenda-cold")
    prefix = "" if cohort == "brenda-cold" else "brenda/"
    random_split = cohort.startswith("paper-")
    indexed = random_split or cohort == "cold-seven"
    scheme = "random_split" if random_split else "all_split"
    data = data / prefix
    split_file = f"{scheme}/testing_datas_{fold}.csv"
    for name in ("enzymes.csv", "reaction_smiles.csv", split_file):
        if hashlib.sha256((data / name).read_bytes()).hexdigest() != audit["sha256"][prefix + name]:
            raise ValueError(f"Wrong evaluation data: {name}")
    raw = pd.read_csv(data / split_file)
    if indexed:
        raw = raw.loc[raw.structure_index >= 0]
    raw = raw[raw.ecnumber.str.fullmatch(r"\d+\.\d+\.\d+\.\d+", na=False) &
              raw.ecnumber.eq(raw.fake_ecnumber)].copy()
    enzymes = pd.read_csv(data / "enzymes.csv", keep_default_na=False, skip_blank_lines=False)
    molecules = pd.read_csv(data / "reaction_smiles.csv", keep_default_na=False, skip_blank_lines=False)
    raw["sequence_sha256"] = raw.enzyme.map({
        i: hashlib.sha256(normalize_sequence(enzymes.sequences[i]).encode()).hexdigest()
        for i in raw.enzyme.unique()
    })
    raw["smiles"] = raw.reaction.map({
        i: canonical_smiles(molecules.substrates[i]) for i in raw.reaction.unique()
    })
    key = ["sequence_sha256", "smiles", "label"]
    unique = raw[key + ["ecnumber"]].drop_duplicates()
    unique = unique[~unique.duplicated(key, keep=False)]
    test = pd.read_csv(run / "test.csv", keep_default_na=False)
    if cohort == "cold-seven":
        from .ezs650_cold import prediction_digest
        if prediction_digest(test) != audit["splits"]["test"]["pair_sha256"]:
            raise ValueError("Cold test identities or labels differ from audit")
    if (len(test) != audit["splits"]["test"]["rows"] or test.duplicated(key[:2]).any()
            or not test.nc_score.between(0, 1).all() or not test.label.isin([0, 1]).all()):
        raise ValueError("Invalid saved test predictions")
    if indexed:
        test = test.loc[test.family == "brenda"]
    selected = test.merge(unique, on=key, validate="1:1")
    return dict(fold=fold, matched_rows=len(selected), **concordance(selected))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--run", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.data, args.run), indent=2))
