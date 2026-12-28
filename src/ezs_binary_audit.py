"""Offline classification checks on observed labels. No production annotation dependencies."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np


def _inputs(labels, scores):
    y = np.asarray(labels)
    x = np.asarray(scores, dtype=float)
    if y.ndim != 1 or y.size == 0 or y.shape != x.shape or not np.isin(y, [0, 1]).all():
        raise ValueError("Require one observed binary label per score")
    if not np.isfinite(x).all():
        raise ValueError("Missing or non-finite scores")
    return y.astype(int), x


def validation_cutoff(labels, scores):
    """Maximize validation F1 over distinct scores, with the stricter cutoff on ties."""
    y, x = _inputs(labels, scores)
    if y.min() == y.max():
        raise ValueError("Both classes are required in validation")
    order = np.argsort(-x)
    z = x[order]
    end = np.r_[z[:-1] != z[1:], True]
    f1 = 2 * y[order].cumsum()[end] / (y.sum() + np.flatnonzero(end) + 1)
    return float(z[end][f1.argmax()])


def binary_summary(labels, scores, cutoff):
    """Classify at a frozen cutoff. Undefined denominators are explicit, not zeros."""
    y, x = _inputs(labels, scores)
    if not math.isfinite(cutoff):
        raise ValueError("Require a finite validation cutoff")
    tn, fp, fn, tp = np.bincount(2 * y + (x >= cutoff), minlength=4).tolist()

    def rate(a, b):
        return a / b if b else None

    denominator = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return dict(n=len(y), positives=tp + fn, tp=tp, fp=fp, tn=tn, fn=fn,
                precision=rate(tp, tp + fp), recall=rate(tp, tp + fn),
                specificity=rate(tn, tn + fp), f1=rate(2 * tp, 2 * tp + fp + fn),
                mcc=rate(tp * tn - fp * fn, denominator))


def audit(path):
    """Require pair-level identity and explicit label provenance in each fold."""
    folds = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"fold", "split", "pair_id", "label", "label_source", "score"}
        if reader.fieldnames and len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("Repeated columns in the evaluation table")
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Required columns: " + ", ".join(sorted(required)))
        for i, row in enumerate(reader, 2):
            if None in row:
                raise ValueError(f"Unexpected extra columns on line {i}")
            fields = {k: (row[k] or "").strip() for k in required}
            if not all(fields.values()) or fields["label"] not in ("0", "1"):
                raise ValueError(f"Missing identity, score or observed binary label on line {i}")
            if fields["label_source"] not in ("assay", "published_binary"):
                raise ValueError(f"Invalid label source on line {i}")
            if fields["split"] not in ("val", "test"):
                raise ValueError(f"Invalid split on line {i}")
            fold = folds.setdefault(fields["fold"], {})
            if fields["pair_id"] in fold:
                raise ValueError(f"Duplicate or leaked pair within fold on line {i}")
            fold[fields["pair_id"]] = fields
    if not folds:
        raise ValueError("No observations")
    report = {}
    for fold, records in folds.items():
        if len({r["label_source"] for r in records.values()}) != 1:
            raise ValueError("Do not mix measured and published binary panels within one fold")

        def arrays(split):
            subset = [r for r in records.values() if r["split"] == split]
            return [int(r["label"]) for r in subset], [float(r["score"]) for r in subset]

        labels, scores = arrays("val")
        cutoff = validation_cutoff(labels, scores)
        report[fold] = dict(label_source=next(iter(records.values()))["label_source"],
                            validation_n=len(labels), cutoff=cutoff,
                            test=binary_summary(*arrays("test"), cutoff))
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args(argv)
    try:
        print(json.dumps(audit(args.csv), allow_nan=False, indent=2))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
