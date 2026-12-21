"""Verify four independent cold-seven runs, then report per-fold and macro metrics."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from .ezs650_cold import COHORT, ColdTables
from .ezs_nc_eval import evaluate
from .ezs_nc_train import metrics, select_threshold


FIELDS = ["sequence_sha256", "smiles", "label", "family"]
METRICS = ["auroc", "ap", "precision", "recall", "f1", "prevalence"]


def align(path, part):
    """Require exactly the expected test rows, including each pair's source."""
    observed = pd.read_csv(path, keep_default_na=False, float_precision="round_trip")
    expected = part.assign(sequence_sha256=part.sequence.map(
        lambda s: sha256(s.encode("ascii")).hexdigest()))[FIELDS]
    if len(observed) != len(expected) or observed.duplicated(FIELDS[:2]).any():
        raise ValueError(f"Missing or repeated pairs in {path}")
    merged = expected.merge(observed[FIELDS + ["nc_score"]], on=FIELDS, how="left", validate="1:1")
    if not merged.nc_score.between(0, 1).all():
        raise ValueError(f"Invalid scores or mismatched identities in {path}")
    # The legacy NC head writes float32 probabilities using short decimals.
    merged["nc_score"] = merged.nc_score.astype(np.float32)
    return merged


def by_source(frame, cutoff):
    result = {}
    for source, rows in frame.groupby("family"):
        if rows.label.nunique() == 2:
            result[source] = metrics(rows.label.to_numpy(), rows.nc_score.to_numpy(), cutoff)
        else:
            result[source] = dict(n=len(rows), positives=int(rows.label.sum()),
                                  auroc=None, ap=None, reason="single_class")
    return result


def verify_checkpoint(path, report, audit):
    """Bind the actual weight file to the recorded split and operating point."""
    if sha256(path.read_bytes()).hexdigest() != report["checkpoint_sha256"]:
        raise ValueError(f"Wrong checkpoint: {path}")
    state = torch.load(path, map_location="cpu", weights_only=True)
    expected = dict(cohort=COHORT, fold=audit["fold"], seed=report["seed"],
                    data_sha256=audit["sha256"], epoch=report["selected_epoch"],
                    threshold=report["threshold"])
    if "variant" in report:
        expected.update(variant=report["variant"], schema=tuple(report["features"]),
                        parent_sha256=None, inference_precision="fp32")
    else:
        expected["features"] = report["features"]
    for key, value in expected.items():
        if key not in state or state[key] != value:
            raise ValueError(f"Checkpoint {key} mismatch: {path}")


def audit_fold(data, tables, run, fold):
    parts, expected = tables.prepare(fold)
    audit = json.loads((run / "data_audit.json").read_text())
    report = json.loads((run / "metrics.json").read_text())
    if (audit != expected or report["cohort"] != COHORT or report["fold"] != fold
            or report.get("parent_sha256") is not None):
        raise ValueError(f"Wrong cold split or training provenance: {run}")
    verify_checkpoint(run / "model.pt", report, audit)
    best = max(report["history"], key=lambda record: record["val_ap"])
    if best["epoch"] != report["selected_epoch"]:
        raise ValueError(f"Not the validation AP maximum: {run}")
    val = align(run / "val.csv", parts["val"])
    cutoff = select_threshold(val.label.to_numpy(), val.nc_score.to_numpy())
    if cutoff != report["threshold"]:
        raise ValueError(f"Not a validation F1 threshold: {run}")
    test = align(run / "test.csv", parts["test"])
    scores = metrics(test.label.to_numpy(), test.nc_score.to_numpy(), cutoff)
    if any(not np.isclose(report["test"][k], v, atol=1e-7, rtol=0) for k, v in scores.items()):
        raise ValueError(f"Cannot reproduce test metrics: {run}")
    protocol = {k: report.get(k) for k in ("variant", "seed", "features", "schedule",
                                          "batch_size", "max_epochs")}
    return dict(fold=fold, epoch=best["epoch"], threshold=cutoff, test=scores, protocol=protocol,
                within_ec=evaluate(data, run), sources=by_source(test, cutoff),
                checkpoint_sha256=report["checkpoint_sha256"])


def summarize(data, runs):
    if len(runs) != 4:
        raise ValueError("Expected fold directories 0, 1, 2, 3 in order")
    tables = ColdTables(data)
    folds = [audit_fold(data, tables, run, fold) for fold, run in enumerate(runs)]
    if any(f["protocol"] != folds[0]["protocol"] for f in folds):
        raise ValueError("Cannot aggregate different training protocols")
    if len({f["checkpoint_sha256"] for f in folds}) != 4:
        raise ValueError("Expected four independently trained checkpoints")
    values = {m: [f["test"][m] for f in folds] for m in METRICS}
    values["within_ec"] = [f["within_ec"]["concordance"] for f in folds]
    macro = {k: dict(mean=float(np.mean(v)), sample_sd=float(np.std(v, ddof=1)))
             for k, v in values.items()}
    return dict(cohort=COHORT, total_evaluations=sum(f["test"]["n"] for f in folds),
                macro=macro, folds=folds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--runs", type=Path, nargs=4, required=True,
                        help="Four output directories, in fold order")
    parser.add_argument("--output", type=Path, required=True)
    options = parser.parse_args()
    summary = summarize(options.data, options.runs)
    with options.output.open("x", encoding="utf-8") as handle:
        handle.write(json.dumps(summary, allow_nan=False, indent=2) + "\n")
    print(json.dumps(summary["macro"]))
