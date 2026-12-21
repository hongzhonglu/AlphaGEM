"""Train an independent sequence and SMILES classifier on ESIBank."""

import argparse
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import (average_precision_score, confusion_matrix,
                             precision_recall_curve, roc_auc_score)
import torch
from torch.nn import functional as F

from .ezs_nc_data import prepare
from .ezs_nc_esibank import COHORTS, prepare_esibank
from .ezs650_cold import COHORT as COLD, ColdTables
from .ezs_nc_model import Inputs, NCModel, load_model, metadata, scores


def select_threshold(y, pred):
    precision, recall, thresholds = precision_recall_curve(y, pred)
    f1 = 2 * precision * recall / np.maximum(precision + recall, 1e-12)
    # Prefer the stricter threshold when multiple operating points tie.
    idx = np.flatnonzero(f1[:-1] == f1[:-1].max())[-1]
    return float(thresholds[idx])


def metrics(y, pred, threshold):
    tn, fp, fn, tp = confusion_matrix(y, pred >= threshold, labels=[0, 1]).ravel().tolist()
    return dict(n=len(y), positives=tp + fn, prevalence=(tp + fn) / len(y),
                auroc=float(roc_auc_score(y, pred)),
                ap=float(average_precision_score(y, pred)),
                precision=tp / max(1, tp + fp), recall=tp / max(1, tp + fn),
                f1=2 * tp / max(1, 2 * tp + fp + fn), tp=tp, fp=fp, fn=fn, tn=tn)


def fit(inputs, train, val, train_labels, val_labels, epochs, batch_size):
    model = NCModel().to(inputs.device)
    ids = train[:, 0].unique()
    # Estimate scaling from each distinct training protein exactly once.
    std, mean = torch.std_mean(inputs.protein.index_select(0, ids), dim=(0, 1))
    model.mean.copy_(mean)
    model.std.copy_(std.clamp_min(1e-5))
    y = torch.tensor(train_labels, device=inputs.device, dtype=torch.float)
    opt = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=0.02)
    history = []
    best = -1
    for epoch in range(1, epochs + 1):
        model.train()
        running = torch.zeros((), device=inputs.device)
        for ids in torch.randperm(len(y), device=inputs.device).split(batch_size):
            protein, molecule = inputs.batch(train[ids])
            logits = model(protein, molecule)
            loss = F.binary_cross_entropy_with_logits(logits, y[ids])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            opt.step()
            running += loss.detach() * len(ids)
        pred = scores(model, inputs, val)
        ap = float(average_precision_score(val_labels, pred))
        record = dict(epoch=epoch, loss=float(running / len(y)), val_ap=ap,
                      val_auroc=float(roc_auc_score(val_labels, pred)))
        print(record, flush=True)
        history.append(record)
        if ap > best:
            best = ap
            best_epoch = epoch
            weights = copy.deepcopy(model.state_dict())
            threshold = select_threshold(val_labels, pred)
        elif epoch - best_epoch >= 4:
            break
    return dict(state_dict={k: v.cpu() for k, v in weights.items()}, features=metadata(),
                threshold=threshold, epoch=best_epoch), history


def _write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def run(args):
    if args.epochs < 1 or args.batch_size < 1:
        raise ValueError("Expected positive epoch and batch counts")
    args.out.mkdir(parents=True, exist_ok=False)
    if args.cohort == "brenda-cold":
        splits, audit = prepare(args.data, args.fold)
    elif args.cohort == COLD:
        splits, audit = ColdTables(args.data).prepare(args.fold)
    else:
        splits, audit = prepare_esibank(args.data, args.cohort, args.fold)
    _write_json(args.out / "data_audit.json", audit)
    print(audit["splits"], flush=True)
    if any(df.label.nunique() != 2 for df in splits.values()):
        raise ValueError("Both labels required per split")
    keys = ["train", "val", "test"]
    pairs = pd.concat([splits[s][["sequence", "smiles"]] for s in keys], ignore_index=True)
    inputs = Inputs(pairs, args.device, args.cache)
    rows = dict(zip(keys, inputs.rows.split([len(splits[s]) for s in keys])))
    train_y = splits["train"].label.to_numpy()
    val_y = splits["val"].label.to_numpy()
    # An ESM cache miss can consume random numbers while initializing the encoder.
    torch.manual_seed(args.seed)
    if args.device == "cuda":
        torch.set_float32_matmul_precision("high")
    checkpoint, history = fit(inputs, rows["train"], rows["val"], train_y, val_y,
                              args.epochs, args.batch_size)
    checkpoint.update(fold=args.fold, seed=args.seed, data_sha256=audit["sha256"],
                      cohort=args.cohort)
    path = args.out / "model.pt"
    torch.save(checkpoint, path)
    model, threshold = load_model(path, args.device)
    report = dict(features=metadata(), seed=args.seed, fold=args.fold, cohort=args.cohort,
                  batch_size=args.batch_size, max_epochs=args.epochs, history=history,
                  selected_epoch=checkpoint["epoch"], threshold=threshold,
                  checkpoint_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                  torch=torch.__version__, device=args.device,
                  encoder_precision="fp16" if args.device == "cuda" else "fp32")
    for name in ("val", "test"):
        frame = splits[name]
        pred = scores(model, inputs, rows[name])
        report[name] = metrics(frame.label, pred, threshold)
        result = frame.assign(sequence_sha256=frame.sequence.map(
            lambda s: hashlib.sha256(s.encode()).hexdigest()), nc_score=pred)
        result.drop(columns="sequence").to_csv(args.out / f"{name}.csv", index=False)
    _write_json(args.out / "metrics.json", report)
    print(json.dumps(report, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--cohort", choices=("brenda-cold", COLD, *COHORTS), default="brenda-cold")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--fold", type=int, default=0)
    parser.add_argument("--epochs", type=int, default=20)
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--seed", type=int, default=20261221)
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
