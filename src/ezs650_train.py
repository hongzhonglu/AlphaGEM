"""Train the two independent NC650 variants on identical, decontaminated pairs."""

import argparse
import copy
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import average_precision_score, roc_auc_score
from torch.nn.functional import binary_cross_entropy_with_logits

from .ezs_nc_esibank import prepare_esibank
from .ezs_nc_train import metrics, select_threshold
from .ezs650_model import ResidueAtom, VARIANTS
from .ezs650_runtime import SCHEMA, PairBank, load_model, predict
from .ezs650_cold import COHORT as COLD, ColdTables


def published_lr(opt, epoch):
    """Zero-based warm-up, followed by the optimizer's AP-controlled learning rate."""
    if epoch <= 8:
        return 5e-6 + (3e-4 - 5e-6) * epoch / 8
    return opt.param_groups[0]["lr"]


def _write(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def fit(variant, bank, indices, labels, args, audit):
    init = getattr(args, "init", None)
    cold = args.cohort == COLD
    if cold and init is not None:
        raise ValueError("Double-cold evaluation requires a fresh classifier")
    origin = dict(variant=variant, cohort=args.cohort, fold=args.fold,
                  data_sha256=audit["sha256"])
    rng = np.random.default_rng(args.seed)
    torch.manual_seed(args.seed)
    if init is None:
        model = ResidueAtom(variant).to(bank.device)
        evaluated = model
        parent = None
    else:
        # A second training stage, not a restart of the original optimizer.
        model, _ = load_model(init, bank.device, expected=origin)
        evaluated = copy.deepcopy(model).requires_grad_(False)
        parent = hashlib.sha256(init.read_bytes()).hexdigest()
    directory = args.out / variant
    directory.mkdir(exist_ok=False)
    _write(directory / "data_audit.json", audit)
    cuda = bank.device.type == "cuda"
    opt = torch.optim.AdamW(model.parameters(), lr=3e-4, fused=cuda)
    patience = 6 if init is not None else 4
    schedule = "cosine-ema" if init is not None else "warmup"
    if cold:
        patience, schedule = 60, "released-plateau"
        scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
            opt, mode="max", patience=10, factor=0.5, min_lr=5e-6)
    targets = torch.as_tensor(labels["train"], device=bank.device, dtype=torch.float32)
    path = directory / "model.pt"
    history, best = [], -1.0
    for epoch in range(1, args.epochs + 1):
        started = time.monotonic()
        # Warm up the attention head, leaving both pretrained encoders frozen.
        if cold:
            lr = published_lr(opt, epoch - 1)
        elif init is None:
            lr = 6e-6 + (3e-4 - 6e-6) * min(1., epoch / 8)
        else:
            progress = (epoch - 1) / max(1, args.epochs - 1)
            lr = 6e-6 + 0.5 * (2e-4 - 6e-6) * (1 + math.cos(math.pi * progress))
        for group in opt.param_groups:
            group["lr"] = lr
        model.train()
        loss_sum = torch.zeros((), device=bank.device)
        count = 0
        for ids, batch in bank.batches(indices["train"], args.batch_size, rng):
            opt.zero_grad(set_to_none=True)
            with torch.autocast("cuda", dtype=torch.bfloat16, enabled=cuda):
                logits = model(*batch)
                loss = binary_cross_entropy_with_logits(logits, targets[ids])
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 8.)
            opt.step()
            if init is not None:
                # Smooth updates across length buckets. Only the running mean is
                # evaluated and serialized. Neither encoder contains trainable state.
                with torch.no_grad():
                    for mean, current in zip(evaluated.parameters(), model.parameters()):
                        mean.lerp_(current, 0.005)
            loss_sum += loss.detach() * len(ids)
            count += len(ids)
        if count != len(targets) or not torch.isfinite(loss_sum):
            raise ValueError("Incomplete training pass or invalid loss")
        val = predict(evaluated, bank, indices["val"], args.batch_size,
                      mixed=not cold, logits=cold)
        ap = float(average_precision_score(labels["val"], val))
        if cold:
            scheduler.step(ap)
        history.append(dict(epoch=epoch, lr=lr, loss=float(loss_sum / count), val_ap=ap,
                            val_auroc=float(roc_auc_score(labels["val"], val)),
                            seconds=round(time.monotonic() - started, 2)))
        _write(directory / "history.json", history)
        print(variant, history[-1], flush=True)
        if ap > best:
            best, selected = ap, epoch
            checkpoint = dict(schema=SCHEMA, seed=args.seed, epoch=epoch,
                              threshold=select_threshold(labels["val"], torch.from_numpy(val).sigmoid().numpy()
                                                         if cold else val),
                              state_dict={k: v.cpu() for k, v in evaluated.state_dict().items()},
                              parent_sha256=parent, **origin)
            torch.save(checkpoint, path.with_suffix(".tmp"))
            path.with_suffix(".tmp").replace(path)
        elif epoch - selected >= patience:
            break
    return dict(selected_epoch=selected, history=history, variant=variant, seed=args.seed,
                features=list(SCHEMA), batch_size=args.batch_size, max_epochs=args.epochs,
                cohort=args.cohort, fold=args.fold, torch=torch.__version__, device=args.device,
                parent_sha256=parent, schedule=schedule,
                checkpoint_sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def finalize(directory, report, bank, indices, parts):
    """Recalibrate the selected head at deployment precision, without fitting."""
    path = directory / "model.pt"
    if hashlib.sha256(path.read_bytes()).hexdigest() != report["checkpoint_sha256"]:
        raise ValueError("Training checkpoint has changed")
    model, _ = load_model(path, bank.device)
    threshold = None
    for name in ("val", "test"):
        pred = predict(model, bank, indices[name], report["batch_size"])
        df = parts[name]
        labels = df.label.to_numpy()
        if name == "val":
            threshold = select_threshold(labels, pred)
            report["threshold"] = threshold
            report["inference_precision"] = "fp32"
            record = torch.load(path, weights_only=True, map_location="cpu")
            record.update(threshold=threshold, inference_precision="fp32")
            torch.save(record, path.with_suffix(".tmp"))
            path.with_suffix(".tmp").replace(path)
            report["checkpoint_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        report[name] = metrics(labels, pred, threshold)
        output = df.assign(sequence_sha256=df.sequence.map(
            lambda s: hashlib.sha256(s.encode()).hexdigest()), nc_score=pred.astype(float))
        output.drop(columns="sequence").to_csv(directory / f"{name}.csv", index=False)
    _write(directory / "metrics.json", report)


def run(args):
    if args.batch_size < 1 or args.epochs < 1:
        raise ValueError("Expected positive batch size and epochs")
    args.out.mkdir(parents=True, exist_ok=True)
    variants = VARIANTS if args.variant == "both" else [args.variant]
    if args.init is not None and len(variants) != 1:
        raise ValueError("--init requires a single --variant matching the checkpoint")
    for variant in variants:
        if (args.out / variant).exists():
            raise FileExistsError(args.out / variant)
    if args.cohort == COLD:
        if args.init is not None:
            raise ValueError("Cannot initialize a double-cold fold with another checkpoint")
        parts, audit = ColdTables(args.data).prepare(args.fold)
    else:
        parts, audit = prepare_esibank(args.data, args.cohort, args.fold)
    print(audit["splits"], flush=True)
    names = ("train", "val", "test")
    labels = {k: parts[k].label.to_numpy() for k in names}
    if any(len(np.unique(y)) != 2 for y in labels.values()):
        raise ValueError("Need both classes in each split")
    frame = pd.concat([parts[k][["sequence", "smiles"]] for k in names], ignore_index=True)
    bank = PairBank(frame, args.device, args.cache, args.resources, resident=args.resident)
    indices, start = {}, 0
    for name in names:
        indices[name] = np.arange(start, start + len(parts[name]))
        start += len(parts[name])
    print("Ready:", len(bank.plen), "proteins;", len(bank.alen), "substrates", flush=True)
    for variant in variants:
        report = fit(variant, bank, indices, labels, args, audit)
        report["resident"] = args.resident
        finalize(args.out / variant, report, bank, indices, parts)
        print(variant, "selected", report["selected_epoch"], report["test"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data", "out", "cache", "resources"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--variant", choices=(*VARIANTS, "both"), default="both")
    parser.add_argument("--init", type=Path,
                        help="Refine a same-variant, same-split NC650 checkpoint with cosine decay and EMA")
    parser.add_argument("--device", choices=("cuda", "cpu"), default="cpu")
    parser.add_argument("--resident", action="store_true",
                        help="Build the token tables directly on the training device to save host RAM")
    parser.add_argument("--cohort", choices=("paper-all", "cold-augmented", COLD), default="paper-all")
    parser.add_argument("--fold", type=int, default=0)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--epochs", type=int, help="Default: 200 for cold-seven, 14 otherwise")
    parser.add_argument("--seed", type=int, default=3407)
    args = parser.parse_args()
    if args.epochs is None:
        args.epochs = 200 if args.cohort == COLD else 14
    run(args)


if __name__ == "__main__":
    main()
