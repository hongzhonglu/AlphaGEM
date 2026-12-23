"""Compare direction-free aggregations on a fixed NC650 replay. Never write gene rules."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from math import fsum, log
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from src.agd_leaf import read_leaf_policy
from src.ec_specificity import content_digest, file_digest

METHODS = ("rescue", "all_max", "all_mean", "side", "rarity", "contrast", "tie_only")


def rows(path, sep=","):
    with path.open(encoding="utf-8-sig", newline="") as src:
        yield from csv.DictReader(src, delimiter=sep)


def load_scores(run, prior, manifest):
    scores, votes, owners = {}, {}, {}
    paths = []
    for archive, entry in manifest["archives"].items():
        path = prior / archive / "nc650_pairs.tsv"
        if file_digest(path) != entry["baseline"][path.name]:
            raise ValueError(f"Wrong pairs for {archive}")
        paths.append(path)
    thresholds = np.array([f["threshold"] for f in manifest["model"]["folds"]])
    for path in paths + [run / "extra.tsv"]:
        for row in rows(path, "\t"):
            pid = row["pair_id"]
            values = np.array([float(row[f"fold{i}"]) for i in range(4)])
            mean = float(row["mean_score"])
            vote = int(row["folds_above_cutoff"])
            owner = row["sequence_sha256"]
            if (pid != content_digest([owner, row["smiles"]])
                    or not np.isfinite(values).all() or not np.isfinite(mean)
                    or abs(mean - values.mean()) > 1e-8 or vote != (values >= thresholds).sum()
                    or abs(scores.setdefault(pid, mean) - mean) > 1e-5
                    or votes.setdefault(pid, vote) != vote):
                raise ValueError(f"Invalid score {pid}")
            owners[pid] = owner
    return scores, votes, owners


def mean(values):
    return fsum(values) / len(values)


def pool_group(group, scores):
    """Scores use no reference labels. All members have some input. Preserve ties."""
    frequency = Counter(p for row in group for p in row["full"])
    n = len(group)
    classes = defaultdict(list)
    for row in group:
        full, old = row["full"], row["base"]
        row["all_max"] = max(scores[p] for p in full)
        row["rescue"] = max(scores[p] for p in old or full)
        row["all_mean"] = mean([scores[p] for p in full])
        row["side"] = max(mean([scores[p] for p in side]) for side in row["sides"] if side)
        weights = {p: 1 + log(n / frequency[p]) for p in full}
        row["rarity"] = fsum(w * scores[p] for p, w in weights.items()) / fsum(weights.values())
        distinct = full - {p for p in full if frequency[p] == n}
        row["contrast"] = mean([scores[p] for p in distinct]) if distinct else None
        classes[row["rescue"]].append(row)
    # If a candidate loses all discriminating inputs do not demote it by assigning zero.
    if any(row["contrast"] is None for row in group):
        for row in group:
            row["contrast"] = row["all_mean"]
    for tied in classes.values():
        complete = all(r["full"] - r["base"] for r in tied)
        for row in tied:
            extra = row["full"] - row["base"]
            row["tie_only"] = (row["rescue"], mean([scores[p] for p in extra]) if complete else 0)


def edges(run, prior):
    manifest = json.loads((run / "manifest.json").read_text())
    for name, digest in manifest["sha256"].items():
        if file_digest(run / name) != digest:
            raise ValueError(f"Corrupt replay: {name}")
    scores, votes, owners = load_scores(run, prior, manifest)
    too_long = {}
    for arc, source in manifest["archives"].items():
        report = json.loads((prior / arc / "nc650_report.json").read_bytes())
        if report["sha256"] != source["baseline"]:
            raise ValueError(f"Archived report mismatch: {arc}")
        too_long[arc] = set(report["sequence_too_long"])
    with (run / "edges.jsonl").open() as src:
        for line in src:
            data = json.loads(line)
            base = [frozenset(s["old"].values()) for s in data["sides"]]
            sides = [b.union(s["extra"].values()) for b, s in zip(base, data["sides"])]
            old, full = frozenset.union(*base), frozenset.union(*sides)
            if any(owners[p] != data["sequence"] for p in full):
                raise ValueError("Wrong pair owner")
            yield dict(archive=data["archive"], gene=data["gene"], reaction=data["reaction"],
                       ecset=",".join(data["ecs"]), eligible=data["eligible"],
                       old_sides=sum(map(bool, base)), new_sides=sum(map(bool, sides)),
                       base=old, full=full, sides=sides, sequence=data["sequence"],
                       too_long=data["gene"] in too_long[data["archive"]],
                       before_mean=mean([scores[p] for p in old]) if old else None,
                       before_side=max((mean([scores[p] for p in part])
                                        for part in base if part), default=None),
                       old_vote=max((votes[p] for p in old), default=-1),
                       new_vote=max((votes[p] for p in full), default=-1),
                       status=";".join(sorted(s["status"] for s in data["sides"]))), scores


def metrics(values, y):
    ranks = {v: i for i, v in enumerate(sorted(set(values)))}
    x = np.array([ranks[v] for v in values])
    delta = x[y, None] - x[None, ~y]
    ties = (delta == 0).mean()
    return y[x == x.max()].mean(), (delta > 0).mean() + ties / 2, ties


def compare(panel, group, scores):
    if not group:
        return
    y = np.array([row["known"] for row in group], dtype=bool)
    if y.all() or not y.any():
        return
    pool_group(group, scores)
    first = group[0]
    legacy = [row["legacy"] for row in group]
    baseline = metrics(legacy, y)[0]
    rescue = metrics([row["rescue"] for row in group], y)[0]
    methods = list(METHODS)
    if panel in ("fixed", "fixed_cited"):
        methods.extend(["before_mean", "before_side"])
    if panel.startswith("other_protein"):
        methods = ["side", "other_side", "all_mean", "other_mean"]
    for method in methods:
        vals = [row[method] for row in group]
        top, win, tie = metrics(vals, y)
        joint = metrics(list(zip(legacy, vals)), y)[0]
        reference = {"side": "before_side", "all_mean": "before_mean",
                     "other_side": "side", "other_mean": "all_mean"}.get(method)
        paired = (metrics([row[reference] for row in group], y)[0]
                  if reference and reference in methods else rescue)
        yield dict(panel=panel, method=method, archive=first["archive"], gene=first["gene"],
                   ecset=first["ecset"], n=len(group), references=y.sum(),
                   chance=y.mean(), top=top, win=win, tie=tie, prior=baseline, joint=joint,
                   vs_random=top-y.mean(), vs_rescue=top-rescue, vs_legacy=joint-baseline,
                   vs_matched=top-paired)


def summarize(df):
    fields = ["chance", "top", "win", "tie", "prior", "joint", "vs_random", "vs_rescue",
              "vs_legacy", "vs_matched"]
    w = 1 / df.groupby(["archive", "gene"]).gene.transform("size")
    a = df[fields].mul(w, axis=0).assign(weight=w).groupby(df.ecset).sum().to_numpy()
    point = a.sum(0) / w.sum()
    rng = np.random.default_rng(20261222)
    b = rng.multinomial(len(a), np.full(len(a), 1 / len(a)), size=10000) @ a
    low, high = np.quantile(b[:, :-1] / b[:, [-1]], [.025, .975], axis=0)
    result = dict(genes=round(w.sum()), groups=len(df), ecsets=len(a), edges=df.n.sum(),
                  references=df.references.sum())
    for i, name in enumerate(fields):
        result[name] = point[i]
        if name.startswith("vs_"):
            result[name+"_lo"], result[name+"_hi"] = low[i], high[i]
    return result


def evaluate(args, dest):
    # These tables supply evaluation labels only, never generation or weighting.
    policy = read_leaf_policy(args.index)
    excluded = Counter()
    pool, known, old = set(), {}, set()
    for row in rows(args.references, "\t"):
        reason = policy.reason(row["reaction_id"], row.get("master_id", ""))
        if reason:
            excluded["reference:" + reason] += 1
            continue
        k = row["archive"], row["gene_id"]
        pool.add(k)
        key = (*k, policy.canonical(row["reaction_id"]))
        known[key] = known.get(key, False) or bool(row["experimental_pmids"])
    for row in rows(args.legacy):
        reason = policy.reason(row["equation"], row.get("master", ""))
        if reason:
            excluded["legacy:" + reason] += 1
            continue
        old.add((row["archive"], row["gene"], policy.canonical(row["equation"])))
    outputs, groups, seen = [], defaultdict(list), set()
    # Other sequences for the exact same EC set and reaction, one vote per sequence.
    background = defaultdict(dict)
    for row, scores in edges(args.run, args.prior):
        reason = policy.reason(row["reaction"])
        if reason:
            excluded["candidate:" + reason] += 1
            continue
        row["reaction"] = policy.canonical(row["reaction"])
        k = row["archive"], row["gene"], row["reaction"]
        if k in seen:
            raise ValueError("Repeated edge")
        seen.add(k)
        row.update(in_pool=k[:2] in pool, known=k in known, experiment=known.get(k, False),
                   legacy=k in old)
        outputs.append({f: v for f, v in row.items() if f not in ("full", "base", "sides")})
        if row["eligible"] and row["full"]:
            pool_group([row], scores)
            bg_key = row["ecset"], row["reaction"]
            background[bg_key][row["sequence"]] = row["side"], row["all_mean"]
            if row["in_pool"]:
                groups[(*k[:2], row["ecset"])].append(row)
    table = pd.DataFrame(outputs)
    table.to_csv(dest / "coverage.csv", index=False)
    records = []
    for group in groups.values():
        fixed = [row for row in group if row["base"]]
        new = [row for row in group if not row["base"]]
        for row in group:
            bg = background[row["ecset"], row["reaction"]]
            others = [scores_pair for key, scores_pair in bg.items() if key != row["sequence"]]
            if others:
                row["other_side"], row["other_mean"] = map(mean, zip(*others))
        for label, subset in (("fixed", fixed), ("expanded", group), ("only_new", new)):
            if subset and all("other_side" in row for row in subset):
                records.extend(compare("other_protein_" + label, subset, scores))
        for name, members in [("fixed", fixed), ("expanded", group), ("only_new", new),
                              ("added_in_group", group if new else [])]:
            records.extend(compare(name, members, scores))
            cited = [row for row in members if row["experiment"] or not row["known"]]
            records.extend(compare(name+"_cited", cited, scores))
    if not records:
        raise ValueError("No matched mixed groups")
    data = pd.DataFrame(records)
    data.to_csv(dest / "groups.csv", index=False)
    result = pd.DataFrame([dict(panel=p, method=m, **summarize(t))
                           for (p, m), t in data.groupby(["panel", "method"], sort=False)])
    result.to_csv(dest / "comparison.csv", index=False)
    meta = dict(references=file_digest(args.references), legacy=file_digest(args.legacy),
                replay=file_digest(args.run / "manifest.json"), reference_edges=len(known),
                reference_genes=len(pool), overlap=len(known.keys() & seen),
                leaf_policy=policy.metadata, excluded=dict(excluded))
    (dest / "audit.json").write_text(json.dumps(meta, indent=2))
    print(result[["panel", "method", "genes", "chance", "top", "win", "tie", "joint"]]
          .round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=Path, default=Path(__file__).resolve().parents[1]
                        / "data_available/agd/AGD-v2.7-R36/ec.sqlite")
    for arg in ("run", "prior", "references", "legacy", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as stage:
        target = Path(stage) / "result"
        target.mkdir()
        evaluate(args, target)
        target.rename(args.out)
