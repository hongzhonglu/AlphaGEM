"""Recompute automatic retrieval coverage from archived pre-filter NC650 reaction CSVs."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from src.agd_leaf import read_leaf_policy
from src.ec_specificity import file_digest


def subset(path, dest, policy, rejected):
    keys, cited, raw = set(), set(), set()
    counts = Counter()
    with path.open(encoding="utf-8-sig", newline="") as src, dest.open("x", newline="") as out:
        reader = csv.DictReader(src, strict=True)
        fields = reader.fieldnames
        if not {"archive", "gene", "reaction"} <= set(fields):
            raise ValueError(f"Missing identity fields in {path}")
        if dest.stem == "references" and "experimental_pmids" not in fields:
            raise ValueError("Missing citation field")
        writer = csv.DictWriter(out, fields)
        writer.writeheader()
        for row in reader:
            if None in row or None in row.values() or not row["archive"] or not row["gene"]:
                raise ValueError(f"Invalid row in {path}")
            rid = row["reaction"]
            key = row["archive"], row["gene"], policy.canonical(rid)
            master = row.get("master", "")
            if rid:
                if dest.stem == "candidates" and key in raw:
                    raise ValueError(f"Repeated candidate: {key}")
                raw.add(key)
            reason = policy.reason(rid, master)
            if reason:
                counts[reason] += 1
                rejected.writerow([dest.stem, *key, master, reason])
                continue
            keys.add(key)
            if row.get("experimental_pmids", "").strip():
                cited.add(key)
            writer.writerow(dict(row, reaction=key[-1]))
    return keys, cited, raw, dict(counts)


def coverage(candidates, labels):
    return dict(found=len(candidates & labels), total=len(labels))


def evaluate(args, dest, policy):
    files = {name: getattr(args, name) for name in ("candidates", "legacy", "references")}
    if args.gaps:
        files["gaps"] = args.gaps
    summary = dict(leaf_policy=policy.metadata, inputs={k: file_digest(p) for k, p in files.items()})
    with (dest / "excluded.csv").open("x", newline="") as f:
        rejected = csv.writer(f)
        rejected.writerow(["source", "archive", "gene", "reaction", "master", "reason"])
        data = {k: subset(p, dest / (k + ".csv"), policy, rejected) for k, p in files.items()}
    summary["excluded_rows"] = {name: v[3] for name, v in data.items()}
    candidates, _, raw, _ = data["candidates"]
    legacy, _, raw_old, _ = data["legacy"]
    references, cited, raw_ref, _ = data["references"]
    summary.update(before=dict(candidates=len(raw), legacy=coverage(raw, raw_old),
                               references=coverage(raw, raw_ref)),
                   candidates=len(candidates), distinct_equations=len({k[2] for k in candidates}),
                   legacy=coverage(candidates, legacy), references=coverage(candidates, references),
                   cited=coverage(candidates, cited), cited_outside_legacy=coverage(candidates, cited - legacy))
    if args.gaps:
        gaps, _, raw_gaps, _ = data["gaps"]
        if not gaps <= cited:
            raise ValueError("Gap panel contains non-cited or unknown keys")
        summary.update(gaps_before=len(raw_gaps), gaps=coverage(candidates, gaps),
                       gap_equations=len({k[2] for k in gaps}))
    (dest / "metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("index", "candidates", "legacy", "references", "out"):
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument("--gaps", type=Path, help="Optional cited subset with missing index links")
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as stage:
        target = Path(stage) / "result"
        target.mkdir()
        print(json.dumps(evaluate(args, target, read_leaf_policy(args.index)), indent=2))
        target.rename(args.out)
