"""Read a published R6 master and reclassify the old 18-archive comparisons by EC scope."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from .agd_union_interface import open_handoff_index
from .agd_formula_trace import _check
from .plmsearch_pipeline import file_sha256


def review(release, destination):
    release, destination = Path(release).resolve(), Path(destination).resolve()
    if destination.exists():
        raise FileExistsError(destination)
    summary = json.loads((release / "summary.json").read_bytes())
    archive = "regression/gene_ec.csv"
    archive_path = _check(release / archive, summary["output_sha256"][archive])
    all_eq, valid, transport, strict = (defaultdict(set) for _ in range(4))
    with open_handoff_index(release / "ec.sqlite") as db:
        for ec, rid, result in db.execute("SELECT ec,reaction_id,result FROM annotation_pair"):
            all_eq[ec].add(rid)
            if result not in {"scope_conflict", "unverified_ec"}:
                valid[ec].add(rid)
            if result == "transport":
                transport[ec].add(rid)
            elif result == "retrieved":
                strict[ec].add(rid)
    with archive_path.open(encoding="utf-8-sig") as f:
        calls = list(csv.DictReader(f))
    seen, stats = set(), Counter()
    by_gene = defaultdict(set)
    for row in calls:
        key = row["archive"], row["gene_id"], row["ec"]
        ec = key[2]
        if (key in seen or int(row["r6_ez"]) != len(strict[ec])
                or int(row["r6"]) != len(all_eq[ec] - transport[ec])):
            raise ValueError("Index and archive disagree")
        seen.add(key)
        lost = bool(int(row["r5_strict"])) and not strict[ec]
        row.update(all_lookup=len(all_eq[ec]), scope_checked=len(valid[ec]),
                   transport=len(transport[ec]), strict_lost_call=int(lost))
        by_gene[key[:2]].update(valid[ec])
        stats.update(passed=1, all_lookup=bool(all_eq[ec]), scope_checked=bool(valid[ec]),
                     strict_lost=lost, strict_lost_ec7=lost and ec.startswith("7."),
                     strict_lost_with_transport=lost and bool(transport[ec]),
                     strict_lost_without_transport=lost and not transport[ec])
    stats.update(gene_equations=sum(map(len, by_gene.values())), genes=sum(map(bool, by_gene.values())))
    if stats["strict_lost"] != summary["regression"]["totals"]["r6_ez_vs_r5_strict_lost_calls"]:
        raise ValueError("Missing strict handoff differences")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "scope"
        stage.mkdir()
        path = stage / "calls.csv"
        with path.open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(calls[0]))
            writer.writeheader()
            writer.writerows(calls)
        result = dict(source=file_sha256(release / "summary.json"), totals=stats, calls_sha256=file_sha256(path))
        (stage / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
        stage.rename(destination)
    return result


if __name__ == "__main__":
    print(review(*sys.argv[1:]))
