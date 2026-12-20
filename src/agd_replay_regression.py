"""Replay fixed R5 calls and measure strict retrieval changes against R10.

Archive pairs are scoped by (archive, gene, equation), not by EC. A different
supporting EC for an existing pair is recorded separately. Pilot comparisons
remain case-specific, separately for the full and exclusion runs.
"""
from collections import Counter, defaultdict
from contextlib import closing
import csv
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from .agd_evidence_expansion import _R5_DIR
from .agd_evidence_rescue import _archive_inputs, _csv
from .agd_formula_trace import _check
from .agd_reconcile_regression import _delta, _map, _read
from .agd_union_regression import _MODES, regression as _r5_regression
from .plmsearch_pipeline import file_sha256


_R10 = "fcb6fb9f3cb5860f822bf8f7abe8ae257eef7f449d4af6c095e6eceb402153d6"


def _baseline(base, pin=_R10):
    release = json.loads(_check(base / "summary.json", pin).read_bytes())
    hashes = release["output_sha256"]
    _check(base / "alphagem_master.sqlite", hashes["alphagem_master.sqlite"])
    prior = release["regression"]
    for name, sha in prior["output_sha256"].items():
        if hashes["regression/" + name] != sha:
            raise ValueError("Conflicting baseline CSV receipt: " + name)
        _check(base / "regression" / name, sha)
    return prior, _read(_check(base / "ec.sqlite", hashes["ec.sqlite"]))


def _strict(master):
    result = defaultdict(set)
    with closing(sqlite3.connect(master.as_uri() + "?mode=ro", uri=True)) as db:
        for ec, eq in db.execute("""
            SELECT ec,equation_id FROM annotation_lookup WHERE partition='metabolic'
              AND ez_ready AND NOT scope_conflict AND NOT unverified_only"""):
            result[ec].add(eq)
    return result


def _rename(value, version="r11"):
    if not isinstance(value, dict):
        return value
    return {key.replace("r6", version): _rename(v, version) for key, v in value.items()}


def _changes(path, fields, rows):
    # A zero-change replay must still produce a parseable, header-only CSV.
    with path.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields.split(","))
        writer.writerows(rows)


def _compare_archive(archive, calls, old, new):
    before, after = _map(calls, old), _map(calls, new)
    added, lost = _delta(before, after)
    changed = []
    for decision, pairs, hits in (("added", added, after), ("lost", lost, before)):
        for gene, eq in pairs:
            changed.append((archive, gene, eq, decision, ";".join(sorted(hits[gene, eq]))))
    revised = []
    for gene, eq in sorted(before.keys() & after.keys()):
        left, right = before[gene, eq], after[gene, eq]
        if left != right:
            revised.append((archive, gene, eq, ";".join(sorted(left)), ";".join(sorted(right))))
    stats = dict(before=len(before), after=len(after), added=len(added), lost=len(lost),
                 retained=len(before) - len(lost), revised_ec=len(revised))
    for metric, a, b in (
        ("genes", {g for g, _ in before}, {g for g, _ in after}),
        ("gene_ec", {c for c in calls if old.get(c[1])}, {c for c in calls if new.get(c[1])}),
    ):
        stats["added_" + metric] = len(b - a)
        stats["lost_" + metric] = len(a - b)
    return stats, changed, revised


def _compare_pilot(row, mode, old, new):
    ec = row["target_ec"]
    passed = row[mode + "_passed"] == "True"
    a, b = (idx.get(ec, set()) if passed else set() for idx in (old, new))
    added, lost = sorted(b - a), sorted(a - b)
    info = dict(case=row["case"], archive=row["archive"], gene_id=row["gene_id"],
                parent=row["parent"], mode=mode, ec=ec, passed=passed)
    changes = [(*info.values(), eq, decision) for decision, pairs in (("added", added), ("lost", lost))
               for eq in pairs]
    counts = dict(before=len(a), after=len(b), added=len(added), lost=len(lost), retained=len(a & b))
    return dict(info, **counts, added_ids=";".join(added), lost_ids=";".join(lost)), changes


def _check_totals(counts, before, after, label="strict"):
    if (counts["before"] != before or counts["after"] != after
            or before - counts["lost"] != counts["retained"]
            or after - counts["added"] != counts["retained"]):
        raise ValueError(f"Inconsistent {label} retrieval totals")


def _expected(report, key):
    return dict(archives=report["totals"][key + "_gene_equations"],
                **{mode: report["pilot_totals"][mode][key + "_equations"] for mode in _MODES})


def _compare(folder, archives, cases, old, new, prior, current):
    return _compare_scope(folder, "r10", archives, cases, old, new,
                          _expected(prior, "r10_ez"), _expected(current, "r11_ez"))


def _compare_scope(folder, prefix, archives, cases, old, new, before, after):
    summaries, changes, revised, totals = [], [], [], Counter()
    for row, calls in archives:
        stats, delta, relabelled = _compare_archive(row["archive"], calls, old, new)
        totals.update(stats)
        summaries.append(dict(archive=row["archive"], **stats))
        changes.extend(delta)
        revised.extend(relabelled)
    _check_totals(totals, before["archives"], after["archives"], prefix)
    _csv(folder / f"{prefix}_archives.csv", summaries)
    _changes(folder / f"{prefix}_changes.csv", "archive,gene_id,equation,decision,ec", changes)
    _changes(folder / f"{prefix}_revised_ec.csv", "archive,gene_id,equation,before_ec,after_ec", revised)

    pilots, details, by_mode = [], [], {}
    for mode in _MODES:
        counts = Counter()
        for row in cases:
            summary, delta = _compare_pilot(row, mode, old, new)
            counts.update({k: summary[k] for k in ("before", "after", "added", "lost", "retained")})
            counts.update(changed_cases=bool(delta))
            pilots.append(summary)
            details.extend(delta)
        _check_totals(counts, before[mode], after[mode], prefix + "/" + mode)
        by_mode[mode] = dict(counts)
    _csv(folder / f"{prefix}_pilot.csv", pilots)
    _changes(folder / f"{prefix}_pilot_changes.csv", "case,archive,gene_id,parent,mode,ec,passed,equation,decision",
             details)
    return dict(totals, changed_pilot_cases=len({row[0] for row in details}), pilot_totals=by_mode)


def regression(root, base, master, folder):
    return _publish(root, base, master, folder, _R10, "r11")


def _publish(root, base, master, folder, pin, version, compare=None):
    """Publish a complete replay atomically after validating all input fingerprints."""
    root, base, master, folder = (Path(p).resolve() for p in (root, base, master, folder))
    if folder.exists():
        raise FileExistsError(folder)
    prior, old = _baseline(base, pin)
    _, archives, cases, inputs = _archive_inputs(root)
    if inputs != prior["inputs"]:
        raise ValueError("Both releases must replay the same archive inputs")
    new = _strict(master)
    folder.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder.parent) as tmp:
        stage = Path(tmp) / "regression"
        report = _rename(_r5_regression(root, root / _R5_DIR, master, stage), version)
        if report["inputs"] != inputs:
            raise ValueError("Changed inputs during regression")
        for name in report["output_sha256"]:
            path = stage / name
            header, body = path.read_bytes().split(b"\n", 1)
            path.write_bytes(header.replace(b"r6", version.encode()) + b"\n" + body)
        if compare is None:
            report["delta"] = _compare(stage, archives, cases, old, new, prior, report)
        else:
            report.update(compare(stage, archives, cases, old, new, prior, report))
        report["previous_manifest"] = pin
        report["previous"] = prior["totals"]
        report["output_sha256"] = {p.name: file_sha256(p) for p in sorted(stage.iterdir())}
        stage.rename(folder)
    return report
