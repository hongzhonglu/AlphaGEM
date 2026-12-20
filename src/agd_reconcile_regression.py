"""Exact R8/R9 archive differences on the same frozen Gene–EC calls."""
from collections import Counter, defaultdict
from contextlib import closing
import csv
import json
import sqlite3

from .agd_evidence_rescue import _archive_inputs, _csv
from .agd_formula_trace import _check
from .agd_reconcile_columns import _R8
from .plmsearch_pipeline import file_sha256


def _read(path):
    result = defaultdict(set)
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as db:
        for ec, rid in db.execute("SELECT ec,reaction_id FROM ec_specific"):
            result[ec].add(rid)
    return result


def _map(calls, index):
    out = defaultdict(set)
    for gene, ec in calls:
        for rid in index.get(ec, ()):
            out[gene, rid].add(ec)
    return out


def _delta(old, new):
    return sorted(new.keys() - old.keys()), sorted(old.keys() - new.keys())


def compare(root, stage, base, report):
    prior = _read(_check(root / _R8 / "ec.sqlite", base["output_sha256"]["ec.sqlite"]))
    current = _read(stage / "ec.sqlite")
    _, archives, cases, inputs = _archive_inputs(root)
    if inputs != base["regression"]["inputs"] or inputs != report["inputs"]:
        raise ValueError("Changed archive inputs")
    with closing(sqlite3.connect((stage / "alphagem_master.sqlite").as_uri() + "?mode=ro", uri=True)) as db:
        reason = {(rid, ec): json.loads(raw)["excluded"]["statement"] for rid, ec, raw in db.execute(
            "SELECT equation_id,ec,detail FROM reconcile_ec WHERE decision='contradicted'")}
        for rid, ec, source in db.execute("SELECT equation_id,ec,source_id FROM reconcile_activity"):
            reason[rid, ec] = source
    summaries, changes, totals = [], [], Counter()
    for row, calls in archives:
        name = row["archive"]
        before, after = (_map(calls, idx) for idx in (prior, current))
        added, lost = _delta(before, after)
        for direction, pairs, hits in (("added", added, after), ("lost", lost, before)):
            for gene, rid in pairs:
                labels = sorted(hits[gene, rid])
                changes.append((name, gene, rid, direction, ";".join(labels),
                                ";".join(reason[rid, ec] for ec in labels)))
        stats = dict(before=len(before), after=len(after), added=len(added), lost=len(lost))
        for label, sets in (("genes", [{g for g, _ in hits} for hits in (before, after)]),
                            ("gene_ec", [{(g, ec) for g, ec in calls if idx.get(ec)} for idx in (prior, current)])):
            old, new = sets
            stats["added_" + label] = len(new - old)
            stats["lost_" + label] = len(old - new)
        totals.update(stats)
        summaries.append(dict(archive=name, **stats))
    if (totals["before"] != report["previous"]["r8_ez_gene_equations"]
            or totals["after"] != report["totals"]["r9_ez_gene_equations"]
            or totals["after"] - totals["before"] != totals["added"] - totals["lost"]):
        raise ValueError("Different assignment totals")
    pilots = []
    for row in cases:
        ec = row["target_ec"]
        for mode in ("all", "exclude"):
            passed = row[mode + "_passed"] == "True"
            old, new = (idx.get(ec, set()) if passed else set() for idx in (prior, current))
            pilots.append(dict(case=row["case"], mode=mode, ec=ec, passed=passed, before=len(old),
                               after=len(new), added=";".join(sorted(new - old)), lost=";".join(sorted(old - new))))
    totals["changed_pilot_cases"] = len({p["case"] for p in pilots if p["added"] or p["lost"]})
    folder = stage / "regression"
    _csv(folder / "r8_archives.csv", summaries)
    _csv(folder / "r8_pilot.csv", pilots)
    with (folder / "r8_changes.csv").open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["archive", "gene", "equation", "decision", "ec", "evidence"])
        writer.writerows(changes)
    for path in folder.glob("r8_*.csv"):
        report["output_sha256"][path.name] = file_sha256(path)
    return dict(totals)
