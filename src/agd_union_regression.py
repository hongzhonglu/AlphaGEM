"""Replay frozen passing gene–EC calls; no rescoring, organism-specific edits or inference."""

from collections import Counter, defaultdict
from contextlib import closing
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from .agd_evidence_rescue import _archive_inputs, _csv
from .agd_formula_trace import _check
from .plmsearch_pipeline import file_sha256


_R5 = "9147d3ab91c23e83bfbaa67d062ac4605fbc59053597176ea87bd8f4170a5279"
_SCOPES = ("r5", "r5_strict", "r6", "r6_ez")
_MODES = ("all", "exclude")
_COMPARISONS = (("r6", "r5"), ("r6_ez", "r5"), ("r6_ez", "r5_strict"))


def _index(old, new, frozen):
    """Keep the old column identity for baseline counts, bridge only for intersections."""
    matrix = dict(old.execute("SELECT id,strict_structure FROM pool_matrix WHERE partition='metabolic'"))
    opened = {rid for rid, in old.execute("SELECT id FROM retention_pool")}
    aliases = dict(old.execute("SELECT alias_id,representative_id FROM pool_alias"))
    bridge = {}
    for rid, eq in new.execute("SELECT old_id,equation_id FROM annotation_alias"):
        if rid in opened:
            if not eq or rid in bridge:
                raise ValueError(f"Ambiguous legacy projection: {rid}")
            bridge[rid] = eq
    if bridge.keys() != opened or any(bridge[a] != bridge[t] for a, t in aliases.items()):
        raise ValueError("Incomplete or inconsistent legacy projection")
    from .agd_union_interface import _display_table
    ready = dict(new.execute(f"SELECT id,ez_ready FROM {_display_table(new)} WHERE partition='metabolic'"))
    if not all(ready.get(bridge[k]) in (0, 1) for k in matrix):
        raise ValueError("Legacy metabolic equation missing or assigned to another partition")
    indexes = {scope: defaultdict(set) for scope in _SCOPES}
    for ec, eq, enabled in new.execute("""
        SELECT ec, equation_id, ez_ready AND NOT scope_conflict AND NOT unverified_only
        FROM annotation_lookup WHERE partition='metabolic'
    """):
        if not ec or enabled not in (0, 1):
            raise ValueError("Invalid EC or readiness in R6")
        indexes["r6"][ec].add(eq)
        if enabled:
            indexes["r6_ez"][ec].add(eq)
    recorded = {(ec, rid) for rid, labels in old.execute(
        "SELECT id,indexed_ec FROM retention_pool WHERE indexed_ec!=''") for ec in labels.split(";")}
    if recorded != {(ec, rid) for ec, ids in frozen.items() for rid in ids}:
        raise ValueError("R5 frozen EC links differ from the archive index")
    coverage, stats = [], Counter()
    for ec, rid in sorted(recorded):
        rep = aliases.get(rid, rid)
        strict = matrix[rep]
        eq = bridge[rid]
        indexes["r5"][ec].add(rep)
        if strict:
            indexes["r5_strict"][ec].add(rep)
        broad = eq in indexes["r6"][ec]
        ez = eq in indexes["r6_ez"][ec]
        coverage.append(dict(ec=ec, r5_id=rid, r5_column=rep, r5_strict=bool(strict),
                             r6_id=eq, r6_ready=bool(ready[eq]), r6_same_ec=broad, r6_same_ec_ready=ez))
        stats.update(raw_pairs=1, alias_pairs=rid != rep)
        if rid == rep:
            stats.update(matrix_pairs=1, same_ec=broad, same_ec_ez=ez,
                         not_ready=broad and not ez, lost_ec=not broad,
                         strict_pairs=bool(strict), strict_lost=bool(strict) and not ez)
    stats.update(legacy_ids=len(bridge), distinct_legacy_targets=len(set(bridge.values())))
    return indexes, bridge, coverage, dict(stats)


def _counts(sets, bridge):
    """Compare equivalent equation IDs, never equal totals as a proxy for retention."""
    mapped = {bridge[k] for k in sets["r5"]}
    strict = {bridge[k] for k in sets["r5_strict"]}
    broad, ez = sets["r6"], sets["r6_ez"]
    result = {scope: len(sets[scope]) for scope in _SCOPES}
    result.update(r5_projected=len(mapped), kept=len(mapped & broad), added=len(broad - mapped),
                  lost=len(mapped - broad), kept_ez=len(mapped & ez), added_ez=len(ez - mapped),
                  lost_ez=len(mapped - ez), strict_lost_ez=len(strict - ez), gained_vs_strict=len(ez - strict))
    return result


def _archive(row, pairs, indexes, bridge):
    name = row["archive"]
    genes = defaultdict(lambda: {scope: set() for scope in _SCOPES})
    # A valid archive can have no direct-annotation worklist. Keep it in
    # the denominator and retain the exact same columns, all zero.
    stats, detail = Counter(), []
    for scope in _SCOPES:
        for suffix in ("_gene_ec", "_gene_ec_equations", "_genes"):
            stats[scope + suffix] = 0
    for scope, old in _COMPARISONS:
        for suffix in ("_gained_calls", "_lost_calls"):
            stats[scope + "_vs_" + old + suffix] = 0
    for metric in _counts({s: set() for s in _SCOPES}, {}):
        stats[metric + "_gene_equations"] = 0
    for gene, ec in sorted(pairs):
        sets = {scope: indexes[scope].get(ec, set()) for scope in _SCOPES}
        counts = _counts(sets, bridge)
        detail.append(dict(archive=name, gene_id=gene, ec=ec, **counts))
        for scope, ids in sets.items():
            genes[gene][scope].update(ids)
            stats[scope + "_gene_ec"] += bool(ids)
            stats[scope + "_gene_ec_equations"] += len(ids)
        for scope, old in _COMPARISONS:
            prefix = scope + "_vs_" + old
            stats[prefix + "_gained_calls"] += bool(sets[scope]) and not sets[old]
            stats[prefix + "_lost_calls"] += bool(sets[old]) and not sets[scope]
    for sets in genes.values():
        for scope in _SCOPES:
            stats[scope + "_genes"] += bool(sets[scope])
        for metric, count in _counts(sets, bridge).items():
            stats[metric + "_gene_equations"] += count
    if (stats["r5_gene_ec"] != int(row["mapped_gene_ec"]) or stats["r5_genes"] != int(row["mapped_genes"])
            or len(genes) != int(row["passed_genes"])):
        raise ValueError("R5 results disagree with archived calls: " + name)
    return dict(archive=name, passed=len(pairs), passed_genes=len(genes), **stats), detail


def _case(row, frozen, indexes, bridge):
    result = dict(case=row["case"], archive=row["archive"], gene_id=row["gene_id"],
                  parent=row["parent"], target_ec=row["target_ec"])
    ec = row["target_ec"]
    for mode in _MODES:
        prefix = mode + "_"
        flag = row[prefix + "passed"]
        score = float(row[prefix + "score"])
        passed = flag == "True"
        passed_ec = set(filter(None, row[prefix + "passed_ec"].split(";")))
        if (flag not in {"True", "False"} or passed != (score >= 0.4) or passed != (ec in passed_ec)
                or int(row[prefix + "equations"]) != (len(frozen.get(ec, ())) if passed else 0)):
            raise ValueError("Invalid pilot pass flag or baseline count: " + row["case"])
        sets = {scope: indexes[scope].get(ec, set()) if passed else set() for scope in _SCOPES}
        result[prefix + "score"] = score
        result[prefix + "passed"] = passed
        for key, value in _counts(sets, bridge).items():
            result[prefix + key] = value
        for scope, ids in sets.items():
            result[prefix + scope + "_ids"] = ";".join(sorted(ids))
    return result


def _pilot_summary(rows, mode):
    prefix = mode + "_"
    result = dict(passed=sum(r[prefix + "passed"] for r in rows))
    for key in _SCOPES:
        result[key + "_cases"] = sum(bool(r[prefix + key]) for r in rows)
    for key in _counts({s: set() for s in _SCOPES}, {}):
        result[key + "_equations"] = sum(r[prefix + key] for r in rows)
    return result



def regression(root: Path, r5: Path, master: Path, out: Path) -> dict:
    """Separate map coverage from EZ-ready retrieval; both refer to metabolic equations only."""
    root, r5, master, out = (Path(p).resolve() for p in (root, r5, master, out))
    if out.exists():
        raise FileExistsError(out)
    release = json.loads(_check(r5 / "summary.json", _R5).read_bytes())
    old_path = _check(r5 / "alphagem_master.sqlite", release["output_sha256"]["alphagem_master.sqlite"])
    frozen, archives, cases, inputs = _archive_inputs(root)
    previous = release["regression"]
    if previous["inputs"] != inputs:
        raise ValueError("Frozen pilot or archive inputs changed")
    with closing(sqlite3.connect(old_path.as_uri() + "?mode=ro", uri=True)) as old, closing(
            sqlite3.connect(master.as_uri() + "?mode=ro", uri=True)) as new:
        new.execute("BEGIN")
        indexes, bridge, coverage, links = _index(old, new, frozen)
    summaries, details = [], []
    for row, pairs in archives:
        counts, observations = _archive(row, pairs, indexes, bridge)
        summaries.append(counts)
        details.extend(observations)
    totals = {k: sum(row[k] for row in summaries) for k in summaries[0] if k != "archive"}
    for metric, old_metric in (("passed", "passed"), ("r5_gene_ec", "retained"),
                               ("r5_genes", "retained_genes"), ("r5_gene_equations", "matrix_gene_columns")):
        if totals[metric] != previous["totals"][old_metric]:
            raise ValueError("R5 archive replay differs: " + metric)
    pilot = [_case(row, frozen, indexes, bridge) for row in cases]
    pilot_totals = {mode: _pilot_summary(pilot, mode) for mode in _MODES}
    for mode, counts in pilot_totals.items():
        prior = previous["pilot_totals"][mode]
        if (counts["passed"], counts["r5_cases"], counts["r5_equations"]) != (
                prior["passed"], prior["retained"], prior["matrix_columns"]):
            raise ValueError("R5 pilot mismatch: " + mode)
    sizes = {scope: dict(ecs=sum(bool(v) for v in idx.values()),
                         pairs=sum(map(len, idx.values())), equations=len(set().union(*idx.values())))
             for scope, idx in indexes.items()}
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "regression"
        stage.mkdir()
        for file, rows in (("archives", summaries), ("gene_ec", details), ("pilot100", pilot),
                           ("r5_coverage", coverage)):
            _csv(stage / (file + ".csv"), rows)
        result = dict(archives=len(summaries), pilot=len(pilot), totals=totals, pilot_totals=pilot_totals,
                      indexes=sizes, r5_coverage=links, inputs=inputs,
                      output_sha256={p.name: file_sha256(p) for p in sorted(stage.iterdir())})
        stage.rename(out)
    return result
