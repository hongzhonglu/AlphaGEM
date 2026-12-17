"""Replay existing EC lookups through the retention gate. Do not infer new ECs."""
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path

from .agd_direct_original import _R4
from .agd_evidence_rescue import _archive_inputs, _csv
from .agd_formula_join import signature
from .agd_formula_trace import _check
from .agd_reaction_database import AGDReactionDatabase


def _columns(db, out, aliases):
    """Report proportional and site-permuted matches, without merging IDs."""
    terms, buckets = defaultdict(list), defaultdict(list)
    for rid, mid, role, q in db.execute("""
        SELECT reaction_id,metabolite_id,role,coefficient FROM reaction_term
        JOIN retention USING(reaction_id) WHERE decision='open' ORDER BY reaction_id,slot
    """):
        terms[rid].append((mid, role, Fraction(q)))
    for rid, column in terms.items():
        key = signature(column)
        if key is None:
            raise ValueError("Degenerate retained equation: " + rid)
        buckets[key].append(rid)
    expected, = db.execute("SELECT count(*) FROM retention WHERE decision='open'").fetchone()
    if expected != len(terms):
        raise ValueError("Incomplete open columns")
    repeated, exact = [], 0
    checked = set()
    for group in buckets.values():
        if len(group) < 2:
            continue
        keys = {}
        for rid in group:
            part, lower, upper, sources, ecs, issue = db.execute("""
                SELECT partition,lower_bound,upper_bound,
                       json_extract(annotations,'$.cross_references."metanetx.reaction"'),
                       indexed_ec,issue FROM reaction JOIN retention ON reaction_id=id WHERE id=?
            """, (rid,)).fetchone()
            keys[rid] = (part, tuple(sorted(terms[rid])), lower, upper)
            repeated.append(dict(group=group[0], reaction_id=rid, partition=part,
                                 matrix_id=aliases.get(rid, rid),
                                 terms=";".join(f"{q} {m}[{k}]" for m, k, q in terms[rid]),
                                 lower=lower, upper=upper, mnx=sources, indexed_ec=ecs,
                                 structure_issue=issue))
        exact += len(group) - len(set(keys.values()))
        for rid in group:
            if rid in aliases and aliases[rid] not in aliases and keys.get(aliases[rid]) == keys[rid]:
                checked.add(rid)
    if checked != aliases.keys() or exact != len(aliases):
        raise ValueError("Matrix aliases differ from exact open stoichiometry and bounds")
    if repeated:
        _csv(out / "duplicate_columns.csv", repeated)
    return dict(open_ids=len(terms), proportional_signatures=len(buckets),
                repeated_ids=len(repeated), exact_redundant_columns=exact,
                matrix_columns=len(terms) - exact,
                proportional_or_permuted_only=len(terms) - len(buckets) - exact)


def _targets(db, index, out):
    retained = {rid for rid, in db.execute("""
        SELECT id FROM reaction JOIN retention ON reaction_id=id
        WHERE decision='open' AND partition='metabolic'""")}
    existing = defaultdict(set)
    for ec, ids in index.items():
        for rid in ids:
            existing[rid].add(ec)
    ledger = {rid: set(ecs.split(";")) for rid, ecs in db.execute(
        "SELECT reaction_id,indexed_ec FROM retention WHERE indexed_ec!=''")}
    if existing != ledger:
        raise ValueError("Retained EC evidence differs from the frozen EC projection")
    targets, report, rows = {}, {}, []
    for kind, query in (("fatty", "SELECT native_id FROM fatty_equation WHERE kind='open'"),
                        ("direct", "SELECT DISTINCT child_id FROM direct_link")):
        ids = {r for r, in db.execute(query)}
        targets[kind] = ids & retained
        ecs = set()
        for rid in sorted(ids):
            status, part, own = db.execute("""
                SELECT decision,partition,own_ec FROM reaction JOIN retention ON id=reaction_id
                WHERE id=?""", (rid,)).fetchone()
            if status != "open":
                raise ValueError("Target outside the open pool: " + rid)
            active = existing.get(rid, set()) if rid in retained else set()
            ecs.update(active)
            rows.append(dict(kind=kind, reaction_id=rid, partition=part, own_ec=own,
                             retrieved_by_ec=";".join(sorted(active))))
        report[kind] = dict(open=len(ids), metabolic=len(targets[kind]),
                            indexed_targets=len(targets[kind] & existing.keys()), ecs=len(ecs))
    if rows:
        _csv(out / "targets.csv", rows)
    return retained, targets, report


def _archive(row, pairs, index, retained, targets, aliases):
    before = {(g, r) for g, ec in pairs for r in index[ec]}
    after = {(g, r) for g, r in before if r in retained}
    if (len(before) != int(row["gene_reactions"])
            or len({g for g, r in before}) != int(row["mapped_genes"])):
        raise ValueError("Archived gene/reaction total changed: " + row["archive"])
    result = dict(archive=row["archive"], passed=len(pairs), baseline=int(row["mapped_gene_ec"]),
                  retained=sum(bool(index[e] & retained) for g, e in pairs),
                  baseline_genes=int(row["mapped_genes"]), retained_genes=len({g for g, r in after}),
                  baseline_gene_reactions=len(before), retained_gene_reactions=len(after),
                  matrix_gene_columns=len({(g, aliases.get(r, r)) for g, r in after}))
    for name, ids in targets.items():
        result[name + "_gene_ec"] = sum(bool(index[e] & ids) for g, e in pairs)
        result[name + "_gene_reactions"] = sum(r in ids for g, r in after)
    return result


def _case(row, index, retained, targets, aliases):
    ids = index[row["target_ec"]]
    kept = ids & retained
    result = dict(case=row["case"], archive=row["archive"], gene_id=row["gene_id"],
                  ec=row["target_ec"], baseline=len(ids), retained=len(kept),
                  matrix_columns=len({aliases.get(r, r) for r in kept}))
    for name, group in targets.items():
        result[name + "_targets"] = len(kept & group)
    for mode in ("all", "exclude"):
        flag = row[mode + "_passed"]
        passed = flag == "True"
        baseline = len(ids) if passed else 0
        if flag not in {"True", "False"} or baseline != int(row[mode + "_equations"]):
            raise ValueError("Archived pilot count changed: " + row["case"])
        result[mode + "_passed"] = passed
        result[mode + "_baseline"] = baseline
        result[mode + "_retained"] = len(kept) if passed else 0
    return result


def regression(root: Path, master: Path, out: Path) -> dict:
    """Replay 18 archives and both 100-case settings using only the original index."""
    index, archives, cases, inputs = _archive_inputs(root)
    baseline = root / "outputs/agd-evidence-rescue-20261217/AGD-v2.7-R4/summary.json"
    if json.loads(_check(baseline, _R4).read_bytes())["regression"]["inputs"] != inputs:
        raise ValueError("Input files differ from the R4 archive replay")
    out.mkdir(parents=True, exist_ok=True)
    with AGDReactionDatabase(master) as database:
        retained, targets, report = _targets(database.db, index, out)
        aliases = dict(database.db.execute("SELECT alias_id,representative_id FROM pool_alias"))
        columns = _columns(database.db, out, aliases)
    results = [_archive(row, pairs, index, retained, targets, aliases) for row, pairs in archives]
    pilot = [_case(row, index, retained, targets, aliases) for row in cases]
    _csv(out / "archives.csv", results)
    _csv(out / "pilot100.csv", pilot)
    totals = {key: sum(r[key] for r in results) for key in results[0] if key != "archive"}
    pilot_totals = {}
    for mode in ("all", "exclude"):
        prefix = mode + "_"
        passed = [r for r in pilot if r[prefix + "passed"]]
        pilot_totals[mode] = dict(
            passed=len(passed), baseline=sum(bool(r["baseline"]) for r in passed),
            retained=sum(bool(r["retained"]) for r in passed),
            baseline_equations=sum(r["baseline"] for r in passed),
            retained_equations=sum(r["retained"] for r in passed),
            matrix_columns=sum(r["matrix_columns"] for r in passed),
            **{k + "_cases": sum(bool(r[k + "_targets"]) for r in passed) for k in targets})
    indexed = set.union(*index.values())
    return dict(archives=len(results), pilot=len(pilot), totals=totals, pilot_totals=pilot_totals,
                indexed_ec=sum(bool(v) for v in index.values()),
                retained_ec=sum(bool(v & retained) for v in index.values()),
                indexed_reactions=len(indexed), retained_reactions=len(indexed & retained),
                indexed_matrix_columns=len({aliases.get(r, r) for r in indexed & retained}),
                targets=report, columns=columns, inputs=inputs)
