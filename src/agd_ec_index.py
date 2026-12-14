"""Create a read-only EC search projection. An EC match is not a GPR."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
from hashlib import sha256
from itertools import groupby
import json
import os
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from .agd_ez_index import _check_destination, _check_frozen, _composition
from .agd_reaction_database import AGDReactionDatabase
from .agd_specificity import open_index


_EC_RELEASE = "40bd5dff9490e77a1d399f3e1fc05b385ffdadb534b764617364bff4e1b0fe6a"
_SCHEMA = """
CREATE TABLE ec_specific (
    ec TEXT NOT NULL, reaction_id TEXT NOT NULL REFERENCES catalogue,
    basis TEXT NOT NULL CHECK (basis IN ('agd', 'rhea_subclass', 'structure_substitution')),
    PRIMARY KEY(ec, reaction_id)
) WITHOUT ROWID;
CREATE TABLE ec_trace (
    parent TEXT NOT NULL, child TEXT NOT NULL, ec TEXT NOT NULL, reaction_id TEXT NOT NULL,
    basis TEXT NOT NULL, reason TEXT NOT NULL, detail TEXT NOT NULL,
    PRIMARY KEY(parent, child, ec, reaction_id, basis)
) WITHOUT ROWID;
CREATE INDEX trace_link ON ec_trace(ec, reaction_id, reason);
"""
_EC = re.compile(r"[1-7]\.\d+\.\d+\.\d+")
_PRIORITY = {"agd": 0, "rhea_subclass": 1, "structure_substitution": 2}


def projection_digest(db):
    digest = sha256()
    for table, order in (("ec_specific", "ec, reaction_id"),
                         ("ec_trace", "parent, child, ec, reaction_id, basis")):
        digest.update(table.encode())
        for row in db.execute(f"SELECT * FROM {table} ORDER BY {order}"):
            digest.update(json.dumps(row, separators=(",", ":")).encode() + b"\n")
    return digest.hexdigest()


def _eligible(db):
    """Consider only open, single-site, graph-complete, balanced columns."""
    terms = db.execute("""
        SELECT t.reaction_id, t.role, t.coefficient, c.status, c.formula, c.charge, c.smiles
        FROM term t JOIN catalogue r USING(reaction_id) JOIN compound c USING(metabolite_id)
        WHERE r.status='metabolic' AND r.annotation_only=0
              AND (r.lower_bound<>0 OR r.upper_bound<>0)
        ORDER BY t.reaction_id, t.slot
    """)
    result = set()
    for rid, rows in groupby(terms, lambda row: row[0]):
        balance = Counter()
        signs, graphs = set(), set()
        for _, role, coef, status, formula, charge, graph in rows:
            q = Fraction(coef)
            if (role != 0 or not q or status != "ok" or not graph or graph in graphs
                    or charge is None or not (elements := _composition(formula))):
                break
            graphs.add(graph)
            signs.add(q > 0)
            balance["charge"] += q * Fraction(str(charge))
            for atom, count in elements.items():
                balance[atom] += q * count
        else:
            if len(signs) == 2 and not any(balance.values()):
                result.add(rid)
    return result


def _decide(rows, original, eligible):
    # Inspect ALL approved parents, including multi-EC parents that cannot
    # donate a unique EC. Filtering those rows first creates false uniqueness.
    parents, declared, inferred = defaultdict(set), defaultdict(set), defaultdict(set)
    for item in rows:
        parents[item["child"]].update(item.get("parent_ecs", ()))
        if item["reason"] == "ok":
            if item["basis"] == "rhea_subclass":
                parents[item["child"]].add(item["ec"])
                declared[item["reaction_id"]].add(item["ec"])
            else:
                inferred[item["reaction_id"]].add(item["ec"])
    for item in rows:
        if item["reason"] != "ok":
            yield item
            continue
        ec, rid, child = item["ec"], item["reaction_id"], item["child"]
        reason = "ok"
        if not _EC.fullmatch(ec) or not child or not item["parent"] or child == item["parent"]:
            reason = "invalid_ec_or_lineage"
        elif rid not in eligible:
            reason = "ineligible_equation"
        elif (parents[child] - {ec}) or (declared[rid] or inferred[rid]) != {ec}:
            reason = "conflicting_parent_ec"
        elif original.get(rid) and ec not in original[rid]:
            reason = "conflicting_agd_ec"
        yield dict(item, reason=reason)


def _project(db, rows, original, eligible):
    # Keep all base tables unchanged. An accepted path can support an
    # existing AGD pair, but cannot add another vote to that pair.
    db.executescript(_SCHEMA)
    pairs = {(ec, rid): "agd" for rid, codes in original.items() if rid in eligible
             for ec in codes if _EC.fullmatch(ec)}
    for row in rows:
        fields = ("parent", "child", "ec", "reaction_id", "basis", "reason")
        detail = {k: v for k, v in row.items() if k not in fields}
        db.execute("INSERT INTO ec_trace VALUES (?,?,?,?,?,?,?)",
                   (*[row[k] for k in fields], json.dumps(detail, sort_keys=True, allow_nan=False)))
        if row["reason"] == "ok":
            key = row["ec"], row["reaction_id"]
            basis = row["basis"]
            if key not in pairs or _PRIORITY[basis] < _PRIORITY[pairs[key]]:
                pairs[key] = basis
    db.executemany("INSERT INTO ec_specific VALUES (?,?,?)",
                   ((ec, rid, basis) for (ec, rid), basis in sorted(pairs.items())))


def _summary(db):
    return {
        "ec_specific_sha256": projection_digest(db),
        "pairs": dict(db.execute("SELECT basis,count(*) FROM ec_specific GROUP BY basis")),
        "distinct_ec": db.execute("SELECT count(DISTINCT ec) FROM ec_specific").fetchone()[0],
        "distinct_reactions": db.execute("SELECT count(DISTINCT reaction_id) FROM ec_specific").fetchone()[0],
        "trace": {basis: dict(db.execute(
            "SELECT reason,count(*) FROM ec_trace WHERE basis=? GROUP BY reason", (basis,)))
            for basis in ("rhea_subclass", "structure_substitution")},
    }


def build(root, master, index, output):
    """Extend a verified #18 projection, never the master or its EC evidence."""
    from .agd_ec_evidence import evidence as hierarchy
    from .agd_ec_substitution import evidence as substitutions

    root = Path(root).resolve(strict=True)
    master = Path(master).resolve(strict=True)
    dest = Path(output).absolute()
    _check_destination(dest)
    _check_frozen(master)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as scratch:
        path = Path(scratch) / "ec.sqlite"
        with open_index(index) as source, AGDReactionDatabase(master) as database:
            if is_extended(source):
                raise ValueError("Use the original AGD structure index, not a prior extension")
            original = defaultdict(set)
            for ec, rid in source.execute("SELECT ec, reaction_id FROM ec_link"):
                original[rid].add(ec)
            eligible = _eligible(source)
            raw = list(hierarchy(root, database))
            seeded = list(_decide(raw, original, eligible))
            extra = list(substitutions(root, database, source, seeded=seeded))
            # Structure-only proposals must agree with declared parents.
            # They cannot demote or replace a previously verified seed.
            with closing(sqlite3.connect(path)) as db:
                source.backup(db)
                db.execute("PRAGMA foreign_keys=ON")
                with db:
                    _project(db, _decide(raw + extra, original, eligible), original, eligible)
                if db.execute("PRAGMA foreign_key_check").fetchone() or (
                        db.execute("PRAGMA integrity_check").fetchall() != [("ok",)]):
                    raise ValueError("Invalid EC index")
                summary = _summary(db)
        _check_frozen(master)
        with open_index(path) as checked:
            verify(checked)
        _check_destination(dest)
        os.link(path, dest)
    return summary


def is_extended(db):
    return bool(db.execute(
        "SELECT 1 FROM sqlite_master WHERE name IN ('ec_specific','ec_trace')"
    ).fetchone())


def verify(db):
    if not is_extended(db) or projection_digest(db) != _EC_RELEASE:
        raise ValueError("Expected the verified EC extension of the AGD v2.7 index")


def lookup(db, ec, parent=None, *, terms=True):
    """One result per EC and specific reaction; keep each supporting path."""
    if not _EC.fullmatch(ec) or (parent is not None and not re.fullmatch("[1-9][0-9]*", parent)):
        raise ValueError("Expected a complete EC and optional numeric Rhea master")
    evidence = defaultdict(list)
    for rid, par, child, basis in db.execute("""
        SELECT reaction_id, parent, child, basis FROM ec_trace
        WHERE ec=? AND reason='ok' ORDER BY reaction_id, parent, child, basis
    """, (ec,)):
        if parent is None or parent == par:
            evidence[rid].append(dict(parent=par, child=child, basis=basis))
    result = []
    for rid, basis in db.execute(
        "SELECT reaction_id, basis FROM ec_specific WHERE ec=? ORDER BY reaction_id", (ec,)
    ):
        if parent is not None and rid not in evidence:
            continue
        row = dict(reaction_id=rid, basis=basis, paths=evidence[rid])
        if terms:
            row["terms"] = [dict(metabolite_id=mid, coefficient=q, role=role) for mid, q, role in db.execute(
                "SELECT metabolite_id, coefficient, role FROM term WHERE reaction_id=? ORDER BY slot", (rid,)
            )]
        result.append(row)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    create = modes.add_parser("build")
    create.add_argument("--resource-root", type=Path, default=Path.cwd())
    create.add_argument("--db", type=Path, required=True)
    create.add_argument("--index", type=Path, required=True, help="Original AGD structure index")
    create.add_argument("--output", type=Path, required=True)
    query = modes.add_parser("lookup")
    query.add_argument("--index", type=Path, required=True)
    query.add_argument("--ec", required=True)
    query.add_argument("--parent-rhea", help="Restrict to accepted paths from this parent master")
    args = parser.parse_args()
    if args.mode == "build":
        result = build(args.resource_root, args.db, args.index, args.output)
    else:
        with open_index(args.index) as db:
            verify(db)
            rows = lookup(db, args.ec, args.parent_rhea)
        result = dict(ec=args.ec, parent=args.parent_rhea, count=len(rows), reactions=rows)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
