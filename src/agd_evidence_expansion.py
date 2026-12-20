"""Publish R7 structural instances and EC evidence, retaining every R6 parent and flux."""
import argparse
from contextlib import closing
import csv
from itertools import zip_longest
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_ec_coverage import open_coverage
from .agd_expand_ec import build_ec
from .agd_expand_instances import (
    _MANIFEST, _R6, build_instances, evidence, initialize, inventory, priorities,
)
from .agd_expand_sides import build_sides
from .agd_family_retention import _unchanged
from .agd_formula_trace import _check
from .agd_union_export import export
from .agd_union_interface import build_index, _EXPANDED
from .agd_union_regression import regression
from .plmsearch_pipeline import file_sha256


_R5_DIR = "outputs/agd-family-retention-20261217/AGD-v2.7-R5"


def _validate(db, r6, r5):
    verified = _unchanged(db, r5)
    db.execute("ATTACH DATABASE ? AS previous", ((r6 / _MASTER).as_uri() + "?mode=ro",))
    # Four R6 tables are append-only. Every other R6 table must be identical.
    tables = list(db.execute("""SELECT name,sql FROM previous.sqlite_master
        WHERE type='table' AND name NOT IN (SELECT name FROM frozen.sqlite_master)"""))
    additions = {"annotation_equation", "annotation_compound", "annotation_term", "annotation_ec"}
    for table, sql in tables:
        if db.execute("SELECT sql FROM main.sqlite_master WHERE name=?", (table,)).fetchone()[0] != sql:
            raise ValueError("R6 schema changed: " + table)
        if table in additions:
            if db.execute(f'SELECT * FROM previous."{table}" EXCEPT SELECT * FROM main."{table}" LIMIT 1').fetchone():
                raise ValueError("Lost R6 evidence: " + table)
        else:
            query = 'SELECT * FROM {}."' + table + '" NOT INDEXED'
            if any(a != b for a, b in zip_longest(db.execute(query.format("previous")),
                                                  db.execute(query.format("main")))):
                raise ValueError("Changed R6 evidence: " + table)
    if db.execute("""SELECT ec,equation_id FROM previous.annotation_lookup
            WHERE NOT scope_conflict AND NOT unverified_only
            EXCEPT SELECT ec,equation_id FROM main.annotation_lookup
            WHERE NOT scope_conflict AND NOT unverified_only LIMIT 1""").fetchone():
        raise ValueError("Lost retained EC pair")
    if db.execute("""SELECT id FROM annotation_equation WHERE id NOT IN
            (SELECT id FROM previous.annotation_equation) AND
            (flux_id IS NOT NULL OR kind!='derived' OR NOT strict_structure OR
             NOT EXISTS(SELECT 1 FROM expansion_instance i WHERE i.child=id))""").fetchone():
        raise ValueError("Unlinked structural instance")
    return verified + len(tables)


def _stats(db, stage):
    _table(db, stage / "equations.csv", "SELECT * FROM annotation_inventory ORDER BY id")
    _table(db, stage / "instances.csv", "SELECT * FROM expansion_instance ORDER BY 1,2,4")
    _table(db, stage / "structures.csv", "SELECT * FROM expansion_molecule ORDER BY 1,2")
    _table(db, stage / "decisions.csv", "SELECT * FROM expansion_decision ORDER BY 1")
    _table(db, stage / "ec_gaps.csv", """
        SELECT d.equation_id,old.partition,old.lookup_ec AS previous_labels,
            d.reason AS direct_review,d.added_ec,i.verified_scope_ec AS final_ec,
            CASE WHEN d.added_ec!='' THEN 'source_review'
                 WHEN i.verified_scope_ec!='' THEN 'structural_inheritance'
                 ELSE d.reason END AS outcome,d.detail
        FROM r7_ec_decision d JOIN main.annotation_inventory i ON i.id=d.equation_id
        JOIN previous.annotation_inventory old ON old.id=d.equation_id ORDER BY 1""")
    _table(db, stage / "ec_evidence.csv", "SELECT * FROM annotation_ec ORDER BY 1,2,3,4,5")
    _table(db, stage / "inheritance.csv", "SELECT * FROM expansion_ec_link ORDER BY 1,2,3")
    _table(db, stage / "sides.csv", "SELECT * FROM expansion_side ORDER BY 1,2")
    _table(db, stage / "without_ec.csv", """
        SELECT i.id,i.name,i.partition,i.kind,i.strict_structure,
          coalesce(d.reason,'structural_child_without_ec') AS decision,
          coalesce((SELECT group_concat(s.source||':'||s.accession,';')
          FROM annotation_source s WHERE s.equation_id=i.id),'') AS verified_sources,
          i.terms FROM annotation_inventory i LEFT JOIN r7_ec_decision d ON d.equation_id=i.id
          WHERE i.verified_scope_ec='' ORDER BY i.id""")
    _table(db, stage / "previously_blocked.csv", """
        WITH eligible AS (SELECT DISTINCT equation_id,ec FROM main.annotation_lookup
                          WHERE ez_ready AND NOT scope_conflict AND NOT unverified_only),
        old AS (SELECT DISTINCT equation_id,ec FROM previous.annotation_lookup
                WHERE partition='metabolic' AND NOT strict_structure
                  AND NOT scope_conflict AND NOT unverified_only)
        SELECT o.equation_id,group_concat(DISTINCT o.ec) AS original_ec,
            count(DISTINCT e.equation_id) AS matching_children,
            count(DISTINCT i.child) AS structural_children, d.status,
            max(s.status='materials_ready') AS one_side_materials
        FROM old o JOIN expansion_decision d USING(equation_id)
        JOIN expansion_side s USING(equation_id)
        LEFT JOIN expansion_instance i ON i.parent=o.equation_id
        LEFT JOIN eligible e ON e.equation_id=i.child AND e.ec=o.ec
        GROUP BY o.equation_id ORDER BY 1""")
    with (stage / "previously_blocked.csv").open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 5322:
        raise ValueError("Incomplete R6 metabolic audit")
    stats = dict(previously_blocked=len(rows),
                 any_child=sum(int(r["structural_children"]) > 0 for r in rows),
                 compatible_child=sum(int(r["matching_children"]) > 0 for r in rows),
                 side_only=sum(int(r["one_side_materials"]) and not int(r["matching_children"]) for r in rows))
    for selector in ("'all'", "partition", "CASE WHEN id GLOB 'V7r_*' THEN 'new' ELSE 'original' END"):
        records = db.execute(f"""SELECT {selector},count(*),sum(lookup_ec!=''),
            sum(verified_scope_ec!=''),sum(strict_structure),sum(eligible)
            FROM main.annotation_inventory GROUP BY 1""")
        for name, n, labels, scoped, strict, eligible in records:
            stats[name] = dict(equations=n, labelled=labels, scope_valid=scoped, strict=strict, handoff=eligible)
    stats["distinct_ec"], stats["pairs"] = db.execute("""SELECT count(DISTINCT ec),count(*)
        FROM annotation_lookup WHERE NOT scope_conflict AND NOT unverified_only""").fetchone()
    with (stage / "ec_gaps.csv").open(encoding="utf-8-sig") as stream:
        gaps = list(csv.DictReader(stream))
    if len(gaps) != 37634 or sum(not row["previous_labels"] for row in gaps) != 37627:
        raise ValueError("Incomplete EC dispositions")
    stats["initial_unlabelled_now_valid"] = sum(
        not row["previous_labels"] and bool(row["final_ec"]) for row in gaps)
    stats["original_conflicts_now_valid"] = sum(
        bool(row["previous_labels"]) and bool(row["final_ec"]) for row in gaps)
    return stats


def _regression(root, master, r5, base, stage):
    def rename(d):
        return {k.replace("r6", "r7"): rename(v) if isinstance(v, dict) else v for k, v in d.items()}

    folder = stage / "regression"
    report = regression(root, r5, master, folder)
    for path in folder.glob("*.csv"):
        head, rest = path.read_bytes().split(b"\n", 1)
        path.write_bytes(head.replace(b"r6", b"r7") + b"\n" + rest)
        report["output_sha256"][path.name] = file_sha256(path)
    for metric in ("r6_gene_ec", "r6_gene_equations", "r6_ez_gene_ec", "r6_ez_gene_equations"):
        if report["totals"][metric] < base["regression"]["totals"][metric]:
            raise ValueError("Lost annotation scope: " + metric)
    result = rename(report)
    result["previous"] = base["regression"]["totals"]
    return result

def build(root, work, destination):
    root, work, destination = [Path(p).resolve() for p in (root, work, destination)]
    r6, r5 = root / _R6, root / _R5_DIR
    base = json.loads(_check(r6 / "summary.json", _MANIFEST).read_bytes())
    master_sha = base["output_sha256"][_MASTER]
    source = _check(r6 / _MASTER, master_sha)
    frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                    base["regression"]["inputs"]["coverage/ec.sqlite"])
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(exist_ok=True, parents=True)
    work.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(source, master)
        _check(master, master_sha)
        report = dict(release=_EXPANDED, r6_manifest=_MANIFEST, previous_master=master_sha)
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, open_coverage(frozen) as ix, db:
            db.execute("PRAGMA foreign_keys=ON")
            states, groups = inventory(root, db)
            receipts, routes, report["routing"] = priorities(root, work, groups)
            (stage / "routing").mkdir()
            for file in receipts.glob("*.json"):
                shutil.copyfile(file, stage / "routing" / file.name)
            hits = evidence(root, db, work)
            report["stereo_sha256"] = file_sha256(work / "stereo.json")
            initialize(db)
            report["ec_audit"] = build_ec(root, db, ix)
            print("EC audit", report["ec_audit"], flush=True)
            report["expansion"] = build_instances(db, states, groups, routes, hits)
            print("instances", report["expansion"], flush=True)
            report["sides"] = build_sides(db)
            db.commit()
            report["verified_tables"] = _validate(db, r6, r5)
            report["coverage"] = _stats(db, stage)
            print("coverage", report["coverage"], flush=True)
        for name, sha in base["output_sha256"].items():
            if name.startswith("open_pool/"):
                (stage / name).parent.mkdir(exist_ok=True)
                shutil.copyfile(_check(r6 / name, sha), stage / name)
                _check(stage / name, sha)
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_EXPANDED)
        report["regression"] = _regression(root, master, r5, base, stage)
        print("index", report["index"], flush=True)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        if (report["index"]["eligible_equations"] != report["coverage"]["all"]["handoff"]
                or report["regression"]["indexes"]["r7_ez"]["pairs"] != report["index"]["eligible_pairs"]
                or report["coverage"]["all"]["equations"] != 36518 +
                sum(row["reaction"] for row in report["closed_exports"].values())):
            raise ValueError("Annotation coverage does not reconcile")
        _check(source, master_sha)
        report["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
        stage.rename(destination)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.work, args.output)
