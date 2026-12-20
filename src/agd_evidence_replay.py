"""Build AGD R11 from pinned R10 files and public structure records."""
import argparse
from contextlib import closing
import csv
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_formula_trace import _check
from .agd_replay_inventory import priorities, _R10, _PIN
from .agd_union_interface import build_index, _REPLAYED
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256


def _views(db):
    """Use the publisher's clause for recovered labels, keeping all original titles."""
    db.execute("""CREATE VIEW replay_equation AS
        WITH names AS (SELECT equation_id,min(source_id||': '||json_extract(detail,'$.equation')) AS title
            FROM replay_ec WHERE decision IN ('r11_current','r11_member') GROUP BY equation_id)
        SELECT id,coalesce(title,name) AS name,partition,kind,terms,strict_structure,ez_ready,flux_id,chemical_key
        FROM annotation_equation LEFT JOIN names ON equation_id=id""")
    for name, old, new in (
        ("annotation_history", "'r9_split_family'", "'r9_split_family','r11_member'"),
        ("annotation_inventory", "basis='own'", "basis IN ('own','r11_current')"),
    ):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE type='view' AND name=?", (name,)).fetchone()
        if sql.count(old) != 1 or sql.count("annotation_equation") != 1:
            raise ValueError("Unexpected R10 view: " + name)
        db.execute("DROP VIEW " + name)
        db.execute(sql.replace(old, new).replace("annotation_equation", "replay_equation"))


def _validate(db, base):
    n = check_previous_tables(db, base)
    for table in ("annotation_equation", "annotation_term", "annotation_compound",
                  "expansion_instance", "expansion_side"):
        if db.execute(f"SELECT * FROM main.{table} EXCEPT SELECT * FROM previous.{table} LIMIT 1").fetchone():
            raise ValueError("Changed R10 table: " + table)
    for query in (
        """SELECT parent,assignment_id FROM replay_origin_audit WHERE issues=''
           EXCEPT SELECT parent,assignment_id FROM replay_origin""",
        """SELECT parent,child FROM replay_link_audit WHERE issues!=''
           INTERSECT SELECT parent,child FROM replay_active_instance""",
        """SELECT parent FROM replay_space s WHERE mode='explicit' AND CAST(size AS INTEGER)!=
           (SELECT count(*) FROM replay_trial t WHERE t.parent=s.parent)""",
        """SELECT parent,ordinal,assignment_id FROM replay_trial WHERE assignment_id IS NOT NULL
           EXCEPT SELECT parent,ordinal,assignment_id FROM replay_origin""",
        """SELECT id FROM replay_assignment EXCEPT SELECT assignment_id FROM replay_origin""",
        """SELECT e.equation_id,e.ec,e.basis,e.source_id FROM main.annotation_ec e
           EXCEPT SELECT equation_id,ec,basis,source_id FROM previous.annotation_ec
           EXCEPT SELECT equation_id,ec,decision,source_id FROM replay_ec WHERE decision IN ('r11_current','r11_member')""",
        """SELECT equation_id,ec FROM replay_ec WHERE decision IN ('r11_current','r11_member')
           EXCEPT SELECT equation_id,ec FROM main.annotation_lookup WHERE ez_ready AND NOT scope_conflict
                AND NOT unverified_only""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("Inconsistent R11 audit: " + str(row))
    return n


def _statistics(db, stage, *, position=False, expected_parents=(16762, 5322), current_scope=False):
    tables = ("space", "trial", "assignment", "origin", "match", "link_audit", "origin_audit",
              "ec", "ec_source", "ec_gap", "ccd", "ccd_member", "form", "active_instance")
    for name in (("active_instance",) if position else tables):
        order = "1,2" if name == "form" else "1,2,3"
        _table(db, stage / (name + ".csv"), f"SELECT * FROM replay_{name} ORDER BY {order}")
    _table(db, stage / "annotation_inventory.csv", "SELECT * FROM main.annotation_inventory ORDER BY id")
    if not position:
        _table(db, stage / "without_ec.csv", """
        SELECT a.id,a.name,a.partition,a.kind,a.strict_structure,a.lookup_ec,d.decision,d.detail,a.terms
        FROM main.annotation_inventory a JOIN replay_ec_gap d ON a.id=d.equation_id
        WHERE a.verified_scope_ec='' ORDER BY a.id""")
    trials = "position_trial" if position else "replay_trial"
    targets = ("replay_equation" if db.execute("SELECT 1 FROM sqlite_master WHERE name='direct_added'").fetchone()
               else "annotation_equation")
    cohort = "main" if current_scope else "previous"
    _table(db, stage / "weak.csv", f"""
        WITH children AS (
            SELECT DISTINCT x.parent,x.child
            FROM replay_active_instance x JOIN main.{targets} e ON e.id=x.child
            WHERE e.strict_structure
        ), supported AS (
            SELECT DISTINCT x.parent,x.child FROM children x
            JOIN {cohort}.annotation_lookup p ON p.equation_id=x.parent
            JOIN main.annotation_lookup c ON c.equation_id=x.child AND c.ec=p.ec
            WHERE c.ez_ready AND NOT p.scope_conflict AND NOT p.unverified_only
              AND NOT c.scope_conflict AND NOT c.unverified_only
        ), summary AS (
            SELECT x.parent,count(*) AS n,count(s.child) AS same_ec
            FROM children x LEFT JOIN supported s USING(parent,child) GROUP BY x.parent
        ), counts AS (
            SELECT parent,count(*) AS trials,count(DISTINCT assignment_id) AS hypotheses
            FROM {trials} GROUP BY parent
        )
        SELECT a.id,a.name,a.partition,a.verified_scope_ec AS ec,
            coalesce(n,0) AS children,coalesce(same_ec,0) AS same_ec_strict,
            coalesce(v.mode,'prior_instance') AS mode,v.size,coalesce(trials,0) AS tested,
            coalesce(hypotheses,0) AS hypotheses,json_extract(v.detail,'$.blockers') AS blockers
        FROM {cohort}.annotation_inventory a LEFT JOIN replay_space v ON v.parent=a.id
        LEFT JOIN summary s ON s.parent=a.id LEFT JOIN counts c ON c.parent=a.id
        WHERE NOT a.strict_structure ORDER BY a.id""")
    stats = {}
    for by in ("'all'", "partition"):
        for label, n, valid, strict, ready in db.execute(f"""SELECT {by},count(*),
                sum(verified_scope_ec!=''),sum(strict_structure),sum(eligible)
                FROM main.annotation_inventory GROUP BY 1"""):
            stats[label] = dict(equations=n, scope_valid=valid, strict=strict, handoff=ready)
    stats["distinct_ec"], stats["pairs"] = db.execute("""SELECT count(DISTINCT ec),count(*)
        FROM main.annotation_lookup WHERE NOT scope_conflict AND NOT unverified_only""").fetchone()
    stats["no_ec"] = stats["all"]["equations"] - stats["all"]["scope_valid"]
    with (stage / "weak.csv").open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    scoped = [r for r in rows if r["ec"] and r["partition"] == "metabolic"]
    if (len(rows), len(scoped)) != expected_parents:
        raise ValueError("Wrong previous weak-structure denominator")
    stats["weak"] = dict(parents=len(rows), with_child=sum(int(r["children"]) > 0 for r in rows),
                         metabolic_labelled=len(scoped), compatible=sum(int(r["same_ec_strict"]) > 0 for r in scoped))
    return stats


def build(root, work, output):
    from . import agd_replay_assignments as hypotheses, agd_replay_audit, agd_replay_ccd, agd_replay_ec
    from .agd_replay_regression import regression
    from .agd_union_export import export

    root, work, output = (Path(p).resolve() for p in (root, work, output))
    base = root / _R10
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(exist_ok=True, parents=True)
    prev = json.loads(_check(base / "summary.json", _PIN).read_bytes())
    src = _check(base / _MASTER, prev["output_sha256"][_MASTER])
    _check(base / "ec.sqlite", prev["output_sha256"]["ec.sqlite"])
    report = dict(release=_REPLAYED, previous_manifest=_PIN, previous_coverage=prev["coverage"],
                  previous_master=prev["output_sha256"][_MASTER])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, report["previous_master"])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            folder, routes, report["routing"] = priorities(root, work, db)
            (stage / "routing").mkdir()
            for path in sorted(folder.glob("*.json")):
                shutil.copyfile(path, stage / "routing" / path.name)
            report["ccd"] = agd_replay_ccd.audit(root, db, work / "ccd")
            report["structures"] = hypotheses.build(db, routes)
            print("Structures", report["structures"], flush=True)
            report["audit"] = agd_replay_audit.audit(db)
            report["matches"] = hypotheses.register(db)
            print("Matches", report["matches"], flush=True)
            report["ec"] = agd_replay_ec.audit(root, db)
            _views(db)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"] = _statistics(db, stage)
            print("Coverage", report["coverage"], flush=True)
        for name, sha in prev["output_sha256"].items():
            if name.startswith("open_pool/"):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prev["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_REPLAYED)
        report["regression"] = regression(root, base, master, stage / "regression")
        _check(src, report["previous_master"])
        report["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                    for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
        stage.rename(output)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.work, args.output)
