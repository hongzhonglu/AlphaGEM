"""R10: compatible whole ionic drawings and separately addressable alternatives."""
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
from .agd_ionic_columns import build as match_columns
from .agd_ionic_assignments import build as enumerate_explicit
from .agd_union_interface import build_index, _IONIC
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_R9 = "outputs/agd-source-reconciliation-20261220/AGD-v2.7-R9"
_PIN = "000a203a2221ecc4602bbf28291131ba926e381ddd19525d268c4c24b07978ba"


def _validate(db, r9):
    n = check_previous_tables(db, r9)
    for sql in [
        """SELECT equation_id FROM reconcile_decision WHERE decision IN ('missing_member','no_joint_identity')
           EXCEPT SELECT parent FROM ionic_decision""",
        """SELECT parent FROM ionic_decision d WHERE (d.decision='linked') != EXISTS(
            SELECT 1 FROM ionic_trial t WHERE t.parent=d.parent AND t.decision='verified_column')""",
        """SELECT parent,target FROM ionic_trial WHERE decision='verified_column'
           EXCEPT SELECT parent,child FROM main.expansion_instance WHERE relation='r10_registered_ionic'""",
        """SELECT parent,child FROM main.expansion_instance WHERE relation='r10_registered_ionic'
           EXCEPT SELECT parent,target FROM ionic_trial WHERE decision='verified_column'""",
        """SELECT parent FROM ionic_trial JOIN main.annotation_equation e ON e.id=target
           WHERE e.strict_structure!=1 OR parent=target""",
        """SELECT id FROM ionic_assignment EXCEPT SELECT assignment_id FROM ionic_assignment_origin""",
    ]:
        if row := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("Inconsistent R10 coverage: " + str(row))

    # Evidence links are the only extension of an R9 table in this release.
    for table in ("annotation_equation", "annotation_compound", "annotation_term", "annotation_ec",
                  "annotation_lookup", "expansion_side"):
        if db.execute(f"SELECT * FROM main.{table} EXCEPT SELECT * FROM previous.{table} LIMIT 1").fetchone():
            raise ValueError("Unexpected change in " + table)
    return n


def _statistics(db, stage):
    for name in ("decision", "trial", "assignment", "assignment_origin"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM ionic_{name} ORDER BY 1,2")
    _table(db, stage / "instances.csv", "SELECT * FROM main.expansion_instance ORDER BY 1,2,4")
    _table(db, stage / "weak.csv", """
        WITH children AS (
            SELECT DISTINCT x.parent,x.child
            FROM main.expansion_instance x JOIN main.annotation_equation e ON e.id=x.child
            WHERE e.strict_structure
        ), supported AS (
            SELECT DISTINCT x.parent,x.child FROM children x
            JOIN main.annotation_lookup p ON p.equation_id=x.parent
            JOIN main.annotation_lookup c ON c.equation_id=x.child AND c.ec=p.ec
            WHERE c.ez_ready AND NOT p.scope_conflict AND NOT p.unverified_only
              AND NOT c.scope_conflict AND NOT c.unverified_only
        ), summary AS (
            SELECT x.parent,count(*) AS n,count(s.child) AS same_ec
            FROM children x LEFT JOIN supported s USING(parent,child) GROUP BY x.parent
        )
        SELECT a.id,a.name,a.partition,a.verified_scope_ec AS ec,d.decision AS r9,
            coalesce(v.decision,'previous_child') AS r10,coalesce(n,0) AS children,
            coalesce(same_ec,0) AS same_ec_strict,v.detail
        FROM main.annotation_inventory a JOIN reconcile_decision d ON a.id=d.equation_id
        LEFT JOIN ionic_decision v ON a.id=v.parent LEFT JOIN summary s ON a.id=s.parent
        WHERE NOT a.strict_structure ORDER BY a.id""")
    with (stage / "weak.csv").open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    scoped = [r for r in rows if r["ec"] and r["partition"] == "metabolic"]
    if len(rows) != 16762 or len(scoped) != 5322:
        raise ValueError("Wrong weak-structure denominator")
    return dict(parents=len(rows), with_child=sum(int(r["children"]) > 0 for r in rows),
                metabolic_labelled=len(scoped), compatible=sum(int(r["same_ec_strict"]) > 0 for r in scoped),
                without_ec_newly_linked=sum(not r["ec"] and r["r10"] == "linked" for r in rows))

def _unchanged_index(previous, current):
    with closing(sqlite3.connect(current.as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("ATTACH DATABASE ? AS prior", (previous.as_uri() + "?mode=ro",))
        for table in ("annotation_pair", "compound", "term", "ec_alias"):
            for left, right in (("main", "prior"), ("prior", "main")):
                if db.execute(f"SELECT * FROM {left}.{table} EXCEPT SELECT * FROM {right}.{table} LIMIT 1").fetchone():
                    raise ValueError("Changed EC retrieval inputs: " + table)


def build(root, output):
    from .agd_ionic_phosphate import build as phosphate

    root, output = Path(root).resolve(), Path(output).resolve()
    base = root / _R9
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(exist_ok=True, parents=True)
    prev = json.loads(_check(base / "summary.json", _PIN).read_bytes())
    src = _check(base / _MASTER, prev["output_sha256"][_MASTER])
    old = _check(base / "ec.sqlite", prev["output_sha256"]["ec.sqlite"])
    report = dict(release=_IONIC, r9_manifest=_PIN, previous_master=prev["output_sha256"][_MASTER],
                  coverage={k: v for k, v in prev["coverage"].items() if k not in ("new", "original")},
                  previous_weak=prev["coverage"]["weak"],
                  closed_exports=prev["closed_exports"], routing=prev["routing"])
    report["coverage"].update(original=prev["coverage"]["all"],
                              new=dict(equations=0, scope_valid=0, strict=0, handoff=0))
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, report["previous_master"])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["registered"] = match_columns(db)
            print("Registered", report["registered"], flush=True)
            report["phosphate"] = phosphate(db)
            print("Phosphate", report["phosphate"], flush=True)
            report["assignments"] = enumerate_explicit(db)
            print("Assignments", report["assignments"], flush=True)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"]["weak"] = _statistics(db, stage)
            _table(db, stage / "phosphate.csv", "SELECT * FROM ionic_phosphate ORDER BY parent")
            print("Coverage", report["coverage"]["weak"], flush=True)
        for name, sha in prev["output_sha256"].items():
            if name.startswith(("open_pool/", "annotation_pool/", "routing/")) or name in (
                    "annotation_inventory.csv", "without_ec.csv"):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)

        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prev["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_IONIC)
        _unchanged_index(old, stage / "ec.sqlite")
        from .agd_union_regression import regression
        from .agd_evidence_expansion import _R5_DIR

        folder = stage / "regression"
        replay = regression(root, root / _R5_DIR, master, folder)
        for path in folder.glob("*.csv"):
            header, rows = path.read_bytes().split(b"\n", 1)
            reference = _check(base / "regression" / path.name, prev["regression"]["output_sha256"][path.name])
            if reference.read_bytes() != header.replace(b"r6", b"r9") + b"\n" + rows:
                raise ValueError("R9 regression changed: " + path.name)
            path.write_bytes(header.replace(b"r6", b"r10") + b"\n" + rows)
            replay["output_sha256"][path.name] = file_sha256(path)

        def rename(d):
            return {key.replace("r6", "r10"): rename(v) if isinstance(v, dict) else v for key, v in d.items()}

        report["regression"] = rename(replay)
        _check(src, report["previous_master"])
        report["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
        stage.rename(output)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
