"""AGD R12: check positional evidence and reconcile transport topology on R11."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_evidence_replay import _statistics
from .agd_formula_trace import _check
from .agd_position_regression import _R11, regression
from .agd_union_interface import build_index, _POSITION
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_BASE = "outputs/agd-evidence-replay-20261220/AGD-v2.7-R11"


def _views(db):
    """Apply decisions as views so historical rows remain recoverable."""
    for name, old, new in (
        ("annotation_history", "'r11_member'", "'r11_member','r12_transport_member'"),
        ("annotation_inventory", "'r11_current'", "'r11_current','r12_transport'"),
        ("replay_active_instance", "CREATE VIEW replay_active_instance", "CREATE VIEW position_prior_instance"),
        ("annotation_lookup", "CREATE VIEW annotation_lookup", "CREATE VIEW position_prior_lookup"),
    ):
        original = db.execute("SELECT sql FROM sqlite_master WHERE name=?", (name,)).fetchone()[0]
        if original.count(old) != 1:
            raise ValueError("Changed R11 view: " + name)
        db.execute("DROP VIEW " + name)
        db.execute(original.replace(old, new))
    db.executescript("""
        CREATE VIEW annotation_lookup AS SELECT p.ec,p.equation_id,p.name,p.partition,p.kind,p.strict_structure,
            p.ez_ready,p.flux_id,p.terms,
            CASE WHEN s.withheld THEN p.evidence||',r12_cargo_conflict' ELSE p.evidence END AS evidence,
            p.inherited_only,p.unverified_only,(p.scope_conflict OR coalesce(s.withheld,0)) AS scope_conflict
            FROM position_prior_lookup p LEFT JOIN position_scope s USING(equation_id,ec);
        CREATE VIEW replay_active_instance AS SELECT * FROM position_prior_instance UNION ALL
            SELECT parent,child,'r12_registered_position',substitutions,proof FROM position_match x
            WHERE decision='registered' AND ordinal=(SELECT min(ordinal) FROM position_match y
                WHERE x.parent=y.parent AND x.child=y.child AND y.decision='registered');
        CREATE VIEW position_trial AS
            SELECT t.parent,t.ordinal,CASE WHEN o.decision='withheld' THEN 'position_conflict'
                ELSE t.decision END AS decision,CASE WHEN o.decision='withheld' THEN NULL
                ELSE t.assignment_id END AS assignment_id,
                CASE WHEN o.decision='withheld' THEN o.detail ELSE t.issues END AS issues
            FROM replay_trial t LEFT JOIN position_origin o USING(parent,ordinal);
        CREATE VIEW position_active_origin AS SELECT r.* FROM replay_origin r
            JOIN position_origin o USING(parent,ordinal) WHERE o.decision='retained';
        CREATE VIEW position_active_assignment AS SELECT a.* FROM replay_assignment a WHERE EXISTS
            (SELECT 1 FROM position_active_origin o WHERE o.assignment_id=a.id);
    """)


def _validate(db, base):
    n = check_previous_tables(db, base)
    for table in ("annotation_equation", "annotation_compound", "annotation_term",
                  "expansion_side", "expansion_instance"):
        if db.execute(f"SELECT * FROM main.{table} EXCEPT SELECT * FROM previous.{table} LIMIT 1").fetchone():
            raise ValueError("R11 table extended unexpectedly: " + table)
    for query in (
        """SELECT * FROM previous.annotation_lookup WHERE partition='metabolic'
            EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM main.annotation_lookup WHERE partition='metabolic'
            EXCEPT SELECT * FROM previous.annotation_lookup""",
        """SELECT equation_id,ec,basis,source_id FROM main.annotation_ec
            EXCEPT SELECT equation_id,ec,basis,source_id FROM previous.annotation_ec
            EXCEPT SELECT equation_id,ec,decision,source_id FROM position_transport_trial
                WHERE decision IN ('r12_transport','r12_transport_member')""",
        """SELECT equation_id,ec FROM position_transport_trial
            WHERE decision IN ('r12_transport','r12_transport_member')
            EXCEPT SELECT equation_id,ec FROM main.annotation_lookup
            WHERE partition='transport' AND NOT ez_ready AND NOT scope_conflict AND NOT unverified_only""",
        """SELECT parent,ordinal FROM main.replay_origin EXCEPT SELECT parent,ordinal FROM position_origin""",
        """SELECT x.parent,x.child FROM position_match x JOIN position_origin o USING(parent,ordinal)
            WHERE x.decision='registered' AND o.decision!='retained'""",
        """SELECT x.parent,x.child FROM position_match x JOIN main.annotation_equation c ON c.id=x.child
            WHERE x.decision='registered' AND NOT c.strict_structure""",
        """SELECT parent,child FROM position_match WHERE decision='registered'
            INTERSECT SELECT parent,child FROM previous.replay_active_instance""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("Inconsistent R12 decision: " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True)
    for name in ("scope", "graph", "match", "trial", "active_origin", "active_assignment",
                 "transport_gap", "transport_trial", "transport_source", "transport_legacy"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM position_{name} ORDER BY 1,2,3")
    _table(db, stage / "without_ec.csv", """
        SELECT a.id,a.name,a.partition,a.kind,a.strict_structure,a.lookup_ec,
            coalesce(s.decision,t.decision,r.decision) AS decision,
            coalesce(s.detail,t.detail,r.detail) AS proof,a.terms
        FROM main.annotation_inventory a
        LEFT JOIN position_transport_gap t ON t.equation_id=a.id
        LEFT JOIN main.replay_ec_gap r ON r.equation_id=a.id
        LEFT JOIN position_scope s ON s.equation_id=a.id AND s.withheld
        WHERE a.verified_scope_ec='' ORDER BY 1""")
    _table(db, stage / "scope_changes.csv", """
        SELECT s.equation_id,s.ec,'withheld' AS change,s.decision,s.detail FROM position_scope s WHERE s.withheld
        UNION ALL SELECT equation_id,ec,'added',decision,detail FROM position_transport_trial
            WHERE decision IN ('r12_transport','r12_transport_member') ORDER BY 1,2""")
    stats["hypotheses"] = db.execute("SELECT count(*) FROM position_active_assignment").fetchone()[0]
    return stats


def build(root, output):
    from . import agd_position_columns, agd_position_scope, agd_position_transport
    from .agd_union_export import export

    root, output = Path(root).resolve(), Path(output).resolve()
    base = root / _BASE
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    prior = json.loads(_check(base / "summary.json", _R11).read_bytes())
    hashes = prior["output_sha256"]
    src = _check(base / _MASTER, hashes[_MASTER])
    _check(base / "ec.sqlite", hashes["ec.sqlite"])
    report = dict(release=_POSITION, previous_master=hashes[_MASTER], previous_manifest=_R11,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["positions"] = agd_position_columns.audit(db)
            print("Positions", report["positions"], flush=True)
            report["transport"] = agd_position_transport.audit(root, db)
            report["scope"] = agd_position_scope.audit(root, db)
            _views(db)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"] = _export(db, stage)
            print("Coverage", report["coverage"], flush=True)
        for name, sha in hashes.items():
            if name.startswith(("open_pool/", "routing/")):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_POSITION)
        report["regression"] = regression(root, base, master, stage / "regression")
        _check(src, hashes[_MASTER])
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
