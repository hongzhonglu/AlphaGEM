"""R13: attach verified original structures, without opening model flux."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_evidence_replay import _statistics
from .agd_expand_sides import build_sides
from .agd_formula_trace import _check
from .agd_position_regression import regression
from .agd_union_interface import build_index, _RECOVERED
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_BASE = "outputs/agd-position-topology-20261220/AGD-v2.7-R12"
_PIN = "4f91e2b6aea12cad4fa889bc5a20fdc34f9c6f17376da1c3dcbe3d0ed7a6cdd3"


def _attach(db):
    db.executescript("""
        CREATE TABLE recovery_instance(
            parent TEXT REFERENCES annotation_equation,child TEXT REFERENCES annotation_equation,
            relation TEXT NOT NULL, substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
            proof TEXT NOT NULL CHECK(json_valid(proof)),PRIMARY KEY(parent,child)) WITHOUT ROWID;
        INSERT INTO recovery_instance
            SELECT a.parent,a.child,'r13_publisher_label',b.substitutions,a.detail
            FROM recovery_label a JOIN position_match b USING(parent,ordinal,child) WHERE a.decision='registered';
        INSERT INTO recovery_instance SELECT parent,child,'r13_inverse',substitutions,detail
            FROM recovery_inverse WHERE decision='registered';
        INSERT INTO recovery_instance SELECT parent,child,'r13_terminal',substitutions,detail
            FROM recovery_centre_trial WHERE decision='registered';
        INSERT INTO recovery_instance SELECT parent,child,'r13_primary',substitutions,detail
            FROM recovery_registration WHERE child IS NOT NULL;
        INSERT INTO recovery_instance SELECT parent,child,'r13_exact',substitutions,detail
            FROM recovery_missing_trial WHERE decision='registered';
    """)
    for view, anchor, replacement in (
        ("annotation_inventory", "'r12_transport'", "'r12_transport','r13_current'"),
        ("replay_active_instance", "CREATE VIEW replay_active_instance", "CREATE VIEW recovery_prior_instance"),
    ):
        sql = db.execute("SELECT sql FROM sqlite_master WHERE type='view' AND name=?", (view,)).fetchone()[0]
        if sql.count(anchor) != 1:
            raise ValueError("Changed R12 views")
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(anchor, replacement))
    db.execute("""CREATE VIEW replay_active_instance AS SELECT * FROM recovery_prior_instance
                  UNION ALL SELECT * FROM recovery_instance""")


def _validate(db, base):
    n = check_previous_tables(db, base)
    for query in (
        """SELECT parent,child FROM recovery_instance INTERSECT
            SELECT parent,child FROM previous.replay_active_instance""",
        """SELECT x.parent FROM recovery_instance x JOIN main.annotation_equation c ON x.child=c.id
            JOIN main.annotation_equation p ON x.parent=p.id
            WHERE NOT c.strict_structure OR c.partition!=p.partition OR p.strict_structure""",
        """SELECT id FROM main.annotation_equation EXCEPT SELECT id FROM previous.annotation_equation
            EXCEPT SELECT child FROM recovery_registration WHERE decision='new_instance'""",
        """SELECT equation_id,ec FROM main.annotation_lookup
            EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup
            EXCEPT SELECT equation_id,ec FROM recovery_ec WHERE decision='r13_current'""",
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT child FROM recovery_registration WHERE decision='new_instance'
            EXCEPT SELECT id FROM main.annotation_equation WHERE flux_id IS NULL AND kind='derived'
            AND strict_structure=1 AND partition='metabolic'""",
        """SELECT id FROM main.annotation_equation
            EXCEPT SELECT equation_id FROM main.expansion_side GROUP BY equation_id HAVING count(*)=2""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R13 consistency failure: " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True)
    for table in ("instance", "registration", "ec", "label", "inverse", "centre", "centre_site", "centre_trial",
                  "missing", "missing_member", "missing_parent", "missing_trial"):
        _table(db, stage / (table + ".csv"), f"SELECT * FROM recovery_{table} ORDER BY 1,2")
    _table(db, stage / "without_ec.csv", """
        SELECT a.id,a.name,a.partition,a.kind,a.strict_structure,a.lookup_ec,
            coalesce(s.decision,t.decision,r.decision,
                CASE WHEN p.child IS NOT NULL THEN 'verified_structure_without_primary_ec' END) AS decision,
            coalesce(s.detail,t.detail,r.detail,p.detail) AS proof,a.terms
        FROM main.annotation_inventory a
        LEFT JOIN main.position_transport_gap t ON t.equation_id=a.id
        LEFT JOIN main.replay_ec_gap r ON r.equation_id=a.id
        LEFT JOIN main.position_scope s ON s.equation_id=a.id AND s.withheld
        LEFT JOIN recovery_registration p ON p.child=a.id AND p.decision='new_instance'
        WHERE a.verified_scope_ec='' ORDER BY 1""")
    return stats


def build(root, output):
    from . import agd_recovery_centres, agd_recovery_inverse, agd_recovery_labels
    from . import agd_recovery_missing, agd_recovery_register
    from .agd_union_export import export

    root, output = Path(root).resolve(), Path(output).resolve()
    base = root / _BASE
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    prior = json.loads(_check(base / "summary.json", _PIN).read_bytes())
    hashes = prior["output_sha256"]
    src = _check(base / _MASTER, hashes[_MASTER])
    _check(base / "ec.sqlite", hashes["ec.sqlite"])
    report = dict(release=_RECOVERED, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["labels"] = agd_recovery_labels.audit(root, db)
            report["inverse"] = agd_recovery_inverse.audit(db)
            report["centres"] = agd_recovery_centres.audit(root, db)
            report["missing"] = agd_recovery_missing.audit(root, db)
            report["registered"] = agd_recovery_register.register(root, db)
            _attach(db)
            print("Registration", report["registered"], flush=True)
            db.execute("DROP TABLE expansion_side")
            report["sides"] = build_sides(db)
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
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_RECOVERED)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r12", version="r13")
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
