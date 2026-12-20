"""R14: verify exceptional structures, independent topology and EC eligibility."""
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
from .agd_position_regression import regression
from .agd_union_interface import build_index, _BOUNDARY
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_BASE = "outputs/agd-structure-recovery-20261220/AGD-v2.7-R13"
_PIN = "9d08d4a6a15db3b13e0aa5f536d1e07e67eabf1a94961dcb100b7a126ac949a8"


def _validate(db, base):
    n = check_previous_tables(db, base)
    labels = "equation_id,ec FROM {}.annotation_lookup WHERE ez_ready AND NOT scope_conflict AND NOT unverified_only"
    for query in (
        "SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM boundary_prior_annotation_lookup",
        "SELECT * FROM boundary_prior_annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup",
        "SELECT " + labels.format("previous") + " EXCEPT SELECT " + labels.format("main"),
        "SELECT " + labels.format("main") + " EXCEPT SELECT " + labels.format("previous") +
        " EXCEPT SELECT equation_id,ec FROM boundary_pair WHERE ready",
        """SELECT parent,child FROM boundary_pmf_trial WHERE decision='registered' INTERSECT
            SELECT parent,child FROM previous.replay_active_instance""",
        """SELECT x.parent FROM boundary_pmf_trial x JOIN main.replay_equation c ON x.child=c.id
            JOIN main.replay_equation p ON x.parent=p.id WHERE x.decision='registered'
            AND (NOT c.strict_structure OR c.partition!=p.partition OR p.partition!='transport' OR p.strict_structure)""",
        """SELECT chemical_key FROM main.replay_equation WHERE strict_structure
            GROUP BY chemical_key HAVING count(*)!=1 OR NOT length(coalesce(chemical_key,''))""",
        """SELECT id FROM main.annotation_equation EXCEPT SELECT equation_id FROM boundary_active_side
            GROUP BY equation_id HAVING count(*)=2 AND min(side)='negative' AND max(side)='positive'""",
        """SELECT equation_id FROM boundary_side WHERE NOT json_extract(detail,'$.strict_structure')""",
        """SELECT id FROM main.annotation_equation EXCEPT SELECT id FROM boundary_outcome""",
        """SELECT * FROM main.annotation_equation EXCEPT SELECT * FROM previous.annotation_equation""",
        """SELECT * FROM main.annotation_ec EXCEPT SELECT * FROM previous.annotation_ec""",
        """SELECT e.equation_id FROM boundary_original e JOIN main.annotation_source s USING(source,accession)
            WHERE s.equation_id IS NOT NULL AND s.equation_id!=e.equation_id""",
        """SELECT parent FROM boundary_coordination WHERE decision='symmetric'
            EXCEPT SELECT equation_id FROM boundary_original""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R14 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True)
    for name in ("identity", "identity_site", "coordination", "coordination_site", "pair", "side",
                 "pmf", "pmf_origin", "pmf_trial", "original", "outcome"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM boundary_{name} ORDER BY 1,2")
    _table(db, stage / "without_ec.csv", """
        SELECT a.id,a.name,a.partition,a.kind,a.strict_structure,a.lookup_ec,b.ec_decision,
            coalesce(c.detail,s.detail,t.detail,r.detail,p.detail) AS proof,a.terms
        FROM main.annotation_inventory a JOIN boundary_outcome b ON a.id=b.id
        LEFT JOIN main.position_transport_gap t ON t.equation_id=a.id
        LEFT JOIN main.replay_ec_gap r ON r.equation_id=a.id
        LEFT JOIN main.position_scope s ON s.equation_id=a.id AND s.withheld
        LEFT JOIN main.recovery_registration p ON p.child=a.id AND p.decision='new_instance'
        LEFT JOIN boundary_coordination c ON c.parent=a.id AND c.decision='symmetric'
        WHERE b.ec='' ORDER BY 1""")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM boundary_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "active_side.csv", "SELECT * FROM boundary_active_side ORDER BY 1,2")
    return stats


def build(root, output):
    from . import agd_boundary_coordination, agd_boundary_evidence, agd_boundary_identity, agd_boundary_pmf
    from .agd_boundary_outcomes import ledger, overlay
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
    report = dict(release=_BOUNDARY, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["coordination"] = agd_boundary_coordination.audit(root, db)
            report["labels"] = agd_boundary_evidence.audit(root, db)
            report["identity"] = agd_boundary_identity.audit(root, db)
            report["pmf"] = agd_boundary_pmf.audit(root, db)
            overlay(db)
            report["outcomes"] = ledger(db)
            print("Decisions", report["outcomes"], flush=True)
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
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_BOUNDARY)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r13", version="r14")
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
