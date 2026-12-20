"""R18: recover concrete source relationships and index structural choices without assigning EC."""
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
from .agd_union_interface import _FINITE, build_index
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256


_BASE = "outputs/agd-original-forms-20261221/AGD-v2.7-R17"
_PIN = "457616f6874cfa2743acfc6887a85325a3dcaa86ccf75065fdea4041f1504ffa"
_DIGITS = "58d082550f81e15a0e33cf7cb6b8101d6fe59d0275fca44abc7160bbc5436727"


def _validate(db, base):
    n = check_previous_tables(db, base)
    for query in (
        """SELECT * FROM previous.replay_active_instance EXCEPT SELECT * FROM main.finite_prior_instance""",
        """SELECT * FROM main.finite_prior_instance EXCEPT SELECT * FROM previous.replay_active_instance""",
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.finite_prior_annotation_lookup""",
        """SELECT * FROM main.finite_prior_annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup""",
        """SELECT id,verified_scope_ec,eligible FROM main.annotation_inventory
            EXCEPT SELECT id,verified_scope_ec,eligible FROM previous.annotation_inventory""",
        """SELECT id,(strict_structure OR parent IS NOT NULL),ec,ec_decision,handoff
            FROM previous.original_outcome LEFT JOIN finite_original ON id=parent
            EXCEPT SELECT id,strict_structure,ec,ec_decision,handoff FROM finite_outcome""",
        """SELECT id,strict_structure FROM main.annotation_inventory
            EXCEPT SELECT id,strict_structure FROM finite_outcome""",
        """SELECT parent,child FROM finite_added INTERSECT SELECT parent,child FROM previous.replay_active_instance""",
        """SELECT id FROM finite_outcome LEFT JOIN
            (SELECT parent,count(DISTINCT child) AS n FROM main.replay_active_instance GROUP BY parent)
            ON id=parent WHERE children!=coalesce(n,0)""",
        """SELECT parent FROM finite_domain WHERE decision='excluded'
            INTERSECT SELECT parent FROM domain_address WHERE decision='exact'""",
        """SELECT parent,ordinal FROM domain_address WHERE decision='exact'
            EXCEPT SELECT parent,ordinal FROM finite_inverse_match WHERE decision='verified'""",
        """SELECT parent,ordinal FROM finite_inverse_match WHERE decision='verified'
            EXCEPT SELECT parent,ordinal FROM domain_address WHERE decision='exact'""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R18 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True, expected_parents=(16720, 5304))
    _table(db, stage / "active_side.csv", "SELECT * FROM finite_active_side ORDER BY 1,2")
    for name in ("added", "domain", "digit", "inverse", "inverse_match", "wildcard", "legacy", "family",
                 "missing", "missing_member", "missing_parent", "missing_trial", "withdrawn", "outcome",
                 "original", "repair", "side"):
        order = "1,2,3,4" if name == "inverse_match" else "1,2"
        _table(db, stage / (name + ".csv"), f"SELECT * FROM finite_{name} ORDER BY {order}")
    _table(db, stage / "without_ec.csv", "SELECT * FROM finite_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM finite_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.parent,b.name,b.partition,a.relation,a.child,c.name AS child_name,b.ec AS parent_ec,
            c.ec AS child_ec,c.handoff AS child_handoff,a.substitutions,a.proof
        FROM finite_added a JOIN finite_outcome b ON a.parent=b.id JOIN finite_outcome c ON a.child=c.id
        ORDER BY a.parent,a.child""")
    return stats

def build(root, output, digits=None):
    from . import (agd_finite_digits, agd_finite_domains, agd_finite_family, agd_finite_inverse,
                   agd_finite_missing, agd_finite_original, agd_finite_outcomes, agd_finite_withdrawn)
    from .agd_union_export import export

    root, output = Path(root).resolve(), Path(output).resolve()
    base = root / _BASE
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(exist_ok=True, parents=True)
    prior = json.loads(_check(base / "summary.json", _PIN).read_bytes())
    hashes = prior["output_sha256"]
    src = _check(base / _MASTER, hashes[_MASTER])
    _check(base / "ec.sqlite", hashes["ec.sqlite"])
    report = dict(release=_FINITE, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            if digits is None:
                digits = stage / "digits.jsonl"
                agd_finite_digits.scan(db, digits)
            else:
                shutil.copyfile(digits, stage / "digits.jsonl")
            data = _check(stage / "digits.jsonl", _DIGITS)
            report["domains"] = agd_finite_domains.audit(db, data)
            report["inverse"] = agd_finite_inverse.audit(db)
            report["missing"] = agd_finite_missing.audit(root, db)
            report["families"] = agd_finite_family.audit(root, db)
            report["withdrawn"] = agd_finite_withdrawn.audit(root, db)
            report["originals"] = agd_finite_original.audit(db)
            report["outcomes"] = agd_finite_outcomes.overlay(db)
            print("Decisions", report["outcomes"], flush=True)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"] = _export(db, stage)
            print("Coverage", report["coverage"], flush=True)
        for name, sha in hashes.items():
            if name.startswith(("open_pool/", "routing/")) or name in (
                    "drawing.csv", "record.csv", "factor.csv", "space.csv", "address.csv",
                    "origin.csv", "form.csv", "locant.csv", "withheld.csv"):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_FINITE)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r17", version="r18")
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
    parser.add_argument("--digits", type=Path, help="Reuse the pinned R18 molecular replay JSONL")
    args = parser.parse_args()
    build(args.resource_root, args.output, args.digits)
