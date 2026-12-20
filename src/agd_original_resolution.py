"""R17: recover original ionic forms and check product positions before EZ preparation."""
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
from .agd_union_interface import build_index, _ORIGINAL
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_BASE = "outputs/agd-structure-domains-20261220/AGD-v2.7-R16"
_PIN = "43018fd0041e3a714a02408362b66535b51a4b3e22b7a7ad2ca720eb7d10a503"


def _validate(db, base):
    n = check_previous_tables(db, base)
    for query in (
        """SELECT * FROM previous.replay_equation EXCEPT SELECT * FROM main.original_prior_replay_equation""",
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.original_prior_annotation_lookup""",
        """SELECT * FROM previous.replay_active_instance EXCEPT SELECT * FROM main.replay_active_instance""",
        """SELECT parent,child FROM original_form WHERE decision='registered'
            INTERSECT SELECT parent,child FROM previous.replay_active_instance""",
        """SELECT equation_id,ec FROM original_locant EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup""",
        """SELECT equation_id,ec FROM main.annotation_lookup WHERE ez_ready
            EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup WHERE ez_ready""",
        """SELECT equation_id,ec FROM previous.annotation_lookup WHERE ez_ready
            EXCEPT SELECT equation_id,ec FROM main.annotation_lookup WHERE ez_ready
            EXCEPT SELECT equation_id,ec FROM original_locant WHERE withheld""",
        """SELECT p.id FROM previous.annotation_inventory p JOIN main.annotation_inventory a USING(id)
            WHERE p.verified_scope_ec!=a.verified_scope_ec OR p.lookup_ec!=a.lookup_ec
            OR p.terms!=a.terms OR p.flux_id IS NOT a.flux_id OR p.strict_structure!=a.strict_structure""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
            EXCEPT SELECT id,ec,handoff,strict_structure FROM original_outcome""",
        """SELECT a.parent FROM original_form a JOIN main.witness_origin b USING(parent,ordinal)
            WHERE json_extract(a.detail,'$.assignment_id') IS NOT b.assignment_id
            OR (a.child IS NOT NULL AND (b.child IS NOT NULL OR b.decision!='no_complete_molecular_evidence'))""",
        """SELECT parent,ordinal FROM main.domain_origin EXCEPT SELECT parent,ordinal FROM original_origin""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R17 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True, expected_parents=(16720, 5304))
    for name in ("form", "locant", "origin", "outcome"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM original_{name} ORDER BY 1,2")
    _table(db, stage / "without_ec.csv", "SELECT * FROM original_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM original_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "withheld.csv", """
        SELECT f.equation_id,f.ec,f.decision,f.detail FROM original_locant f
        JOIN previous.annotation_lookup p USING(equation_id,ec)
        WHERE f.withheld AND p.ez_ready AND NOT p.scope_conflict AND NOT p.unverified_only ORDER BY 1,2""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.parent,b.name,b.partition,a.ordinal,a.child,c.name AS child_name,b.ec AS parent_ec,
            c.ec AS child_ec,c.handoff,a.substitutions,a.detail
        FROM original_form a JOIN original_outcome b ON a.parent=b.id JOIN original_outcome c ON a.child=c.id
        WHERE a.decision='registered' ORDER BY a.parent,a.ordinal""")
    return stats


def build(root, output):
    from . import agd_original_forms, agd_original_locants, agd_original_outcomes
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
    report = dict(release=_ORIGINAL, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["forms"] = agd_original_forms.audit(db)
            report["locants"] = agd_original_locants.audit(root, db)
            report["outcomes"] = agd_original_outcomes.overlay(db)
            print("Decisions", report["outcomes"], flush=True)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"] = _export(db, stage)
            print("Coverage", report["coverage"], flush=True)
        for name, sha in hashes.items():
            if name.startswith(("open_pool/", "routing/")) or name in ("drawing.csv", "active_side.csv", "record.csv",
                                                                       "factor.csv", "space.csv", "address.csv"):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_ORIGINAL)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r16", version="r17")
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
