"""R15: resolve source-supported structures and split chemical alternatives by origin."""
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
from .agd_union_interface import build_index, _WITNESS
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_BASE = "outputs/agd-structure-boundaries-20261220/AGD-v2.7-R14"
_PIN = "e0c61b73d1a15cc24b6ba7361e09d03d2887f2152002121814f1a6affd20a6e7"


def _validate(db, base):
    n = check_previous_tables(db, base)
    for query in (
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT equation_id,ec FROM main.annotation_lookup EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup
            EXCEPT SELECT equation_id,ec FROM witness_ec WHERE decision='r15_member'""",
        """SELECT parent,child FROM witness_instance INTERSECT SELECT parent,child FROM previous.replay_active_instance""",
        """SELECT x.parent FROM witness_instance x JOIN main.replay_equation c ON x.child=c.id
            JOIN main.replay_equation p ON x.parent=p.id
            WHERE NOT c.strict_structure OR c.partition!=p.partition OR p.strict_structure""",
        """SELECT id FROM main.annotation_equation EXCEPT SELECT id FROM previous.annotation_equation
            EXCEPT SELECT child FROM witness_registration WHERE decision='new_instance'""",
        """SELECT child FROM witness_registration WHERE decision='new_instance'
            EXCEPT SELECT id FROM main.annotation_equation WHERE strict_structure AND flux_id IS NULL AND kind='derived'""",
        """SELECT chemical_key FROM main.replay_equation WHERE strict_structure
            GROUP BY chemical_key HAVING count(*)!=1 OR NOT length(coalesce(chemical_key,''))""",
        """SELECT id FROM main.annotation_equation EXCEPT SELECT equation_id FROM main.boundary_active_side
            GROUP BY equation_id HAVING count(*)=2 AND min(side)='negative' AND max(side)='positive'""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
            EXCEPT SELECT id,ec,handoff,strict_structure FROM witness_outcome""",
        """SELECT id FROM main.position_active_assignment EXCEPT SELECT id FROM witness_variant""",
        """SELECT id FROM witness_variant EXCEPT SELECT id FROM witness_drawing""",
        """SELECT parent,ordinal FROM main.replay_trial EXCEPT SELECT parent,ordinal FROM witness_origin""",
        """SELECT parent,ordinal FROM witness_origin WHERE child IS NOT NULL
            INTERSECT SELECT parent,ordinal FROM witness_trial WHERE decision IN
            ('coupling_changed','rejected','position_conflict')""",
        """SELECT parent,child FROM witness_instance
            EXCEPT SELECT parent,child FROM witness_origin WHERE decision='registered'""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R15 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True, expected_parents=(16753, 5315))
    for name in ("name", "label", "match", "molecule_trial", "registration", "ec", "instance",
                 "outcome", "drawing", "origin", "retry"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM witness_{name} ORDER BY 1,2")
    _table(db, stage / "without_ec.csv", "SELECT * FROM witness_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM witness_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.parent,b.name,b.partition,a.child,c.name AS child_name,a.relation,b.ec AS parent_ec,
            c.ec AS child_ec,c.handoff,a.substitutions,a.proof
        FROM witness_instance a JOIN witness_outcome b ON a.parent=b.id JOIN witness_outcome c ON a.child=c.id
        ORDER BY a.parent,a.child""")
    _table(db, stage / "active_side.csv", "SELECT * FROM main.boundary_active_side ORDER BY 1,2")
    return stats


def build(root, output):
    from . import agd_witness_labels, agd_witness_matches, agd_witness_molecules
    from . import agd_witness_register, agd_witness_registry, agd_witness_retry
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
    report = dict(release=_WITNESS, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["matches"] = agd_witness_matches.audit(root, db)
            report["molecules"] = agd_witness_molecules.audit(root, db)
            report["registered"] = agd_witness_register.register(root, db)
            print("Registration", report["registered"], flush=True)
            report["labels"] = agd_witness_labels.audit(root, db)
            db.execute("""INSERT INTO witness_name SELECT mid,name,detail FROM witness_label
                          WHERE decision='corrected'""")
            report["retry"] = agd_witness_retry.audit(db)
            report["outcomes"] = agd_witness_registry.build(db)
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
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_WITNESS)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r14", version="r15")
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
