"""R21: use signed columns to verify indexed structures and unlabelled EC members."""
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
from .agd_union_interface import _BROAD, build_index
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256


_BASE = "outputs/agd-direct-evidence-20261221/AGD-v2.7-R20"
_PIN = "d528daed3992de13e293736207e952cc022e4999f9624afb7369abab2ecf9333"


def _validate(db, base):
    n = check_previous_tables(db, base)
    for view in ("replay_active_instance", "replay_equation", "annotation_lookup"):
        old, saved = "previous." + view, "main.broad_prior_" + view
        for left, right in ((old, saved), (saved, old)):
            if db.execute(f"SELECT * FROM {left} EXCEPT SELECT * FROM {right} LIMIT 1").fetchone():
                raise ValueError("R20 projection not preserved: " + view)
    for query in (
        """SELECT ec,equation_id,name,partition,kind,ez_ready,flux_id,terms,evidence,
                   inherited_only,unverified_only,scope_conflict FROM previous.annotation_lookup
           EXCEPT SELECT ec,equation_id,name,partition,kind,ez_ready,flux_id,terms,evidence,
                   inherited_only,unverified_only,scope_conflict FROM main.annotation_lookup""",
        """SELECT equation_id,ec,ez_ready FROM main.annotation_lookup
           EXCEPT SELECT equation_id,ec,ez_ready FROM previous.annotation_lookup
           EXCEPT SELECT equation_id,ec,ready FROM broad_label""",
        """SELECT equation_id,ec,ready FROM broad_label
           EXCEPT SELECT equation_id,ec,ez_ready FROM main.annotation_lookup
           WHERE strict_structure AND NOT scope_conflict AND NOT unverified_only""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM broad_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM broad_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT id,chemical_key FROM previous.replay_equation WHERE strict_structure
           EXCEPT SELECT id,chemical_key FROM main.replay_equation WHERE strict_structure""",
        """SELECT id FROM main.replay_equation WHERE strict_structure
           EXCEPT SELECT id FROM previous.replay_equation WHERE strict_structure
           EXCEPT SELECT parent FROM broad_receipt""",
        """SELECT id,name,kind,partition,terms,flux_id FROM previous.replay_equation
           EXCEPT SELECT id,name,kind,partition,terms,flux_id FROM main.replay_equation""",
        """SELECT id FROM broad_outcome LEFT JOIN
           (SELECT parent,count(DISTINCT child) AS n FROM main.replay_active_instance GROUP BY parent)
           ON id=parent WHERE children!=coalesce(n,0)""",
        """SELECT a.parent FROM broad_added a JOIN broad_outcome p ON p.id=a.parent
           JOIN broad_outcome c ON c.id=a.child
           WHERE p.partition!=c.partition OR p.strict_structure OR NOT c.strict_structure""",
        """SELECT accession FROM broad_match GROUP BY source,accession HAVING count(*)!=1""",
        """SELECT id FROM previous.direct_outcome WHERE strict_structure AND ec=''
           EXCEPT SELECT equation_id FROM broad_gap""",
        """SELECT id FROM previous.direct_outcome WHERE structure IN ('indexed_partial','indexed_hypotheses_only')
           EXCEPT SELECT parent FROM broad_inverse""",
        """SELECT parent,ordinal,chemical_key FROM broad_match WHERE decision='verified_drawing'
           EXCEPT SELECT parent,ordinal,chemical_key FROM broad_receipt""",
        """SELECT parent,ordinal,chemical_key FROM broad_receipt
           EXCEPT SELECT parent,ordinal,chemical_key FROM broad_match WHERE decision='verified_drawing'""",
        """SELECT equation_id FROM broad_active_side GROUP BY 1
           HAVING count(*)!=2 OR count(DISTINCT side)!=2""",
        """SELECT id FROM broad_outcome EXCEPT SELECT equation_id FROM broad_active_side""",
        """SELECT parent FROM broad_receipt JOIN main.replay_equation e USING(chemical_key)
           WHERE e.strict_structure AND e.id!=parent""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R21 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True, expected_parents=(16711, 5301))
    _table(db, stage / "structure_variants.csv", "SELECT * FROM broad_drawing ORDER BY id")
    _table(db, stage / "structure_addresses.csv", """
        SELECT 'R11:'||o.parent||'@'||o.ordinal AS address,o.*,b.ec AS parent_ec_only
        FROM broad_origin o JOIN broad_outcome b ON b.id=o.parent
        ORDER BY o.parent,length(o.ordinal),o.ordinal""")
    for name in ("added", "gap", "scope", "label", "outcome", "receipt", "repair", "side",
                 "active_side", "domain", "digit", "inverse", "match", "form", "form_parent", "cargo"):
        order = "1,2,3,4" if name == "match" else "1,2,3" if name == "scope" else "1,2"
        _table(db, stage / ("broad_" + name + ".csv" if name in ("domain", "digit", "inverse", "form")
                            else name + ".csv"), f"SELECT * FROM broad_{name} ORDER BY {order}")
    _table(db, stage / "without_ec.csv", "SELECT * FROM broad_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM broad_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.id,a.name,a.partition,a.structure,b.child,a.ec,a.handoff,
            coalesce(r.detail,b.proof) AS proof
        FROM broad_outcome a LEFT JOIN broad_receipt r ON r.parent=a.id
        LEFT JOIN broad_added b ON b.parent=a.id
        WHERE r.parent IS NOT NULL OR b.child IS NOT NULL ORDER BY a.id,b.child""")
    return stats


def build(root, output):
    from . import agd_broad_cargo, agd_broad_forms, agd_broad_inverse, agd_broad_scope, agd_broad_overlay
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
    report = dict(release=_BROAD, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["inverse"] = agd_broad_inverse.audit(root, db)
            report["forms"] = agd_broad_forms.audit(root, db)
            report["cargo"] = agd_broad_cargo.audit(root, db)
            report["scope"] = agd_broad_scope.audit(root, db)
            report["outcomes"] = agd_broad_overlay.overlay(db)
            report["catalogue"] = agd_broad_overlay.catalogue(db)
            print("Decisions", report["outcomes"], flush=True)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"] = _export(db, stage)
            print("Coverage", report["coverage"], flush=True)
        for name, sha in hashes.items():
            if name.startswith(("open_pool/", "routing/")) or name in (
                    "drawing.csv", "record.csv", "factor.csv", "space.csv", "address.csv",
                    "origin.csv", "form.csv", "locant.csv", "withheld.csv",
                    "digits.jsonl", "digit.csv", "domain.csv", "inverse.csv", "inverse_match.csv"):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_BROAD)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r20", version="r21")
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
