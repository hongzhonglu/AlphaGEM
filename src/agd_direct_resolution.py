"""R20: replay original source structures and verify historical labels against primary equations."""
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
from .agd_union_interface import _DIRECT, build_index
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256


_BASE = "outputs/agd-cross-sources-20261221/AGD-v2.7-R19"
_PIN = "9de1004fb009edd665db5eebe0e22646d888f8d8b1b085671d62ac1f32a3fee3"


def _validate(db, base):
    n = check_previous_tables(db, base)
    for view in ("replay_active_instance", "replay_equation", "annotation_lookup"):
        old, saved = "previous." + view, "main.direct_prior_" + view
        for left, right in ((old, saved), (saved, old)):
            if db.execute(f"SELECT * FROM {left} EXCEPT SELECT * FROM {right} LIMIT 1").fetchone():
                raise ValueError("R19 projection not preserved: " + view)
    for query in (
        """SELECT ec,equation_id,name,partition,kind,ez_ready,flux_id,terms,evidence,
                   inherited_only,unverified_only,scope_conflict FROM previous.annotation_lookup
           EXCEPT SELECT ec,equation_id,name,partition,kind,ez_ready,flux_id,terms,evidence,
                   inherited_only,unverified_only,scope_conflict FROM main.annotation_lookup""",
        """SELECT equation_id,ec,ez_ready FROM main.annotation_lookup
           EXCEPT SELECT equation_id,ec,ez_ready FROM previous.annotation_lookup
           EXCEPT SELECT equation_id,ec,ready FROM direct_label""",
        """SELECT equation_id,ec,ready FROM direct_label
           EXCEPT SELECT equation_id,ec,ez_ready FROM main.annotation_lookup
           WHERE strict_structure AND NOT scope_conflict AND NOT unverified_only""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM direct_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM direct_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT id,chemical_key FROM previous.replay_equation WHERE strict_structure
           EXCEPT SELECT id,chemical_key FROM main.replay_equation WHERE strict_structure""",
        """SELECT id FROM main.replay_equation WHERE strict_structure
           EXCEPT SELECT id FROM previous.replay_equation WHERE strict_structure
           EXCEPT SELECT parent FROM direct_receipt""",
        """SELECT id,name,kind,partition,terms,flux_id FROM previous.replay_equation
           EXCEPT SELECT id,name,kind,partition,terms,flux_id FROM main.replay_equation""",
        """SELECT id FROM direct_outcome LEFT JOIN
           (SELECT parent,count(DISTINCT child) AS n FROM main.replay_active_instance GROUP BY parent)
           ON id=parent WHERE children!=coalesce(n,0)""",
        """SELECT a.parent FROM direct_added a JOIN direct_outcome p ON p.id=a.parent
           JOIN direct_outcome c ON c.id=a.child
           WHERE p.partition!=c.partition OR p.strict_structure OR NOT c.strict_structure""",
        """SELECT accession FROM direct_source GROUP BY 1 HAVING count(*)!=1""",
        """SELECT equation_id FROM direct_active_side GROUP BY 1
           HAVING count(*)!=2 OR count(DISTINCT side)!=2""",
        """SELECT id FROM direct_outcome EXCEPT SELECT equation_id FROM direct_active_side""",
        """SELECT parent FROM direct_receipt JOIN main.replay_equation e USING(chemical_key)
           WHERE e.strict_structure AND e.id!=parent""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R20 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True, expected_parents=(16719, 5303))
    for name in ("added", "xml_member", "xml", "parent", "parent_source", "original", "scope",
                 "label", "outcome", "receipt", "repair", "side", "active_side"):
        order = "1,2,3,4" if name in ("scope", "parent", "original") else "1,2"
        _table(db, stage / (name + ".csv"), f"SELECT * FROM direct_{name} ORDER BY {order}")
    _table(db, stage / "without_ec.csv", "SELECT * FROM direct_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM direct_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.id,a.name,a.partition,a.structure,b.child,a.ec,a.handoff,
            coalesce(r.detail,b.proof) AS proof
        FROM direct_outcome a LEFT JOIN direct_receipt r ON r.parent=a.id
        LEFT JOIN direct_added b ON b.parent=a.id
        WHERE r.parent IS NOT NULL OR b.child IS NOT NULL ORDER BY a.id,b.child""")
    _table(db, stage / "source_recovery.csv", """
        SELECT b.accession,b.child,f.name,f.partition,f.ec,a.decision AS previous,b.detail
        FROM direct_xml b JOIN main.annotation_source a USING(accession)
        JOIN direct_outcome f ON b.child=f.id
        WHERE a.source='BiGG' AND a.equation_id IS NULL AND b.decision='exact_column'
        ORDER BY 1,2""")
    return stats


def build(root, output):
    from . import agd_direct_xml, agd_direct_parent, agd_direct_originals, agd_direct_scope, agd_direct_overlay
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
    report = dict(release=_DIRECT, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["xml"] = agd_direct_xml.audit(root, db)
            report["parent"] = agd_direct_parent.audit(root, db)
            report["originals"] = agd_direct_originals.audit(root, db)
            report["scope"] = agd_direct_scope.audit(root, db)
            report["outcomes"] = agd_direct_overlay.overlay(db)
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
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_DIRECT)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r19", version="r20")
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
