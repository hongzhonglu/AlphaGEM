"""R19: independent whole-equation verification of unlabeled transport and missing source records."""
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
from .agd_union_interface import _CROSS, build_index
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256


_BASE = "outputs/agd-source-domains-20261221/AGD-v2.7-R18"
_PIN = "6e8baacdc8a7d5c18003ca74dbbf990087c859c54c3fc0e4dc377709e1e77916"


def _validate(db, base):
    n = check_previous_tables(db, base)
    for query in (
        """SELECT * FROM previous.replay_active_instance EXCEPT SELECT * FROM main.cross_prior_replay_active_instance""",
        """SELECT * FROM main.cross_prior_replay_active_instance EXCEPT SELECT * FROM previous.replay_active_instance""",
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.cross_prior_annotation_lookup""",
        """SELECT * FROM main.cross_prior_annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup""",
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM main.annotation_lookup WHERE partition='metabolic' OR ez_ready
            EXCEPT SELECT * FROM previous.annotation_lookup""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
            EXCEPT SELECT id,ec,handoff,strict_structure FROM cross_outcome""",
        """SELECT id,handoff,strict_structure FROM previous.finite_outcome
            EXCEPT SELECT id,handoff,strict_structure FROM cross_outcome""",
        """SELECT id,ec FROM previous.finite_outcome WHERE ec!='' EXCEPT SELECT id,ec FROM cross_outcome""",
        """SELECT id FROM cross_outcome LEFT JOIN
            (SELECT parent,count(DISTINCT child) AS n FROM main.replay_active_instance GROUP BY parent)
            ON id=parent WHERE children!=coalesce(n,0)""",
        """SELECT parent,child FROM finite_legacy WHERE decision='no_independent_original_pair'
            EXCEPT SELECT parent,child FROM cross_family""",
        """SELECT a.accession FROM previous.annotation_source a LEFT JOIN cross_bigg_source b USING(accession)
            WHERE a.source='BiGG' AND a.decision IN ('exact','new_closed')
            AND json_extract(a.packet,'$.projection') IS NULL AND b.child IS NOT a.equation_id""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R19 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True, expected_parents=(16719, 5303))
    for name in ("added", "bigg", "bigg_source", "family", "parent", "transport", "unassigned", "label", "outcome"):
        order = "1,2,3,4" if name == "unassigned" else "1,2,3" if name == "transport" else "1,2"
        _table(db, stage / (name + ".csv"), f"SELECT * FROM cross_{name} ORDER BY {order}")
    _table(db, stage / "source_drawings.csv", "SELECT * FROM cross_drawing ORDER BY accession")
    _table(db, stage / "without_ec.csv", "SELECT * FROM cross_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM cross_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.parent,b.name,b.partition,a.relation,a.child,c.name AS child_name,b.ec AS parent_ec,
            c.ec AS child_ec,c.handoff AS child_handoff,a.substitutions,a.proof
        FROM cross_added a JOIN cross_outcome b ON a.parent=b.id JOIN cross_outcome c ON a.child=c.id
        ORDER BY a.parent,a.child""")
    _table(db, stage / "source_recovery.csv", """
        SELECT b.accession,b.child,f.name,f.partition,f.ec,a.decision AS previous,
            json_extract(b.detail,'$.crossed') AS repaired_molecules,
            json_extract(b.detail,'$.packet.prior_targets') AS prior_targets,
            CASE WHEN json_array_length(b.detail,'$.packet.prior_targets')=0 THEN 'no_previous_target'
                 WHEN b.child IN (SELECT value FROM json_each(b.detail,'$.packet.prior_targets'))
                 THEN 'same_target' ELSE 'different_target' END AS comparison
        FROM cross_bigg_source b JOIN main.annotation_source a USING(accession)
        JOIN cross_outcome f ON b.child=f.id
        WHERE a.source='BiGG' AND a.equation_id IS NULL AND b.decision='exact_column'
        ORDER BY 1,2""")
    return stats

def build(root, output):
    from . import agd_cross_bigg, agd_cross_drawings, agd_cross_family, agd_cross_transport, agd_cross_outcomes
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
    report = dict(release=_CROSS, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["bigg"] = agd_cross_bigg.audit(root, db)
            report["drawings"] = agd_cross_drawings.audit(root, db)
            report["family"] = agd_cross_family.audit(root, db)
            report["transport"] = agd_cross_transport.audit(root, db)
            report["outcomes"] = agd_cross_outcomes.overlay(db)
            print("Decisions", report["outcomes"], flush=True)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"] = _export(db, stage)
            print("Coverage", report["coverage"], flush=True)
        for name, sha in hashes.items():
            if name.startswith(("open_pool/", "routing/")) or name in (
                    "drawing.csv", "record.csv", "factor.csv", "space.csv", "address.csv",
                    "origin.csv", "form.csv", "locant.csv", "withheld.csv", "active_side.csv",
                    "digits.jsonl", "digit.csv", "domain.csv", "inverse.csv", "inverse_match.csv"):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_CROSS)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r18", version="r19")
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
