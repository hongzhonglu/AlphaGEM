"""R32: chemical-class resolution of direct Rhea children previously lacking EC."""
import argparse
from collections import Counter
from pathlib import Path

from . import agd_primary_classes
from .agd_class_resolution import _artifacts, _refresh
from .agd_paired_resolution import publish
from .agd_series_register import _materials
from .agd_union_interface import _PRIMARY_CLASSES
from .agd_union_prepare import dump
from .agd_variant_resolution import check_previous_tables


_BASE = "outputs/agd-class-edges-20261221/AGD-v2.7-R31"
_PIN = "7170557426cd78a399bc1ed0e596bed31cd12db95f68b4bbfb75ad81db2d890f"


def _review(root, db, report):
    decisions, stats = agd_primary_classes.collect(root, db)
    counts, members = Counter(), set()
    for (rid, code, parent, ec), (state, detail) in sorted(decisions.items()):
        detail["release"] = "r32"
        db.execute("INSERT INTO class_review VALUES(?,?,?,?,?,?)",
                   (rid, code, parent, ec, state, dump(detail)))
        if state != "verified":
            continue
        if (detail["adverse"] or detail["represented_by"] or detail["source_ec"] or not detail["proof"]
                or detail["chemical_check"] != "verified" or detail["note_review"] is None
                or ec not in detail["current_clauses"] or not _materials(db, rid)):
            raise ValueError("Inconsistent primary class: " + rid)
        if rid not in members:
            db.execute("INSERT INTO class_prior_outcome SELECT * FROM acid_outcome WHERE id=? AND ec=''", (rid,))
            if db.execute("SELECT changes()").fetchone()[0] != 1:
                raise ValueError("Not an unlabelled equation: " + rid)
            db.execute("""INSERT INTO class_equation SELECT * FROM replay_equation WHERE id=?
                        AND partition='metabolic' AND strict_structure AND ez_ready AND chemical_key=?""",
                       (rid, detail["chemical_key"]))
            if db.execute("SELECT changes()").fetchone()[0] != 1:
                raise ValueError("Changed material column: " + rid)
            members.add(rid)
        record = {k: detail[k] for k in ("chemical_key", "represented_by", "scope", "specific_activity_inferred",
                  "target_protein_assigned", "assay_direction", "flux_transfer", "direct_child_ec", "release")}
        method = detail["proof"]["method"]
        db.execute("INSERT INTO class_label VALUES(?,?,?,?,?,?)",
                   (rid, ec, code, parent, 1, dump(dict(record, method=method))))
        counts[method] += 1
    db.execute("DROP VIEW annotation_lookup")
    db.execute("""CREATE VIEW annotation_lookup AS SELECT * FROM class_prior_lookup
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
               e.terms,CASE WHEN json_extract(l.detail,'$.release')='r32'
                 THEN 'r32_verified_subclass' ELSE 'r31_verified_subclass' END,1,0,0
        FROM class_label l JOIN class_equation e ON e.id=l.equation_id""")
    _refresh(db)
    report.update(primary_classes=stats, delta=dict(newly_labelled=len(members), pairs=sum(counts.values()),
                                                    methods=dict(counts)))


def _validate(db, base):
    n = check_previous_tables(db, base, append=("class_review", "class_label", "class_prior_outcome", "class_equation"),
                              archives={"acid_outcome": "class_prior_outcome"})
    for sql in (
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM main.annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup
           EXCEPT SELECT * FROM main.annotation_lookup WHERE evidence='r32_verified_subclass'""",
        """SELECT * FROM previous.replay_equation EXCEPT SELECT * FROM main.replay_equation""",
        """SELECT * FROM main.replay_equation EXCEPT SELECT * FROM previous.replay_equation""",
        """SELECT * FROM main.class_equation EXCEPT SELECT * FROM previous.replay_equation""",
        """SELECT * FROM main.class_prior_outcome EXCEPT SELECT * FROM previous.class_prior_outcome
           EXCEPT SELECT * FROM previous.acid_outcome WHERE ec=''""",
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM main.class_label
           WHERE json_extract(detail,'$.release')='r32') EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT id FROM main.class_equation GROUP BY id HAVING count(*)!=1""",
        """SELECT id FROM main.class_prior_outcome GROUP BY id HAVING count(*)!=1""",
    ):
        if row := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("Class evidence mismatch: " + sql + str(row))
    return n


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_PRIMARY_CLASSES, previous="r31",
                   version="r32", review=_review, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
