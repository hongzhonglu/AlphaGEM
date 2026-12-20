"""R36: structure-only access independent of EC, with all model permissions unchanged."""
import argparse
from pathlib import Path

from .agd_annotation_union import _table
from .agd_paired_resolution import publish
from .agd_supplement_resolution import artifacts as prior_artifacts
from .agd_union_interface import _UNLABELLED
from .agd_unlabelled_index import materialize
from .agd_variant_resolution import check_previous_tables


_BASE = "outputs/agd-ontology-members-20261221/AGD-v2.7-R35"
_PIN = "de48baf0e82331a59d865584d4c1463a2cbd9bff31376e4fd2c5524fd48ea36d"


def _validate(db, base):
    n = check_previous_tables(db, base)
    for table in ("annotation_lookup", "annotation_inventory", "replay_equation"):
        for a, b in (("main", "previous"), ("previous", "main")):
            if db.execute(f"SELECT * FROM {a}.{table} EXCEPT SELECT * FROM {b}.{table} LIMIT 1").fetchone():
                raise ValueError("Changed primary evidence: " + table)
    for sql in (
        """SELECT u.origin FROM unlabelled_route u JOIN main.acid_outcome o ON u.origin=o.id
           WHERE u.partition!=o.partition OR u.relation IS NOT CASE
             WHEN o.strict_structure AND u.member=u.origin THEN 'original'
             WHEN NOT o.strict_structure AND o.children>0 AND u.member!='' THEN 'verified_instance'
             WHEN NOT o.strict_structure AND o.children=0 AND u.member='' THEN 'no_verified_structure' END""",
        """SELECT origin,member FROM unlabelled_route WHERE relation='verified_instance'
           EXCEPT SELECT parent,child FROM main.replay_active_instance""",
        """SELECT i.parent,i.child FROM main.replay_active_instance i JOIN main.acid_outcome o
           ON i.parent=o.id WHERE o.ec='' EXCEPT SELECT origin,member FROM unlabelled_route""",
        """SELECT member,master FROM unlabelled_review WHERE decision='verified'
           EXCEPT SELECT member,master FROM unlabelled_family""",
        """SELECT member FROM unlabelled_family WHERE json_extract(detail,'$.source_synonym') IS NOT 0""",
    ):
        if db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("Unaccounted non-EC relation: " + sql)
    return n


def _artifacts(db, stage, base, hashes):
    for name in ("unlabelled_route", "unlabelled_family", "unlabelled_review", "unlabelled_term"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM {name} ORDER BY 1,2,3")
    return prior_artifacts(db, stage, base, hashes)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_UNLABELLED, previous="r35",
                   version="r36", review=materialize, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
