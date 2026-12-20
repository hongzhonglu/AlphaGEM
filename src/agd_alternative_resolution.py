"""R26: retract no history; verify alternative reactions for existing EC links."""
import argparse
import json
from pathlib import Path

from . import agd_alternative_review
from .agd_annotation_union import _table
from .agd_union_interface import _ALTERNATIVE
from .agd_union_prepare import dump
from .agd_variant_resolution import check_previous_tables

_BASE = "outputs/agd-paired-instances-20261221/AGD-v2.7-R25"
_PIN = "04e563b8ff89cda3205c303deeb37ec0a1bb2ac7e6ca01fc9b79a1f3b647e5a5"


def _overlay(db):
    db.execute("""CREATE TABLE alternative_prior_outcome AS SELECT * FROM acid_outcome
                  WHERE id IN (SELECT equation_id FROM alternative_ready)""")
    for view in ("annotation_lookup", "replay_equation"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        prefix = "CREATE VIEW " + view + " AS"
        if not sql.startswith(prefix):
            raise ValueError("Unexpected projection: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(prefix, "CREATE VIEW alternative_prior_" + view + " AS", 1))
    db.execute("""CREATE VIEW annotation_lookup AS
        SELECT a.ec,a.equation_id,a.name,a.partition,a.kind,a.strict_structure,
               max(a.ez_ready,r.ec IS NOT NULL) AS ez_ready,a.flux_id,a.terms,
               a.evidence||CASE WHEN r.ec IS NOT NULL THEN ',r26_documented_alternative' ELSE '' END AS evidence,
               a.inherited_only,a.unverified_only,a.scope_conflict
        FROM alternative_prior_annotation_lookup a LEFT JOIN alternative_ready r USING(equation_id,ec)""")
    db.execute("""CREATE VIEW replay_equation AS
        SELECT id,name,partition,kind,terms,strict_structure,
               max(ez_ready,id IN (SELECT equation_id FROM alternative_ready)) AS ez_ready,flux_id,chemical_key
        FROM alternative_prior_replay_equation""")
    for rid, raw in db.execute("SELECT id,detail FROM alternative_prior_outcome"):
        detail = json.loads(raw)
        approved = dict(db.execute("""SELECT ec,sabio FROM alternative_review
            WHERE equation_id=? AND ready ORDER BY ec""", (rid,)))
        detail["prior_r25_scope_check"] = detail.pop("scope_check")
        detail.update(handoff_ec=sorted(approved), handoff_reason="ready_for_preparation",
                      alternative_sources=approved)
        db.execute("""UPDATE acid_outcome SET handoff=1,ec_decision='documented_alternative',detail=?
                      WHERE id=? AND NOT handoff""", (dump(detail), rid))


def _validate(db, base):
    n = check_previous_tables(db, base, archives={"acid_outcome": "alternative_prior_outcome"})
    for view in ("annotation_lookup", "replay_equation"):
        for a, b in (("previous.", "main.alternative_prior_"), ("main.alternative_prior_", "previous.")):
            if db.execute(f"SELECT * FROM {a}{view} EXCEPT SELECT * FROM {b}{view} LIMIT 1").fetchone():
                raise ValueError("Changed previous projection: " + view)
    for q in (
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM alternative_ready)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT id,ec,strict_structure,children FROM previous.acid_outcome EXCEPT
           SELECT id,ec,strict_structure,children FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT * FROM main.alternative_prior_outcome EXCEPT SELECT * FROM previous.acid_outcome""",
        """SELECT id,name,terms,kind,flux_id,chemical_key,strict_structure,partition FROM previous.replay_equation
           EXCEPT SELECT id,name,terms,kind,flux_id,chemical_key,strict_structure,partition FROM main.replay_equation""",
        """SELECT equation_id,ec FROM previous.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM main.annotation_lookup WHERE ez_ready""",
        """SELECT equation_id,ec FROM main.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM alternative_ready""",
        """SELECT id FROM previous.acid_outcome WHERE json_extract(detail,'$.handoff_reason')='specific_scope_unconfirmed'
           EXCEPT SELECT equation_id FROM alternative_review""",
        """SELECT equation_id FROM alternative_ready EXCEPT SELECT id FROM main.replay_equation WHERE ez_ready""",
    ):
        if db.execute(q + " LIMIT 1").fetchone():
            raise ValueError("Changed R26 evidence: " + q)
    return n

def _review(root, db, report):
    report["review"] = agd_alternative_review.audit(root, db)
    _overlay(db)
    report["delta"] = report["review"]["decisions"]


def _artifacts(db, stage, base, hashes):
    from .agd_paired_resolution import _artifacts as export_prior
    _table(db, stage / "alternative_review.csv", "SELECT * FROM alternative_review ORDER BY 1,2")
    _table(db, stage / "alternative_prior_outcome.csv", "SELECT * FROM alternative_prior_outcome ORDER BY id")
    return export_prior(db, stage, base, hashes)


def build(root, output):
    from .agd_paired_resolution import publish

    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_ALTERNATIVE, previous="r25",
                   version="r26", review=_review, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
