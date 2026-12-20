"""R30: correct class contradictions without rewriting a reaction or its sources."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from . import agd_clause_discrepancy as clauses
from . import agd_relative_names as names
from . import agd_transfer_review as transfers
from .agd_annotation_union import _table
from .agd_paired_resolution import publish
from .agd_parent_resolution import _artifacts as export_prior
from .agd_union_interface import _DISCREPANCY
from .agd_union_prepare import dump
from .agd_variant_resolution import check_previous_tables

_BASE = "outputs/agd-parent-evidence-20261221/AGD-v2.7-R29"
_PIN = "47af563efba191f391f2df6112d50c70f075768e70fb22e617ebdd2fe3b2b880"
_CONFLICT = {"different_acceptor_direct", "different_acceptor_ancestor", "disjoint_equation"}
_SCHEMA = (
    """CREATE TABLE discrepancy_review(equation_id TEXT,ec TEXT,decision TEXT NOT NULL,
       action TEXT NOT NULL CHECK(action IN ('retain','conflict','unverified','no_link')),
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""",
    """CREATE TABLE discrepancy_withheld(equation_id TEXT,ec TEXT,was_ready INTEGER NOT NULL,
       action TEXT NOT NULL CHECK(action IN ('conflict','unverified')),decision TEXT NOT NULL,
       PRIMARY KEY(equation_id,ec),FOREIGN KEY(equation_id,ec) REFERENCES discrepancy_review) WITHOUT ROWID""",
)


def _verdict(original, transfer):
    state, proof = original or ("", {})
    independent = transfer.get("independent_review", {})
    if original and not proof["annotation_present"]:
        return state, "no_link"
    if state in ("main_equation", "in_vitro_substitution"):
        return state, "retain"
    if independent.get("exact_current_matches"):
        if state in _CONFLICT:
            raise ValueError("Conflicting primary measurements")
        return "independent_current_witness", "retain"
    if state in _CONFLICT:
        return state, "conflict"
    if (transfer.get("transfer_only") and transfer["extent"] == "complete_mismatch"
            and transfer["previous_decision"] == "different_principal_equation"
            and transfer["checks"] and all(c.get("opposition") == "opposite_stereochemistry"
                and c["source"] in independent.get("stereo_only", []) for c in transfer["checks"])):
        return "opposite_stereo_only_transfer", "conflict"
    # A complete original dossier with no primary or alternative witness is
    # distinct from an incomplete census record. Do not infer inhibition.
    if state in {"transfer_only_unconfirmed", "current_unconfirmed"}:
        return state, "unverified"
    return state or transfer["extent"], "retain"


def _review(root, db, report):
    primary, receipts = clauses.collect(root, db)
    transfer, audit = transfers.collect(root, db)
    current = transfers.check_current(root, db, primary)
    corrections = names.collect(root, db)
    for sql in _SCHEMA:
        db.execute(sql)
    db.executemany("INSERT INTO paired_display VALUES(?,?,?,?)", (
        (mid, old, new, dump(proof)) for mid, (old, new, proof) in sorted(corrections.items())))
    previous = {(r, ec): (ready, conflict, unverified) for r, ec, ready, conflict, unverified in db.execute(
        "SELECT equation_id,ec,ez_ready,scope_conflict,unverified_only FROM annotation_lookup")}
    counts = Counter()
    for pair in sorted(set(primary) | set(transfer)):
        src, census = primary.get(pair), transfer.get(pair, {})
        review = current.get(pair, {})
        if review and not review.get("tested") and not review.get("requires_site_review"):
            raise ValueError("Missing independent comparison: " + str(pair))
        reason, action = _verdict(src, dict(census, independent_review=review) if review else census)
        if (pair in previous) == (action == "no_link"):
            raise ValueError("Changed prior label: " + str(pair))
        detail = dict(transfer=census, original=src[1] if src else None, prior=previous.get(pair),
                      excludes_secondary_activity=False, flux_transfer=False)
        db.execute("INSERT INTO discrepancy_review VALUES(?,?,?,?,?)", (*pair, reason, action, dump(detail)))
        if action in ("conflict", "unverified"):
            ready, blocked, uncertain = previous[pair]
            if blocked or uncertain:
                raise ValueError("Previously excluded relation")
            db.execute("INSERT INTO discrepancy_withheld VALUES(?,?,?,?,?)", (*pair, ready, action, reason))
        counts[action] += 1
    _project(db)
    report.update(primary_receipts=receipts, transfers=audit, display_inputs=names.PINS,
                  delta=dict(counts, display_names=len(corrections)))


def _project(db):
    db.execute("""CREATE TABLE discrepancy_prior_outcome AS SELECT * FROM acid_outcome
        WHERE id IN (SELECT equation_id FROM discrepancy_withheld)""")
    db.execute("CREATE TABLE discrepancy_prior_lookup AS SELECT * FROM annotation_lookup")
    db.execute("CREATE UNIQUE INDEX discrepancy_lookup_key ON discrepancy_prior_lookup(equation_id,ec)")
    db.execute("DROP VIEW annotation_lookup")
    db.execute("""CREATE VIEW annotation_lookup AS
        SELECT a.ec,a.equation_id,a.name,a.partition,a.kind,a.strict_structure,
               CASE WHEN w.ec IS NULL THEN a.ez_ready ELSE 0 END AS ez_ready,a.flux_id,a.terms,
               a.evidence||coalesce(',r30_'||w.decision,'') AS evidence,a.inherited_only,
               max(a.unverified_only,w.action IS 'unverified') AS unverified_only,
               max(a.scope_conflict,w.action IS 'conflict') AS scope_conflict
        FROM discrepancy_prior_lookup a LEFT JOIN discrepancy_withheld w USING(equation_id,ec)""")
    sql, = db.execute("SELECT sql FROM sqlite_master WHERE name='replay_equation' AND type='view'").fetchone()
    prefix = "CREATE VIEW replay_equation AS"
    if not sql.startswith(prefix):
        raise ValueError("Unexpected replay view")
    db.execute("DROP VIEW replay_equation")
    db.execute(sql.replace(prefix, "CREATE VIEW discrepancy_prior_equation AS", 1))
    db.execute("""CREATE VIEW replay_equation AS
        SELECT e.id,e.name,e.partition,e.kind,e.terms,e.strict_structure,
               coalesce(x.ready,e.ez_ready) AS ez_ready,e.flux_id,e.chemical_key
        FROM discrepancy_prior_equation e LEFT JOIN (
            SELECT equation_id,max(ez_ready AND NOT scope_conflict AND NOT unverified_only) AS ready
            FROM annotation_lookup WHERE equation_id IN (SELECT equation_id FROM discrepancy_withheld)
            GROUP BY equation_id) x ON x.equation_id=e.id""")
    active, withheld = defaultdict(list), defaultdict(dict)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup WHERE ez_ready
            AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
        active[rid].append(ec)
    for rid, ec, action, reason in db.execute("SELECT equation_id,ec,action,decision FROM discrepancy_withheld"):
        withheld[rid][ec] = dict(action=action, reason=reason)
    for rid, labels, valid, ok, raw in db.execute("""SELECT i.id,i.lookup_ec,i.verified_scope_ec,i.eligible,p.detail
            FROM annotation_inventory i JOIN discrepancy_prior_outcome p USING(id)"""):
        data = json.loads(raw)
        data.update(lookup_ec=labels, handoff_ec=active[rid], discrepancy=withheld[rid],
                    handoff_reason="ready_for_preparation" if ok else "insufficient_clause_support")
        db.execute("UPDATE acid_outcome SET ec=?,ec_decision=?,handoff=?,detail=? WHERE id=?",
                   (valid, "current_in_scope" if valid else "insufficient_clause_support", ok, dump(data), rid))


def _validate(db, base):
    n = check_previous_tables(db, base, append=("paired_display",),
                              archives={"acid_outcome": "discrepancy_prior_outcome"})
    for sql in (
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM discrepancy_prior_lookup""",
        """SELECT * FROM discrepancy_prior_lookup EXCEPT SELECT * FROM previous.annotation_lookup""",
        """SELECT * FROM previous.replay_equation EXCEPT SELECT * FROM discrepancy_prior_equation""",
        """SELECT * FROM discrepancy_prior_equation EXCEPT SELECT * FROM previous.replay_equation""",
        """SELECT id,formula,charge,smiles FROM previous.acid_active_compound
           EXCEPT SELECT id,formula,charge,smiles FROM main.acid_active_compound""",
        """SELECT mid,name FROM main.paired_display EXCEPT SELECT id,name FROM main.acid_active_compound""",
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM discrepancy_withheld)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT * FROM discrepancy_prior_outcome EXCEPT SELECT * FROM previous.acid_outcome""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT equation_id,ec FROM previous.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM main.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM discrepancy_withheld WHERE was_ready""",
        """SELECT equation_id,ec FROM main.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup WHERE ez_ready""",
    ):
        if row := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("Source discrepancy mismatch: " + sql + str(row))
    return n


def _artifacts(db, stage, base, hashes):
    for name in ("review", "withheld", "prior_outcome"):
        _table(db, stage / ("discrepancy_" + name + ".csv"), f"SELECT * FROM discrepancy_{name} ORDER BY 1,2")
    return export_prior(db, stage, base, hashes)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_DISCREPANCY, previous="r29",
                   version="r30", review=_review, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
