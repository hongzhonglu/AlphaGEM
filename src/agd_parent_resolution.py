"""R29. Index verified chemical subclasses separately from direct EC assignments."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re

from . import agd_direct_scope as direct
from .agd_annotation_union import _table
from .agd_paired_resolution import publish
from .agd_parent_evidence import collect
from .agd_relative_resolution import _artifacts as export_prior
from .agd_series_register import _existing, _materials
from .agd_series_scope import _notes
from .agd_union_interface import _PARENT
from .agd_union_prepare import dump
from .agd_variant_resolution import check_previous_tables

_BASE = "outputs/agd-relative-series-20261221/AGD-v2.7-R28"
_PIN = "51e3884da14f9b3e3a789d619084b70be48df6720d0f1e37303ba66f0b09bc3e"
_SCHEMA = (
    """CREATE TABLE parent_review(equation_id TEXT,accession TEXT REFERENCES paired_source,
       parent TEXT,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
       PRIMARY KEY(equation_id,accession,parent)) WITHOUT ROWID""",
    """CREATE TABLE parent_label(equation_id TEXT,ec TEXT,accession TEXT,parent TEXT,
       ready INTEGER NOT NULL CHECK(ready IN (0,1)),detail TEXT NOT NULL CHECK(json_valid(detail)),
       PRIMARY KEY(equation_id,ec),FOREIGN KEY(equation_id,accession,parent)
       REFERENCES parent_review(equation_id,accession,parent)) WITHOUT ROWID""",
)


def _check_scope(db, proof, ec, definitions):
    packet = json.loads(db.execute(
        "SELECT packet FROM annotation_source WHERE source='Rhea' AND accession=?",
        (proof["parent"],)).fetchone()[0])
    if direct._eligibility("Rhea", packet["id"], packet, ec, definitions, {}, {}):
        raise ValueError("Parent is not a current primary classification")
    # Only a single-site chemical column was matched. An explicit denial of
    # transmembrane pumping is compatible; do not strip substrate exclusions.
    notes = proof["parent_notes"][ec]
    notes = re.sub(r"(?:^|-!-) (?:Unlike EC [\d.]+, )?this enzyme does not pump "
                   r"(?:protons?|proteons?) (?:or|of) sodium ions across the membrane\.(?= -!-|$)", "", notes)
    if _notes(notes, proof["parent_equation"]) is None:
        raise ValueError("Unresolved exclusion in parent clause: " + ec)


def _classify(rid, ec, proof, context, trial):
    labels, eligible, ancestors, blocks = context
    if (rid, ec) in labels:
        return "prior_link", {}
    if proof["source_ec"]:
        return "explicit_child_requires_direct_review", {}
    negative = {k: sorted(blocks[k, ec]) for k in sorted(ancestors[rid] | {rid}) if blocks.get((k, ec))}
    if negative:
        return "prior_counterevidence", {"adverse": negative}
    if (proof["chemical_check"] != "verified" or proof["chemical_key"] != trial["chemical_key"]
            or proof["proof"]["redox_replay"] != "both_directions" or len(proof["direction_links"]) != 4
            or ec not in proof["current_clauses"] or ec not in proof["current_ec"]
            or proof["proof"]["forward_h"] != proof["proof"]["parent_h"]
            or proof["proof"]["reverse_h"] != proof["proof"]["child_h"]):
        raise ValueError("Unverified parent clause: " + rid)
    reps = sorted(set(trial["related_by"]) & eligible[ec])
    evidence = dict(chemical_key=trial["chemical_key"], represented_by=reps, n=trial["n"],
                    basis="verified_subclass", scope="chemical_class_only", parent=proof["parent"],
                    specific_activity_inferred=False, target_protein_assigned=False, assay_direction=None,
                    flux_transfer=False, direct_child_ec=False)
    return ("represented_ion" if reps else "retrieval"), evidence


def _review(root, db, report):
    records, stats = collect(root, db)
    definitions = direct._definitions(direct._check(root / direct._ENZYME,
                                      stats["inputs"][direct._ENZYME]).read_text())
    context = _existing(db)
    for sql in _SCHEMA:
        db.execute(sql)
    tally = Counter()
    for (rid, code, parent), (decision, proof) in sorted(records.items()):
        trial = json.loads(db.execute("""SELECT detail FROM paired_trial
            WHERE equation_id=? AND accession=?""", (rid, code)).fetchone()[0])
        proof["index_decisions"] = {}
        rows = []
        for ec in proof["current_ec"]:
            reason, evidence = _classify(rid, ec, proof, context, trial)
            if reason in ("represented_ion", "retrieval"):
                _check_scope(db, proof, ec, definitions)
                ready = reason == "retrieval" and _materials(db, rid)
                if not ready and reason == "retrieval":
                    reason = "no_materials"
                rows.append((rid, ec, code, parent, ready, dump(evidence)))
            proof["index_decisions"][ec] = dict(decision=reason, **evidence)
            tally[reason] += 1
        db.execute("INSERT INTO parent_review VALUES(?,?,?,?,?)", (rid, code, parent, decision, dump(proof)))
        db.executemany("INSERT INTO parent_label VALUES(?,?,?,?,?,?)", rows)
    report.update(hierarchy=stats, delta=dict(tally))
    _project(db)


def _project(db):
    db.execute("""CREATE TABLE parent_prior_outcome AS SELECT * FROM acid_outcome
        WHERE id IN (SELECT equation_id FROM parent_label)""")
    for view in ("annotation_lookup", "replay_equation"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        prefix = "CREATE VIEW " + view + " AS"
        if not sql.startswith(prefix):
            raise ValueError("Unexpected view: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(prefix, "CREATE VIEW parent_prior_" + view + " AS", 1))
    db.execute("""CREATE VIEW replay_equation AS
        SELECT id,name,partition,kind,terms,strict_structure,
               max(ez_ready,id IN (SELECT equation_id FROM parent_label WHERE ready)) AS ez_ready,
               flux_id,chemical_key FROM parent_prior_replay_equation""")
    db.execute("""CREATE VIEW annotation_lookup AS SELECT * FROM parent_prior_annotation_lookup
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
               e.terms,'r29_verified_subclass',1,0,0
        FROM parent_label l JOIN replay_equation e ON e.id=l.equation_id""")
    _refresh(db)


def _refresh(db):
    handoff, indexed = defaultdict(list), defaultdict(dict)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup WHERE ez_ready
            AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
        handoff[rid].append(ec)
    for rid, ec, code, parent, raw in db.execute("SELECT equation_id,ec,accession,parent,detail FROM parent_label"):
        indexed[rid][ec] = dict(json.loads(raw), accession=code, parent=parent)
    for rid, labels, valid, active, raw in db.execute("""SELECT i.id,i.lookup_ec,i.verified_scope_ec,
            i.eligible,p.detail FROM annotation_inventory i JOIN parent_prior_outcome p USING(id)"""):
        detail = json.loads(raw)
        reason = ("represented_ionic_form" if all(v["represented_by"] for v in indexed[rid].values())
                  else "not_ready")
        detail.update(parent_index=indexed[rid], lookup_ec=labels, handoff_ec=handoff[rid],
                      handoff_reason="ready_for_preparation" if active else reason)
        db.execute("UPDATE acid_outcome SET ec=?,ec_decision=?,handoff=?,detail=? WHERE id=?",
                   (valid, "current_in_scope", active, dump(detail), rid))


def _validate(db, base):
    n = check_previous_tables(db, base, archives={"acid_outcome": "parent_prior_outcome"})
    for sql in (
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM main.annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup
           EXCEPT SELECT * FROM main.annotation_lookup WHERE evidence='r29_verified_subclass'""",
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM parent_label)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT * FROM parent_prior_outcome EXCEPT SELECT * FROM previous.acid_outcome""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT equation_id,accession FROM main.paired_trial
           EXCEPT SELECT equation_id,accession FROM parent_review""",
        """SELECT id,name,partition,kind,terms,strict_structure,
           max(ez_ready,id IN (SELECT equation_id FROM parent_label WHERE ready)),flux_id,chemical_key
           FROM previous.replay_equation EXCEPT SELECT * FROM main.replay_equation""",
        """SELECT id FROM main.replay_equation EXCEPT SELECT id FROM previous.replay_equation""",
        """SELECT equation_id,ec FROM parent_label WHERE NOT ready
           AND json_array_length(detail,'$.represented_by')=0""",
        """SELECT s.value,l.ec FROM parent_label l,json_each(l.detail,'$.represented_by') s
           EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup
           WHERE ez_ready AND NOT scope_conflict AND NOT unverified_only""",
        """SELECT a.equation_id,a.ec FROM main.annotation_lookup a WHERE a.ez_ready
           EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM parent_label WHERE ready""",
    ):
        if row := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("Parent evidence mismatch: " + sql + str(row))
    return n


def _artifacts(db, stage, base, hashes):
    for name in ("review", "label", "prior_outcome"):
        _table(db, stage / ("parent_" + name + ".csv"), f"SELECT * FROM parent_{name} ORDER BY 1,2,3")
    return export_prior(db, stage, base, hashes)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_PARENT, previous="r28",
                   version="r29", review=_review, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
