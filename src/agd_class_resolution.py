"""R31: bind exact concrete Rhea children to verified chemical classes."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import re

from . import agd_class_edges as edges
from .agd_annotation_union import _table
from .agd_discrepancy_resolution import _artifacts as export_prior
from .agd_paired_resolution import publish
from .agd_series_register import _materials
from .agd_union_interface import _CLASS_EDGES
from .agd_union_prepare import dump
from .agd_variant_resolution import check_previous_tables

_BASE = "outputs/agd-clause-discrepancy-20261221/AGD-v2.7-R30"
_PIN = "c75041f483dce136b9296477ebe19ad19a28fdd2e7f887da02c2764645bf5b21"
_SCHEMA = (
    """CREATE TABLE class_review(equation_id TEXT,accession TEXT,parent TEXT,ec TEXT,decision TEXT NOT NULL,
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,accession,parent,ec)) WITHOUT ROWID""",
    """CREATE TABLE class_label(equation_id TEXT,ec TEXT,accession TEXT,parent TEXT,
       ready INTEGER NOT NULL CHECK(ready IN (0,1)),detail TEXT NOT NULL CHECK(json_valid(detail)),
       PRIMARY KEY(equation_id,ec),FOREIGN KEY(equation_id,accession,parent,ec)
       REFERENCES class_review(equation_id,accession,parent,ec)) WITHOUT ROWID""",
)


def _display(db, details):
    # Only replace a label if a named counterion is absent from the actual
    # molecule. Do not rewrite synonyms, stereochemistry, or ionic forms.
    names = {}
    for proof in details:
        for change in proof["display_differences"]:
            absent = sorted(element for word, element in (("sodium", "Na"), ("potassium", "K"),
                            ("calcium", "Ca"), ("magnesium", "Mg"), ("lithium", "Li"))
                            if re.search(r"\b" + word + r"\b", change["original_name"], re.I)
                            and element not in re.findall("[A-Z][a-z]?", change["formula"]))
            if not absent:
                continue
            mid = change["mid"]
            previous = db.execute("SELECT name,formula,charge,smiles FROM acid_active_compound WHERE id=?",
                                  (mid,)).fetchone()
            if (not change["same_identity"] or not change["chebi_name"] or not change["inchikey"]
                    or previous != tuple(change[k] for k in ("original_name", "formula", "charge", "graph"))):
                raise ValueError("Unverified counterion label: " + mid)
            name = change["chebi_name"]
            if mid in names and names[mid][1] != name:
                raise ValueError("Inconsistent publication names: " + mid)
            names[mid] = previous[0], name, dump(dict(change, absent_elements=absent, name=name))
    db.executemany("INSERT INTO paired_display VALUES(?,?,?,?)", ((m, *v) for m, v in sorted(names.items())))
    return len(names)


def _review(root, db, report):
    records, stats = edges.collect(root, db)
    for sql in _SCHEMA:
        db.execute(sql)
    added = 0
    for key, (state, info) in sorted(records.items()):
        rid, code, parent, ec = key
        db.execute("INSERT INTO class_review VALUES(?,?,?,?,?,?)", (*key, state, dump(info)))
        if state != "verified":
            continue
        if (edges._verdict(info) != state or info["source_ec"] or info["prior_link"]
                or info["adverse"] or info["represented_by"] or len(info["direction_links"]) != 4
                or ec not in info["current_clauses"] or info["chemical_check"] != "verified"
                or info["proof"]["forward_h"] != info["proof"]["parent_h"]
                or info["proof"]["reverse_h"] != info["proof"]["child_h"]):
            raise ValueError("Invalid class proof: " + rid)
        ready, = db.execute("""SELECT ez_ready FROM replay_equation WHERE id=? AND strict_structure
            AND partition='metabolic' AND chemical_key=?""", (rid, info["chemical_key"])).fetchone()
        if not ready or not _materials(db, rid):
            raise ValueError("No independent material evidence for class member: " + rid)
        evidence = {field: info[field] for field in (
            "chemical_key", "scope", "represented_by", "specific_activity_inferred",
            "target_protein_assigned", "assay_direction", "flux_transfer", "direct_child_ec")}
        db.execute("INSERT INTO class_label VALUES(?,?,?,?,?,?)", (rid, ec, code, parent, ready, dump(evidence)))
        added += 1
    names = _display(db, (proof for _, proof in records.values()))
    _project(db)
    report.update(class_edges=stats, delta=dict(added=added, display_names=names))


def _project(db):
    db.execute("""CREATE TABLE class_prior_outcome AS SELECT * FROM acid_outcome
                  WHERE id IN (SELECT equation_id FROM class_label)""")
    # R30 derives material flags from the live lookup. Preserve only these
    # exact columns before extending it, so the two views cannot recurse.
    db.execute("""CREATE TABLE class_equation AS SELECT * FROM replay_equation
                  WHERE id IN (SELECT equation_id FROM class_label)""")
    sql, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_lookup' AND type='view'").fetchone()
    prefix = "CREATE VIEW annotation_lookup AS"
    if not sql.startswith(prefix):
        raise ValueError("Unexpected lookup schema")
    db.execute("DROP VIEW annotation_lookup")
    db.execute(sql.replace(prefix, "CREATE VIEW class_prior_lookup AS", 1))
    db.execute("""CREATE VIEW annotation_lookup AS SELECT * FROM class_prior_lookup
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
               e.terms,'r31_verified_subclass',1,0,0
        FROM class_label l JOIN class_equation e ON e.id=l.equation_id""")
    _refresh(db)


def _refresh(db, *, supplemental=False):
    ready, added = defaultdict(list), defaultdict(dict)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup WHERE ez_ready
            AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
        ready[rid].append(ec)
    query = "SELECT equation_id,ec,accession,parent,detail FROM class_label"
    if supplemental:
        query += " UNION ALL SELECT equation_id,ec,accession,parent,detail FROM supplement_label"
    for rid, ec, code, parent, raw in db.execute(query):
        if ec in added[rid]:
            raise ValueError("Duplicate class: " + rid + " " + ec)
        added[rid][ec] = dict(json.loads(raw), accession=code, parent=parent)
    for rid, labels, valid, active, raw in db.execute("""SELECT i.id,i.lookup_ec,i.verified_scope_ec,
            i.eligible,p.detail FROM annotation_inventory i JOIN class_prior_outcome p USING(id)"""):
        detail = json.loads(raw)
        detail.update(class_index=added[rid], lookup_ec=labels, handoff_ec=ready[rid],
                      handoff_reason="ready_for_preparation" if active else "represented_ionic_form")
        db.execute("UPDATE acid_outcome SET ec=?,ec_decision=?,handoff=?,detail=? WHERE id=?",
                   (valid, "current_in_scope", active, dump(detail), rid))


def _validate(db, base):
    n = check_previous_tables(db, base, append=("paired_display",), archives={"acid_outcome": "class_prior_outcome"})
    for sql in (
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM main.annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup
           EXCEPT SELECT * FROM main.annotation_lookup WHERE evidence='r31_verified_subclass'""",
        """SELECT * FROM previous.replay_equation EXCEPT SELECT * FROM main.replay_equation""",
        """SELECT * FROM main.replay_equation EXCEPT SELECT * FROM previous.replay_equation""",
        """SELECT * FROM class_equation EXCEPT SELECT * FROM previous.replay_equation""",
        """SELECT id,formula,charge,smiles FROM previous.acid_active_compound
           EXCEPT SELECT id,formula,charge,smiles FROM main.acid_active_compound""",
        """SELECT mid,name FROM main.paired_display EXCEPT SELECT id,name FROM main.acid_active_compound""",
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM class_label)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT * FROM class_prior_outcome EXCEPT SELECT * FROM previous.acid_outcome""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT s.value,l.ec FROM class_label l,json_each(l.detail,'$.represented_by') s
           EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup
           WHERE ez_ready AND NOT scope_conflict AND NOT unverified_only""",
        """SELECT equation_id,ec FROM class_review WHERE decision='verified'
           EXCEPT SELECT equation_id,ec FROM class_label""",
    ):
        if row := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("Class registration mismatch: " + sql + str(row))
    return n


def _artifacts(db, stage, base, hashes):
    for name in ("review", "label", "prior_outcome"):
        _table(db, stage / ("class_" + name + ".csv"), f"SELECT * FROM class_{name} ORDER BY 1,2,3")
    return export_prior(db, stage, base, hashes)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_CLASS_EDGES, previous="r30",
                   version="r31", review=_review, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
