"""Report a chemical and EC decision for every registered equation, including blanks."""
from collections import Counter, defaultdict
import json

from .agd_union_prepare import dump


def overlay(db):
    """Keep previous graph keys, address spaces, raw labels and signed sides immutable."""
    history = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_history'").fetchone()[0]
    if history.count("JOIN replay_equation ") != 1:
        raise ValueError("Unexpected R13 history")
    db.execute("DROP VIEW annotation_history")
    db.execute(history.replace("JOIN replay_equation ", "JOIN boundary_prior_replay_equation "))
    for view in ("replay_equation", "annotation_lookup", "replay_active_instance"):
        sql = db.execute("SELECT sql FROM sqlite_master WHERE name=?", (view,)).fetchone()[0]
        anchor = "CREATE VIEW " + view + " AS"
        if sql.count(anchor) != 1:
            raise ValueError("Unexpected R13 view: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(anchor, "CREATE VIEW boundary_prior_" + view + " AS"))
    db.executescript("""
        CREATE TABLE boundary_original(source TEXT,accession TEXT,equation_id TEXT NOT NULL
            REFERENCES annotation_equation, PRIMARY KEY(source,accession),
            FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID;
        INSERT INTO boundary_original
            SELECT json_extract(o.value,'$.packet.source'),json_extract(o.value,'$.packet.id'),c.parent
            FROM boundary_coordination c, json_each(c.detail,'$.originals') o WHERE c.decision='symmetric';
        CREATE VIEW replay_equation AS
            SELECT p.id,p.name,p.partition,p.kind,p.terms,
                (p.strict_structure OR c.parent IS NOT NULL) AS strict_structure,
                (p.ez_ready OR EXISTS(SELECT 1 FROM boundary_pair s
                    WHERE s.equation_id=p.id AND s.ready)) AS ez_ready,p.flux_id,
                coalesce(json_extract(c.detail,'$.graph_key'),p.chemical_key) AS chemical_key
            FROM boundary_prior_replay_equation p LEFT JOIN boundary_coordination c
                ON p.id=c.parent AND c.decision='symmetric';
        CREATE VIEW annotation_lookup AS
            SELECT p.ec,p.equation_id,p.name,p.partition,p.kind,
                (p.strict_structure OR c.parent IS NOT NULL) AS strict_structure,
                CASE WHEN c.parent IS NOT NULL THEN coalesce(b.ready,0) ELSE p.ez_ready END AS ez_ready,
                p.flux_id,p.terms,
                CASE WHEN b.ready THEN p.evidence||',r14_'||b.decision ELSE p.evidence END AS evidence,
                p.inherited_only,p.unverified_only,p.scope_conflict
            FROM boundary_prior_annotation_lookup p LEFT JOIN boundary_pair b USING(equation_id,ec)
            LEFT JOIN boundary_coordination c ON c.parent=p.equation_id AND c.decision='symmetric';
        CREATE VIEW boundary_active_side AS SELECT e.* FROM expansion_side e WHERE NOT EXISTS(
            SELECT 1 FROM boundary_side s WHERE e.equation_id=s.equation_id AND e.side=s.side)
            UNION ALL SELECT * FROM boundary_side;
        CREATE VIEW replay_active_instance AS SELECT * FROM boundary_prior_replay_active_instance
            UNION ALL SELECT parent,child,'r14_independent_topology',substitutions,detail
            FROM boundary_pmf_trial WHERE decision='registered';
    """)


def _status(strict, links, detail):
    if strict:
        return "symmetric_column" if detail.get("coordination") == "symmetric" else "strict_column"
    if links:
        return "registered_instances"
    if detail.get("identity") == "chemical_only":
        return "verified_nonstandard_chemistry"
    if detail.get("identity") == "duplicate_chemical_column":
        return "duplicate_chemical_column"
    if detail.get("mode") == "indexed":
        return "indexed_not_enumerated"
    if detail.get("mode") == "explicit":
        return "hypotheses_only" if detail["hypotheses"] else "all_explicit_rejected"
    if detail.get("mode") != "blocked" or not detail["blockers"]:
        raise ValueError("No structural decision")
    return "missing_required_evidence"


def ledger(db):
    details = defaultdict(dict)
    for rid, mode, raw in db.execute("SELECT parent,mode,detail FROM replay_space"):
        space = json.loads(raw)
        details[rid].update(mode=mode, addresses=space["size"], blockers=space["blockers"],
                            hypotheses=0, changed_coupling=space["coupling"])
    for rid, n in db.execute("""SELECT parent,count(DISTINCT assignment_id)
            FROM position_active_origin GROUP BY parent"""):
        details[rid]["hypotheses"] = n
    for field, table in (("identity", "boundary_identity"), ("coordination", "boundary_coordination"),
                         ("pmf", "boundary_pmf"), ("graph", "recovery_missing_parent"),
                         ("centres", "recovery_centre")):
        for rid, decision in db.execute(f"SELECT parent,decision FROM {table}"):
            details[rid][field] = decision
    for rid, ec, reason in db.execute("SELECT equation_id,ec,decision FROM boundary_pair"):
        details[rid].setdefault("scope_check", {})[ec] = reason
    children = dict(db.execute("""SELECT parent,count(DISTINCT child) FROM replay_active_instance
        JOIN replay_equation e ON e.id=child WHERE e.strict_structure GROUP BY parent"""))
    gaps = dict(db.execute("""SELECT child,'verified_structure_without_primary_ec'
        FROM recovery_registration WHERE decision='new_instance'"""))
    for query in ("replay_ec_gap", "position_transport_gap", "position_scope WHERE withheld"):
        gaps.update(db.execute("SELECT equation_id,decision FROM " + query + " ORDER BY 1,2"))
    ready = defaultdict(list)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup
            WHERE ez_ready AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
        ready[rid].append(ec)
    db.execute("""CREATE TABLE boundary_outcome(
        id TEXT PRIMARY KEY REFERENCES annotation_equation,name TEXT NOT NULL,kind TEXT NOT NULL,
        partition TEXT NOT NULL,structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,
        ec TEXT NOT NULL,ec_decision TEXT NOT NULL,handoff INTEGER NOT NULL,
        children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        CHECK(handoff IN (0,1) AND strict_structure IN (0,1) AND children>=0),
        CHECK(NOT handoff OR (ec!='' AND strict_structure AND partition='metabolic'))) WITHOUT ROWID""")
    states, labels, delivery = Counter(), Counter(), Counter()
    entries = []
    for rid, name, kind, part, strict, ec, older, eligible in db.execute("""
            SELECT id,name,kind,partition,strict_structure,verified_scope_ec,lookup_ec,eligible
            FROM annotation_inventory ORDER BY id"""):
        detail = details[rid]
        n = children.get(rid, 0)
        state = _status(strict, n, detail)
        if not ec:
            reason = gaps.get(rid)
            if not reason or reason in {"current", "member", "r12_transport", "r12_transport_member"}:
                raise ValueError("Unexplained EC gap: " + rid)
            if state == "symmetric_column":
                detail["prior_ec_review"] = reason
                reason = "verified_structure_without_primary_ec"
        else:
            reason = "current_in_scope"
            if detail.get("scope_check") and set(ready[rid]) != set(ec.split(";")):
                reason = "partial_scope" if eligible else "specific_scope_unconfirmed"
        if strict and "mode" in detail:
            detail["prior_space"] = {k: detail.pop(k) for k in
                                     ("mode", "addresses", "blockers", "hypotheses", "changed_coupling")}
        if bool(eligible) != bool(ready[rid]) or set(ready[rid]).difference(ec.split(";")):
            raise ValueError("Inconsistent eligible labels: " + rid)
        if eligible:
            status = "ready_for_preparation"
        elif part == "transport":
            status = "separate_transport"
        elif not ec:
            status = "no_in_scope_ec"
        elif not strict:
            status = "non_strict_column"
        elif detail.get("scope_check"):
            status = "specific_scope_unconfirmed"
        else:
            raise ValueError("Unexplained preparation failure: " + rid)
        detail.update(lookup_ec=older, handoff_ec=ready[rid], handoff_reason=status)
        entries.append((rid, name, kind, part, state, strict, ec, reason, eligible, n, dump(detail)))
        states[state] += 1
        labels[reason] += 1
        delivery[status] += 1
    db.executemany("INSERT INTO boundary_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)", entries)
    return dict(structure=dict(states), ec=dict(labels), handoff=dict(delivery),
                no_strict_column_or_child=sum(not r[5] and not r[9] for r in entries))
