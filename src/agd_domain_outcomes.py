"""R16 read layer. A molecular repair never opens flux or propagates EC."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_expand_sides import _check, _classify, _currency
from .agd_ez_catalogue import _ligand_issue
from .agd_ionic_assignments import _signature
from .agd_union_prepare import dump


def _sides(db):
    checked = dict(db.execute("SELECT mid,graph FROM domain_terminal_molecule WHERE decision='verified'"))
    db.execute("""CREATE TABLE domain_side(equation_id TEXT REFERENCES annotation_equation,
        side TEXT,status TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,side)) WITHOUT ROWID""")
    currency = _currency(db)
    counts = Counter()
    for parent, part, raw in db.execute("""SELECT t.parent,e.partition,t.detail
            FROM domain_terminal t JOIN replay_equation e ON e.id=t.parent WHERE t.decision='verified'"""):
        record = json.loads(raw)
        checks, sides = {}, {"negative": [], "positive": []}
        terms = []
        for m, k, q, g, f, z in db.execute("""SELECT t.mid,t.role,t.q,c.smiles,c.formula,c.charge
                FROM annotation_term t JOIN annotation_compound c ON c.id=t.mid
                WHERE t.equation_id=? ORDER BY t.slot""", (parent,)):
            if m in checked:
                if checked[m] != g:
                    raise ValueError("Different terminal drawing: " + m)
                checks[m] = (_ligand_issue(g) or "", None)
            else:
                checks[m] = _check(g, f, z, currency)
            sides["negative" if Fraction(q) < 0 else "positive"].append([m, k, q])
            terms.append([m, k, q, g])
        if terms != record["terms"] or _signature(terms)[1] != record["chemical_key"]:
            raise ValueError("Changed terminal drawing: " + parent)
        for side, rows in sides.items():
            status, detail = _classify(rows, checks, part)
            if not rows or not detail["strict_structure"] or detail["assay_direction"] is not None:
                raise ValueError("Unresolved signed side: " + parent)
            db.execute("INSERT INTO domain_side VALUES(?,?,?,?)", (parent, side, status, dump(detail)))
            counts[status] += 1
    return dict(counts)


def overlay(db):
    with rdBase.BlockLogs():
        counts = _sides(db)
    for view in ("replay_equation", "annotation_lookup", "replay_active_instance"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        head = "CREATE VIEW " + view + " AS"
        if not sql.startswith(head):
            raise ValueError("Unexpected previous view: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(head, "CREATE VIEW domain_prior_" + view + " AS", 1))
    db.executescript("""
        CREATE TABLE domain_original(source TEXT,accession TEXT,equation_id TEXT NOT NULL
            REFERENCES annotation_equation, PRIMARY KEY(source,accession),
            FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID;
        INSERT INTO domain_original
            SELECT json_extract(o.value,'$.packet.source'),json_extract(o.value,'$.packet.id'),t.parent
            FROM domain_terminal t, json_each(t.detail,'$.originals') o WHERE t.decision='verified';
        INSERT INTO domain_original
            SELECT 'Rhea',a.value,p.equation_id FROM domain_pair p,json_each(p.detail,'$.accessions') a
            WHERE p.ready;
        CREATE VIEW domain_active_side AS SELECT b.* FROM boundary_active_side b WHERE NOT EXISTS(
            SELECT 1 FROM domain_side s WHERE b.equation_id=s.equation_id AND b.side=s.side)
            UNION ALL SELECT * FROM domain_side;
        CREATE TABLE domain_eligible(equation_id TEXT,ec TEXT,decision TEXT NOT NULL,
            PRIMARY KEY(equation_id,ec), FOREIGN KEY(equation_id,ec) REFERENCES domain_pair) WITHOUT ROWID;
        INSERT INTO domain_eligible
            SELECT p.equation_id,p.ec,p.decision FROM domain_pair p
            JOIN domain_prior_annotation_lookup a USING(equation_id,ec)
            WHERE p.ready AND a.partition='metabolic' AND NOT a.scope_conflict AND NOT a.unverified_only
            AND NOT a.inherited_only AND EXISTS(SELECT 1 FROM domain_side s
                WHERE s.equation_id=p.equation_id AND s.status='materials_ready');
        CREATE UNIQUE INDEX domain_by_parent ON domain_terminal(parent) WHERE decision='verified';
        CREATE VIEW replay_equation AS
            SELECT p.id,p.name,p.partition,p.kind,p.terms,
                (p.strict_structure OR t.parent IS NOT NULL) AS strict_structure,
                CASE WHEN t.parent IS NULL THEN p.ez_ready ELSE EXISTS(
                    SELECT 1 FROM domain_eligible s WHERE s.equation_id=p.id) END AS ez_ready,
                p.flux_id,coalesce(json_extract(t.detail,'$.chemical_key'),p.chemical_key) AS chemical_key
            FROM domain_prior_replay_equation p LEFT JOIN domain_terminal t
                ON p.id=t.parent AND t.decision='verified';
        CREATE VIEW annotation_lookup AS
            SELECT p.ec,p.equation_id,p.name,p.partition,p.kind,
                (p.strict_structure OR t.parent IS NOT NULL) AS strict_structure,
                CASE WHEN t.parent IS NULL THEN p.ez_ready ELSE (b.ec IS NOT NULL) END AS ez_ready,
                p.flux_id,p.terms,
                CASE WHEN b.ec IS NOT NULL THEN p.evidence||',r16_'||b.decision ELSE p.evidence END AS evidence,
                p.inherited_only,p.unverified_only,p.scope_conflict
            FROM domain_prior_annotation_lookup p LEFT JOIN domain_eligible b USING(equation_id,ec)
            LEFT JOIN domain_terminal t ON t.parent=p.equation_id AND t.decision='verified'
            UNION ALL SELECT s.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,
                e.ez_ready AND EXISTS(SELECT 1 FROM domain_active_side d
                    WHERE d.equation_id=e.id AND d.status='materials_ready'),
                e.flux_id,e.terms,'r16_iubmb_kegg_member',0,0,0
            FROM domain_supplement s JOIN domain_prior_replay_equation e ON s.equation_id=e.id
            WHERE s.decision='current_class_member' AND e.strict_structure AND e.partition='metabolic';
        CREATE TABLE domain_instance(parent TEXT REFERENCES annotation_equation,child TEXT REFERENCES annotation_equation,
            relation TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
            proof TEXT NOT NULL CHECK(json_valid(proof)), PRIMARY KEY(parent,child),CHECK(parent!=child)) WITHOUT ROWID;
        INSERT INTO domain_instance
            SELECT parent,child,'r16_member_positions',substitutions,detail FROM domain_position
            WHERE decision='registered';
        INSERT INTO domain_instance
            SELECT parent,child,'r16_component_column',substitutions,detail FROM domain_fragment
            WHERE decision='registered';
        CREATE VIEW replay_active_instance AS SELECT * FROM domain_prior_replay_active_instance
            UNION ALL SELECT * FROM domain_instance;
    """)
    inventory, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_inventory'").fetchone()
    anchor = "OR basis GLOB 'source_*'"
    if inventory.count(anchor) != 1:
        raise ValueError("Unexpected R15 inventory")
    db.execute("DROP VIEW annotation_inventory")
    db.execute(inventory.replace(anchor, anchor + " UNION SELECT equation_id FROM domain_supplement"))
    return counts


def ledger(db):
    """Keep every historical disposition, while showing the current decision first."""
    db.execute("""CREATE TABLE domain_outcome(
        id TEXT PRIMARY KEY REFERENCES annotation_equation,name TEXT NOT NULL,kind TEXT NOT NULL,
        partition TEXT NOT NULL,structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,
        ec TEXT NOT NULL,ec_decision TEXT NOT NULL,handoff INTEGER NOT NULL,
        children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        CHECK(handoff IN (0,1) AND strict_structure IN (0,1) AND children>=0),
        CHECK(NOT handoff OR (ec!='' AND strict_structure AND partition='metabolic'))) WITHOUT ROWID""")
    children = dict(db.execute("SELECT parent,count(DISTINCT child) FROM replay_active_instance GROUP BY parent"))
    ready, decisions, refs = defaultdict(list), defaultdict(dict), defaultdict(dict)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup
            WHERE ez_ready AND NOT unverified_only AND NOT scope_conflict ORDER BY 1,2"""):
        ready[rid].append(ec)
    for rid, ec, status in db.execute("SELECT equation_id,ec,decision FROM domain_pair"):
        decisions[rid][ec] = status
    for rid, code, status in db.execute("SELECT equation_id,accession,decision FROM domain_reference"):
        refs[rid][code] = status
    supplements = dict(db.execute("""SELECT equation_id,ec FROM domain_supplement
        WHERE decision='current_class_member'"""))
    factors = {p: (state, json.loads(raw)) for p, state, raw in db.execute("SELECT * FROM domain_factor")}
    exact = defaultdict(list)
    for rid, i in db.execute("SELECT parent,ordinal FROM domain_address WHERE decision='exact' ORDER BY 1,2"):
        exact[rid].append(i)
    terminal = dict(db.execute("SELECT parent,ordinal FROM domain_terminal WHERE decision='verified'"))
    frag = dict(db.execute("SELECT parent,decision FROM domain_fragment"))
    counts, unresolved = Counter(), Counter()
    rows = []
    for row in db.execute("""SELECT i.id,i.name,i.kind,i.partition,i.strict_structure,i.verified_scope_ec,
            i.lookup_ec,i.eligible,w.structure,w.ec,w.ec_decision,w.detail
            FROM annotation_inventory i JOIN witness_outcome w USING(id) ORDER BY i.id"""):
        rid, name, kind, part, strict, labels, lookup, eligible, state, prior, reason, raw = row
        info = json.loads(raw)
        n = children.get(rid, 0)
        if rid in terminal:
            state = "verified_original_drawing"
            info = dict(prior_r15=info, terminal_ordinal=terminal[rid], scope_check=decisions[rid])
            if not labels:
                reason = "verified_structure_without_primary_ec"
            elif eligible:
                reason = "current_in_scope" if set(ready[rid]) == set(labels.split(";")) else "partial_scope"
            elif part != "transport":
                reason = "specific_scope_unconfirmed"
            else:
                reason = "requires_topology_review"
        if rid in supplements:
            if prior or labels != supplements[rid] or not strict:
                raise ValueError("Unexpected new primary class member: " + rid)
            info["prior_ec_review"] = reason
            reason = "current_class_member"
            info["classification"] = "IUBMB"
            info["member_equation"] = "KEGG"
        elif labels != prior:
            raise ValueError("Changed an unrelated EC: " + rid)
        if rid in refs:
            info["swiss_activity"] = refs[rid]
        if rid in frag:
            info["component_review"] = frag[rid]
        if rid in factors:
            decision, data = factors[rid]
            info["explicit_hypotheses"] = info.pop("hypotheses", 0)
            info["factor"] = dict(decision=decision, **{k: data[k] for k in
                                  ("size", "passed", "rejected", "undetermined")})
            if exact[rid]:
                # Exact addresses found independently are already included in a complete screen.
                remaining = int(data["undetermined"]) - (len(exact[rid]) if decision == "axis_limit" else 0)
                if remaining < 0 or (decision != "axis_limit" and int(data["passed"]) < len(exact[rid])):
                    raise ValueError("Verified address rejected by factor screening: " + rid)
                info["factor"].update(exact_witnesses=exact[rid], remaining_after_witnesses=str(remaining))
            state = ("indexed_partial" if decision == "axis_limit" else "indexed_all_rejected"
                     if not int(data["passed"]) else "indexed_coupling_changed" if info["changed_coupling"]
                     else "indexed_hypotheses_only")
        if n and not strict:
            state = "registered_instances"
        elif not strict:
            unresolved[state] += 1
        if bool(eligible) != bool(ready[rid]) or set(ready[rid]).difference(labels.split(";")):
            raise ValueError("Inconsistent handoff: " + rid)
        if rid in terminal or rid in supplements:
            info["handoff_reason"] = ("ready_for_preparation" if eligible else "separate_transport"
                                      if part == "transport" else "no_in_scope_ec" if not labels
                                      else "specific_scope_unconfirmed")
        info.update(handoff_ec=ready[rid], lookup_ec=lookup)
        rows.append((rid, name, kind, part, state, strict, labels, reason, eligible, n, dump(info)))
        counts[state] += 1
    db.executemany("INSERT INTO domain_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)", rows)
    return dict(structure=dict(counts), without_strict_instance=dict(unresolved),
                total_unresolved=sum(unresolved.values()))
