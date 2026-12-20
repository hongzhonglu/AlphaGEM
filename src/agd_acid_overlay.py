"""R22: add separately identified ionic equations, never silently rewrite an acid."""
from collections import defaultdict
import json

from .agd_ionic_assignments import _signature
from .agd_union_prepare import dump


def _labels(db):
    db.execute("""CREATE TABLE IF NOT EXISTS acid_label(equation_id TEXT REFERENCES acid_equation,ec TEXT,
            ready INTEGER NOT NULL CHECK(ready IN (0,1)),evidence TEXT NOT NULL CHECK(json_valid(evidence)),
            PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""")
    for rid, ec, accession, raw in db.execute("""SELECT equation_id,ec,accession,detail
            FROM acid_scope s WHERE decision='registered'
            AND NOT EXISTS(SELECT 1 FROM acid_label l WHERE l.equation_id=s.equation_id AND l.ec=s.ec)
            ORDER BY 1,2,3"""):
        proof = json.loads(raw)
        ready, reps = proof["ready"], proof["represented_by"]
        row = db.execute("SELECT chemical_key,ez_ready FROM acid_equation WHERE id=?", (rid,)).fetchone()
        if (not row or not ec or ec.startswith("7.") or row[0] != proof["chemical_key"]
                or type(ready) is not bool or ready and (reps or not row[1])):
            raise ValueError("Unsupported projected EC: " + rid)
        evidence = dict(source=accession, direct=proof["basis"] == "direct_main_clause",
                        basis=proof["basis"], represented_by=reps)
        db.execute("INSERT INTO acid_label VALUES(?,?,?,?)", (rid, ec, int(ready), dump(evidence)))


def _project(db):
    for view in ("replay_active_instance", "replay_equation", "annotation_lookup"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        prefix = "CREATE VIEW " + view + " AS"
        if not sql.startswith(prefix):
            raise ValueError("Unrecognized R21 view: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(prefix, "CREATE VIEW acid_prior_" + view + " AS", 1))
    db.execute("""CREATE VIEW replay_active_instance AS SELECT * FROM acid_prior_replay_active_instance
                  UNION ALL SELECT * FROM acid_added""")
    db.execute("""CREATE VIEW acid_active_term AS SELECT * FROM annotation_term
                  UNION ALL SELECT * FROM acid_term""")
    db.execute("""CREATE VIEW acid_active_compound AS SELECT * FROM finite_compound
                  UNION ALL SELECT * FROM acid_compound""")
    db.execute("""CREATE VIEW acid_active_side AS SELECT * FROM broad_active_side
                  UNION ALL SELECT * FROM acid_side""")
    db.execute("""CREATE VIEW replay_equation AS SELECT * FROM acid_prior_replay_equation
        UNION ALL SELECT e.id,e.name,e.partition,e.kind,e.terms,e.strict_structure,
            coalesce(l.ready,0) AS ez_ready,e.flux_id,e.chemical_key
        FROM acid_equation e LEFT JOIN (SELECT equation_id,max(ready) ready FROM acid_label
            GROUP BY equation_id) l ON l.equation_id=e.id""")
    db.execute("""CREATE VIEW annotation_lookup AS SELECT * FROM acid_prior_annotation_lookup
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
            e.terms,CASE WHEN json_extract(l.evidence,'$.direct') THEN 'r22_main_clause'
                         ELSE 'r22_verified_member' END,NOT json_extract(l.evidence,'$.direct'),0,0
        FROM acid_label l JOIN acid_equation e ON e.id=l.equation_id""")
    sql, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_inventory'").fetchone()
    anchor = "UNION SELECT equation_id FROM domain_supplement"
    if sql.count(anchor) != 1:
        raise ValueError("Unrecognized inventory")
    db.execute("DROP VIEW annotation_inventory")
    db.execute(sql.replace(anchor, anchor + " UNION SELECT equation_id FROM acid_label "
                                           "WHERE json_extract(evidence,'$.direct')"))
    db.execute("""CREATE VIEW acid_origin AS
        SELECT o.parent,o.ordinal,o.assignment_id,
            CASE WHEN a.parent IS NULL THEN o.decision ELSE 'registered' END AS decision,
            coalesce(a.child,o.child) AS child,o.verified_equation,o.verified_ionic_equation,
            o.registered_form_child,o.form_review,coalesce(a.proof,o.detail) AS detail
        FROM broad_origin o LEFT JOIN acid_added a ON a.parent=o.parent
          AND cast(json_extract(a.proof,'$.ordinal') AS TEXT)=o.ordinal""")
    db.execute("""CREATE VIEW acid_drawing AS
        WITH gains AS (SELECT 'IA10_'||json_extract(proof,'$.chemical_key') AS uid,
                 min(child) AS child,count(*) AS n FROM acid_added GROUP BY 1)
        SELECT d.id,d.chemical_key,d.terms,d.origins,d.verified+coalesce(g.n,0) AS verified,
               coalesce(g.child,d.target) AS target,
               CASE WHEN g.n IS NULL THEN d.status ELSE 'verified_at_listed_origins' END AS status
        FROM broad_drawing d LEFT JOIN gains g ON d.id=g.uid""")


def _outcomes(db, *, refresh=False):
    db.execute("""CREATE TABLE IF NOT EXISTS acid_outcome(
        id TEXT PRIMARY KEY,name TEXT NOT NULL,kind TEXT NOT NULL,partition TEXT NOT NULL,
        structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,ec TEXT NOT NULL,ec_decision TEXT NOT NULL,
        handoff INTEGER NOT NULL,children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        CHECK(handoff IN (0,1) AND strict_structure IN (0,1) AND children>=0),
        CHECK(NOT handoff OR (ec!='' AND strict_structure AND partition='metabolic'))) WITHOUT ROWID""")
    statuses = dict(db.execute("SELECT parent,decision FROM acid_original"))
    links = {p: (c, json.loads(raw)) for p, c, raw in db.execute("SELECT parent,child,proof FROM acid_added")}
    origins = defaultdict(list)
    if refresh:
        db.execute("""DELETE FROM acid_outcome WHERE id IN (SELECT parent FROM acid_original)
                      OR id IN (SELECT id FROM acid_equation)""")
    else:
        db.execute("""INSERT INTO acid_outcome SELECT * FROM broad_outcome
                      WHERE id NOT IN (SELECT parent FROM acid_original)""")
    for row in db.execute("SELECT * FROM broad_outcome WHERE id IN (SELECT parent FROM acid_original)"):
        p, name, kind, part, state, strict, ec, reason, ready, count, raw = row
        info = json.loads(raw)
        info["acid_review"] = statuses[p]
        if p in links:
            if strict or count or ready or state != "hypotheses_only":
                raise ValueError("Not a previously unresolved parent: " + p)
            c, proof = links[p]
            info.update(prior_r21_structure=state, prior_r21_address_decisions=info["address_decisions"],
                        acid_registered=dict(child=c, ordinal=proof["ordinal"], basis=proof["evidence_basis"]))
            info["address_decisions"] = dict(db.execute(
                "SELECT decision,count(*) FROM acid_origin WHERE parent=? GROUP BY decision", (p,)))
            state, count = "registered_instances", 1
            if not ec and reason == "incomplete_structure":
                reason = "registered_child_without_primary_ec"
            origins[c].append(p)
        db.execute("INSERT INTO acid_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (p, name, kind, part, state, strict, ec, reason, ready, count, dump(info)))

    labels = defaultdict(dict)
    for rid, ec, ready, raw in db.execute("SELECT * FROM acid_label ORDER BY 1,2"):
        labels[rid][ec] = dict(ready=bool(ready), **json.loads(raw))
    for rid, name, part, kind, reason, raw in db.execute("""SELECT e.id,e.name,e.partition,e.kind,g.decision,g.detail
            FROM acid_equation e JOIN acid_gap g ON e.id=g.equation_id ORDER BY 1"""):
        detail = json.loads(raw)
        pairs = labels.get(rid, {})
        ec = ";".join(pairs)
        eligible = [e for e, item in pairs.items() if item["ready"]]
        if sorted(pairs) != detail["labels"] or eligible != detail["handoff_ec"] or not origins[rid]:
            raise ValueError("Inconsistent EC decision: " + rid)
        if ec:
            reason = "current_in_scope" if all(item["direct"] for item in pairs.values()) else "verified_member"
        status = ("ready_for_preparation" if eligible else "no_in_scope_ec" if not ec
                  else "represented_ionic_form" if all(item["represented_by"] for item in pairs.values())
                  else "specific_scope_unconfirmed")
        info = dict(acid_parents=sorted(origins[rid]), acid_review=reason, acid_scope=detail,
                    acid_labels=pairs, lookup_ec=ec, handoff_ec=eligible, handoff_reason=status)
        db.execute("INSERT INTO acid_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (rid, name, kind, part, "strict_ionic_instance", 1, ec, reason, int(bool(eligible)), 0, dump(info)))
    states = dict(db.execute("SELECT structure,count(*) FROM acid_outcome GROUP BY 1"))
    gaps = dict(db.execute("""SELECT structure,count(*) FROM acid_outcome
            WHERE NOT strict_structure AND NOT children GROUP BY 1"""))
    return dict(structure=states, without_strict_instance=gaps, total_unresolved=sum(gaps.values()),
                recovered_parents=len(links), added_labelled_equations=len(labels),
                added_pairs=sum(map(len, labels.values())),
                new_handoffs=sum(d["ready"] for pairs in labels.values() for d in pairs.values()))


def overlay(db, *, extend=False):
    prior = {}
    if extend:
        n, l, h = db.execute("""SELECT count(DISTINCT equation_id),count(*),coalesce(sum(ready),0)
                               FROM acid_label""").fetchone()
        # Registration already appended the new links. Only children previously
        # present in the outcome ledger belong to the historical population.
        recovered, = db.execute("""SELECT count(*) FROM acid_added a JOIN acid_outcome o
                                   ON a.parent=o.id WHERE o.children>0""").fetchone()
        prior = dict(added_labelled_equations=n, added_pairs=l, new_handoffs=h, recovered_parents=recovered)
    _labels(db)
    if not extend:
        _project(db)
    report = _outcomes(db, refresh=extend)
    for key, count in prior.items():
        report[key] -= count
    return report


def attach(db, parent, item):
    row = db.execute("""SELECT a.child,a.proof,e.chemical_key FROM acid_added a
        JOIN replay_equation e ON a.child=e.id WHERE a.parent=?
        AND cast(json_extract(a.proof,'$.ordinal') AS TEXT)=? AND e.strict_structure""",
                     (parent, str(item["ordinal"]))).fetchone()
    if not row:
        return
    child, raw, key = row
    proof = json.loads(raw)
    if (item["assignment_id"] != "IA10_" + key or key != proof["chemical_key"]
            or _signature(proof["original_terms"])[1] != proof["source_chemical_key"]
            or proof["source_chemical_key"] == key or _signature(item["terms"])[1] != key
            or sorted(item["terms"]) != sorted(proof["terms"])
            or item.get("child") or item.get("verified_child") or item.get("verified_equation")):
        raise ValueError("Changed ion projection: " + parent)
    item.update(verified_child=child, prior_r21=item["decision"], decision="registered",
                resolution="registered", acid_proof=proof)
