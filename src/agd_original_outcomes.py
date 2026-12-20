"""R17: distinguish a publisher-equivalent form from an exact stored drawing."""
from collections import Counter, defaultdict
import json

from .agd_union_prepare import dump


def overlay(db):
    for view in ("replay_active_instance", "annotation_lookup", "replay_equation"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        prefix = "CREATE VIEW " + view + " AS"
        if not sql.startswith(prefix):
            raise ValueError("Unrecognized R16 projection: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(prefix, "CREATE VIEW original_prior_" + view + " AS", 1))
    db.executescript("""
        CREATE VIEW replay_active_instance AS SELECT * FROM original_prior_replay_active_instance
            UNION ALL SELECT parent,child,'r17_source_form',substitutions,detail
            FROM original_form WHERE decision='registered';
        CREATE VIEW annotation_lookup AS
            SELECT a.ec,a.equation_id,a.name,a.partition,a.kind,a.strict_structure,
              CASE WHEN f.withheld THEN 0 ELSE a.ez_ready END AS ez_ready,a.flux_id,a.terms,
              CASE WHEN f.withheld THEN a.evidence||',r17_'||f.decision ELSE a.evidence END AS evidence,
              a.inherited_only,a.unverified_only,a.scope_conflict
            FROM original_prior_annotation_lookup a LEFT JOIN original_locant f USING(equation_id,ec);
        CREATE TABLE original_hold(equation_id TEXT PRIMARY KEY REFERENCES annotation_equation) WITHOUT ROWID;
        INSERT INTO original_hold SELECT equation_id FROM annotation_lookup
            GROUP BY equation_id HAVING NOT max(ez_ready AND NOT scope_conflict AND NOT unverified_only)
            AND equation_id IN (SELECT equation_id FROM original_locant WHERE withheld);
        CREATE VIEW replay_equation AS
            SELECT e.id,e.name,e.partition,e.kind,e.terms,e.strict_structure,
                CASE WHEN h.equation_id IS NULL THEN e.ez_ready ELSE 0 END AS ez_ready,
                e.flux_id,e.chemical_key
            FROM original_prior_replay_equation e LEFT JOIN original_hold h ON h.equation_id=e.id;
        CREATE VIEW original_origin AS
            SELECT o.*,f.decision AS form_review,f.child AS registered_form_child
            FROM domain_origin o LEFT JOIN original_form f
            ON o.parent=f.parent AND o.ordinal=cast(f.ordinal AS TEXT);
        CREATE TABLE original_outcome(
            id TEXT PRIMARY KEY REFERENCES annotation_equation,name TEXT NOT NULL,kind TEXT NOT NULL,
            partition TEXT NOT NULL,structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,
            ec TEXT NOT NULL,ec_decision TEXT NOT NULL,handoff INTEGER NOT NULL,
            children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
            CHECK(handoff IN (0,1) AND strict_structure IN (0,1) AND children>=0),
            CHECK(NOT handoff OR (ec!='' AND strict_structure AND partition='metabolic'))) WITHOUT ROWID;
    """)
    linked = dict(db.execute("SELECT parent,count(DISTINCT child) FROM replay_active_instance GROUP BY parent"))
    form, locants, eligible = defaultdict(dict), defaultdict(dict), defaultdict(list)
    for p, i, c, decision in db.execute("SELECT parent,ordinal,child,decision FROM original_form"):
        form[p][str(i)] = dict(decision=decision, registered_form_child=c)
    for rid, ec, decision, blocked in db.execute("SELECT equation_id,ec,decision,withheld FROM original_locant"):
        locants[rid][ec] = dict(decision=decision, withheld=bool(blocked))
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup
            WHERE ez_ready AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
        eligible[rid].append(ec)
    states, gaps = Counter(), Counter()
    for row in db.execute("SELECT * FROM domain_outcome ORDER BY id"):
        rid, name, kind, part, state, strict, ec, reason, ready, prior, raw = row
        n = linked.get(rid, 0)
        detail = json.loads(raw)
        if rid in form:
            detail["form_review"] = form[rid]
        if n != prior:
            if prior or strict or not any(x["registered_form_child"] for x in form[rid].values()):
                raise ValueError("Unexpected source relationship: " + rid)
            state = "registered_instances"
        if rid in locants:
            detail["locants"] = locants[rid]
        removed = {e for e, entry in locants[rid].items() if entry["withheld"]}
        old = set(detail["handoff_ec"])
        if set(eligible[rid]) != old - removed:
            raise ValueError("Unexpected change of EC eligibility: " + rid)
        if old & removed:
            detail["prior_handoff_ec"] = detail["handoff_ec"]
            detail["handoff_ec"] = eligible[rid]
            ready = int(bool(eligible[rid]))
            reason = "partial_scope" if ready else "specific_scope_unconfirmed"
            if not ready:
                detail["handoff_reason"] = "specific_scope_unconfirmed"
        db.execute("INSERT INTO original_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (rid, name, kind, part, state, strict, ec, reason, ready, n, dump(detail)))
        states[state] += 1
        if not n and not strict:
            gaps[state] += 1
    return dict(structure=dict(states), without_strict_instance=dict(gaps), total_unresolved=sum(gaps.values()))


def attach(db, parent, ordinal, item):
    """An alternate acid form has its own graph key and must not masquerade as an exact child."""
    row = db.execute("""SELECT decision,child,detail FROM original_form
            WHERE parent=? AND ordinal=?""", (parent, ordinal)).fetchone()
    if row is None:
        return
    decision, child, raw = row
    proof = json.loads(raw)
    if proof["assignment_id"] != item["assignment_id"]:
        raise ValueError("Original evidence belongs to a different address")
    item["form_review"] = dict(decision=decision, evidence=proof)
    if child:
        if (decision != "registered" or item.get("verified_child") or item.get("child")
                or proof["previous"] != item.get("resolution", item["decision"])
                or not db.execute("""SELECT 1 FROM replay_active_instance a JOIN replay_equation e ON e.id=a.child
                    WHERE a.parent=? AND a.child=? AND a.relation='r17_source_form' AND e.strict_structure
                      AND e.chemical_key=?""", (parent, child, proof["forms"][child]["key"])).fetchone()):
            raise ValueError("Inconsistent source-form registration")
        item.update(registered_form_child=child, resolution="registered_source_form")
