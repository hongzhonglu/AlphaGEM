"""Index each explicit chemical drawing once while keeping origin-specific decisions."""
from collections import Counter, defaultdict
import json

from .agd_union_prepare import dump


def _link(db):
    prior = db.execute("SELECT sql FROM sqlite_master WHERE name='replay_active_instance'").fetchone()[0]
    head = "CREATE VIEW replay_active_instance AS"
    if prior.count(head) != 1:
        raise ValueError("Unexpected R14 instance view")
    db.execute("DROP VIEW replay_active_instance")
    db.execute(prior.replace(head, "CREATE VIEW witness_prior_instance AS"))
    db.executescript("""
        CREATE TABLE witness_instance(parent TEXT REFERENCES annotation_equation,child TEXT REFERENCES annotation_equation,
            relation TEXT NOT NULL, substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
            proof TEXT NOT NULL CHECK(json_valid(proof)), PRIMARY KEY(parent,child)) WITHOUT ROWID;
        INSERT INTO witness_instance
            SELECT parent,child,'r15_exact_original',substitutions,detail FROM witness_match
            WHERE decision='registered';
        INSERT INTO witness_instance
            SELECT parent,child,'r15_whole_column',substitutions,detail FROM witness_registration
            WHERE child IS NOT NULL;
        CREATE VIEW replay_active_instance AS SELECT * FROM witness_prior_instance
            UNION ALL SELECT * FROM witness_instance;
        CREATE VIEW witness_compound AS
            SELECT c.id,coalesce(w.name,c.name) AS name,c.formula,c.charge,c.smiles
            FROM annotation_compound c LEFT JOIN witness_name w ON c.id=w.mid;
    """)


_SCHEMA = """
CREATE TABLE witness_origin(parent TEXT,ordinal INTEGER,assignment_id TEXT,
    decision TEXT NOT NULL,child TEXT REFERENCES annotation_equation,detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(parent,ordinal), FOREIGN KEY(parent,ordinal) REFERENCES replay_trial,
    CHECK((decision='registered')=(child IS NOT NULL)),CHECK(child IS NULL OR assignment_id IS NOT NULL))
    WITHOUT ROWID;
CREATE INDEX witness_by_key ON witness_origin(assignment_id);
CREATE TABLE witness_variant(id TEXT PRIMARY KEY,
    same_graph TEXT REFERENCES annotation_equation,origin_count INTEGER NOT NULL,verified_count INTEGER NOT NULL,
    CHECK(origin_count>0 AND verified_count BETWEEN 0 AND origin_count)) WITHOUT ROWID;
CREATE VIEW witness_drawing AS
    SELECT v.id,a.chemical_key,a.terms,v.same_graph,v.origin_count,v.verified_count
    FROM witness_variant v JOIN witness_all_drawing a USING(id);
"""


def _decision(trial, issues, same_graph, registered, reviews):
    """A formula or exact chemical match never overrides a denied origin."""
    if trial in {"position_conflict", "rejected"}:
        if not issues:
            raise ValueError("Missing rejection reason")
        return trial, None, dict(reviews, issues=issues)
    if trial == "coupling_changed":
        return trial, None, dict(reviews, changed_coupling=True)
    if trial not in {"structural_hypothesis", "witnessed_molecules"}:
        raise ValueError("Unknown chemical trial: " + trial)
    detail = dict(reviews)
    if registered:
        return "registered", registered, detail
    if same_graph:
        detail["same_graph"] = same_graph
        return "unconfirmed_origin", None, detail
    if trial == "witnessed_molecules":
        return "no_joint_confirmation", None, detail
    return "no_complete_molecular_evidence", None, detail


def _index(db):
    db.executescript(_SCHEMA)
    graphs = {key: rid for key, rid in db.execute("SELECT chemical_key,id FROM replay_equation WHERE strict_structure")}
    links = set(db.execute("SELECT parent,child FROM replay_active_instance"))
    reviews = defaultdict(dict)
    for table in ("witness_match", "witness_molecule_trial", "witness_registration"):
        for p, i, reason in db.execute(f"SELECT parent,ordinal,decision FROM {table}"):
            reviews[p, i][table] = reason
    by_id, by_parent, outcomes = Counter(), defaultdict(Counter), Counter()
    verified = Counter()
    projections = {}
    for p, i, raw in db.execute("""SELECT t.parent,t.ordinal,t.issues FROM witness_retry r
            JOIN replay_trial t USING(parent,ordinal)"""):
        reviews[p, i]["prior_rejection"] = json.loads(raw)
    rows = db.execute("""SELECT t.parent,t.ordinal,t.decision,t.assignment_id,t.issues,a.chemical_key
        FROM witness_trial t LEFT JOIN witness_all_drawing a ON a.id=t.assignment_id ORDER BY 1,2""")
    for p, i, trial, uid, raw, key in rows:
        if bool(uid) != (trial not in {"position_conflict", "rejected"}) or (uid and uid != "IA10_" + key):
            raise ValueError("Inconsistent address: " + p)
        same = graphs.get(key)
        child = same if (p, same) in links else None
        state, target, info = _decision(trial, json.loads(raw), same, child, reviews.get((p, i), {}))
        if uid:
            by_id[uid] += 1
            verified[uid] += int(bool(target))
            projections[uid] = same
        by_parent[p][state] += 1
        outcomes[state] += 1
        db.execute("INSERT INTO witness_origin VALUES(?,?,?,?,?,?)", (p, i, uid, state, target, dump(info)))
    db.executemany("INSERT INTO witness_variant VALUES(?,?,?,?)",
                   ((uid, projections[uid], count, verified[uid]) for uid, count in by_id.items()))
    return by_parent, dict(addresses=sum(outcomes.values()), drawings=len(by_id),
                           verified_drawings=sum(v > 0 for v in verified.values()), decisions=dict(outcomes))

def _outcomes(db, counts):
    db.execute("""CREATE TABLE witness_outcome(
        id TEXT PRIMARY KEY REFERENCES annotation_equation,name TEXT NOT NULL,kind TEXT NOT NULL,
        partition TEXT NOT NULL,structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,
        ec TEXT NOT NULL,ec_decision TEXT NOT NULL,handoff INTEGER NOT NULL,
        children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    children = dict(db.execute("SELECT parent,count(DISTINCT child) FROM replay_active_instance GROUP BY parent"))
    strict = Counter()
    active = dict(db.execute("""SELECT parent,count(DISTINCT assignment_id) FROM witness_origin
        WHERE assignment_id IS NOT NULL GROUP BY parent"""))
    for row in db.execute("""SELECT e.id,e.name,e.kind,e.partition,b.structure,e.strict_structure,b.ec,
                b.ec_decision,b.handoff,b.detail FROM replay_equation e
                LEFT JOIN boundary_outcome b USING(id) ORDER BY 1"""):
        rid, name, kind, part, state, valid, labels, status, handoff, raw = row
        detail = json.loads(raw) if raw else {}
        n = children.get(rid, 0)
        if not state:
            if not valid or kind != "derived" or not db.execute(
                    "SELECT 1 FROM witness_registration WHERE child=? AND decision='new_instance'", (rid,)).fetchone():
                raise ValueError("Unregistered new equation: " + rid)
            state, labels, status, handoff = "strict_column", "", "verified_structure_without_primary_ec", 0
            detail.update(lookup_ec="", handoff_ec=[], handoff_reason="no_in_scope_ec")
            checked = [e for e, in db.execute("""SELECT ec FROM witness_ec WHERE equation_id=?
                       AND decision='r15_member' ORDER BY ec""", (rid,))]
            if checked:
                labels, status, handoff = ";".join(checked), "current_class_member", 1
                detail.update(lookup_ec=labels, handoff_ec=checked, handoff_reason="ready_for_preparation")
        if rid in counts:
            detail.update(address_decisions=dict(counts[rid]), hypotheses=active.get(rid, 0))
            if not n and not valid:
                state = "hypotheses_only" if active.get(rid) else "all_explicit_rejected"
                if counts[rid]["coupling_changed"]:
                    if set(counts[rid]) - {"coupling_changed", "position_conflict", "rejected"}:
                        raise ValueError("Inconsistent compartment ledger: " + rid)
                    state = "coupling_changed_only"
                    detail.update(coupling_drawings=detail["hypotheses"], hypotheses=0)
        if n and not valid:
            state = "registered_instances"
        strict[state] += 1
        db.execute("INSERT INTO witness_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (rid, name, kind, part, state, valid, labels, status, handoff, n, dump(detail)))
    return dict(strict)


def build(db):
    _link(db)
    counts, report = _index(db)
    report["structure"] = _outcomes(db, counts)
    return report


def read_assignment(db, uid):
    row = db.execute("""SELECT v.id,coalesce(a.chemical_key,x.chemical_key),coalesce(a.terms,x.terms),
                        v.same_graph,v.origin_count,v.verified_count FROM witness_variant v
                        LEFT JOIN replay_assignment a ON v.id=a.id LEFT JOIN witness_extra x ON x.id=v.id
                        WHERE v.id=?""", (uid,)).fetchone()
    if not row:
        raise KeyError(uid)
    origins = []
    for parent, ordinal, decision, child, raw, column, evidence in db.execute("""
            SELECT o.parent,o.ordinal,o.decision,o.child,o.detail,coalesce(r.terms,p.terms),
                coalesce(r.evidence,p.evidence)
            FROM witness_origin o LEFT JOIN witness_retry r USING(parent,ordinal)
            LEFT JOIN replay_origin p USING(parent,ordinal)
            WHERE o.assignment_id=? ORDER BY 1,2""", (uid,)):
        origins.append(dict(parent=parent, ordinal=ordinal, decision=decision, child=child,
                            detail=json.loads(raw), terms=json.loads(column), evidence=json.loads(evidence)))
    if len(origins) != row[4] or sum(bool(o["child"]) for o in origins) != row[5]:
        raise ValueError("Broken assignment origins: " + uid)
    return dict(id=uid, chemical_key=row[1], terms=json.loads(row[2]), same_graph=row[3],
                origin_count=row[4], verified_count=row[5], origins=origins)
