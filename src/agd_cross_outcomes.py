"""Keep a source's restored chemistry, a family relation and an EC decision separate."""
from collections import Counter, defaultdict
import json

from .agd_union_prepare import dump


def _wrap(db, view):
    sql, = db.execute("SELECT sql FROM sqlite_master WHERE type='view' AND name=?", (view,)).fetchone()
    prefix = "CREATE VIEW " + view + " AS"
    if not sql.startswith(prefix):
        raise ValueError("Unrecognized source projection: " + view)
    db.execute("DROP VIEW " + view)
    db.execute(sql.replace(prefix, "CREATE VIEW cross_prior_" + view + " AS", 1))


def _project(db):
    _wrap(db, "replay_active_instance")
    _wrap(db, "annotation_lookup")
    db.execute("""CREATE TABLE cross_added(
        parent TEXT REFERENCES annotation_equation,child TEXT REFERENCES annotation_equation,
        relation TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
        proof TEXT NOT NULL CHECK(json_valid(proof)),PRIMARY KEY(parent,child),
        CHECK(parent!=child)) WITHOUT ROWID""")
    for table, relation in (("cross_family", "r19_family"), ("cross_bigg", "r19_bigg")):
        db.execute(f"""INSERT INTO cross_added SELECT parent,child,?,substitutions,detail
                       FROM {table} WHERE decision='registered'""", (relation,))
    db.execute("""CREATE VIEW replay_active_instance AS SELECT * FROM cross_prior_replay_active_instance
                  UNION ALL SELECT * FROM cross_added""")
    db.execute("""CREATE VIEW cross_recovery AS
        SELECT parent,child,decision,substitutions,detail FROM finite_missing_trial
        WHERE decision IN ('registered','verified_original')
        UNION ALL SELECT parent,child,decision,substitutions,detail FROM cross_bigg
        WHERE decision='registered'""")
    db.execute("""CREATE VIEW cross_source AS
        SELECT b.accession,b.child,b.detail,a.decision AS previous FROM cross_bigg_source b
        JOIN annotation_source a USING(accession) WHERE a.source='BiGG' AND a.equation_id IS NULL
        AND b.decision='exact_column'""")
    db.execute("""CREATE TABLE cross_label(
        equation_id TEXT REFERENCES annotation_equation,ec TEXT,PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""")
    db.execute("""INSERT INTO cross_label SELECT DISTINCT equation_id,ec
                  FROM cross_transport WHERE decision='registered'""")
    db.execute("""CREATE VIEW annotation_lookup AS SELECT * FROM cross_prior_annotation_lookup
        UNION ALL SELECT c.ec,r.id,r.name,r.partition,r.kind,r.strict_structure,0,r.flux_id,r.terms,
            'r19_relative_transport',1,0,0 FROM cross_label c JOIN replay_equation r ON c.equation_id=r.id""")
    for query in (
        """SELECT parent FROM cross_added JOIN finite_outcome p ON parent=p.id JOIN finite_outcome c ON child=c.id
            WHERE p.strict_structure OR NOT c.strict_structure OR c.partition!=p.partition
            OR substitutions IN ('{}','[]','null')""",
        """SELECT parent,child FROM cross_added INTERSECT SELECT parent,child FROM cross_prior_replay_active_instance""",
        """SELECT c.equation_id FROM cross_label c JOIN finite_outcome f ON f.id=c.equation_id
            WHERE f.partition!='transport' OR NOT f.strict_structure OR f.handoff OR f.ec!='' OR c.ec NOT LIKE '7.%'""",
        """SELECT equation_id FROM cross_label INTERSECT SELECT equation_id FROM cross_prior_annotation_lookup""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("Unverified cross-source projection: " + repr(row))


def overlay(db):
    _project(db)
    db.execute("""CREATE TABLE cross_outcome(
        id TEXT PRIMARY KEY REFERENCES annotation_equation,name TEXT NOT NULL,kind TEXT NOT NULL,
        partition TEXT NOT NULL,structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,
        ec TEXT NOT NULL,ec_decision TEXT NOT NULL,handoff INTEGER NOT NULL,
        children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        CHECK(handoff IN (0,1) AND strict_structure IN (0,1) AND children>=0),
        CHECK(NOT handoff OR (ec!='' AND strict_structure AND partition='metabolic'))) WITHOUT ROWID""")
    added, labels, review = defaultdict(list), defaultdict(list), defaultdict(dict)
    for p, c, rel in db.execute("SELECT parent,child,relation FROM cross_added ORDER BY 1,2"):
        added[p].append(dict(child=c, relation=rel))
    for p, ec in db.execute("SELECT * FROM cross_label ORDER BY 1,2"):
        labels[p].append(ec)
    for p, ec, code, state in db.execute("SELECT equation_id,ec,accession,decision FROM cross_transport ORDER BY 1,2,3"):
        review[p].setdefault("transport", []).append(dict(ec=ec, accession=code, decision=state))
    for p, state in db.execute("SELECT parent,decision FROM cross_parent"):
        review[p]["parent"] = state
    for table in ("family", "bigg"):
        for p, state, n in db.execute(f"SELECT parent,decision,count(*) FROM cross_{table} GROUP BY 1,2"):
            review[p].setdefault(table, {})[state] = n
    states, gaps, recovered = Counter(), Counter(), Counter()
    for row in db.execute("SELECT * FROM finite_outcome ORDER BY id"):
        rid, name, kind, part, state, strict, ec, reason, ready, count, raw = row
        info = json.loads(raw)
        if rid in review:
            info["cross_review"] = review[rid]
        if rid in added:
            if not count:
                recovered["with_ec" if ec else "without_ec"] += 1
            info.update(prior_r18_structure=state, cross_registered=added[rid])
            count += len(added[rid])
            state = "registered_instances"
        if rid in labels:
            ec = ";".join(labels[rid])
            info.update(prior_ec_review=reason, lookup_ec=ec, handoff_reason="separate_transport",
                        relative_roles_only=True)
            reason = "relative_transport"
        if not count and not strict:
            gaps[state] += 1
        states[state] += 1
        db.execute("INSERT INTO cross_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (rid, name, kind, part, state, strict, ec, reason, ready, count, dump(info)))
    return dict(structure=dict(states), without_strict_instance=dict(gaps), total_unresolved=sum(gaps.values()),
                recovered=dict(recovered), new_links=sum(map(len, added.values())),
                added_transport_equations=len(labels), added_transport_pairs=sum(map(len, labels.values())))
