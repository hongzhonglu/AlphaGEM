"""Record structural evidence without transferring a label, a bound or a reaction ID."""
from collections import Counter, defaultdict
import json

from .agd_union_prepare import dump


def _links(db):
    sql, = db.execute("""SELECT sql FROM sqlite_master
        WHERE type='view' AND name='replay_active_instance'""").fetchone()
    prefix = "CREATE VIEW replay_active_instance AS"
    if not sql.startswith(prefix):
        raise ValueError("Unrecognized prior structural instance projection")
    db.execute("DROP VIEW replay_active_instance")
    db.execute(sql.replace(prefix, "CREATE VIEW finite_prior_instance AS", 1))
    db.execute("""CREATE TABLE finite_added(
        parent TEXT REFERENCES annotation_equation,child TEXT REFERENCES annotation_equation,
        relation TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
        proof TEXT NOT NULL CHECK(json_valid(proof)),PRIMARY KEY(parent,child),
        CHECK(parent!=child)) WITHOUT ROWID""")
    for table, relation in (("finite_family", "r18_finite_family"), ("finite_missing_trial", "r18_missing_form"),
                            ("finite_withdrawn", "r18_withdrawn_form")):
        db.execute(f"""INSERT INTO finite_added SELECT parent,child,?,substitutions,detail FROM {table}
                    WHERE decision='registered'""", (relation,))
    db.execute("""CREATE VIEW replay_active_instance AS SELECT * FROM finite_prior_instance
                UNION ALL SELECT * FROM finite_added""")
    if db.execute("""SELECT a.parent FROM finite_added a JOIN original_outcome p ON a.parent=p.id
            JOIN original_outcome c ON a.child=c.id WHERE p.strict_structure OR NOT c.strict_structure
            OR p.partition!=c.partition OR p.children OR NOT json_valid(a.proof)
            OR a.substitutions IN ('{}','[]','null') LIMIT 1""").fetchone():
        raise ValueError("Invalid, redundant or cross-partition structural recovery")


def overlay(db):
    _links(db)
    db.execute("""CREATE TABLE finite_outcome(
        id TEXT PRIMARY KEY REFERENCES annotation_equation,name TEXT NOT NULL,kind TEXT NOT NULL,
        partition TEXT NOT NULL,structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,
        ec TEXT NOT NULL,ec_decision TEXT NOT NULL,handoff INTEGER NOT NULL,
        children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        CHECK(handoff IN (0,1) AND strict_structure IN (0,1) AND children>=0),
        CHECK(NOT handoff OR (ec!='' AND strict_structure AND partition='metabolic'))) WITHOUT ROWID""")
    added = defaultdict(list)
    for p, c, reason in db.execute("SELECT parent,child,relation FROM finite_added ORDER BY 1,2"):
        added[p].append(dict(child=c, relation=reason))
    checks = defaultdict(dict)
    for source in ("inverse", "wildcard", "missing_parent", "withdrawn"):
        for parent, state in db.execute(f"SELECT parent,decision FROM finite_{source}"):
            if source in checks[parent]:
                raise ValueError("Ambiguous review: " + parent)
            checks[parent][source] = state
    factors = {p: (state, json.loads(raw)) for p, state, raw in db.execute("SELECT * FROM finite_domain")}
    states, gaps, recovered = Counter(), Counter(), Counter()
    repairs = {p: json.loads(raw) for p, raw in db.execute("SELECT parent,detail FROM finite_original")}
    for row in db.execute("SELECT * FROM original_outcome ORDER BY id"):
        rid, name, kind, part, state, strict, ec, reason, ready, count, raw = row
        info = json.loads(raw)
        if rid in repairs:
            if strict or count or ready or rid in added or rid in factors:
                raise ValueError("Already registered original: " + rid)
            original = repairs[rid]
            reason_for_hold = ("represented_ionic_form" if ec and all(original["represented"].values())
                               and original["represented"] else "specific_scope_unconfirmed" if ec
                               else "no_in_scope_ec")
            info = dict(prior_r17=info, original=original, lookup_ec=info["lookup_ec"],
                        handoff_ec=[], handoff_reason=reason_for_hold)
            state, strict = "verified_original_drawing", 1
            recovered["original"] += 1
        if rid in checks:
            info["finite_review"] = checks[rid]
        if rid in factors:
            status, factor = factors[rid]
            info["prior_factor"] = info["factor"]
            info["factor"] = dict(decision=status, **{k: factor[k] for k in (
                "size", "retained", "passed", "rejected", "undetermined", "exact_witnesses")})
            if not count and not strict:
                state = ("indexed_partial" if status == "on_demand" else
                         "indexed_all_rejected" if status == "excluded" else
                         "indexed_coupling_changed" if info["changed_coupling"] else "indexed_hypotheses_only")
        if rid in added:
            info.update(prior_structure=state, registered=added[rid])
            count, state = len(added[rid]), "registered_instances"
            recovered["with_ec" if ec else "without_ec"] += 1
        if not count and not strict:
            gaps[state] += 1
        states[state] += 1
        db.execute("INSERT INTO finite_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (rid, name, kind, part, state, strict, ec, reason, ready, count, dump(info)))
    return dict(structure=dict(states), without_strict_instance=dict(gaps), total_unresolved=sum(gaps.values()),
                recovered=dict(recovered), new_links=sum(map(len, added.values())))
