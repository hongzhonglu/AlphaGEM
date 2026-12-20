"""Re-evaluate explicit rejections after a documented label repair, preserving the original address."""
from collections import Counter
import json

from rdkit import rdBase

from .agd_position_columns import positions
from .agd_replay_assignments import _row
from .agd_union_prepare import dump


_SCHEMA = """
CREATE TABLE witness_retry(parent TEXT,ordinal INTEGER,decision TEXT NOT NULL,
    assignment_id TEXT,issues TEXT NOT NULL,terms TEXT NOT NULL,evidence TEXT NOT NULL,
    PRIMARY KEY(parent,ordinal),FOREIGN KEY(parent,ordinal) REFERENCES replay_trial) WITHOUT ROWID;
CREATE TABLE witness_extra(id TEXT PRIMARY KEY,chemical_key TEXT NOT NULL UNIQUE,terms TEXT NOT NULL)
    WITHOUT ROWID;
CREATE VIEW witness_all_drawing AS
    SELECT * FROM replay_assignment UNION ALL SELECT * FROM witness_extra;
CREATE VIEW witness_trial AS
    SELECT p.parent,p.ordinal,p.decision,p.assignment_id,p.issues
    FROM position_trial p WHERE NOT EXISTS(
        SELECT 1 FROM witness_retry w WHERE w.parent=p.parent AND w.ordinal=p.ordinal)
    UNION ALL SELECT parent,ordinal,decision,assignment_id,issues FROM witness_retry;
"""


def _labels(db):
    labels = {mid: (n, None) for mid, n in db.execute("SELECT mid,name FROM witness_name")}
    for mid, decision, name, raw in db.execute("SELECT * FROM witness_label"):
        info = json.loads(raw)
        if decision == "corrected":
            if not name or not info.get("allowed_graphs") or labels.get(mid, (name,))[0] != name:
                raise ValueError("Missing or conflicting corrected drawings: " + mid)
            labels[mid] = name, set(info["allowed_graphs"])
        elif decision in {"not_isotope", "not_mixture"}:
            allowed = set(info.get("allowed_graphs", ())) if decision == "not_mixture" else None
            if not info.get("screen_name") or allowed == set():
                raise ValueError("Missing label disambiguation: " + mid)
            labels[mid] = info["screen_name"], allowed
    return labels


def _retry(desc, specs, forms, i, labels):
    # The original graph, fixed centres, compartment, coefficients and axes
    # never change. Run every screen again, not just the first previous error.
    record, (decision, uid, raw), (column, evidence) = _row(desc, specs, forms, i)
    terms = json.loads(column)
    issues = json.loads(raw)
    for mid, _, _, graph in terms:
        allowed = labels.get(mid, (None, None))[1]
        if allowed is not None and graph not in allowed:
            issues[mid] = "outside_published_members"
    if issues:
        return None, ("rejected", None, dump(issues), column, evidence)
    checks = positions(specs, terms)
    flags = {m: detail for m, (state, detail) in checks.items() if state == "conflict"}
    if flags:
        return None, ("position_conflict", None, dump(flags), column, evidence)
    return record, (decision, uid, raw, column, evidence)


def audit(db):
    db.executescript(_SCHEMA)
    labels = _labels(db)
    specs = {m: (labels.get(m, (n,))[0], f, z, g)
             for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    forms = {}
    for m, raw in db.execute("SELECT mid,detail FROM replay_form"):
        form = json.loads(raw)
        if m in labels:
            form["spec"][0] = labels[m][0]
        forms[m] = form
    counts, parents = Counter(), set()
    with rdBase.BlockLogs():
        previous, desc = None, None
        for p, i, raw in db.execute("""SELECT parent,ordinal,issues FROM replay_trial
                WHERE decision='rejected' ORDER BY 1,2"""):
            if not labels.keys() & json.loads(raw).keys():
                continue
            if previous != p:
                desc = json.loads(db.execute("SELECT detail FROM replay_space WHERE parent=?", (p,)).fetchone()[0])
                previous = p
            record, trial = _retry(desc, specs, forms, i, labels)
            if record:
                known = db.execute("SELECT * FROM witness_all_drawing WHERE id=?", (record[0],)).fetchone()
                if not known:
                    db.execute("INSERT INTO witness_extra VALUES(?,?,?)", record)
                elif tuple(known) != record:
                    raise ValueError("Conflicting chemical signature: " + record[0])
            db.execute("INSERT INTO witness_retry VALUES(?,?,?,?,?,?,?)", (p, i, *trial))
            parents.add(p)
            counts[trial[0]] += 1
    return dict(parents=len(parents), decisions=dict(counts))
