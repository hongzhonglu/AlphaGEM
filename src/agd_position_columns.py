"""Check positional evidence in all explicit R11 origins, without EC propagation."""
from collections import Counter
from functools import lru_cache
import json

from .agd_ionic_assignments import _signature
from .agd_position_rules import assess
from .agd_union_prepare import dump


_SCHEMA = """
CREATE TABLE position_graph(mid TEXT REFERENCES annotation_compound, graph TEXT, status TEXT NOT NULL,
    detail TEXT NOT NULL,PRIMARY KEY(mid,graph)) WITHOUT ROWID;
CREATE TABLE position_origin(parent TEXT,ordinal INTEGER,decision TEXT NOT NULL,detail TEXT NOT NULL,
    PRIMARY KEY(parent,ordinal),FOREIGN KEY(parent,ordinal) REFERENCES replay_origin) WITHOUT ROWID;
CREATE TABLE position_match(parent TEXT,ordinal INTEGER,child TEXT REFERENCES annotation_equation,
    decision TEXT NOT NULL,substitutions TEXT NOT NULL,proof TEXT NOT NULL,
    PRIMARY KEY(parent,ordinal), FOREIGN KEY(parent,ordinal) REFERENCES replay_match) WITHOUT ROWID;
"""


@lru_cache(100000)
def _assess(spec, graph):
    return assess(spec[0], spec[-1], graph)


def positions(specs, terms):
    return {mid: _assess(specs[mid], g) for mid, _, _, g in terms if specs[mid][-1] != g}


def _review_match(parent, n, trial, evidence, column, specs):
    """Confirm both stored signatures, all changed positions and the registered target."""
    child, status, raw, proof, target, key, part, other = trial
    info = json.loads(proof)
    required = info["unresolved"]
    changed = json.loads(raw)
    candidate = _signature(column)
    final = [[m, k, q, specs[m][-1]] for m, k, q in json.loads(target)]
    if (not candidate or candidate != _signature(final) or candidate[1] != key or info["id"] != candidate[0]
            or info["address"] != n or part != other or not required or not required.keys() <= evidence.keys()
            or changed != {m: g for m, k, q, g in column if g != specs[m][-1]}):
        raise ValueError(f"Inconsistent R11 target at {parent}@{n}")
    info["positions"] = evidence
    if any(v[0] == "conflict" for v in evidence.values()):
        return "position_conflict", info
    if any(evidence[m][0] != "compatible" for m in required):
        return "unresolved", info
    if status != "unresolved_label" or info["conflicts"] or info["prior"] != "structure_or_sign":
        return "other_veto", info
    return "registered", info


def audit(db):
    db.executescript(_SCHEMA)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    matches = {}
    for parent, n, *row in db.execute("""SELECT x.parent,x.ordinal,x.child,x.decision,x.substitutions,
            x.proof,c.terms,c.chemical_key,p.partition,c.partition FROM replay_match x
            JOIN annotation_equation p ON p.id=x.parent JOIN annotation_equation c ON c.id=x.child
            WHERE x.decision='unresolved_label' AND c.strict_structure"""):
        matches[parent, n] = row
    checks, counts, graph_counts, seen = Counter(), Counter(), Counter(), set()
    for parent, n, raw in db.execute("""SELECT o.parent,o.ordinal,o.terms FROM replay_origin o
            JOIN replay_space s USING(parent) ORDER BY s.priority,o.parent,o.ordinal"""):
        terms = json.loads(raw)
        evidence = positions(specs, terms)
        for mid, _, _, graph in terms:
            if mid not in evidence or (mid, graph) in seen:
                continue
            seen.add((mid, graph))
            tag, detail = evidence[mid]
            graph_counts[tag] += 1
            db.execute("INSERT INTO position_graph VALUES(?,?,?,?)", (mid, graph, tag, dump(detail)))
        conflicts = sorted(m for m, (tag, _) in evidence.items() if tag == "conflict")
        counts["withheld" if conflicts else "retained"] += 1
        db.execute("INSERT INTO position_origin VALUES(?,?,?,?)",
                   (parent, n, "withheld" if conflicts else "retained", dump(conflicts)))
        trial = matches.pop((parent, n), None)
        if trial:
            decision, detail = _review_match(parent, n, trial, evidence, terms, specs)
            checks[decision] += 1
            db.execute("INSERT INTO position_match VALUES(?,?,?,?,?,?)",
                       (parent, n, trial[0], decision, trial[2], dump(detail)))
    if matches or sum(checks.values()) != 150 or sum(counts.values()) != 176492:
        raise ValueError("Incomplete R11 structural cohort")
    return dict(graphs=dict(graph_counts), origins=dict(counts), matches=dict(checks))
