"""Read back R10 projected links and structure hypotheses, recording hard negatives.

The R8 ordinal is embedded in source_id. R9 carries an opaque A9_ token and
has no ordinal. Preserve the full origin key; one assignment may have several
origins with different names. An empty issue string is not positive evidence.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from .agd_ionic_assignments import _signature
from .agd_replay_descriptors import conflict
from .agd_union_prepare import dump


_LINKS = """CREATE TABLE replay_link_audit(
    parent TEXT NOT NULL, child TEXT NOT NULL,
    issues TEXT NOT NULL CHECK(issues='' OR json_valid(issues)),
    PRIMARY KEY(parent,child),
    FOREIGN KEY(parent,child) REFERENCES ionic_trial(parent,target)
) WITHOUT ROWID"""
_ORIGINS = """CREATE TABLE replay_origin_audit(
    parent TEXT NOT NULL, source TEXT NOT NULL, source_id TEXT NOT NULL,
    assignment_id TEXT NOT NULL REFERENCES ionic_assignment,
    issues TEXT NOT NULL CHECK(issues='' OR json_valid(issues)),
    PRIMARY KEY(parent,source,source_id),
    FOREIGN KEY(parent,source,source_id) REFERENCES ionic_assignment_origin(parent,source,source_id)
) WITHOUT ROWID"""


def _check(compounds, records):
    """Each occurrence has its own role and coefficient, including repeated solutes."""
    negatives = []
    for scope, mid, role, q, graph in records:
        name, original = compounds[mid]
        if not graph:
            raise ValueError("Missing R10 structure for " + mid)
        reason = conflict(name, original, graph)
        if reason:
            negatives.append(dict(scope=scope, mid=mid, name=name, role=role, coefficient=str(q),
                                  original=original, graph=graph, reason=reason))
    return negatives


def _slots(column, compounds):
    return Counter((m, k, Fraction(q)) for m, k, q in column if compounds[m][1] != "[H+]")


def _link_records(parent, child, proof, compounds):
    """The source name belongs to the projected form, the target name to its own graph."""
    left, right = Counter(), Counter()
    mapped = {}
    scale = Fraction(proof["scale"])
    roles = {int(k): v for k, v in proof["sites"].items()}
    if (not scale or set(roles) != {k for m, k, q in parent}
            or set(roles.values()) != {k for m, k, q in child} or len(roles) != len(set(roles.values()))):
        raise ValueError("Invalid R10 compartment mapping or scale")
    for slot in proof["slots"]:
        mid, new = slot["mid"], slot["target"]
        k, q = slot["role"], Fraction(slot["coefficient"])
        old, target = compounds[mid][1], compounds[new][1]
        evidence = slot["evidence"]
        if evidence.get("identical"):
            if old != target:
                raise ValueError("R10 identity changed: " + mid)
            projected = old
        else:
            if evidence["source"] != old or evidence["target"] != target:
                raise ValueError("R10 proof changed: " + mid)
            projected = evidence["projected"]
        if mapped.setdefault(old, target) != target:
            raise ValueError("Contradictory repeated solute: " + mid)
        left[mid, k, q] += 1
        right[new, roles[k], q * scale] += 1
        yield "parent_projection", mid, k, q, projected
        yield "child", new, roles[k], q * scale, target
    if left != _slots(parent, compounds) or right != _slots(child, compounds):
        raise ValueError("Lost or altered R10 participant")


class _Totals:
    def __init__(self):
        self.n = self.flagged = 0
        self.parents, self.affected, self.molecules = set(), set(), set()
        self.reasons = Counter()

    def record(self, parent, negatives):
        self.n += 1
        self.parents.add(parent)
        if negatives:
            self.flagged += 1
            self.affected.add(parent)
            self.molecules.update(item["mid"] for item in negatives)
            self.reasons.update(sorted({item["reason"] for item in negatives}))
        return dump(negatives) if negatives else ""

    def counts(self):
        return dict(total=self.n, with_issues=self.flagged, without_issues=self.n - self.flagged,
                    parents=len(self.parents), affected_parents=len(self.affected),
                    affected_molecules=len(self.molecules), reasons=dict(self.reasons))


def _links(db, compounds):
    totals = _Totals()
    for parent, child, source, target, proof in db.execute("""
            SELECT t.parent,t.target,p.terms,c.terms,t.detail
            FROM ionic_trial t JOIN annotation_equation p ON p.id=t.parent
            JOIN annotation_equation c ON c.id=t.target
            WHERE t.decision='verified_column' ORDER BY 1,2"""):
        records = _link_records(json.loads(source), json.loads(target), json.loads(proof), compounds)
        issues = totals.record(parent, _check(compounds, records))
        db.execute("INSERT INTO replay_link_audit VALUES(?,?,?)", (parent, child, issues))
    if totals.n != 331:
        raise ValueError("Expected all 331 R10 links")
    return totals.counts()


def _origin_records(raw, source, uid):
    """Recheck the signed parent as well as the direction-free assignment identifier."""
    terms = json.loads(raw)
    if [slot[:3] for slot in terms] != json.loads(source):
        raise ValueError("Changed R10 parent column: " + uid)
    record = _signature(terms)
    if not record or record[0] != uid:
        raise ValueError("Changed R10 assignment: " + uid)
    return (("origin", *slot) for slot in terms)


def _origins(db, compounds):
    totals = _Totals()
    sources, flagged_sources = Counter(), Counter()
    clean = set()
    flags = defaultdict(set)
    for parent, source, code, uid, raw, column in db.execute("""
            SELECT a.parent,a.source,a.source_id,a.assignment_id,a.terms,e.terms
            FROM ionic_assignment_origin a JOIN annotation_equation e ON e.id=a.parent
            ORDER BY 1,2,3"""):
        records = _origin_records(raw, column, uid)
        negatives = _check(compounds, records)
        issues = totals.record(parent, negatives)
        db.execute("INSERT INTO replay_origin_audit VALUES(?,?,?,?,?)",
                   (parent, source, code, uid, issues))
        sources[source] += 1
        if negatives:
            flagged_sources[source] += 1
            flags[uid].update(item["reason"] for item in negatives)
        else:
            clean.add(uid)
    every = clean | flags.keys()
    if (sources != {"R8": 58845, "R9": 404} or len(every) != 55537
            or every != {rid for rid, in db.execute("SELECT id FROM ionic_assignment")}):
        raise ValueError("Incomplete R10 origins or assignment inventory")
    reasons = Counter(reason for rules in flags.values() for reason in sorted(rules))
    assignments = dict(total=len(every), with_issues=len(flags), without_issues=len(clean - flags.keys()),
                       all_origins_affected=len(flags.keys() - clean), mixed=len(clean & flags.keys()),
                       reasons=dict(reasons))
    return dict(**totals.counts(), sources=dict(sources), affected_sources=dict(flagged_sources)), assignments


def audit(db):
    """Append only the two evidence ledgers, atomically. Never alter the R10 rows."""
    compounds = {m: (name, graph) for m, name, graph in db.execute(
        "SELECT id,name,smiles FROM annotation_compound")}
    db.execute("SAVEPOINT replay_descriptors")
    try:
        db.execute(_LINKS)
        db.execute(_ORIGINS)
        links = _links(db, compounds)
        origins, assignments = _origins(db, compounds)
    except BaseException:
        db.execute("ROLLBACK TO replay_descriptors")
        raise
    finally:
        db.execute("RELEASE replay_descriptors")
    return dict(links=links, origins=origins, assignments=assignments)
