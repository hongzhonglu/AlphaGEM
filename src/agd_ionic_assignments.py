"""Chemical hypotheses only: index explicit R8 and R9 structural assignments.

Preserve the supplied orientation and coefficient scale at each origin. Store
one direction-free relative-site signature for lookup. Neither table provides
an enzyme, organism, direction or evidence that a transformation occurs.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json

from rdkit import rdBase

from .agd_expand_stereo import refines
from .agd_expand_witness import _strict, stereo_conflict
from .agd_formula_join import balance, signature
from .agd_ionic_sites import name_graph_conflict
from .agd_union_catalogue import _encode_key, encode
from .agd_union_prepare import digest, dump
from .agd_variant_space import variants


_PENDING = "('missing_member','no_joint_identity')"
_ACCEPTED = {"unconfirmed_stereo", "witnessed_members_only"}
_R9_TRIALS = {"requires_joint_evidence", "multiple_equivalents"}
_SCHEMA = (
    """CREATE TABLE ionic_assignment(
        id TEXT PRIMARY KEY, chemical_key TEXT NOT NULL UNIQUE,
        terms TEXT NOT NULL CHECK(json_valid(terms))) WITHOUT ROWID""",
    """CREATE TABLE ionic_assignment_origin(
        assignment_id TEXT NOT NULL REFERENCES ionic_assignment(id),
        parent TEXT NOT NULL REFERENCES annotation_equation(id),
        source TEXT NOT NULL CHECK(source IN ('R8','R9')),
        source_id TEXT NOT NULL, terms TEXT NOT NULL CHECK(json_valid(terms)),
        PRIMARY KEY(parent,source,source_id)) WITHOUT ROWID""",
    "CREATE INDEX ionic_origins_by_id ON ionic_assignment_origin(assignment_id)",
)


@lru_cache(maxsize=65536)
def _check_graph(compound, graph):
    name, formula, charge, original = compound
    if not graph or _strict(graph, formula, charge) != graph:
        return "invalid_or_incomplete_graph"
    if issue := name_graph_conflict(name, graph):
        return issue
    if not original or original == graph:
        return ""
    if not refines(original, graph):
        return "original_connectivity_or_stereo_conflict"
    label = stereo_conflict(name, graph, original)
    # A previously rejected assignment is never reopened. A new publisher
    # witness can be *unconfirmed* under a label, not directly opposed to it.
    if label and not label.endswith("_unverified"):
        return label
    return ""


def _signature(terms):
    key = signature([(g, k, Fraction(q)) for _, k, q, g in terms])
    if not key:
        return None
    chemical_key = _encode_key(key)
    return "IA10_" + chemical_key, chemical_key, dump(encode(key))


def _admissible(terms, compounds, members):
    substitutions = {}
    for mid, _, _, graph in terms:
        if mid in members and graph not in members[mid]:
            return "superseded_by_r9"
        if substitutions.setdefault(mid, graph) != graph:
            return "inconsistent_repeat"
        if reason := _check_graph(compounds[mid], graph):
            return reason
    return ""


def _r9(parent, column, changes, detail, compounds):
    source_id = "A9_" + digest([parent, changes])[:24]
    if source_id != detail["assignment_id"] or not changes.keys() <= {m for m, _, _ in column}:
        raise ValueError("Invalid R9 assignment identifier: " + parent)
    terms = [[m, k, q, changes.get(m, compounds[m][-1])] for m, k, q in column]
    if [[g, k, str(Fraction(q))] for m, k, q, g in terms] != detail["terms"]:
        raise ValueError("R9 assignment does not reproduce original terms: " + source_id)
    return source_id, terms


def _origins(db, parents, compounds, rejected):
    for parent, ordinal, decision, chemical_key, text in db.execute(f"""
        SELECT a.parent,a.ordinal,a.decision,a.chemical_key,a.terms
        FROM variant_assignment a JOIN reconcile_decision r ON r.equation_id=a.parent
        WHERE r.decision IN {_PENDING} ORDER BY a.parent,a.ordinal"""):
        if decision.startswith("rejected:"):
            rejected["r8_rejected"] += 1
            continue
        if decision not in _ACCEPTED or not chemical_key:
            raise ValueError("Unexpected R8 disposition: " + parent)
        terms = json.loads(text)
        if [item[:3] for item in terms] != parents[parent]:
            raise ValueError("Changed R8 stoichiometry: " + parent)
        yield parent, "R8", f"{parent}@{ordinal}", terms, chemical_key
    for parent, decision, raw, evidence in db.execute(f"""
        SELECT t.parent,t.decision,t.changes,t.detail FROM reconcile_trial t
        JOIN reconcile_decision r ON r.equation_id=t.parent
        WHERE r.decision IN {_PENDING} AND t.child IS NULL AND t.method='structure'
        ORDER BY t.parent,t.changes"""):
        if decision not in _R9_TRIALS:
            rejected["r9_" + decision] += 1
            continue
        source_id, terms = _r9(parent, parents[parent], json.loads(raw), json.loads(evidence), compounds)
        yield parent, "R9", source_id, terms, None


def _collect(db, parents, compounds, members):
    origins, rejected, keys, seen, accepted = Counter(), Counter(), {}, set(), defaultdict(set)
    for parent, source, source_id, terms, stored in _origins(db, parents, compounds, rejected):
        if reason := _admissible(terms, compounds, members):
            rejected[reason] += 1
            continue
        record = _signature(terms)
        if not record or (stored and record[1] != stored):
            raise ValueError("Invalid or changed chemical signature: " + source_id)
        uid, _, encoded = record
        if uid not in keys:
            keys[uid] = encoded
            db.execute("INSERT INTO ionic_assignment VALUES(?,?,?)", record)
        elif keys[uid] != encoded:
            raise ValueError("Chemical key collision: " + uid)
        db.execute("INSERT INTO ionic_assignment_origin VALUES(?,?,?,?,?)",
                   (uid, parent, source, source_id, dump(terms)))
        accepted[source].add(uid)
        seen.add(parent)
        origins[source] += 1
    return dict(unique=len(keys), parents_with_assignments=len(seen), origins=dict(origins),
                distinct_by_source={s: len(v) for s, v in accepted.items()},
                cross_source_overlap=len(accepted["R8"] & accepted["R9"]), rejected=dict(rejected))


def build(db):
    """Index only unresolved R9 parents. Leave all R8 address spaces intact."""
    parents, modes, indexed = {}, Counter(), 0
    for parent, raw, mode, size in db.execute(f"""
        SELECT e.id,e.terms,s.mode,s.size FROM reconcile_decision r
        JOIN annotation_equation e ON e.id=r.equation_id
        LEFT JOIN variant_space s ON s.parent=e.id
        WHERE r.decision IN {_PENDING} ORDER BY e.id"""):
        if mode not in {"blocked", "explicit", "indexed"}:
            raise ValueError("Missing R8 address space for " + parent)
        parents[parent] = json.loads(raw)
        modes[mode] += 1
        if mode == "indexed":
            indexed += int(size)
    if len(parents) != 11218:
        raise ValueError("Expected all 11,218 unresolved R9 equations")
    compounds = {mid: (n, f, z, g) for mid, n, f, z, g in db.execute(
        "SELECT id,name,formula,charge,smiles FROM annotation_compound")}
    members = defaultdict(set)
    for mid, graph in db.execute("SELECT mid,graph FROM reconcile_member"):
        members[mid].add(graph)
    for parent, column in parents.items():
        if balance([(*compounds[m][1:3], Fraction(q)) for m, k, q in column]):
            raise ValueError("Unbalanced source equation: " + parent)
    db.execute("SAVEPOINT ionic_assignments")
    try:
        for statement in _SCHEMA:
            db.execute(statement)
        with rdBase.BlockLogs():
            report = _collect(db, parents, compounds, members)
    except BaseException:
        db.execute("ROLLBACK TO ionic_assignments")
        raise
    finally:
        db.execute("RELEASE ionic_assignments")
    return dict(parents=len(parents), spaces=dict(modes), indexed_addresses=str(indexed), **report)


def page(db, parent, start=0, limit=100):
    """Lossless R8 pagination with current R9 vetoes, including rejected addresses.

    Indexed addresses are not storage rows or a count of unique molecules.
    Explicit R9-only origins are stored directly, outside the ordinal range.
    """
    if not db.execute(f"""SELECT 1 FROM reconcile_decision
        WHERE equation_id=? AND decision IN {_PENDING}""", (parent,)).fetchone():
        raise KeyError(parent)
    result = variants(db, parent, start, limit)
    compounds = {m: (n, f, z, g) for m, n, f, z, g in db.execute("""
        SELECT c.id,c.name,c.formula,c.charge,c.smiles FROM annotation_equation e
        JOIN json_each(e.terms) t JOIN annotation_compound c ON c.id=json_extract(t.value,'$[0]')
        WHERE e.id=?""", (parent,))}
    members = defaultdict(set)
    for mid in compounds:
        for graph, in db.execute("SELECT graph FROM reconcile_member WHERE mid=?", (mid,)):
            members[mid].add(graph)
    with rdBase.BlockLogs():
        for item in result["items"]:
            if item["decision"] not in _ACCEPTED:
                continue
            if reason := _admissible(item["terms"], compounds, members):
                item["decision"] = "rejected:" + reason
                continue
            record = _signature(item["terms"])
            if not record or record[1] != item["chemical_key"]:
                raise ValueError("Invalid chemical address: " + item["id"])
            item["assignment_id"] = record[0]
    result["additional_origins"] = [
        dict(assignment_id=uid, source_id=source_id, terms=json.loads(terms))
        for uid, source_id, terms in db.execute("""SELECT assignment_id,source_id,terms
            FROM ionic_assignment_origin WHERE parent=? AND source='R9' ORDER BY source_id""", (parent,))]
    return result
