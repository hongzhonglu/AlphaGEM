"""R26: inspect unresolved scope without changing chemistry or assigning new ECs."""
from collections import Counter
from fractions import Fraction
import json

from . import agd_alternative_literature as literature
from . import agd_alternative_sabio as sabio
from . import agd_clause_graph as graph
from .agd_broad_scope import _scoped_slots
from .agd_expand_sides import get_sides
from .agd_formula_trace import _check
from .agd_ionic_assignments import _signature
from .agd_union_prepare import dump

_OTHER = "outputs/agd-global-forms-20261221/non-sabio/"
_PINS = {
    _OTHER + "manifest.json": "048ff3b75d7dfe08b704819f01fd20e963085fd71ad46752f009bb338d653c8f",
    _OTHER + "audit.json": "96a5c1a26a75dde14bdb83e072317d504e1876306b76885b47fa3b48f16f22a1",
}
_SCHEMA = (
    """CREATE TABLE alternative_review(equation_id TEXT REFERENCES acid_outcome,ec TEXT,
       sabio TEXT,decision TEXT NOT NULL,ready INTEGER CHECK(ready IN (0,1)) NOT NULL,
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,ec),
       CHECK(ready=(decision='verified_alternative'))) WITHOUT ROWID""",
    """CREATE INDEX alternative_source ON alternative_review(sabio)""",
    """CREATE VIEW alternative_ready AS SELECT equation_id,ec FROM alternative_review WHERE ready""",
)


def _related(root, db, keys):
    # Frozen negative reviews are explanations, never a grant.
    files, audit = [json.loads(_check(root / path, pin).read_bytes()) for path, pin in _PINS.items()]
    if any("/" in name or name.startswith(".") for name in files):
        raise ValueError("Invalid reference path")
    for name, meta in files.items():
        _check(root / _OTHER / name, meta["sha256"])
    rows = {(r["id"], r["ec"]): r for r in audit["rows"]}
    if len(rows) != len(audit["rows"]) or rows.keys() != keys:
        raise ValueError("Incomplete counterevidence")
    for (rid, _), r in rows.items():
        actual = list(db.execute("""SELECT t.mid,t.role,t.q,coalesce(b.graph,c.smiles),c.formula,c.charge
             FROM acid_active_term t JOIN acid_active_compound c ON c.id=t.mid
             LEFT JOIN broad_active_repair b USING(equation_id,mid)
             WHERE t.equation_id=? ORDER BY t.mid""", (rid,)))
        recorded = sorted((v["mid"], v["role"], v["q"], v["smiles"], v["formula"], v["charge"])
                          for v in r["terms"])
        if not actual or actual != recorded:
            raise ValueError("Changed substrate evidence: " + rid)
    return rows


def _eligible(db, key, state, detail, proof, nodes, changes):
    rid, ec = key
    if (state not in ("reviewed_analog_pair", "verified_amine_class") or not proof.get("matched")
            or not proof.get("chemical_proof") or proof["assay_direction"] is not None
            or proof["target_protein_assigned"] or proof["flux_transfer"] or proof["is_rhea_synonym"]
            or detail.get("adverse") or detail.get("locant") or detail["column"]["test"]["residual"]):
        return "unconfirmed_scope"
    prior = db.execute("""SELECT terms FROM annotation_lookup WHERE equation_id=? AND ec=?
        AND NOT scope_conflict AND NOT unverified_only AND NOT inherited_only AND strict_structure
        AND partition='metabolic' AND NOT ez_ready""", key).fetchone()
    if not prior:
        raise ValueError("Not an existing inactive EC link: " + rid)
    target = detail["target"]
    t = _scoped_slots(rid, json.loads(prior[0]), nodes, changes)
    raw = [[r["mid"], r["role"], r["q"], r["graph"]] for r in t]
    if (target["historical_ez_ready"] or _signature(raw)[1] != target["chemical_key"]
            or raw != [[v["mid"], 0, v["q"], v["graph"]] for v in target["terms"]]):
        raise ValueError("Unexpected current column: " + rid)
    sides = get_sides(db, rid)
    for side in sides:
        info = side["detail"]
        terms = [[m, role, q] for m, role, q, _ in raw if (Fraction(q) < 0) == (side["side"] == "negative")]
        if (info["assay_direction"] is not None or not info["strict_structure"]
                or sorted(info["terms"]) != sorted(terms)):
            raise ValueError("Changed side: " + rid)
    if not any(s["status"] == "materials_ready" and s["detail"]["graphs"] for s in sides):
        return "no_ready_side"
    detail["active_sides"] = sides
    prior = list(db.execute("""SELECT equation_id,terms FROM annotation_lookup WHERE ec=?
        AND NOT scope_conflict AND NOT unverified_only AND strict_structure
        AND partition='metabolic' AND ez_ready ORDER BY 1""", (ec,)))
    detail["tested_representatives"] = len(prior)
    for other, raw in prior:
        terms = _scoped_slots(other, json.loads(raw), nodes, changes)
        if graph.equivalent(dict(terms=t), dict(terms=terms)):
            detail["representative"] = other
            return "already_represented"
    return "verified_alternative"

def audit(root, db):
    source = sabio.collect(root, db)
    entries, stats = source
    papers, refs = literature.collect(root, db, source)
    if not papers.keys() <= entries.keys():
        raise ValueError("Unrelated publication")
    other = _related(root, db, {k for k, (s, _) in entries.items() if s == "no_sabio_origin"})
    for sql in _SCHEMA:
        db.execute(sql)
    nodes = {m: (g, f, z, name) for m, name, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
    changes = {(r, m): g for r, m, g in db.execute("SELECT * FROM broad_active_repair")}
    results = Counter()
    for key, (state, detail) in sorted(entries.items()):
        detail["original_decision"] = state
        if key in other:
            detail["other_review"] = other[key]
            state = "insufficient_specific_evidence"
        if key in papers:
            document, proof = papers[key]
            detail.update(literature=proof, literature_decision=document)
            state = (_eligible(db, key, state, detail, proof, nodes, changes)
                     if document == "matched" else "unconfirmed_publication")
        if state in ("reviewed_analog_pair", "verified_amine_class"):
            state = "missing_publication"
        if code := detail.get("accession"):
            raw, priority, sha = db.execute("""SELECT packet,priority,prompt_sha256 FROM annotation_source
                WHERE source='SABIO-RK' AND accession=?""", (code,)).fetchone()
            original = json.loads(raw)
            if not (priority and sha and original["id"] == code):
                raise ValueError("Missing original route: " + code)
            detail.update(routing=dict(priority=priority, prompt_sha256=sha))
        db.execute("INSERT INTO alternative_review VALUES(?,?,?,?,?,?)",
                   (*key, code, state, state == "verified_alternative", dump(detail)))
        results[state] += 1
    return dict(source=stats, literature=refs, external_receipts=_PINS, decisions=dict(results))
