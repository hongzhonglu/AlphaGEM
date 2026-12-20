"""Require a current, primary clause for EZ retrieval of newly resolved metal drawings."""
from collections import Counter
from fractions import Fraction
import json
import re

from rdkit import rdBase

from .agd_ec_coverage import _PINS
from .agd_expand_ec import _ENZYME
from .agd_expand_sides import _check, _classify, _currency
from .agd_ez_catalogue import _ligand_issue, _read
from .agd_formula_join import balance, signature
from .agd_reconcile_ec import _notes
from .agd_union_prepare import dump
from .agd_variant_cofactors import _authorities, _clauses, _molecules

# ChEBI accessions of the electron acceptor pair and water/peroxide species.
# No organism, EC or AGD reaction identifier participates in this rule.
_OX, _RED = "CHEBI:5020", "CHEBI:5032"
_PEROXIDE, _WATER, _PROTON = "CHEBI:16240", "CHEBI:15377", "CHEBI:15378"


def _alternative(terms, comment):
    """A specifically documented alternate acceptor; do not swap arbitrary cofactors."""
    if not re.fullmatch(r"(?:-!- )?ferricyanide(?:, quinones)?(?:, etc\.,)? can replace H2O2\.",
                        comment.strip(), re.I):
        return None
    column = {m: q for m, _, q in terms}
    if (len(column) != len(terms) or column.get(_PEROXIDE) != -1 or column.get(_WATER) != 2
            or _OX in column or _RED in column):
        return None
    del column[_PEROXIDE], column[_WATER]
    column[_PROTON] = column.get(_PROTON, 0) + 2
    column[_OX], column[_RED] = -2, 2
    return [(m, 0, Fraction(q)) for m, q in column.items() if q]


def _scope(target, ec, comments, authorities, molecules, sources):
    """Compare full signed graphs, including unchanged donor and all local protons."""
    if not any(ec in source["packet"].get("ec", []) for source in sources):
        return "no_matching_primary_label", {}
    notes = comments.get(ec, "")
    entries = authorities.get(ec, [])
    for code, clause, terms in entries:
        alternate = _alternative(terms, notes) if len(entries) == 1 else None
        for rule, form in (("primary", terms), ("documented_acceptor", alternate)):
            if not form or any(m not in molecules for m, _, _ in form):
                continue
            if balance([(*molecules[m][1:], q) for m, k, q in form]):
                continue
            if signature([(molecules[m][0], k, q) for m, k, q in form]) == target:
                return rule, dict(rhea=code, clause=clause, notes=notes,
                                  terms=[[m, k, str(q)] for m, k, q in form])
    return "no_confirmed_scope", dict(notes=notes)


def _sides(terms, specs, checked, currency):
    sides, checks = {"negative": [], "positive": []}, {}
    for mid, k, q in terms:
        graph, f, z = specs[mid]
        if mid in checked:
            checks[mid] = (_ligand_issue(graph) or "", None)
        else:
            checks[mid] = _check(graph, f, z, currency)
        sides["negative" if Fraction(q) < 0 else "positive"].append([mid, k, q])
    return {s: _classify(rows, checks, "metabolic") for s, rows in sides.items()}


def audit(root, db):
    db.executescript("""
        CREATE TABLE boundary_pair(equation_id TEXT REFERENCES annotation_equation,ec TEXT,decision TEXT NOT NULL,
            ready INTEGER NOT NULL CHECK(ready IN (0,1)),detail TEXT NOT NULL,
            PRIMARY KEY(equation_id,ec)) WITHOUT ROWID;
        CREATE TABLE boundary_side(equation_id TEXT REFERENCES annotation_equation,side TEXT,status TEXT NOT NULL,
            detail TEXT NOT NULL,PRIMARY KEY(equation_id,side)) WITHOUT ROWID;
    """)
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    clauses = _clauses(text)
    comments = {ec: cc for ec, cc in _notes(text) if len(clauses.get(ec, ())) == 1}
    labels = list(db.execute("""SELECT equation_id,ec FROM annotation_lookup e
        JOIN boundary_coordination b ON b.parent=e.equation_id
        WHERE b.decision='symmetric' AND NOT e.scope_conflict AND NOT e.unverified_only ORDER BY 1,2"""))
    authorities = _authorities(db, {ec for _, ec in labels}, clauses)
    specs = {m: (g, f, z) for m, g, f, z in db.execute("SELECT id,smiles,formula,charge FROM annotation_compound")}
    counts = Counter()
    checked = {}
    with rdBase.BlockLogs():
        currency = _currency(db)
        molecules = _molecules(db)
        for mid, raw in db.execute("SELECT mid,detail FROM boundary_coordination_site WHERE decision='symmetric'"):
            data = json.loads(raw)
            cid = data["chebi"]
            if molecules.get(cid, specs[mid]) != specs[mid] or data["graph"] != specs[mid][0]:
                raise ValueError("Conflicting coordination evidence for " + mid)
            checked[mid] = cid
            molecules[cid] = specs[mid]
        for parent, raw in db.execute("SELECT parent,detail FROM boundary_coordination WHERE decision='symmetric'"):
            record = json.loads(raw)
            terms = record["terms"]
            key = signature([(specs[m][0], k, Fraction(q)) for m, k, q in terms])
            sides = _sides(terms, specs, checked, currency)
            for side, (status, info) in sides.items():
                if not info["strict_structure"]:
                    raise ValueError("Incomplete coordination side: " + parent)
                db.execute("INSERT INTO boundary_side VALUES(?,?,?,?)", (parent, side, status, dump(info)))
            for rid, ec in labels:
                if rid != parent:
                    continue
                reason, proof = _scope(key, ec, comments, authorities, molecules, record["originals"])
                ready = reason in {"primary", "documented_acceptor"} and any(
                    row[0] == "materials_ready" for row in sides.values())
                db.execute("INSERT INTO boundary_pair VALUES(?,?,?,?,?)", (parent, ec, reason, ready, dump(proof)))
                counts[reason] += 1
    return dict(links=len(labels), decisions=dict(counts), enzyme_sha256=_PINS["enzyme.dat"])
