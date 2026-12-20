"""Join only current complete catalytic clauses. Isolate direct counterevidence."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_ec_coverage import _PINS
from .agd_expand_ec import _ENZYME
from .agd_reconcile_split import audit as split_audit
from .agd_ez_catalogue import _read
from .agd_union_prepare import dump
from .agd_variant_cofactors import _authorities, _clauses, _compare, _molecules
from .agd_variant_ec import _column


def recover(root, db, frozen):
    """Require independent ENZYME, approved Rhea and strict whole-graph witnesses.

    Consider all current structured clauses; an earlier assignment is never a
    search requirement. A proton-equivalent form may match multiple strict
    equations; preserve every independent proof.
    """
    clauses = _clauses(_read(root, _ENZYME, _PINS["enzyme.dat"]).decode())
    authorities = _authorities(db, set(clauses), clauses)
    compounds = {m: (g, f, z) for m, g, f, z in db.execute(
        "SELECT id,smiles,formula,charge FROM annotation_compound")}
    previous = {(m, ec) for m, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup
        WHERE NOT scope_conflict AND NOT unverified_only""")}
    db.execute("""CREATE TABLE reconcile_activity(
        equation_id TEXT REFERENCES annotation_equation,ec TEXT,source_id TEXT,detail TEXT NOT NULL,
        PRIMARY KEY(equation_id,ec,source_id)) WITHOUT ROWID""")
    with rdBase.BlockLogs():
        molecules = _molecules(db)
        index, stats = defaultdict(list), Counter()
        for ec, items in sorted(authorities.items()):
            if ec.startswith("7."):
                continue
            for code, clause, source in items:
                stats["clauses"] += 1
                left = _column(source, molecules)
                if left:
                    index[left[0]].append((ec, code, clause, source))
                    stats["complete"] += 1
        for rid, raw in db.execute("""SELECT id,terms FROM annotation_equation
                WHERE strict_structure AND partition='metabolic' ORDER BY id"""):
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
            right = _column(terms, compounds)
            if not right:
                continue
            for ec, code, clause, source in index.get(right[0], ()):
                if (rid, ec) in previous:
                    continue
                stats["compared"] += 1
                verdict, proof = _compare(source, terms, molecules, compounds)
                if verdict == "allow":
                    db.execute("INSERT INTO reconcile_activity VALUES(?,?,?,?)", (
                        rid, ec, "Rhea:" + code, dump(dict(clause=clause, proof=proof))))
                    stats["proofs"] += 1
        split = split_audit(db, frozen, authorities, molecules, compounds)
    db.execute("""INSERT INTO annotation_ec SELECT equation_id,ec,
        CASE WHEN json_extract(detail,'$.decision')='class_match'
        THEN 'r9_split_family' ELSE 'r9_activity' END,source_id,ec,'current'
        FROM reconcile_activity""")
    return dict(stats, split=split)

def apply_scope(db):
    """Keep raw evidence inspectable; suppress only a conflicting pair, not its equation."""
    if db.execute("""SELECT 1 FROM reconcile_ec e JOIN reconcile_activity a USING(equation_id,ec)
        WHERE e.decision='contradicted' LIMIT 1""").fetchone():
        raise ValueError("New evidence overlaps an explicit publisher exclusion")
    view, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_lookup'").fetchone()
    if view.count(" AS scope_conflict") != 1 or view.count("'r8_structure'") != 1:
        raise ValueError("Unexpected baseline EC view")
    view = view.replace("'r8_structure'", "'r8_structure','r9_split_family'")
    db.execute("DROP VIEW annotation_lookup")
    db.execute(view.replace("CREATE VIEW annotation_lookup", "CREATE VIEW annotation_history"))
    db.execute("""CREATE VIEW annotation_lookup AS
        SELECT h.ec,h.equation_id,h.name,h.partition,h.kind,h.strict_structure,h.ez_ready,h.flux_id,h.terms,
        CASE WHEN c.decision='contradicted' AND v.ec IS NULL THEN h.evidence||',r9_contradicted'
             ELSE h.evidence END AS evidence,h.inherited_only,h.unverified_only,
        (h.scope_conflict OR (coalesce(c.decision,'')='contradicted' AND v.ec IS NULL)) AS scope_conflict
        FROM annotation_history h LEFT JOIN reconcile_ec c USING(equation_id,ec)
        LEFT JOIN (SELECT DISTINCT equation_id,ec FROM reconcile_activity) v USING(equation_id,ec)""")
