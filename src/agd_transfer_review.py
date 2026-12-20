"""Separate re-numbering from chemical evidence, including cached transfer copies."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from . import agd_direct_scope as direct
from . import agd_reconcile_ec as prior


def _only(rows):
    return all(reason == "transferred" or (basis == "frozen" and source.endswith(":enzyme_transfer"))
               for basis, source, _, reason in rows)


def _extent(checks, clauses):
    if not checks:
        return "not_comparable"
    if any(c["comparison"] == "allow" for c in checks):
        return "principal_match"
    if not all(c["comparison"] in ("ca_equation_mismatch", "cofactor_mismatch") for c in checks):
        return "incomplete_or_mixed"
    if any(c["unresolved"] for c in checks) or {c["clause"] for c in checks} != clauses:
        return "incomplete_mismatch"
    return "complete_mismatch"


def _alternatives(db, rid, ec, context):
    find, sources, compounds = context
    raw, strict, part = db.execute("SELECT terms,strict_structure,partition FROM replay_equation WHERE id=?",
                                   (rid,)).fetchone()
    slots = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
    if not strict or part != "metabolic" or any(k for _, k, _ in slots):
        return {"requires_site_review": True}
    hits, tested, stereo = [], 0, []
    for reference in sorted(sources.get(ec, ())):
        witness = find(reference, ec)
        if not witness:
            continue
        terms, mols = witness
        tested += 1
        result, evidence = prior._compare(terms, slots, mols, compounds)
        if result == "allow":
            hits.append(dict(reference=reference, proof=evidence))
        elif prior._stereo_only(terms, slots, mols, compounds):
            stereo.append(reference)
    return dict(tested=tested, exact_current_matches=hits, stereo_only=stereo)


def _context(root, db):
    return (*prior._source_lookup(root, db, prior._molecules(db)),
            {m: (g, f, z) for m, f, z, g in db.execute("SELECT id,formula,charge,smiles FROM acid_active_compound")})


def check_current(root, db, records):
    """Replay original-only assertions too, even if no renumbering was needed."""
    with rdBase.BlockLogs():
        context = _context(root, db)
        return {pair: _alternatives(db, *pair, context) for pair, (state, _) in records.items()
                if state in ("current_unconfirmed", "transfer_only_unconfirmed", "disjoint_equation",
                             "different_acceptor_direct", "different_acceptor_ancestor")}


def collect(root, db):
    text = direct._check(root / direct._ENZYME, direct._PINS_EXTRA[direct._ENZYME]).read_text()
    definitions, clauses, comments = direct._definitions(text), direct._clauses(text), dict(direct._notes(text))
    groups, result = defaultdict(list), {}
    for rid, ec, basis, src, raw, reason in db.execute("""SELECT * FROM annotation_ec
            WHERE (equation_id,ec) IN (SELECT equation_id,ec FROM annotation_ec WHERE normalization='transferred')
            ORDER BY equation_id,ec,basis,source_id,raw_ec"""):
        if direct._resolve(definitions, raw) != (ec, reason):
            raise ValueError("Renumbering disagreement: " + raw)
        groups[rid, ec].append((basis, src, raw, reason))
    previous = {(rid, ec): (decision, json.loads(raw)) for rid, ec, decision, raw in db.execute(
        """SELECT equation_id,ec,decision,detail FROM reconcile_ec
           WHERE (equation_id,ec) IN (SELECT equation_id,ec FROM annotation_ec WHERE normalization='transferred')""")}
    with rdBase.BlockLogs():
        context = _context(root, db)
        counts = Counter()
        for (rid, ec), evidence in groups.items():
            decision, detail = previous[rid, ec]
            checks = detail.get("checks", [])
            extent = _extent(checks, clauses.get(ec, set()))
            only = _only(evidence)
            proof = dict(transfer_only=only, sources=evidence, previous_decision=decision,
                         checks=checks, notes=comments.get(ec, ""), extent=extent)
            if extent == "complete_mismatch":
                proof["independent_review"] = _alternatives(db, rid, ec, context)
            counts["only" if only else "mixed"] += 1
            counts[("only_" if only else "mixed_") + extent] += 1
            result[rid, ec] = proof
    return result, dict(counts)
