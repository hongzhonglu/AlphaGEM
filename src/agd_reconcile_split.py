"""Audit legacy split EC numbers against every current successor.

A unique cut on each molecule separately is too restrictive for polyols.
The signed reaction must instead admit exactly one common, anchored fragment.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
import re

from rdkit import Chem

from .agd_ec_substitution import _pattern
from .agd_formula_scope import scope_conflict
from .agd_union_prepare import dump
from .agd_variant_cofactors import _compare


@lru_cache(8192)
def _cuts(graph, pattern, name):
    mol = Chem.MolFromSmiles(graph)
    fragments = set()
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        cut = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
        pieces = Chem.MolToSmiles(cut, isomericSmiles=True).split(".")
        if len(pieces) != 2 or pieces.count(pattern) != 1:
            continue
        pieces.remove(pattern)
        if not scope_conflict(name, pattern, graph, (pieces[0],)):
            fragments.add(pieces[0])
    return frozenset(fragments)


def _family(source, target, molecules, compounds, patterns):
    if any(k for _, k, _ in source + target):
        return "requires_topology", {}
    fixed = {m: q for m, k, q in source if m in molecules}
    wild = {m: q for m, k, q in source if m not in molecules}
    missing = [m for m in wild if m not in patterns]
    if missing:
        return "unresolved_publisher_slot", dict(unsupported=missing)
    if not fixed or len(wild) != 2 or set(wild.values()) != {-1, 1}:
        return "no_supported_two_sided_pattern", {}
    # Restrict positive scope to structurally defined functional groups
    # already covered by the audited R7 class contract. Carrier identities
    # come from the full publisher equation, never from the old EC number.
    if {(patterns[m][0], patterns[m][1]) for m in wild} != {
            ("*OO", "a hydroperoxide"), ("*O", "an alcohol")}:
        return "unsupported_class_scope", {}
    entries = {compounds[m][0]: (m, q) for m, k, q in target}
    absent = [m for m in fixed if molecules[m][0] not in entries]
    if absent:
        return "fixed_participant_not_matched", dict(missing=absent)
    if len(source) != len(target) or len(entries) != len(source):
        return "slot_count_mismatch", {}
    ratios, proof = set(), {}
    for m, q in fixed.items():
        mid, amount = entries.pop(molecules[m][0])
        ratios.add(amount / q)
        proof[m] = mid
    if len(ratios) != 1 or {q for mid, q in entries.values()} != {-1, 1}:
        return "inconsistent_sign_or_scale", {}
    scale, = ratios
    if abs(scale) != 1:
        return "unverified_scale", {}
    cuts = []
    for m, q in wild.items():
        graph, mid = next((g, mid) for g, (mid, coeff) in entries.items() if q * scale == coeff)
        proof[m] = mid
        cuts.append(_cuts(graph, *patterns[m]))
    shared = cuts[0] & cuts[1]
    if len(shared) != 1:
        return "no_unique_joint_cut", dict(common=len(shared))
    return "class_match", dict(scale=str(scale), mapping=proof, fragment=next(iter(shared)),
                               cuts=[len(v) for v in cuts])


def records(db):
    return db.execute("""SELECT a.equation_id,e.ec FROM reaction_ec_evidence e
        JOIN annotation_alias a ON e.reaction_id=a.old_id
        UNION SELECT equation_id,j.value FROM annotation_source s,json_each(s.packet,'$.ec') j
            WHERE s.decision IN ('exact','verified_form','new_closed')
        UNION SELECT a.equation_id,e.ec FROM generic_ec e JOIN annotation_alias a ON e.child_id=a.old_id""")


def audit(db, frozen, authorities, molecules, compounds):
    aliases = {ec: re.findall(r"\d+\.\d+\.\d+\.\d+", text) for ec, text in frozen.execute(
        "SELECT ec,definition FROM ec_alias WHERE reason='split'")}
    cohort = {rid for rid, in db.execute(
        "SELECT equation_id FROM r8_ec_decision WHERE reason='unresolved_prior_split'")}
    legacy = {(rid, ec) for rid, ec in records(db) if rid in cohort and ec in aliases}
    if cohort != {rid for rid, ec in legacy}:
        raise ValueError("Unaccounted legacy split")
    db.execute("""CREATE TABLE reconcile_split(equation_id TEXT REFERENCES annotation_equation,
        previous_ec TEXT,successor TEXT,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,previous_ec,successor)) WITHOUT ROWID""")
    needed = {mid for _, old in legacy for ec in aliases[old] for _, _, terms in authorities.get(ec, ())
              for mid, k, q in terms if mid not in molecules}
    patterns = {}
    for mid in sorted(needed):
        row = db.execute("""SELECT packet FROM annotation_molecule WHERE source='Rhea'
            AND accession=? AND issue='missing_or_generic_structure'""", (mid,)).fetchone()
        if row:
            node = json.loads(row[0])
            pattern = _pattern(node.get("smiles"))
            if pattern:
                patterns[mid] = pattern, node["name"]
    counts, added = Counter(), []
    for rid, old in sorted(legacy):
        raw, = db.execute("""SELECT terms FROM annotation_equation
            WHERE id=? AND strict_structure AND partition='metabolic'""", (rid,)).fetchone()
        target = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        for ec in sorted(aliases[old]):
            checks = []
            for code, clause, source in authorities.get(ec, ()):
                if all(m in molecules for m, _, _ in source):
                    result, info = _compare(source, target, molecules, compounds)
                else:
                    result, info = _family(source, target, molecules, compounds, patterns)
                checks.append(dict(source="Rhea:" + code, clause=clause, decision=result, proof=info))
                if result == "class_match":
                    added.append((rid, ec, "Rhea:" + code, dump(dict(previous=old, **checks[-1]))))
            labels = {row["decision"] for row in checks}
            label = ("class_match" if "class_match" in labels else "allow" if "allow" in labels
                     else "no_complete_current_authority" if not labels
                     else next(iter(labels)) if len(labels) == 1 else "no_matching_clause")
            counts[label] += 1
            db.execute("INSERT INTO reconcile_split VALUES(?,?,?,?,?)", (rid, old, ec, label, dump(checks)))
    db.executemany("INSERT INTO reconcile_activity VALUES(?,?,?,?)", added)
    return dict(equations=len(cohort), prior_pairs=len(legacy), checked=sum(counts.values()),
                decisions=dict(counts), family_proofs=len(added))
