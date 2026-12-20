"""R8: EC inheritance requires a current, complete catalytic activity.

ENZYME text selects an exact activity, including every cofactor. An approved
structured equation supplies identities, not a name-based molecule lookup.
Only the full signed structure comparison can authorize a retrieval label.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
import re

from rdkit import Chem, rdBase

from .agd_ec_coverage import _PINS, _definitions, _resolve
from .agd_expand_ec import _ENZYME
from .agd_ez_catalogue import _CURRENCY, _read
from .agd_formula_join import balance
from .agd_formula_residual import _replay
from .agd_union_catalogue import _typed_terms
from .agd_union_prepare import dump
from .agd_variant_ec import _column, _prove


# Classify reasons for refusals. No molecule, including water, is exempted
# from the whole-equation comparison. Only protonation may change H+ counts.
_COFACTORS = {"CHEBI:" + k for k in _CURRENCY | {"16240", "60377"}} - {"CHEBI:15378"}


def _clauses(text):
    definitions = _definitions(text)
    result = {}
    for block in text.split("\n//\n"):
        header = re.search(r"^ID   (.+)$", block, re.MULTILINE)
        if not header or _resolve(definitions, header[1]) != (header[1], "current"):
            continue
        # Restore wrapped chemical names without altering stereochemical
        # descriptors, signs, or a space that separates a coefficient.
        lines = re.findall(r"^CA   (.+)$", block, re.MULTILINE)
        ca = "\n".join(lines).replace("-\n", "-").replace("\n", " ")
        result[header[1]] = {v.strip().removesuffix(".") for v in
                            re.split(r"(?:^| )\(\d+\) ", ca) if v.count(" = ") == 1}
    return result


def _molecules(db):
    """Recover only same-accession ChEBI records with the original full key."""
    registry = defaultdict(set)
    for g, records in db.execute("SELECT smiles,evidence FROM variant_witness"):
        for row in json.loads(records):
            proof = row["proof"]
            if (row["source"] == "ChEBI" and proof.get("relation") == "publisher"
                    and proof.get("source_key") and row["smiles"] == g):
                registry[row["accession"]].add((g, proof["source_key"], proof["formula"], proof["charge"]))
    result = {}
    for cid, graph, issue, raw in db.execute("""SELECT accession,graph,issue,packet
            FROM annotation_molecule WHERE source='Rhea'"""):
        item = json.loads(raw)
        if issue == "graph_formula_charge_or_stereo" and len(registry[cid]) == 1:
            (graph, key, formula, charge), = registry[cid]
            if ((key, formula, charge) != (item.get("inchikey"), item["formula"], item["charge"])
                    or Chem.MolToInchiKey(Chem.MolFromSmiles(graph)) != key):
                continue
        elif issue:
            continue
        if graph:
            result[cid] = graph, item["formula"], int(item["charge"])
    return result


def _authorities(db, needed, clauses):
    """Index only exact ENZYME clauses with their own primary EC label."""
    matches = defaultdict(list)
    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND json_array_length(packet,'$.ec')>0 ORDER BY accession"""):
        item = json.loads(raw)
        labels = needed.intersection(item["ec"])
        if not labels or item["status"] != "Approved" or item["transport"] or item["issue"]:
            continue
        issue, terms = _typed_terms(item)
        if issue or any(k for _, k, _ in terms):
            continue
        for ec in labels:
            if item["equation"] in clauses.get(ec, ()):
                matches[ec].append((code, item["equation"], terms))
    return matches


def _project_carriers(source, target, molecules, compounds):
    """Some deprotonated aromatic imides change the standard InChI skeleton hash.

    Require identical bond graphs *and* exact forward and reverse isomeric
    SMILES after editing heteroatom H counts and matching charges only.
    This test cannot exchange redox states, replace substrates, or move bonds.
    """
    forms, edits, projected = {}, {}, []
    hydrogen = Fraction()
    for cid, role, q in source:
        old, _, z = molecules[cid]
        forms[cid] = molecules[cid]
        if cid == "CHEBI:15378":
            hydrogen += q
            continue
        projected.append((cid, role, q))
        if cid not in _COFACTORS:
            continue
        candidates = []
        for mid, _, _ in target:
            new, _, charge = compounds[mid]
            if z == charge:
                continue
            proof = _replay(Chem.MolFromSmiles(old), Chem.MolFromSmiles(new))
            if (proof and sum(x[-1] for x in proof["forward"]) == charge - z
                    and sum(x[-1] for x in proof["reverse"]) == z - charge
                    and all(x[2] in {"N", "O"} and abs(x[-1]) == 1 for x in proof["forward"])):
                candidates.append((mid, proof))
        if len(candidates) == 1:
            mid, proof = candidates[0]
            forms[cid] = compounds[mid]
            hydrogen -= q * (compounds[mid][2] - z)
            edits[cid] = dict(target=mid, **proof)
    if edits:
        if hydrogen:
            projected.append(("CHEBI:15378", 0, hydrogen))
            forms["CHEBI:15378"] = ("[H+]", "H", 1)
        if not balance([(*forms[m][1:], q) for m, k, q in projected]):
            return projected, forms, edits


def _compare(source, target, molecules, compounds):
    """Require all participants, a single signed scale and proton accounting."""
    missing = sorted(m for m, _, _ in source if m not in molecules)
    expected = sorted(m for m, _, _ in source if m in _COFACTORS)
    proof = dict(cofactors=expected, unresolved=missing)
    left = _column(source, molecules)
    right = _column(target, compounds)
    if left and right and not balance([(*molecules[m][1:], q) for m, _, q in source]):
        witness = _prove(left, right, molecules, compounds, set())
        if witness:
            return "allow", dict(proof, comparison=witness)
        if left[0] == right[0]:
            shifted = _project_carriers(source, target, molecules, compounds)
            if shifted:
                terms, forms, edits = shifted
                witness = _prove(_column(terms, forms), right, forms, compounds, set())
                if witness:
                    return "allow", dict(proof, comparison=witness, carrier_edits=edits)
    # Distinguish incompatible carrier compositions from an unresolved
    # substrate. This coarse diagnostic is never positive evidence.
    targets = Counter(right[0][1]) if right else Counter()
    carriers = _column([(m, k, q) for m, k, q in source if m in expected], molecules)
    if carriers and not Counter(carriers[0][1]) <= targets:
        return "cofactor_mismatch", proof
    return ("incomplete_ca_structure" if missing else "ca_equation_mismatch"), proof


def _evaluate(ec, part, rows, target, clauses, authorities, molecules, compounds):
    detail = dict(parent_labels=rows, clauses=sorted(clauses.get(ec, ())), checks=[])
    if part != "metabolic" or ec.startswith("7.") or any(k for _, k, _ in target):
        return "transport_requires_direct_evidence", detail
    if not any(basis in {"own", "source_exact", "source_new_closed", "source_verified_form", "r8_source"}
               and raw == ec and status == "current" for basis, raw, status in rows):
        return "no_current_direct_parent_ec", detail
    if not clauses.get(ec):
        return "no_current_catalytic_activity", detail
    for code, equation, terms in authorities.get(ec, ()):
        decision, info = _compare(terms, target, molecules, compounds)
        detail["checks"].append(dict(rhea=code, equation=equation, decision=decision, **info))
        if decision == "allow":
            return decision, detail
    labels = {check["decision"] for check in detail["checks"]}
    if not labels:
        return "no_exact_structured_ca", detail
    return (next(iter(labels)) if len(labels) == 1 else "no_matching_ca"), detail


def audit(root, db):
    """Record a reproducible decision for every directly transferable triple."""
    triples = defaultdict(list)
    for parent, child, ec, basis, raw, status in db.execute("""
            SELECT DISTINCT t.parent,t.child,e.ec,e.basis,e.raw_ec,e.normalization
            FROM variant_trial t JOIN annotation_ec e ON e.equation_id=t.parent
            WHERE t.transfer=1 AND t.child IS NOT NULL ORDER BY 1,2,3,4,5,6"""):
        triples[parent, child, ec].append((basis, raw, status))
    clauses = _clauses(_read(root, _ENZYME, _PINS["enzyme.dat"]).decode())
    authorities = _authorities(db, {ec for p, c, ec in triples}, clauses)
    compounds = {mid: (g, f, z) for mid, g, f, z in db.execute(
        "SELECT id,smiles,formula,charge FROM annotation_compound")}
    db.execute("""CREATE TABLE variant_transfer_check(
        parent TEXT NOT NULL REFERENCES annotation_equation,
        child TEXT NOT NULL REFERENCES annotation_equation,
        ec TEXT NOT NULL,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(parent,child,ec)) WITHOUT ROWID""")
    counts = Counter()
    with rdBase.BlockLogs():
        molecules = _molecules(db)
        for (parent, child, ec), rows in triples.items():
            part, raw = db.execute("SELECT partition,terms FROM annotation_equation WHERE id=?", (child,)).fetchone()
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
            decision, detail = _evaluate(ec, part, rows, terms, clauses, authorities, molecules, compounds)
            db.execute("INSERT INTO variant_transfer_check VALUES(?,?,?,?,?)",
                       (parent, child, ec, decision, dump(detail)))
            counts[decision] += 1
    return dict(reviewed=len(triples), decisions=dict(counts), enzyme_sha256=_PINS["enzyme.dat"])
