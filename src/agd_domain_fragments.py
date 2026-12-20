"""Register an independently witnessed column for a disconnected depiction.

The registration is an evidence link only.  It implies neither dissociation
nor a transport mechanism, and does not transfer EC, GPR, bounds or direction.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json

from rdkit import Chem, rdBase

from .agd_expand_stereo import checked
from .agd_ez_index import _compound, _composition
from .agd_formula_join import balance, signature
from .agd_formula_residual import _form
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump
from .agd_variant_fragments import _alignment, _formula, _inspect


_SCHEMA = """CREATE TABLE domain_fragment(
    parent TEXT PRIMARY KEY REFERENCES annotation_equation,
    child TEXT REFERENCES annotation_equation, decision TEXT NOT NULL,
    substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)),
    CHECK((child IS NOT NULL)=(decision='registered')),
    CHECK(child IS NULL OR child<>parent)) WITHOUT ROWID"""


def _inventory(db, compounds, strict):
    """Reparse the original member, not merged aliases or a guessed counterion."""
    sites = {}
    for mid, notes, previous in db.execute("""
            SELECT mid,annotations,detail FROM variant_fragment_molecule
            JOIN metabolite ON mid=id WHERE json_extract(detail,'$.original_issue')='disconnected'
            ORDER BY mid"""):
        _, f, z = compounds[mid]
        _, rep, raw, _, status, _, _ = _compound(mid, f, z, notes)
        old = json.loads(previous)
        if (status != "disconnected" or old["source_graph"] != raw
                or rep != old["representative"]):
            raise ValueError("Changed fragment representative: " + mid)
        issue, data = _inspect(status, raw, f, z, strict)
        for field in ("registered_formula", "registered_charge", "graph_minus_registered",
                      "problem_atoms", "graph_formula", "graph_charge"):
            if data[field] != old[field]:
                raise ValueError("Changed fragmentation: " + mid)
        refs = json.loads(notes)["source_members"][rep]["cross_references"]
        data.update(representative=rep, references=refs, original_name=old["original_name"])
        data["issue"] = {"component_missing_from_r7": "requires_alternative_form",
                         "all_components_verified": "complete"}.get(issue, issue)
        for c in data["components"]:
            if c["strict"]:
                c["status"] = "registered" if c["matched_ids"] else "strict_unregistered"
        sites[mid] = data
    return sites


def _skeleton(f, z):
    atoms = _composition(f)
    atoms["H"] -= z
    return tuple((k, v) for k, v in sorted(atoms.items()) if v)


def _alternatives(sites, strict, compounds):
    """Element counts shortlist only; reversible per-atom graph edits are required."""
    buckets = defaultdict(set)
    for graph, mids in strict.items():
        buckets[_skeleton(*compounds[mids[0]][1:])].add(graph)
    options = {}
    for site in sites.values():
        for c in site["components"]:
            graph = c["smiles"]
            if not c["strict"] or graph in options:
                continue
            choices = {}
            f, z = c["formula"], c["charge"]
            for g in sorted(buckets[_skeleton(f, z)]):
                ids = [m for m in strict[g] if checked(*compounds[m]) == g]
                if not ids:
                    continue
                proof, delta = None, 0
                if g != graph:
                    status, proof = _form(graph, g, f, z)
                    if status != "verified_form":
                        continue
                    delta = sum(step[-1] for step in proof["forward"])
                    if delta != compounds[ids[0]][2] - z:
                        raise ValueError("Inconsistent atomic proton change: " + graph)
                choices[g] = dict(ids=ids, edit=proof, delta_h=delta)
            options[graph] = choices
    return options


def _projection(terms, sites, compounds, changes):
    """One record per input occurrence; cancel only after assigning its role."""
    ledger, net, protons = [], Counter(), Counter()
    for slot, (m, k, q) in enumerate(terms):
        pieces = ([c["smiles"] for c in sites[m]["components"]]
                  if m in sites else [compounds[m][0]])
        for index, g in enumerate(pieces):
            target, delta = (changes[g] if m in sites else (g, 0))
            compensation = -Fraction(q) * delta
            ledger.append(dict(slot=slot, mid=m, role=k, q=q, fragment=index, source=g,
                               graph=target, proton_coefficient=str(compensation)))
            net[target, k] += Fraction(q)
            net["[H+]", k] += compensation
            protons[k] += compensation
    column = {item: v for item, v in sorted(net.items()) if v}
    residual = balance([(_formula(mol), Chem.GetFormalCharge(mol), q)
                        for (g, k), q in column.items() for mol in [Chem.MolFromSmiles(g)]])
    proof = dict(contributions=ledger, projection=[[g, k, str(q)] for (g, k), q in column.items()],
                 compensations={k: str(v) for k, v in protons.items() if v}, residual=residual)
    return column, proof


def _sources(db, parent, child, column, read):
    """A previous parent accession may never be its own independent witness."""
    origins = set(db.execute("SELECT source,accession FROM annotation_origin WHERE prior_id=?",
                             (parent,)))
    accepted, rejected = [], []
    for src, sid, raw in db.execute("""SELECT source,accession,packet FROM annotation_source
            WHERE equation_id=? ORDER BY source,accession""", (child,)):
        packet = json.loads(raw)
        if (packet["source"], packet["id"]) != (src, sid):
            raise ValueError("Source identity conflict: " + sid)
        reason = ("parent_record" if (src, sid) in origins
                  else _original(packet, column, read))
        if reason == "exact_column":
            accepted.append(dict(source=src, accession=sid, terms=packet["terms"],
                                 equation=packet.get("equation")))
        else:
            rejected.append(dict(source=src, accession=sid, reason=reason))
    return dict(originals=accepted, rejected=rejected)


def _check(db, parent, partition, terms, column, proof, compounds, lookup, read):
    if proof["residual"]:
        return "projection_imbalance"
    if not column:
        return "collapsed_column"
    key = signature([(g, k, q) for (g, k), q in column.items()])
    if not key or {k for g, k in column} != {k for m, k, q in terms}:
        return "lost_side_or_compartment"
    encoded = _encode_key(key)
    proof["chemical_key"] = encoded
    if encoded not in lookup:
        return "no_strict_equation"
    child, category, raw = lookup[encoded]
    native = json.loads(raw)
    target = {(compounds[m][0], k): Fraction(q) for m, k, q in native}
    matches = _alignment(column, target)
    proof.update(target=child, target_terms=native, alignments=matches)
    if (parent == child or partition != category or len(target) != len(native) or not matches
            or any(checked(*compounds[m]) != compounds[m][0] for m, k, q in native)
            or balance([(*compounds[m][1:], Fraction(q)) for m, k, q in native])):
        return "target_conflict"
    proof.update(_sources(db, parent, child, key, read))
    if not proof["originals"]:
        return "no_independent_original"
    if partition == "transport" and proof["compensations"]:
        # A change in proton coupling across a membrane needs separate evidence.
        return "membrane_proton_shift"
    return "supported_column"


def _resolve(trials):
    """Do not manufacture acid/base chemistry out of a zero net projection."""
    if any(t["decision"] == "collapsed_column" for t in trials):
        return "collapsed_column", None
    passing = [t for t in trials if t["decision"] == "supported_column"]
    if len(passing) > 1:
        return "ambiguous_projection", None
    if passing:
        return "registered", passing[0]
    for reason in ("membrane_proton_shift", "no_independent_original", "target_conflict",
                   "projection_imbalance", "lost_side_or_compartment", "no_strict_equation"):
        if any(t["decision"] == reason for t in trials):
            return reason, None
    raise ValueError("Missing fragment decision")


def _parent(db, parent, part, terms, sites, options, compounds, weak, lookup, read):
    active = {m: sites[m] for m in sorted({m for m, _, _ in terms} & sites.keys())}
    fixed = sorted({m for m, _, _ in terms if m not in active})
    blockers = {m: weak.get(m, "invalid_fixed_graph") for m in fixed
                if m in weak or not compounds[m][0] or checked(*compounds[m]) != compounds[m][0]}
    residual = balance([(*compounds[m][1:], Fraction(q)) for m, _, q in terms])
    origins = [dict(source=s, accession=a, equation=json.loads(raw).get("equation"))
               for s, a, raw in db.execute("""SELECT source,accession,packet FROM annotation_origin
                   JOIN annotation_source USING(source,accession)
                   WHERE prior_id=? ORDER BY source,accession""", (parent,))]
    detail = dict(original_terms=terms, partition=part, sites=active, fixed_blockers=blockers,
                  parent_sources=origins, source_residual=residual, trials=[], annotation_transfer=False)
    if residual:
        return "source_imbalance", None, {}, detail
    if any(s["graph_minus_registered"] for s in active.values()):
        return "representative_composition_conflict", None, {}, detail
    pieces = [c for s in active.values() for c in s["components"]]
    unsupported = sorted({c["status"] for c in pieces if not c["strict"]})
    missing = sorted({c["smiles"] for c in pieces if c["strict"] and not options[c["smiles"]]})
    detail.update(unsupported=unsupported, missing_registered_forms=missing)
    if unsupported:
        return "fragment_" + "_and_".join(unsupported), None, {}, detail
    if missing:
        return "missing_registered_form", None, {}, detail
    if blockers:
        return "other_unverified_participant", None, {}, detail

    keys = sorted({c["smiles"] for c in pieces})
    for values in product(*(options[g] for g in keys)):
        forms = dict(zip(keys, values, strict=True))
        changes = {g: (v, options[g][v]["delta_h"]) for g, v in forms.items()}
        column, proof = _projection(terms, active, compounds, changes)
        proof.update(forms=forms, identities={g: options[g][v] for g, v in forms.items()})
        proof["decision"] = _check(db, parent, part, terms, column, proof, compounds, lookup, read)
        detail["trials"].append(proof)
    decision, selected = _resolve(detail["trials"])
    if selected is None:
        return decision, None, {}, detail
    substitutions = {m: [selected["forms"][c["smiles"]] for c in s["components"]]
                     for m, s in active.items()}
    detail["selected"] = detail["trials"].index(selected)
    return decision, selected["target"], substitutions, detail


def audit(root, db):
    """Revisit every disconnected R15 parent against the signed strict catalogue."""
    db.execute(_SCHEMA)
    weak = dict(db.execute("SELECT mid,reason FROM expansion_molecule"))
    compounds = {}
    strict = defaultdict(list)
    for m, g, f, z in db.execute("SELECT id,smiles,formula,charge FROM witness_compound ORDER BY id"):
        compounds[m] = g, f, z
        if g and m not in weak:
            strict[g].append(m)
    lookup = {}
    for key, child, part, raw in db.execute("""
            SELECT chemical_key,id,partition,terms FROM replay_equation WHERE strict_structure"""):
        if key in lookup:
            raise ValueError("Nonunique strict column: " + key)
        lookup[key] = (child, part, raw)

    read = _source_reader(db, {})
    counts, children, covered = Counter(), set(), set()
    with rdBase.BlockLogs():
        sites = _inventory(db, compounds, strict)
        options = _alternatives(sites, strict, compounds)
        for parent, part, raw, original, stored in db.execute("""
                SELECT e.id,e.partition,e.terms,v.detail,e.chemical_key FROM replay_equation e
                JOIN witness_outcome w ON w.id=e.id
                JOIN variant_fragment_equation v ON v.parent=e.id
                WHERE w.structure='missing_required_evidence' AND NOT e.strict_structure
                ORDER BY e.id"""):
            terms = json.loads(raw)
            active = {m for m, k, q in terms if m in sites}
            if not active:
                continue
            key = signature([("id:" + m, k, Fraction(q)) for m, k, q in terms])
            if not key or _encode_key(key) != stored or terms != json.loads(original)["original_terms"]:
                raise ValueError("Changed parent column: " + parent)
            covered.update(active)
            decision, child, changes, proof = _parent(
                db, parent, part, terms, sites, options, compounds, weak, lookup, read)
            counts[decision] += 1
            if child:
                children.add(child)
            db.execute("INSERT INTO domain_fragment VALUES(?,?,?,?,?)",
                       (parent, child, decision, dump(changes), dump(proof)))
    if covered != sites.keys() or len(covered) != 216 or sum(counts.values()) != 314:
        raise ValueError("Incomplete disconnected R15 cohort")
    return dict(molecules=len(covered), parents=sum(counts.values()), decisions=dict(counts),
                registered=counts["registered"], unique_children=len(children))
