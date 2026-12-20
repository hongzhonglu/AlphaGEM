"""Resolve class searches by complete signed chemistry independently of GO."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from . import agd_carrier_paths, agd_class_lipids, agd_conjugate_members
from . import agd_local_classes, agd_ontology_context, agd_triacyl_members


def _fixed_gaps(info, sign):
    """Compare exact fixed terms in either orientation, counting protons separately."""
    present = Counter((t["mid"], str(Fraction(t["q"]) * sign)) for t in info["source_slots"])
    missing = Counter((t["mid"], str(Fraction(t["q"]))) for t in info["parent_slots"]
                      if t["inchikey"] and t["smiles"] != "[H+]") - present
    return sorted([list(k) for k in missing.elements()])


def _graphs(db, info, sign):
    outer, inner = info["parent_record"], info["source_record"]
    if local := agd_local_classes.check(db, outer, inner, sign):
        yield dict(local, method="replayed_" + local["family"])
    if proof := agd_conjugate_members.check(db, outer, inner, sign):
        yield dict(proof, method="replayed_oxygen_conjugate")
    if proof := agd_triacyl_members.check(db, outer, inner, sign):
        yield proof
    if proof := agd_class_lipids.verify(inner, dict(info, sign=sign)):
        # Signed replay of the actual substrate is valid only for the exact
        # water/proton stoichiometry of this published class.
        water = [Fraction(t["q"]) for t in info["parent_slots"] if t["formula"] == "H2O"]
        h = [Fraction(t["q"]) for t in info["parent_slots"] if t["smiles"] == "[H+]"]
        if water == [-1] and h == [1] and len(info["parent_slots"]) == 5:
            yield dict(proof, direction_sign=sign)


def _evaluate(db, state, info):
    if state not in {"needs_chemistry", "unresolved_negative_clause"}:
        return state
    if info["prior_vetoes"] or info["go_authorizes_ec"] or not info["go_terms"]:
        raise ValueError("No valid comparison context")
    gaps = {str(s): _fixed_gaps(info, s) for s in (1, -1)}
    info["fixed_gaps"] = gaps
    if all(gaps.values()):
        return "different_fixed_participants"
    proposals = [(s, proof) for s in (1, -1) if not gaps[str(s)] for proof in _graphs(db, info, s)]
    if not proposals:
        return "no_complete_class_match"
    if len(proposals) != 1:
        return "nonunique_structural_alignment"
    sign, proof = proposals[0]
    info.update(sign=sign, proof=proof, directional_claim=False)
    if sign != proof["direction_sign"]:
        raise ValueError("Inconsistent alignment")
    if any(stage["sign"] != sign for old in info["prior_reviews"]
           if old["parent"] == info["parent"] for stage in old["stages"]):
        return "inconsistent_prior_orientation"
    if proof.get("family") == "amide" and not proof["subtype_aligned"]:
        return "unconfirmed_amino_acid_subtype"
    if info["note_review"] is None:
        if not proof.get("note_review"):
            return "unresolved_negative_clause"
        cleared = {t["block"] for t in proof["note_review"]}
        if not set(info["negative_blocks"]) <= cleared:
            return "unresolved_negative_clause"
        info["note_review"] = proof["note_review"]
    return "verified"


def _review_carriers(db):
    for rid, code, master, ec, raw in db.execute("""SELECT equation_id,accession,parent,ec,detail
            FROM supplement_review WHERE release='r34' AND decision='carrier_class_unverified'"""):
        info = json.loads(raw)
        proof = agd_carrier_paths.explain(db, info)
        state = proof["state"] if proof else "carrier_class_unverified"
        info.update(previous_review=info["release"], prior_decision=info["chemical_check"],
                    chemical_check=state, proof=proof, note_review=proof["note_review"] if proof else None)
        yield (rid, code, master, ec), (state, info)


def resolve(db, rows, stats):
    initial = stats.pop("decisions")
    decisions, pairs = {}, defaultdict(list)
    for key, (state, info) in rows.items():
        info["context_decision"] = state
        verdict = _evaluate(db, state, info)
        info["chemical_check"] = verdict
        decisions[key] = verdict, info
    carriers = dict(_review_carriers(db))
    if carriers.keys() & decisions.keys():
        raise ValueError("Independent reviews overlap")
    decisions.update(carriers)
    for k, (state, info) in decisions.items():
        if state == "verified":
            pairs[k[0], k[3]].append(k)
    for keys in pairs.values():
        if len(keys) > 1:
            for k in keys:
                decisions[k] = "nonunique_parent", dict(decisions[k][1], competing_keys=keys)
    return decisions, dict(stats, context_decisions=initial, carriers=len(carriers),
                           total_reviews=len(decisions), decisions=dict(Counter(v[0] for v in decisions.values())))


def collect(root, db):
    return resolve(db, *agd_ontology_context.collect(root, db))
