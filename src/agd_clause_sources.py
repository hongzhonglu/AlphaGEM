"""Current EC clauses and independent whole-equation checks for acid children."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from . import agd_broad_scope as broad
from . import agd_clause_graph as graph
from . import agd_clause_repeat as repeat
from . import agd_direct_scope as direct
from .agd_union_mnx import _rhea_record


def _candidates(db, entries, definitions, clauses, repeats):
    """Index the whole signed column by heavy composition, including molecular H2."""
    buckets, hits, reasons = defaultdict(set), set(), Counter()
    for rid, row in entries.items():
        key = graph.index(row["terms"])
        if not key:
            raise ValueError("Missing heavy composition: " + rid)
        buckets[key].add(rid)
    molecules = {m: json.loads(raw) for m, raw in db.execute(
        "SELECT accession,packet FROM annotation_molecule WHERE source='Rhea'")}
    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND json_array_length(packet,'$.ec')>0 ORDER BY accession"""):
        record = json.loads(raw)
        labels = [ec for ec in record["ec"] if direct._resolve(definitions, ec) == (ec, "current")
                  and not ec.startswith("7.") and record["equation"] in clauses.get(ec, ())]
        if (not labels or record["status"] != "Approved" or record["transport"]
                or record["issue"] or record["replacements"]):
            reasons["not_current_ordinary_clause"] += 1
            continue
        fixed, variable = [], []
        for m, role, q in record["terms"]:
            node = molecules.get(m)
            if role != "0" or not node:
                break
            if m in repeats:
                variable.append((m, q))
            elif m == "CHEBI:15378":
                if node["smiles"] != "[H+]":
                    raise ValueError("Changed proton identity")
            elif m.startswith("CHEBI:") and graph.heavy(node["formula"]) is not None:
                fixed.append((graph.heavy(node["formula"]), Fraction(q)))
            else:
                break
        else:
            if not variable:
                keys = [min(tuple(sorted((atoms, q * s) for atoms, q in fixed)) for s in (1, -1))]
            elif len(variable) == 2 and not sum(Fraction(q) for _, q in variable):
                keys = [key for key in buckets if graph.could_contain(key, fixed, 2)]
            else:
                reasons["uncoupled_repeat"] += 1
                continue
            found = {rid for key in keys for rid in buckets.get(key, ())}
            hits.update((rid, ec, code) for rid in found for ec in labels)
            reasons["compared" if found else "no_matching_column"] += 1
            continue
        reasons["other_class_or_missing_composition"] += 1
    return sorted(hits), dict(reasons)


def _terms(db, record, owl, repeats):
    result = []
    for term in record["participants"]:
        mid = term["accession"]
        row = dict(mid=mid, q=term["signed_coefficient"], formula=term["formula"])
        if mid in repeats:
            row.update(charge=term["charge"], graph=None)
        elif mid.startswith("CHEBI:"):
            node = direct._material(db, "Rhea", mid)
            z, key = node["charge"], node["inchikey"]
            g = direct._graph(node["smiles"], node["formula"], z)
            if (not g or not key or str(z) != term["charge"] or node["formula"] != term["formula"]
                    or key != term["inchikey"] or not direct._same_owl(owl.get(mid, {}), g, term["formula"], z, key)):
                return [], mid
            row.update(charge=z, graph=g, inchikey=key)
        else:
            return [], mid
        result.append(row)
    return result, None


def _match(source, target, repeats):
    def compare(a, b):
        if a["mid"] in repeats:
            model = repeat.match(repeats, a, b)
            return dict(mode="repeat", instance=model) if model else None
        return graph._slot(a, b)

    proof = graph.align(source, target, compare)
    if not proof:
        return "different_complete_column", None
    copies = [p["evidence"]["instance"] for p in proof["slots"] if p["evidence"]["mode"] == "repeat"]
    if copies:
        if (len(copies) != 2 or not repeat.paired(*copies)
                or sum(Fraction(t["q"]) for t in source if t["mid"] in repeats)):
            return "inconsistent_repeat_count", None
        proof["joint_repeat"] = copies[0]["n"]
    return "registered", proof


def compare_all(root, db, entries, parents, context, blocks):
    definitions, clauses, notes, links, versions = context
    repeats = repeat.load(root)
    hits, summary = _candidates(db, entries, definitions, clauses, repeats)
    records, _ = direct._originals(root, db, {code for _, _, code in hits})
    wanted = {p["accession"] for r in records.values() for p in r["participants"]}
    owl, _ = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), wanted)
    results = {}
    for rid, ec, code in hits:
        rec, target = records[code], entries[rid]
        pkt = json.loads(db.execute("""SELECT packet FROM annotation_source
            WHERE source='Rhea' AND accession=?""", (code,)).fetchone()[0])
        if pkt != _rhea_record(rec, pkt["raw_refs"]):
            raise ValueError("Modified Rhea master: " + code)
        detail = dict(parents=sorted(parents[rid]), source="Rhea", accession=code, equation=rec["equation"],
                      chemical_key=target["chemical_key"], ready=False, represented_by=[], parent_ec_transfer=False,
                      comments=notes.get(ec, ""), assay_direction=None, flux_transfer=False)
        state = direct._eligibility("Rhea", code, pkt, ec, definitions, links, versions)
        if not state and blocks.get((rid, ec)):
            state = "prior_counterevidence"
            detail["adverse"] = blocks[rid, ec]
        if not state and direct._negative_scope(detail["comments"]):
            state = "negative_scope_note"
        if not state and any(broad._MARKED.search(t["name"] or "") for t in rec["participants"]):
            state = "marked_source"
        if not state:
            source, issue = _terms(db, rec, owl, repeats)
            detail.update(source_terms=source, conflicting_node=issue)
            if issue:
                state = "unverified_publisher_identity"
            else:
                state, proof = _match(source, target["terms"], repeats)
                if proof:
                    detail.update(proof=proof, basis="paired_repeat" if "joint_repeat" in proof
                                  else "direct_main_clause")
        results[rid, ec, code] = state, detail
    return results, summary
