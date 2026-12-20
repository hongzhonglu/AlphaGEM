"""Evaluate independent chemical types, never reverse a conflicting source edge."""
from collections import Counter
import html
import json
from pathlib import Path
import re

from . import agd_opposite_class as opposite
from . import agd_primary_classes as primary
from . import agd_direct_scope as direct
from . import agd_ec_substitution as substitution
from . import agd_parent_evidence as parent


_DIR = "outputs/agd-primary-classes-20261221/limits"
_PIN = "5e7987427885f7546a04993e74acfddaa05ed84fbe4650da8b4c7f69fe04aa76"


def _catalogue(root):
    folder = Path(root) / _DIR
    inventory = json.loads(direct._check(folder / "sources.json", _PIN).read_bytes())
    sources = {}
    for name, meta in inventory.items():
        if name == "source":
            continue
        if meta["status"] != 200:
            raise ValueError("Unavailable class authority: " + name)
        data = direct._check(folder / name, meta["sha256"]).read_bytes()
        if name.startswith("iubmb-"):
            text = " ".join(html.unescape(re.sub("<[^>]*>", "", data.decode("latin1"))).split())
            if not text.startswith("EC " + name[6:-5] + " ") or "Reaction:" not in text:
                raise ValueError("Missing nomenclature: " + name)
            source = dict(reaction=text.split("Reaction:", 1)[1].strip())
        elif name.startswith("GO_"):
            source, = json.loads(data)["results"]
            if (source["id"] != name[:-5].replace("_", ":") or source["isObsolete"]
                    or source["aspect"] != "molecular_function"):
                raise ValueError("Inconsistent ontology term: " + name)
        elif name.startswith("R"):
            fields = {line[:12].strip(): line[12:].strip() for line in data.decode().splitlines()
                      if line and line[0].isupper()}
            if fields["ENTRY"].split()[0] != name[:-4]:
                raise ValueError("Inconsistent reaction source: " + name)
            source = dict(definition=fields.get("DEFINITION"), ec=fields.get("ENZYME", "").split())
        else:
            raise ValueError("Unknown authority: " + name)
        sources[name] = source, meta
    return sources


def _templates(proof):
    # Match published chemical templates, not EC, protein or reaction identifiers.
    if proof["method"] == "opposite_nucleoside_phosphate":
        return ("a nucleotide + a 2'-deoxyribonucleoside = a nucleoside + a 2'-deoxyribonucleoside 5'-phosphate",
                "Nucleoside 5'-phosphate + Deoxynucleoside <=> Nucleoside + Deoxynucleoside 5'-phosphate")
    if proof["method"] == "opposite_c3_steroid":
        side = proof["stereo"]
        if side not in {"3alpha", "3beta"}:
            raise ValueError("Undefined C3 stereochemistry")
        name, cofactor = ("3α", "NAD(P)") if side == "3alpha" else ("3β", "NADP")
        return (f"a {name}-hydroxysteroid + {cofactor}+ = a 3-oxosteroid + {cofactor}H + H+",
                f"{side}-Hydroxysteroid + NADP+ <=> 3-Oxosteroid + NADPH + H+")
    if proof["method"] == "opposite_enoyl_coa":
        return "(1) a (3Z)-alk-3-enoyl-CoA = a (2E)-alk-2-enoyl-CoA", None
    raise ValueError("Unknown transformation family")


def _ontology_refs(packet):
    prefix = "http://purl.obolibrary.org/obo/GO_"
    return {"GO_" + ref[len(prefix):] + ".json" for ref in packet["raw_refs"].get(packet["id"], [])
            if ref.startswith(prefix)}


def _classify(sources, child, master, proof, ec, current):
    main, definition = _templates(proof)
    nomenclature, official = sources["iubmb-" + ec + ".html"]
    if not nomenclature["reaction"].startswith(main + " "):
        return "different_official_class", {}
    common = _ontology_refs(child) & _ontology_refs(master)
    if len(common) != 1:
        return "ambiguous_ontology", {}
    term, receipt = sources[next(iter(common))]
    ids = {v["dbId"] for v in term["definition"]["xrefs"] if v["dbCode"] == "EC"}
    check = dict(iubmb=dict(official, main=main), ontology=dict(receipt, term=term["id"], ec=sorted(ids)),
                 direction_inferred=False)
    if definition is None:
        # The ontology cites the Rhea class, not an independent second EC.
        if set(current) == {ec} and not ids:
            return "verified", dict(check, basis="nomenclature_and_complete_graph")
        return "nonunique_official_type", check
    if ids != {ec}:
        return "unsupported_stereospecific_subtype", check
    matching = [dict(meta, definition=definition, eligible_types=row["ec"])
                for name, (row, meta) in sources.items() if name.startswith("R")
                and row["definition"] == definition and ec in row["ec"]]
    if len(matching) != 1:
        return "missing_independent_bilateral_template", check
    return "verified", dict(check, kegg=matching[0], basis="nomenclature_ontology_and_bilateral_template")


def collect(root, db):
    sources = _catalogue(root)
    trials = {(r, c, a, e): json.loads(raw) for r, c, a, e, raw in db.execute("""
        SELECT equation_id,accession,parent,ec,detail FROM class_review WHERE decision='direction_conflict'
        AND json_extract(detail,'$.release')='r32'""")}
    wanted = {(c, a) for _, c, a, _ in trials}
    edges = {(c["master_id"], p["master_id"]): (p, c, s) for p, c, s in parent._edges(root)
             if (c["master_id"], p["master_id"]) in wanted}
    if set(edges) != wanted:
        raise ValueError("Missing original conflicting edge")
    ids = {t["accession"] for p, c, _ in edges.values() for row in (p, c) for t in row["participants"]}
    parents, _ = substitution._ontology(direct._check(Path(root)/direct._CHEBI, direct._CHEBI_SHA), ids)
    results = {}
    for key, prior in trials.items():
        rid, code, ancestor, ec = key
        outer, inner, sign = edges[code, ancestor]
        child = parent._packet(db, code, inner)
        master = parent._packet(db, ancestor, outer)
        if (prior["chemical_check"] != "direction_conflict" or prior["sign"] != sign
                or prior["equation"] != child["equation"] or prior["parent_equation"] != master["equation"]
                or prior["source_ec"] or prior["proof"]):
            raise ValueError("Inconsistent conflict: " + code)
        proof = opposite.check(db, outer, inner, sign, parents)
        if not proof:
            results[key] = "unconfirmed_chemical_family", prior
            continue
        if (proof["direction_links"] != prior["direction_links"] or proof["direction_authorized"]
                or not proof["direction_conflict"] or proof["comparison_sign"] != -sign):
            raise ValueError("Changed direction: " + code)
        verdict, evidence = _classify(sources, child, master, proof, ec, prior["current_clauses"])
        notes = primary._comment(prior["parent_notes"], inner, dict(proof, method="agd_shared_group")
                                 if proof["method"] == "opposite_enoyl_coa" else proof)
        if verdict == "verified":
            if notes is None:
                verdict = "unresolved_negative_clause"
            elif prior["adverse"] or prior["represented_by"]:
                verdict = "counterevidence_or_existing_ion"
        results[key] = verdict, dict(prior, prior_release=prior["release"], proof=proof, independent=evidence,
                                     note_review=notes, signed_edge_used=False, biochemical_direction=None)
    return results, dict(sources=len(edges), trials=len(results), authority_sha256=_PIN,
                         decisions=dict(Counter(state for state, _ in results.values())))
