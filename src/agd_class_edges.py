"""Read-only evidence for direct Rhea edges with concrete ChEBI children.

The unit is (registered equation, child master, parent master, EC). A verified
result describes a chemical class only. This module does not assign labels.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import html
import json
from pathlib import Path
import re

from rdkit import rdBase

from . import agd_broad_scope as broad
from . import agd_clause_graph as graph
from . import agd_direct_scope as direct
from . import agd_parent_evidence as parent
from .agd_clause_sources import _terms
from .agd_formula_join import balance, signature
from .agd_series_register import _existing
from .agd_union_catalogue import _encode_key


_PINS = {**parent._PINS, direct._CHEBI: direct._CHEBI_SHA}


def _sources(root, db, counts):
    """_edges pins the RDF and checks master, LR, RL and bidirectional aliases."""
    for outer, inner, sign in parent._edges(root):
        counts["edges"] += 1
        if any(r["rhea_status"] != "Approved" or r["source_transport"] or r["known_source_locations"]
               or r["source_parse_issues"] or not r["source_balance"] for r in (outer, inner)):
            continue
        counts["approved_single_site"] += 1
        if not inner["complete_structure"] or not all(
                t["accession"].startswith("CHEBI:") for t in inner["participants"]):
            continue
        counts["concrete_children"] += 1
        # Only a prefilter. Both full wildcard graphs must also match the pinned OWL.
        if not {"C6O2R4", "C6H2O2R4"} <= {t.get("formula") for t in outer["participants"]}:
            continue
        master, child = (parent._packet(db, row["master_id"], row) for row in (outer, inner))
        for row, rec in ((outer, master), (inner, child)):
            aliases = rec["direction_aliases"]
            if (rec != direct._rhea_record(row, rec["raw_refs"]) or rec["replacements"]
                    or len(set(aliases)) != 4 or aliases[0] != rec["id"]):
                raise ValueError("Inconsistent direct Rhea source: " + rec["id"])
        shape = parent._shape(db, master)
        if not shape or not shape["fixed"]:
            continue
        counts["supported_shape"] += 1
        yield outer, inner, master, child, sign, shape


def _notes(text):
    """A statement that the reaction does not pump ions is not a substrate veto."""
    reviewed = []
    for block in map(str.strip, text.split("-!-")):
        if not direct._negative_scope(block):
            continue
        # "proteons of sodium ions" is the spelling in the pinned ENZYME record.
        if not re.fullmatch(r"Unlike EC [\d.]+, this enzyme does not pump "
                            r"(?:protons or|proteons of) sodium ions across the membrane\.", block):
            return None
        reviewed.append(dict(block=block, reason="no_ion_pumping_single_site"))
    return reviewed


def _compare(terms, shape, sign):
    """Match by ChEBI ID first. Only the two remaining nonproton slots vary."""
    if sign not in (-1, 1) or len({t["mid"] for t in terms}) != len(terms):
        return "ambiguous_signed_column", {}
    fixed, pair, h = {}, {}, Fraction()
    for t in terms:
        mid, q = t["mid"], sign * Fraction(t["q"])
        if t.get("role", 0) or not q or not mid.startswith("CHEBI:"):
            return "nonconcrete_or_multisite", {}
        if mid in shape["fixed"]:
            fixed[mid] = str(q)
        elif t["graph"] == "[H+]":
            if (t["charge"], t["formula"]) != (1, "H"):
                return "incorrect_proton", {}
            h += q
        elif q in pair:
            return "nonunique_variable_slot", {}
        else:
            pair[q] = t
    required = {v["graph"]: Fraction(v["q"]) for v in shape["generic"].values()}
    if (fixed != shape["fixed"] or len(pair) != 2 or sum(pair) or set(pair) != set(required.values())
            or set(required) != {parent._OX, parent._RED}):
        return "different_signed_slots", {}
    q = required[parent._OX]
    proof = parent._redox(pair[q], pair[-q])
    if not proof:
        return "different_redox_graph", {}
    shift = q * (proof["oxidized"]["delta"] - proof["reduced"]["delta"])
    expected = Fraction(shape["protons"])
    proof.update(fixed=fixed, child_h=str(h), parent_h=str(expected), signed_hq_change=str(shift),
                 forward_h=str(h - shift), reverse_h=str(expected + shift))
    if h - shift != expected or expected + shift != h:
        return "proton_coupling_conflict", proof
    return "verified", proof


def _identity(terms, target, owl, db):
    """Verify full stereochemical drawings, InChI and InChIKey before naming."""
    rows = target["terms"]
    if (target["partition"] != "metabolic" or any(t["role"] for t in rows)
            or len({t["graph"] for t in rows}) != len(rows) or len(rows) != len(terms)):
        raise ValueError("Not a unique single-site column")
    registered = {v["graph"]: v for v in rows}
    sign, identities = set(), []
    for t in terms:
        cid, g, f, z, key = (t[k] for k in ("mid", "graph", "formula", "charge", "inchikey"))
        entry = owl[cid]
        source = direct._material(db, "Rhea", cid)
        item = registered.get(g)
        # _terms validated the full Rhea and ChEBI InChI against this graph.
        if (not item or not key or not g or not Fraction(t["q"])
                or (item["formula"], item["charge"]) != (f, z)
                or direct._strict(g, f, z, key) != g
                or direct._strict(entry["smiles_string"], f, z, key) != g
                or direct._strict(source["smiles"], f, z, key) != g
                or direct._key(item["graph"]) != key or entry["inchi_key_string"] != key
                or entry["label"] not in entry["names"] or source["name"] not in entry["names"]):
            raise ValueError("Incomplete Rhea/ChEBI/registered identity: " + cid)
        sign.add(Fraction(item["q"]) / Fraction(t["q"]))
        identities.append(dict(mid=item["mid"], chebi=cid, original_name=item["name"],
                               rhea_name=source["name"], chebi_name=entry["label"],
                               same_identity=True, graph=g, formula=f, charge=z, inchikey=key,
                               chebi_smiles=entry["smiles_string"], rhea_smiles=source["smiles"],
                               chebi_inchi=entry["inchi_string"], chebi_name_verified=True,
                               source_q=t["q"], registered_q=item["q"]))
    sig = signature([(t["graph"], 0, Fraction(t["q"])) for t in terms])
    if (sign not in ({1}, {-1}) or len({t["mid"] for t in identities}) != len(rows) or not sig
            or _encode_key(sig) != target["chemical_key"]
            or balance([(t["formula"], t["charge"], Fraction(t["q"])) for t in terms])):
        raise ValueError("Different signed whole equation")
    return int(sign.pop()), identities


def _peers(db, targets):
    """Find already registered ionic alternatives without normalizing a site away."""
    nodes = {m: (g, f, z, n) for m, n, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
    changes = {(r, m): g for r, m, g in db.execute("SELECT * FROM broad_active_repair")}
    buckets, peers = defaultdict(list), defaultdict(set)
    for rid, target in targets.items():
        buckets[graph.index(target["terms"])].append(rid)
    for rid, raw in db.execute("""SELECT id,terms FROM replay_equation
            WHERE strict_structure AND partition='metabolic' ORDER BY id"""):
        rows = broad._scoped_slots(rid, json.loads(raw), nodes, changes)
        for other in buckets.get(graph.index(rows), ()):
            if other != rid and graph.align(targets[other]["terms"], rows):
                peers[other].add(rid)
    return peers


def _verdict(info):
    if info["chemical_check"] != "verified":
        return info["chemical_check"]
    if info["adverse"]:
        return "prior_counterevidence"
    if info["source_ec"]:
        return "child_ec_conflict" if info["source_ec"] != [info["ec"]] else "explicit_child_ec"
    if info["note_review"] is None:
        return "negative_scope_note"
    if info["prior_link"]:
        return "prior_link"
    if info["represented_by"]:
        return "represented_ion"
    return "verified"


def _ontology(root, wanted):
    path = direct._check(root / direct._CHEBI, direct._CHEBI_SHA)
    owl, _ = direct._ontology(path, wanted)
    # The regular parser intentionally merges primary and synonym names.
    # Retain the published label separately for display-name reconciliation.
    names = re.compile(r'<rdf:Description rdf:about="http://purl.obolibrary.org/obo/CHEBI_(\d+)">')
    code = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("<rdf:Description "):
                hit = names.match(line)
                code = "CHEBI:" + hit[1] if hit else None
            elif line.startswith("</rdf:Description>"):
                code = None
            elif code in wanted and line.startswith("<rdfs:label>"):
                if "label" in owl[code]:
                    raise ValueError("Conflicting ChEBI labels: " + code)
                owl[code]["label"] = html.unescape(line.partition(">")[2].partition("<")[0])
    return owl


def _review(db, edge, target, owl):
    outer, inner, master, child, sign, shape = edge
    for mid in shape["generic"]:
        data = direct._material(db, "Rhea", mid)
        entry = owl[mid]
        if (data["smiles"] != entry["smiles_string"] or str(data["charge"]) != entry["charge"]
                or data["formula"] != entry["generalized_empirical_formula"]):
            raise ValueError("Different Rhea and ChEBI class drawing: " + mid)
    # Confirm the nonvariable parent slots against the same independent records.
    fixed = [t for t in outer["participants"] if t["accession"] not in shape["generic"]]
    _, issue = _terms(db, {"participants": fixed}, owl, {})
    terms, problem = _terms(db, inner, owl, {})
    if issue or problem:
        raise ValueError("Missing pinned Rhea/ChEBI identity: " + (issue or problem))
    orientation, identities = _identity(terms, target, owl, db)
    state, proof = _compare(terms, shape, sign)
    aliases = (0, 1, 2, 3) if sign == 1 else (0, 2, 1, 3)
    links = [[child["direction_aliases"][i], master["direction_aliases"][j]] for i, j in enumerate(aliases)]
    return dict(source=child["id"], parent=master["id"], equation=child["equation"],
                source_ec=sorted(set(child["ec"]) | set(child["classification"])),
                parent_ec=sorted(master["ec"]), parent_equation=master["equation"],
                parent_shape=shape, parent_sign=sign, registered_sign=orientation,
                chemical_key=target["chemical_key"], chemical_check=state, proof=proof,
                relation="rdfs:subClassOf", direction_links=links, identity=identities,
                display_differences=[v for v in identities if v["original_name"] != v["chebi_name"]],
                source_references=child["refs"], raw_refs=child["raw_refs"], source_pmids=child["pmids"],
                shared_pmids=sorted(set(child["pmids"]) & set(master["pmids"])),
                scope="chemical_class_only", direct_child_ec=False, parent_ec_transfer=False,
                specific_activity_inferred=False, target_protein_assigned=False, assay_direction=None,
                flux_transfer=False, rdf_sha256=direct._RDF_SHA, chebi_sha256=direct._CHEBI_SHA)


def collect(root, db):
    """Audit signed, direct, non-polymer child edges without modifying the input."""
    root = Path(root)
    direct._check(root / direct._AUDIT_FILE, direct._AUDIT_SHA)
    text = direct._check(root / direct._ENZYME, _PINS[direct._ENZYME]).read_text()
    definitions, clauses, notes = direct._definitions(text), direct._clauses(text), dict(direct._notes(text))
    counts, decisions, targets, records = Counter(), {}, {}, {}
    labels, eligible, ancestors, blocks = _existing(db)
    with rdBase.BlockLogs():
        edges = list(_sources(root, db, counts))
        wanted = {t["accession"] for edge in edges for row in edge[:2] for t in row["participants"]}
        owl = _ontology(root, wanted)
        for edge in edges:
            master, child = edge[2:4]
            code, ancestor = child["id"], master["id"]
            rid, status = db.execute("""SELECT equation_id,decision FROM annotation_source
                WHERE source='Rhea' AND accession=?""", (code,)).fetchone()
            if status != "exact" or not rid:
                counts["not_exact"] += 1
                continue
            target = direct._cols(db, rid)
            if issue := broad._verify(target):
                raise ValueError("Inconsistent registered child " + rid + ": " + issue)
            targets[rid] = target
            key = rid, code, ancestor
            if key in records:
                raise ValueError("Duplicate edge " + code)
            records[key] = _review(db, edge, target, owl), master
        peers = _peers(db, targets)
    for (rid, code, ancestor), (info, master) in sorted(records.items()):
        current = sorted(ec for ec in master["ec"] if master["equation"] in clauses.get(ec, ())
                         and not direct._eligibility("Rhea", ancestor, master, ec, definitions, {}, {}))
        if not current:
            counts["no_main_clause"] += 1
        for ec in current:
            check = ancestors[rid] | peers[rid] | {rid}
            adverse = {r: sorted(blocks[r, ec]) for r in sorted(check) if blocks.get((r, ec))}
            note = notes.get(ec, "")
            detail = dict(info, ec=ec, current_clauses=current, prior_link=(rid, ec) in labels,
                          parent_notes=note, note_review=_notes(note), adverse=adverse,
                          related_by=sorted(peers[rid]), represented_by=sorted(peers[rid] & eligible[ec]))
            decisions[rid, code, ancestor, ec] = _verdict(detail), detail
    stats = dict(counts, sources=len({c for _, c, _ in records}), parents=len({a for _, _, a in records}),
                 trials=len(decisions), decisions=dict(Counter(d for d, _ in decisions.values())),
                 sha256=_PINS)
    return decisions, stats
