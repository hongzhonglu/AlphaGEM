"""Read-only GO coannotation context; a shared term never grants a class or EC.

collect(root, db) mirrors agd_class_paths.collect.  The key's third field
is the master supplying a current clause, NOT an asserted Rhea ancestor.
Only the signed identity between the source and AGD is established here.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path
import re

from rdkit import rdBase

from . import agd_class_paths as paths
from . import agd_union_mnx as rhea


primary, direct = paths.primary, paths.direct
_FOLDER = "outputs/agd-primary-classes-20261221/coannotation/"
_RECEIPT = _FOLDER + "receipt.json"
_PINS = {
    **paths._PINS,
    **{k: v for k, v in rhea._FILES.items() if k.startswith(rhea._RAW)},
    _RECEIPT: "6bc0dac19093138d21f98ec087291871663f1316fa109100aa7a98380660e2dd",
}
_GO = re.compile(r"http://purl\.obolibrary\.org/obo/(GO_\d{7})")
_ENDPOINT = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/"


def _master_terms(code, links):
    """Ignore GO-like strings in names, all directional aliases and all parents."""
    return sorted({m[1].replace("_", ":") for url in links.get(code, ())
                   if (m := _GO.fullmatch(url))})


def _reply(meta, response):
    url = meta["url"]
    ids = url.removeprefix(_ENDPOINT).split(",")
    rows = response["results"]
    if (not url.startswith(_ENDPOINT) or meta["status"] != 200
            or any(not re.fullmatch(r"GO:\d{7}", k) for k in ids)
            or len(set(ids)) != len(ids) or response["numberOfHits"] != len(ids)
            or sorted(r["id"] for r in rows) != sorted(ids)):
        raise ValueError("Incomplete or mismatched QuickGO record set: " + url)
    for row in rows:
        if (row["isObsolete"] is not False or row["aspect"] != "molecular_function"
                or not row.get("definition", {}).get("text") or not row["name"]):
            raise ValueError("Not a current GO molecular function: " + row["id"])
    return rows


def _public(root):
    for name, pin in _PINS.items():
        direct._check(root / name, pin)
    receipt = json.loads((root / _RECEIPT).read_text())
    evidence, pins = {}, dict(_PINS)
    for name, meta in sorted(receipt["raw_go"].items()):
        if not re.fullmatch(r"go_\d{3}\.json", name):
            raise ValueError("Unexpected QuickGO artifact: " + name)
        file = _FOLDER + name
        raw = direct._check(root / file, meta["sha256"])
        pins[file] = meta["sha256"]
        for row in _reply(meta, json.loads(raw.read_text())):
            if row["id"] in evidence:
                raise ValueError("Repeated QuickGO term: " + row["id"])
            evidence[row["id"]] = dict(record=row, file=file, url=meta["url"], sha256=meta["sha256"],
                                       definition_is_direction=False, ec_authority=False)
    return evidence, pins


def _groups(db, graph, links, public, definitions, clauses, provisional):
    missing = {k: part for k, part in db.execute(
        "SELECT id,partition FROM acid_outcome WHERE strict_structure AND ec=''")}
    sources, available, current, labels = defaultdict(set), defaultdict(set), {}, {}
    seen, unlabelled = set(), {}
    for code, rid, raw in db.execute(
            "SELECT accession,equation_id,packet FROM annotation_source WHERE source='Rhea'"):
        if code in seen or code not in graph:
            raise ValueError("Missing or repeated Rhea master: " + code)
        seen.add(code)
        row, refs = graph[code], links.get(code, {})
        if json.loads(raw) != direct._rhea_record(row, refs):
            raise ValueError("Changed Rhea packet or RDF cross-reference: " + code)
        if rid in missing:
            unlabelled[code] = rid
        go = _master_terms(code, refs)
        if not go:
            continue
        current[code], labels[code] = paths._classify(row, definitions, clauses, provisional)
        for term in go:
            if rid in missing:
                sources[term].add(code)
            if current[code]:
                available[term].add(code)
    if seen != graph.keys():
        raise ValueError("Incomplete Rhea archive")
    if absent := sources.keys() - public.keys():
        raise ValueError("Missing QuickGO replies: " + ",".join(sorted(absent)))
    groups = defaultdict(list)
    shared = sources.keys() & available.keys()
    for term in sorted(shared):
        for code in sorted(sources[term]):
            for master in sorted(available[term]):
                for ec in current[master]:
                    groups[unlabelled[code], code, master, ec].append(term)
    source_ids = {c for group in sources.values() for c in group}
    stats = dict(strict_unlabelled=len(missing), strict_rhea_sources=len(unlabelled),
                 strict_rhea_equations=len(set(unlabelled.values())), explicit_go_sources=len(source_ids),
                 explicit_go_terms=len(sources), primary_go_terms=len(available), shared_go_terms=len(shared),
                 go_pairs=sum(len(sources[g]) * len(available[g]) for g in shared),
                 no_matching_primary=len(source_ids - {c for _, c, _, _ in groups}))
    return groups, current, labels, stats


def _slots(db, row):
    result = []
    for t in row["participants"]:
        cid = t["accession"]
        data = direct._material(db, "Rhea", cid)
        if ((data.get("inchikey") or "") != (t.get("inchikey") or "")
                or data["formula"] != t["formula"] or data["raw_charge"] != t["charge"]):
            raise ValueError("Changed raw structure slot: " + cid)
        result.append(dict(data, mid=cid, role=t["location"] or "0", q=t["signed_coefficient"]))
    return result


def _deltas(source, master, sign):
    """Multiset of unmatched full slots; neither orientation is preferred."""
    def column(records, scale):
        return Counter((t["mid"], t["role"], str(scale * Fraction(t["q"]))) for t in records)

    def rows(slots):
        return [dict(mid=mid, role=role, q=q) for mid, role, q in sorted(slots.elements())]

    a, b = column(source, sign), column(master, 1)
    return dict(comparison_sign=sign, identical=rows(a & b), source_only=rows(a - b),
                parent_only=rows(b - a))


def _registered(db, row, node, owl, target):
    if node["issues"] or not row["complete_structure"]:
        return None, [], "not_concrete_single_site"
    if (target["partition"] != "metabolic" or any(t["role"] for t in target["terms"])
            or len({t["graph"] for t in target["terms"]}) != len(target["terms"])):
        return None, [], "not_unique_single_site_column"
    terms, issue = primary._terms(db, row, owl, {})
    if issue:
        return None, [], "unverified_material:" + issue
    if len(terms) != len(target["terms"]):
        return None, [], "different_slot_count"
    try:
        scale, records = primary.classes._identity(terms, target, owl, db)
    except ValueError as exc:
        return None, [], str(exc)
    return scale, records, ""


def _old_reviews(db):
    """Keep source-specific vetoes, including those added after class_review."""
    out = defaultdict(list)
    sql = "SELECT equation_id,accession,parent,ec,decision,detail FROM class_review"
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='supplement_review'").fetchone():
        sql += " UNION ALL SELECT equation_id,accession,parent,ec,decision,detail FROM supplement_review"
    for rid, code, master, ec, verdict, raw in db.execute(sql + " ORDER BY 1,2,3,4,5"):
        data = json.loads(raw)
        history = {k: data[k] for k in ("intermediate_conflicts", "nearer_conflicts", "adverse",
                                        "identity_issue", "eligibility", "represented_by") if data.get(k)}
        stages = [dict(chain=row["chain"], state=row["state"], issues=row.get("issues", {}),
                       divergent=row.get("divergent", []), sign=row["sign"])
                  for row in data.get("paths", [])]
        out[rid, code].append(dict(parent=master, ec=ec, release=data.get("release", "class_review"),
                                   decision=verdict, conflicts=history, stages=stages))
    return out


def _veto(review):
    """Only absence of a complete chemical proof is eligible for fresh review."""
    if review["conflicts"]:
        return True
    states = {p["state"] for p in review["stages"]}
    if (any(p["issues"] or p["divergent"] for p in review["stages"])
            or len({p["sign"] for p in review["stages"]}) > 1):
        return True
    soft = {"unverified_intermediate", "unverified_joint_change"}
    if review["decision"] == "path_disagreement":
        return not states or not states <= {"unverified_intermediate", "verified"}
    return (not states or review["decision"] not in soft or not states <= soft)


def _state(info):
    if info["source"] == info["parent"]:
        return "self_reference"
    if info["source_ec"]:
        return "explicit_child_ec"
    if info["eligibility"]:
        return info["eligibility"]
    for node in info["nodes"].values():
        if node["issues"]:
            return node["issues"][0]
        if node["unverified_drawings"]:
            return "unverified_drawing"
    if info["identity_issue"]:
        return "unverified_registered_child"
    if info["prior_link"] or info["adverse"] or info["prior_vetoes"]:
        return "prior_counterevidence"
    if info["represented_by"]:
        return "represented_ion"
    if info["note_review"] is None:
        return "unresolved_negative_clause"
    return "needs_chemistry"


def collect(root, db):
    """Cross-index all eligible pairs; no path, sign or EC is inferred from GO."""
    root = Path(root)
    public, pins = _public(root)
    text = (root / direct._ENZYME).read_text()
    definitions, clauses, notes = direct._definitions(text), direct._clauses(text), dict(direct._notes(text))
    graph, aliases = rhea._rhea_index(root)
    groups, current, labels, stats = _groups(
        db, graph, rhea._rhea_refs(root, aliases), public, definitions, clauses, paths._temporary(text))
    relevant = sorted({k for _, code, master, _ in groups for k in (code, master)})
    wanted = {t["accession"] for code in relevant for t in graph[code]["participants"]}
    owl = primary.classes._ontology(root, wanted)
    prior, existing = _old_reviews(db), primary._existing(db)
    known, eligible, parents, blocks = existing
    nodes, packets, slots, decisions = {}, {}, {}, {}
    targets, identities = {}, {}
    with rdBase.BlockLogs():
        for code in relevant:
            row = graph[code]
            node, packet = paths._master(db, row, current[code], labels[code])
            node["unverified_drawings"] = paths._drawings(db, row, owl)
            nodes[code], packets[code], slots[code] = node, packet, _slots(db, row)
        for rid, code in sorted({k[:2] for k in groups}):
            target = direct._cols(db, rid)
            identities[code] = _registered(db, graph[code], nodes[code], owl, target)
            if target["partition"] == "metabolic":
                targets[rid] = target
        peers = primary.classes._peers(db, targets)
    for key, terms in sorted(groups.items()):
        rid, code, end, ec = key
        source, parent = nodes[code], nodes[end]
        related = {rid, parent["equation_id"]} | peers[rid] | parents[rid]
        adverse = {r: sorted(blocks[r, ec]) for r in sorted(related) if r and blocks.get((r, ec))}
        old = prior.get((rid, code), [])
        vetoes = [v for v in old if (v["ec"] == ec or v["parent"] == end) and _veto(v)]
        note = notes.get(ec, "")
        negative = [b for b in map(str.strip, note.split("-!-")) if direct._negative_scope(b)]
        orientation, identity, issue = identities[code]
        reason = direct._eligibility("Rhea", end, packets[end], ec, definitions, {}, {})
        info = dict(source=code, parent=end, ec=ec, equation=source["equation"],
                    parent_equation=parent["equation"], source_ec=sorted(source["classification"]),
                    current_clauses=parent["current_clauses"], eligibility=reason,
                    paths=[], nodes={code: source, end: parent}, intermediate_conflicts={},
                    nearer_conflicts={}, prior_link=(rid, ec) in known, adverse=adverse,
                    represented_by=sorted(peers[rid] & eligible[ec]), related_by=sorted(peers[rid]),
                    parent_notes=note, negative_blocks=negative, note_review=None if negative else [],
                    identity=identity, identity_issue=issue, registered_sign=orientation, sign=None,
                    chemical_key=targets.get(rid, {}).get("chemical_key"), scope="chemical_class_only",
                    parent_ec_transfer=False, target_protein_assigned=False, specific_activity_inferred=False,
                    flux_transfer=False, assay_direction=None, direct_child_ec=False, source_synonym=False,
                    relation="shared_master_go_annotation", direct_edge=False, proof=None,
                    go_terms=terms, go_evidence=[public[t] for t in terms], go_authorizes_ec=False,
                    source_record=graph[code], parent_record=graph[end], source_slots=slots[code],
                    parent_slots=slots[end], source_raw_ec=packets[code]["classification"],
                    parent_raw_ec=packets[end]["classification"], prior_reviews=old, prior_vetoes=vetoes,
                    slot_differences=[_deltas(slots[code], slots[end], s) for s in (1, -1)])
        state = _state(info)
        info["chemical_check"] = state
        decisions[key] = state, info
    stats.update(sources=len(identities), parents=len({k[2] for k in groups}), trials=len(decisions),
                 endpoint_pairs=len({k[:3] for k in groups}),
                 decisions=dict(Counter(s for s, _ in decisions.values())), sha256=pins)
    return decisions, stats
