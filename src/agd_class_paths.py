"""Audit multilevel Rhea class evidence, without granting any EC.

collect(root, db) returns ((AGD id, Rhea child, Rhea ancestor, EC) ->
(state, evidence), counts). Only endpoints with a current, published exact
clause are compared. audit() also returns all first edges, paths and nodes,
including provisional numbers and paths without a current clause.

The cohort is defined on the supplied DB, not a list of accessions. A path
starts at a strict, unlabelled column through a parent lacking a current
matching clause. Competing paths are retained, never used as extra votes.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from graphlib import CycleError, TopologicalSorter
import json
from pathlib import Path
import re

from rdkit import rdBase

from . import agd_primary_classes as primary
from . import agd_direct_scope as direct


_PINS = primary.classes._PINS


def _graph(edges):
    nodes, up, aliases = {}, defaultdict(dict), {}
    for outer, inner, sign in edges:
        parent, child = outer["master_id"], inner["master_id"]
        if sign not in (-1, 1) or parent in up[child]:
            raise ValueError("Inconsistent or repeated edge: " + child)
        for row in (outer, inner):
            code, ids = row["master_id"], row["direction_aliases"]
            if (len(ids) != 4 or len(set(ids)) != 4 or ids[0] != code
                    or any(not v or aliases.setdefault(v, code) != code for v in ids)
                    or nodes.setdefault(code, row) != row):
                raise ValueError("Inconsistent Rhea alias or master: " + code)
        # _edges verified all four RDF triples, including both orientations.
        order = (0, 1, 2, 3) if sign == 1 else (0, 2, 1, 3)
        links = [[inner["direction_aliases"][i], outer["direction_aliases"][j]]
                 for i, j in enumerate(order)]
        up[child][parent] = dict(child=child, parent=parent, sign=sign, direction_links=links)
    try:
        TopologicalSorter(up).prepare()
    except CycleError as exc:
        raise ValueError("Cycle in Rhea subclass graph: " + repr(exc.args[1])) from exc
    return nodes, up


def _walk(up, child):
    """Enumerate all signed prefixes in a DAG. Never discard later arrivals."""
    todo = [([child], [], 1)]
    while todo:
        path, edges, sign = todo.pop()
        for parent, edge in sorted(up.get(path[-1], {}).items(), reverse=True):
            row = path + [parent], edges + [edge], sign * edge["sign"]
            yield row
            todo.append(row)


def _temporary(text):
    result = {}
    for block in text.split("\n//\n"):
        hit = re.search(r"^ID   ([1-7]\.\d+\.\d+\.n\d+)$", block, re.M)
        if hit:
            if hit[1] in result:
                raise ValueError("Duplicate provisional EC: " + hit[1])
            ca = "\n".join(re.findall(r"^CA   (.+)$", block, re.M)).replace("-\n", "-").replace("\n", " ")
            result[hit[1]] = {v.strip().removesuffix(".") for v in re.split(r"(?:^| )\(\d+\) ", ca)
                              if v.count(" = ") == 1}
    return result


def _classify(row, definitions, clauses, provisional):
    states, current = {}, []
    for ec in sorted(row["ec"]):
        if re.fullmatch(r"[1-7]\.\d+\.\d+\.n\d+", ec):
            alias, status, entries = None, "provisional", provisional
        else:
            alias, status = direct._resolve(definitions, ec)
            entries = clauses
        exact = row["equation"] in entries.get(ec, ())
        states[ec] = dict(status=status, canonical=alias, exact_clause=exact)
        if status == "current" and exact:
            current.append(ec)
    return current, states


def _issues(row, packet, partition):
    issues = []
    if row["rhea_status"] != "Approved" or packet["replacements"]:
        issues.append("inactive_source")
    if (row["source_transport"] or row["known_source_locations"]
            or any(role != "0" for _, role, _ in packet["terms"]) or partition not in ("", "metabolic")):
        issues.append("requires_topology")
    if packet["issue"]:
        issues.append(packet["issue"])
    if not row["source_balance"] or row["source_parse_issues"] or not row["participants"]:
        issues.append("invalid_equation")
    if set(row["chemistry_issues"]) - {"missing_or_unsupported_composition", "nonconcrete_participant"}:
        issues.append("invalid_chemistry")
    coeff = [t["signed_coefficient"] for t in row["participants"]]
    if any(q is None or not Fraction(q) or Fraction(q).denominator != 1 for q in coeff):
        issues.append("unsupported_coefficient")
    elif {Fraction(q) > 0 for q in coeff} != {True, False}:
        issues.append("missing_side")
    return issues


def _master(db, row, current, states):
    code = row["master_id"]
    stored = db.execute("""SELECT a.equation_id, a.packet, o.partition
        FROM annotation_source a LEFT JOIN acid_outcome o ON a.equation_id=o.id
        WHERE a.source='Rhea' AND a.accession=?""", (code,)).fetchall()
    if len(stored) != 1:
        raise ValueError("Nonunique source: " + code)
    (rid, raw, partition), = stored
    packet = json.loads(raw)
    if packet != direct._rhea_record(row, packet["raw_refs"]) or (rid and not partition):
        raise ValueError("Changed Rhea source or missing registration: " + code)
    issues = _issues(row, packet, partition or "")
    return dict(id=code, equation_id=rid or "", partition=partition or "", equation=row["equation"],
                status=row["rhea_status"], replacements=packet["replacements"],
                signed_terms=packet.get("source_terms", packet["terms"]), transport=row["source_transport"],
                classification=states, current_clauses=current, direction_aliases=row["direction_aliases"],
                issues=issues, source_balance=row["source_balance"], chemistry_issues=row["chemistry_issues"]), packet


def _drawings(db, row, owl):
    """Generic slots may lack atoms. Never invent a formula for an ontology node."""
    missing = []
    for term in row["participants"]:
        cid = term["accession"]
        item = direct._material(db, "Rhea", cid)
        entry = owl.get(cid, {})
        f, z, key = (item[k] for k in ("formula", "charge", "inchikey"))
        if (item["smiles"] != entry.get("smiles_string", "") or not entry
                or (key or "") != (term["inchikey"] or "") or (key or "") != entry.get("inchi_key_string", "")
                or f != term["formula"] or str(z) != term["charge"]
                or direct._composition(f) != direct._composition(entry.get("generalized_empirical_formula"))
                or z is None or entry.get("charge") is None or int(entry["charge"]) != z):
            missing.append(cid)
    return sorted(missing)


def _paths(db, graph, up, definitions, clauses, provisional):
    missing = {c: r for c, r in db.execute("""SELECT a.accession, o.id FROM annotation_source a
        JOIN acid_outcome o ON a.equation_id=o.id WHERE a.source='Rhea' AND o.strict_structure AND o.ec=''""")}
    stats = Counter(all_edges=sum(map(len, up.values())))
    nodes, masters, edges, paths, signs = {}, {}, [], [], defaultdict(set)
    # Alternative routes through a direct main clause are shadow checks.
    # A bypass must not erase a nearer incompatible statement.
    for code in sorted(missing.keys() & up.keys()):
        for chain, links, sign in _walk(up, code):
            end = chain[-1]
            for node in chain:
                if node not in nodes:
                    raw = graph[node]
                    nodes[node], masters[node] = _master(db, raw, *_classify(raw, definitions, clauses, provisional))
            signs[code, end].add(sign)
            if len(chain) == 2:
                stats["strict_unlabelled_edges"] += 1
                if nodes[end]["current_clauses"]:
                    stats["direct_clause_edges"] += 1
                    continue
            shadow = bool(nodes[chain[1]]["current_clauses"])
            record = dict(rid=missing[code], chain=chain, links=links, sign=sign, shadow=shadow,
                          current_clauses=nodes[end]["current_clauses"],
                          issues={n: nodes[n]["issues"] for n in chain if nodes[n]["issues"]})
            if len(chain) == 2:
                edges.append(record)
            else:
                paths.append(record)
    for path in edges + paths:
        chain = path["chain"]
        path["divergent"] = [n for n in chain[1:] if len(signs[chain[0], n]) != 1]
    stats.update(remainder_edges=len(edges), remainder_children=len({e["chain"][0] for e in edges}),
                 remainder_parents=len({e["chain"][1] for e in edges}))
    return nodes, masters, edges, paths, stats


def _chemistry(db, outer, inner, sign, parents):
    """Inspect one comparison; never treat an intermediate class as a molecule."""
    if inner["complete_structure"]:
        proof = primary._chemistry(db, outer, inner, sign, parents)
    else:
        _, variable, members = primary._partition(db, outer, inner, sign)
        proof = primary._paths(variable, members, parents)
    state = primary._reason(outer, inner, sign, proof)
    if not proof and state != "direction_conflict":
        _, variable, members = primary._partition(db, outer, inner, -sign)
        if primary._paths(variable, members, parents):
            state = "direction_conflict"
    return dict(state=state, proof=proof, sign=sign)


def _check_path(path, nodes, compare):
    chain = path["chain"]
    if path["issues"]:
        path["state"] = next(iter(path["issues"].values()))[0]
        return
    if path["divergent"]:
        path["state"] = "direction_conflict"
        return
    checks, sense = [], 1
    for link in path["links"]:
        parent, child = link["parent"], link["child"]
        sense *= link["sign"]
        checks.append(dict(edge=compare(parent, child, link["sign"]),
                           cumulative=compare(parent, chain[0], sense)))
    if sense != path["sign"]:
        raise ValueError("Broken direction composition")
    path["checks"] = checks
    path["endpoint"] = checks[-1]["cumulative"]
    path["state"] = path["endpoint"]["state"]
    if any(v["state"] == "direction_conflict" for row in checks for v in row.values()):
        path["state"] = "direction_conflict"
    elif path["state"] == "verified" and any(
            v["state"] != "verified" for row in checks for v in row.values()):
        path["state"] = "unverified_intermediate"
    path["unverified_drawings"] = {n: nodes[n]["unverified_drawings"] for n in chain
                                   if nodes[n].get("unverified_drawings")}
    if path["unverified_drawings"] and path["state"] == "verified":
        path["state"] = "unverified_drawing"


def _single_proton(source, target):
    """Allow only one explicit H+ exchanged with one atom and no other change."""
    if abs(len(source) - len(target)) != 1 or any(
            len({r["graph"] for r in rows}) != len(rows) for rows in (source, target)):
        return
    markers = [r for rows in (source, target) for r in rows if r["graph"] == "[H+]"]
    if len(markers) != 1 or abs(Fraction(markers[0]["q"])) != 1:
        return
    check = primary.classes.graph.align
    forward, reverse = check(source, target), check(target, source)
    if not forward or not reverse or forward["scale"] != reverse["scale"]:
        return
    if {(v["source"], v["target"]) for v in forward["slots"]} != {
            (v["target"], v["source"]) for v in reverse["slots"]}:
        return
    for result in (forward, reverse):
        altered = [v["evidence"] for v in result["slots"] if v["evidence"]["mode"] != "identical"]
        if len(altered) != 1:
            return
        slot, = altered
        if (slot["mode"] != "atom_hq" or slot["source_key"][:-1] != slot["target_key"][:-1]
                or len(slot["forward"]) != 1 or len(slot["reverse"]) != 1):
            return
    return dict(method="one_replayed_proton", source=source, registered=target, forward=forward, reverse=reverse)


def _intermediate(chain, nodes, ec):
    # Even provisional, historical and incomplete labels prevent unqualified
    # inheritance here. An exact, unique, same-EC intermediate is compatible.
    result = {}
    for node in chain[1:-1]:
        item = nodes[node]
        if not item["classification"]:
            continue
        if item["current_clauses"] != [ec] or set(item["classification"]) != {ec}:
            result[node] = sorted(item["classification"])
    return result


def _verdict(paths, info):
    if info["source_ec"]:
        return "explicit_child_ec"
    if info["eligibility"]:
        return info["eligibility"]
    if len({p["sign"] for p in paths}) != 1 or any(p["divergent"] for p in paths):
        return "direction_conflict"
    if info["intermediate_conflicts"]:
        return "intermediate_conflict"
    if info["nearer_conflicts"]:
        return "nearer_conflict"
    if info["adverse"] or info["prior_link"]:
        return "prior_counterevidence"
    states = {p["state"] for p in paths}
    if len(states) > 1:
        return "path_disagreement"
    state, = states
    if state != "verified":
        return state
    if info["identity_issue"]:
        return "unverified_registered_child"
    if info["note_review"] is None:
        return "unresolved_negative_clause"
    if info["represented_by"]:
        return "represented_ion"
    return "verified"


def _decisions(db, graph, up, nodes, masters, groups, identities, targets, definitions, notes):
    labels, eligible, ancestors, blocks = primary._existing(db)
    peers = primary.classes._peers(db, targets)
    decisions = {}
    for key, paths in sorted(groups.items()):
        rid, code, end, ec = key
        child, outer = nodes[code], nodes[end]
        visited = sorted({n for p in paths for n in p["chain"]})
        related = {rid} | peers[rid] | ancestors[rid] | {nodes[n]["equation_id"] for n in visited}
        adverse = {r: sorted(blocks[r, ec]) for r in sorted(related) if r and blocks.get((r, ec))}
        conflict = {n: ecs for p in paths for n, ecs in _intermediate(p["chain"], nodes, ec).items()}
        nearer = {par: sorted(nodes[par]["classification"]) for par in sorted(up[code])
                  if nodes[par]["classification"] and ec not in nodes[par]["current_clauses"]}
        reason = direct._eligibility("Rhea", end, masters[end], ec, definitions, {}, {})
        note = notes.get(ec, "")
        proof = paths[0].get("endpoint", {}).get("proof")
        review = primary._comment(note, graph[code], proof) if proof else None
        orientation, identity, issue = identities[code]
        info = dict(source=code, parent=end, ec=ec, equation=child["equation"],
                    parent_equation=outer["equation"], source_ec=sorted(child["classification"]),
                    current_clauses=outer["current_clauses"], eligibility=reason,
                    paths=paths, nodes={n: nodes[n] for n in visited}, intermediate_conflicts=conflict,
                    nearer_conflicts=nearer, prior_link=(rid, ec) in labels, adverse=adverse,
                    represented_by=sorted(peers[rid] & eligible[ec]), related_by=sorted(peers[rid]),
                    parent_notes=note, note_review=review, identity=identity, identity_issue=issue,
                    registered_sign=orientation, sign=paths[0]["sign"] if len({p["sign"] for p in paths}) == 1 else None,
                    chemical_key=targets.get(rid, {}).get("chemical_key"), scope="chemical_class_only",
                    parent_ec_transfer=False, target_protein_assigned=False, specific_activity_inferred=False,
                    flux_transfer=False, assay_direction=None, direct_child_ec=False, source_synonym=False,
                    relation="rdfs:subClassOf", direct_edge=False, proof=proof)
        state = _verdict(paths, info)
        info["chemical_check"] = state
        decisions[key] = state, info
    return decisions


def audit(root, db):
    root = Path(root)
    direct._check(root / direct._AUDIT_FILE, direct._AUDIT_SHA)
    text = direct._check(root / direct._ENZYME, _PINS[direct._ENZYME]).read_text()
    clauses, definitions, notes = direct._clauses(text), direct._definitions(text), dict(direct._notes(text))
    graph, up = _graph(primary.parent._edges(root))
    nodes, masters, edges, paths, stats = _paths(db, graph, up, definitions, clauses, _temporary(text))
    focus = [p for p in paths if not p["shadow"]]
    selected = [p for p in focus if p["current_clauses"]]
    groups = defaultdict(list)
    for p in selected:
        chain = p["chain"]
        for ec in p["current_clauses"]:
            groups[p["rid"], chain[0], chain[-1], ec].append(p)
    for p in paths:
        if p["shadow"]:
            for ec in p["current_clauses"]:
                k = p["rid"], p["chain"][0], p["chain"][-1], ec
                if k in groups:
                    groups[k].append(p)
    relevant = {n for rows in groups.values() for p in rows for n in p["chain"]}
    ids = {t["accession"] for code in relevant for t in graph[code]["participants"]}
    owl = primary.classes._ontology(root, ids)
    parents, _ = primary.substitution._ontology(root / direct._CHEBI, ids)
    memo, targets, identities = {}, {}, {}

    def compare(outer, inner, sign):
        key = outer, inner, sign
        if key not in memo:
            memo[key] = _chemistry(db, graph[outer], graph[inner], sign, parents)
        return memo[key]

    with rdBase.BlockLogs():
        for code in sorted(relevant):
            nodes[code]["unverified_drawings"] = _drawings(db, graph[code], owl)
        for path in paths:
            if path["current_clauses"] and (not path["shadow"] or any(
                    (path["rid"], path["chain"][0], path["chain"][-1], ec) in groups
                    for ec in path["current_clauses"])):
                _check_path(path, nodes, compare)
        for rid, code in sorted({k[:2] for k in groups}):
            inner = graph[code]
            if nodes[code]["issues"] or not inner["complete_structure"]:
                identities[code] = None, [], "not_concrete_single_site"
                continue
            terms, problem = primary._terms(db, inner, owl, {})
            if problem:
                identities[code] = None, [], "unverified_material:" + problem
                continue
            target = direct._cols(db, rid)
            if (target["partition"] != "metabolic" or any(t["role"] for t in target["terms"])
                    or len({t["graph"] for t in target["terms"]}) != len(target["terms"])):
                identities[code] = None, [], "not_unique_single_site_column"
                continue
            if len(terms) != len(target["terms"]):
                proof = _single_proton(terms, target["terms"])
                if not proof:
                    identities[code] = None, [], "unverified_proton_form"
                    continue
                orientation, identity = proof["forward"]["scale"], [proof]
            else:
                orientation, identity = primary.classes._identity(terms, target, owl, db)
            targets[rid] = target
            identities[code] = orientation, identity, ""
        decisions = _decisions(db, graph, up, nodes, masters, groups, identities, targets, definitions, notes)

    def provisional(p):
        return any(v["status"] == "provisional" for v in nodes[p["chain"][-1]]["classification"].values())

    return decisions, dict(stats, paths=len(focus), path_lengths=dict(Counter(str(len(p["chain"])-1) for p in focus)),
                           direct_provisional=sum(map(provisional, edges)), remote_provisional=sum(map(provisional, focus)),
                           clause_paths=len(selected), sources=len(identities), trials=len(decisions),
                           multiple_paths=sum(len(rows) > 1 for rows in groups.values()),
                           parents=len({k[2] for k in groups}), endpoint_pairs=len({k[:3] for k in groups}),
                           decisions=dict(Counter(s for s, _ in decisions.values())),
                           path_states=dict(Counter(p["state"] for p in selected)),
                           divergent_paths=sum(bool(p["divergent"]) for p in focus), sha256=_PINS), edges, focus, nodes


def collect(root, db):
    return audit(root, db)[:2]
