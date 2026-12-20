"""Finite family edges for unresolved R17 wildcard equations.

An old generic_instance is a locator, not a certificate. Require an original
signed parent, a verified Rhea class route, exact ChEBI membership and a
separate, already registered full equation. Never inherit EC, bounds or flux.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_ec_evidence import _RDF_FILE, _RDF_SHA, _edges
from .agd_expand_witness import _CHEBI, _FROZEN, _check, _strict
from .agd_fatty_inventory import _linear
from .agd_formula_graph import _cuts, _query, pattern
from .agd_formula_join import balance, signature
from .agd_formula_scope import scope_conflict
from .agd_position_rules import assess
from .agd_replay_forms import _screen
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump
from .agd_variant_sources import _ontology
from .agd_variant_wildcards import _paths, _source


_TABLES = (
    """CREATE TABLE finite_wildcard(parent TEXT PRIMARY KEY REFERENCES annotation_equation,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE finite_legacy(parent TEXT REFERENCES finite_wildcard,
        child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,child)) WITHOUT ROWID""",
    """CREATE TABLE finite_family(parent TEXT REFERENCES finite_wildcard,
        child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
        substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
        detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,child),
        CHECK(parent!=child)) WITHOUT ROWID""",
)


def _routes(edges, start):
    """Compose the four-direction subclass proof including opposite orientations."""
    queue = [([start], 1)]
    for path, scale in queue:
        for child, sign in sorted(edges.get(path[-1], {}).items()):
            if child in path:
                raise ValueError("Cycle in reaction hierarchy")
            item = path + [child], scale * sign
            queue.append(item)
            yield item


@lru_cache(maxsize=8192)
def _fragment(core, graph):
    if not core or core.count("*") != 1:
        return None
    cuts = set(_cuts(Chem.MolFromSmiles(graph), core, *_query(core)))
    if len(cuts) == 1:
        return next(iter(cuts))[0][0]
    return None


def _coupled(terms, wild, sub):
    """The same literal, stereospecific substituent must reappear on both sides."""
    slots = [(m, k, q) for m, k, q in terms if m in wild]
    if len(slots) != 2 or slots[0][2] != -slots[1][2] or set(sub) != {m for m, _, _ in slots}:
        return "unpaired_slots", None
    (a, k, _), (b, j, _) = slots
    if k != j and (wild[a]["mnx"] != wild[b]["mnx"] or sub[a] != sub[b]):
        return "transported_identity_changed", None
    pieces = set()
    for m, graph in sub.items():
        item = wild[m]
        piece = _fragment(item["core"], graph)
        if not piece:
            return "no_unique_cut", None
        if issue := scope_conflict(item["name"], item["core"], graph, (piece,)):
            return issue, None
        pieces.add(piece)
    if len(pieces) != 1:
        return "different_substituents", None
    return "", pieces.pop()


def _signed(terms, graphs):
    return signature([(graphs[m], k, Fraction(q)) for m, k, q in terms])


def _registered(db, child, part, specs):
    kind, strict, raw, key = db.execute("""SELECT partition,strict_structure,terms,chemical_key
        FROM annotation_equation WHERE id=?""", (child,)).fetchone()
    if not strict or kind != part:
        return "incompatible_registration", None
    terms = json.loads(raw)
    if balance([(*specs[m][1:3], Fraction(q)) for m, _, q in terms]):
        return "unbalanced_registration", None
    sig = _signed(terms, {m: specs[m][3] for m, _, _ in terms})
    if not sig or _encode_key(sig) != key:
        return "registration_key_mismatch", None
    return "", sig


def _legacy(db, parent, child, raw, record, wild, specs):
    part, terms = record
    data = json.loads(raw)
    sub = {}
    for entry in data["substitutions"].values():
        m, t = entry["generic"], entry["specific"]
        graph = specs[t][3]
        if (m not in wild or entry["pattern"] != wild[m]["core"]
                or not graph or sub.setdefault(m, graph) != graph):
            return "stale_substitution", {}
    issue, sig = _registered(db, child, part, specs)
    if issue:
        return issue, {}
    if part == "transport" and any(Fraction(x) for x in data["local_protons"].values()):
        return "changed_transport_protons", dict(local_protons=data["local_protons"])
    issue, fragment = _coupled(terms, wild, sub)
    if issue:
        return issue, {}
    selected = {m: sub.get(m, specs[m][3]) for m, _, _ in terms}
    if _signed(terms, selected) != sig:
        return "old_projection_mismatch", {}
    return "no_independent_original_pair", dict(fragment=fragment, chemical_key=_encode_key(sig), substitutions=sub)


def _rhea_molecule(db, item):
    mid = item["accession"]
    row = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
        WHERE source='Rhea' AND accession=?""", (mid,)).fetchone()
    if not row:
        return None
    raw, graph, issue = row
    packet = json.loads(raw)
    f, z, key = packet["formula"], packet["charge"], packet.get("inchikey")
    if (packet["source"] != "Rhea" or packet["id"] != mid or f != item["formula"]
            or str(z) != str(item["charge"]) or (key or "") != (item["inchikey"] or "")):
        return None
    if issue:
        why, graph = pattern(packet.get("smiles"), f, z)
        if why != "ok" or graph.count("*") != 1:
            return None
    elif not graph or not key or _strict(packet["smiles"], f, z, key) != graph:
        return None
    return dict(graph=graph, name=packet["name"], formula=f, charge=z, key=key)


def _packet(db, receipt, transport):
    """Compare every side and location to the frozen source, not just its string label."""
    sid = receipt["master_id"]
    raw, status, child = db.execute("""SELECT packet,decision,equation_id FROM annotation_source
        WHERE source='Rhea' AND accession=?""", (sid,)).fetchone()
    packet = json.loads(raw)
    terms = [(m["accession"], m["location"] or "0", Fraction(m["signed_coefficient"]))
             for m in receipt["participants"]]
    if (receipt["rhea_status"] != "Approved" or receipt["source_parse_issues"]
            or not receipt["source_balance"] or receipt["source_transport"] != transport
            or packet["transport"] != transport or packet["id"] != sid or packet["source"] != "Rhea"
            or packet["issue"] or packet["replacements"] or packet["status"] != "Approved"
            or packet["equation"] != receipt["equation"]
            or sorted(terms) != sorted((m, k, Fraction(q)) for m, k, q in packet["terms"])):
        return None
    molecules = {}
    for item in receipt["participants"]:
        obj = _rhea_molecule(db, item)
        if not obj or molecules.setdefault(item["accession"], obj) != obj:
            return None
    if balance([(molecules[m]["formula"], molecules[m]["charge"], q) for m, _, q in terms]):
        return None
    return dict(id=sid, status=status, target=child, terms=packet["terms"],
                equation=packet["equation"], molecules=molecules)


def _replacements(parent, child, sign):
    """Match literal In/Out role and signed coefficient before neutralizing orientation."""
    fixed, slots = [], []
    for code, role, amount in parent["terms"]:
        slot = (code, role, sign * Fraction(amount))
        (slots if "*" in parent["molecules"][code]["graph"] else fixed).append(slot)
    remaining = [(m, k, Fraction(q)) for m, k, q in child["terms"]]
    for slot in fixed:
        if slot not in remaining:
            return None
        remaining.remove(slot)
    if len(remaining) != len(slots) or len(slots) != 2:
        return None
    changes = {}
    for m, k, q in slots:
        matches = [t for t, role, amount in remaining if role == k and amount == q]
        if len(matches) != 1 or changes.setdefault(m, matches[0]) != matches[0]:
            return None
        remaining.remove((matches[0], k, q))
    return changes


def _class_link(before, after, old, new, records, children):
    record, leaf = records.get(before, {}), records.get(after, {})
    path = next((p for m, p in _paths(before, children) if m == after), None)
    if not path:
        return "no_chebi_subclass", {}
    graph = new["graph"]
    if (pattern(record.get("smiles_string"), old["formula"], old["charge"]) != ("ok", old["graph"])
            or record.get("charge") != str(old["charge"]) or new["charge"] != old["charge"]
            or record.get("generalized_empirical_formula") != old["formula"]
            or leaf.get("inchi_key_string") != new["key"]
            or _strict(leaf.get("smiles_string"), leaf.get("generalized_empirical_formula"),
                       leaf.get("charge"), new["key"]) != graph
            or leaf.get("inchi_string") != Chem.MolToInchi(Chem.MolFromSmiles(graph))):
        return "registry_disagreement", dict(path=path)
    piece = _fragment(old["graph"], graph)
    if not piece:
        return "no_unique_cut", dict(path=path)
    issue = scope_conflict(old["name"], old["graph"], graph, (piece,))
    test, evidence = assess(new["name"], graph, graph)
    if test == "conflict":
        issue = "position_conflict"
    detail = dict(path=path, fragment=piece, position=test, check=evidence)
    if old["name"] in {"a fatty acid", "a long-chain fatty acid", "a very long-chain fatty acid"}:
        chain = _linear(Chem.MolFromSmiles(piece))
        if not chain:
            return "not_a_linear_chain", detail
        length, bonds = chain
        detail.update(carbons=length, unsaturation=bonds)
        if ((old["name"] == "a long-chain fatty acid" and not 13 <= length <= 22)
                or (old["name"] == "a very long-chain fatty acid" and length <= 22)):
            return "chain_length_conflict", detail
    return issue, detail


def _trial(db, child, path, sign, packets, record, wild, specs, records, children, edges):
    part, terms = record
    proof = dict(path=path, sign=sign)
    if not all(packets.get(s) for s in path):
        return "invalid_source_equation", {}, proof
    first, last = packets[path[0]], packets[path[-1]]
    proof.update(original=first, concrete=last)
    if last["status"] != "exact" or last["target"] != child:
        return "not_exact_registration", {}, proof
    generic = {m: wild[m]["core"] if m in wild else specs[m][3] for m, _, _ in terms}
    old = _signed(first["terms"], {m: obj["graph"] for m, obj in first["molecules"].items()})
    if not old or old != _signed(terms, generic):
        return "generic_column_mismatch", {}, proof
    mapping = _replacements(first, last, sign)
    if not mapping:
        return "changed_signed_role_or_fixed_slot", {}, proof
    members, checks = {}, {}
    for a, b in mapping.items():
        before, after = first["molecules"][a], last["molecules"][b]
        issue, checks[a] = _class_link(a, b, before, after, records, children)
        if issue:
            return issue, {}, dict(proof, checks=checks)
        if members.setdefault(before["graph"], after["graph"]) != after["graph"]:
            return "ambiguous_core_assignment", {}, proof
    # Every intermediate class must independently admit the final drawing.
    tail_sign = 1
    for i in range(len(path) - 2, 0, -1):
        tail_sign *= edges[path[i]][path[i + 1]]
        middle = packets[path[i]]
        changes = _replacements(middle, last, tail_sign)
        if not changes:
            return "intermediate_role_mismatch", {}, proof
        for a, b in changes.items():
            issue, checks[a] = _class_link(a, b, middle["molecules"][a], last["molecules"][b],
                                           records, children)
            if issue:
                return "intermediate_" + issue, {}, dict(proof, checks=checks)
    proof.update(mapping=mapping, checks=checks)
    sub = {m: members[generic[m]] for m, _, _ in terms if m in wild and generic[m] in members}
    issue, fragment = _coupled(terms, wild, sub)
    if issue:
        return issue, {}, proof
    issue, sig = _registered(db, child, part, specs)
    if issue:
        return issue, {}, proof
    new = _signed(last["terms"], {m: obj["graph"] for m, obj in last["molecules"].items()})
    if not new or not new == sig == _signed(terms, {**generic, **sub}):
        return "concrete_column_mismatch", {}, proof
    for m, in db.execute("SELECT mid FROM annotation_term WHERE equation_id=?", (child,)):
        name, _, _, g = specs[m]
        if _screen(specs[m], g, True) or assess(name, g, g)[0] == "conflict":
            return "registered_position_conflict", {}, dict(proof, mid=m)
    return "registered", sub, dict(proof, fragment=fragment, chemical_key=_encode_key(sig))


def _origins(db, parent, record, wild, compounds, aliases):
    _, terms = record
    source = _source(db, parent, terms, wild, compounds)
    if not source:
        return "unverified_representative", {}
    packet = json.loads(db.execute("""SELECT packet FROM annotation_source WHERE source=? AND accession=?""",
                                   (source["source"], source["accession"])).fetchone()[0])
    direct = {r for r, in db.execute("""SELECT accession FROM annotation_origin
        WHERE prior_id=? AND source='Rhea'""", (parent,))}
    refs = set(packet["refs"].get("Rhea", ()))
    if source["source"] == "MNX":
        # An exchange record or another model's projection cannot stand in
        # for a primary class equation, even when the substrate graph fits.
        if (not direct or direct != {packet.get("preferred", "").removeprefix("rh:")}
                or not direct <= refs):
            return "no_primary_rhea_origin", dict(source=source)
        ids = direct
    else:
        ids = {aliases[x] for x in refs if x in aliases}
    if len(ids) != 1:
        return "missing_or_ambiguous_original", dict(source=source)
    sid, = ids
    return "", dict(source=source, rhea=sid)


def _inventory(db):
    wild = {m: json.loads(raw) for m, raw in db.execute("SELECT mid,detail FROM variant_wildcard")}
    records, info = {}, {}
    for p, part, raw, reason, detail in db.execute("""SELECT e.id,e.partition,e.terms,w.reason,s.detail
            FROM variant_wildcard_equation w JOIN original_outcome o ON o.id=w.parent
            JOIN replay_space s ON s.parent=o.id JOIN annotation_equation e ON e.id=o.id
            WHERE NOT o.strict_structure AND NOT o.children ORDER BY 1"""):
        slots = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        records[p] = part, slots
        info[p] = dict(previous=reason, blockers=json.loads(detail)["blockers"])
    return wild, records, info


def _review(db, parents, info, wild, specs, nodes, edges, aliases, records, children):
    compounds = {m: (f, z, g) for m, (_, f, z, g) in specs.items()}
    trials = {}
    for pid, record in parents.items():
        detail = info[pid]
        blockers = set(detail["blockers"].values()) - {"wildcard"}
        if blockers:
            detail.update(reason="other_blocker")
            continue
        if any(not wild[m]["core"] for m in detail["blockers"]):
            detail.update(reason="unsupported_wildcard_core")
            continue
        reason, link = _origins(db, pid, record, wild, compounds, aliases)
        detail.update(link)
        if reason:
            detail.update(reason=reason)
            continue
        paths = defaultdict(list)
        for path, sign in _routes(edges, link["rhea"]):
            row = db.execute("""SELECT equation_id FROM annotation_source WHERE source='Rhea'
                AND accession=? AND equation_id IS NOT NULL""", (path[-1],)).fetchone()
            if row:
                paths[row[0]].append((path, sign))
        detail["reason"] = "no_registered_descendant"
        if not paths:
            continue
        packets = {a: _packet(db, nodes[a], record[0] == "transport")
                   for a in {s for options in paths.values() for path, _ in options for s in path}}
        for child, options in sorted(paths.items()):
            if len(options) != 1:
                trials[pid, child] = "ambiguous_hierarchy", {}, dict(paths=options)
            else:
                path, sign = options[0]
                trials[pid, child] = _trial(db, child, path, sign, packets, record, wild, specs,
                                            records, children, edges)
    return trials


def audit(root, db):
    """Append only provenance and verified relationships to a writable R17 copy."""
    root = Path(root)
    wild, parents, info = _inventory(db)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    nodes, edges, aliases = {}, defaultdict(dict), {}
    for before, after, sign in _edges(root):
        for item in (before, after):
            nodes[item["master_id"]] = item
            aliases.update({alias: item["master_id"] for alias in item["direction_aliases"]})
        edges[before["master_id"]][after["master_id"]] = sign
    chebi = Path("var/reaction-integration") / _CHEBI
    wanted = {m["accession"] for node in nodes.values() for m in node["participants"]}
    records, children = _ontology(_check(root / chebi, _FROZEN[_CHEBI]), wanted, full=True)
    for sql in _TABLES:
        db.execute(sql)
    with rdBase.BlockLogs():
        trials = _review(db, parents, info, wild, specs, nodes, edges, aliases, records, children)
        prior = {}
        for p, t, raw in db.execute("SELECT parent_id,child_id,proof FROM generic_instance"):
            if p not in parents:
                continue
            issue, proof = _legacy(db, p, t, raw, parents[p], wild, specs)
            if (p, t) in trials:
                state, sub, result = trials[p, t]
                if (state == "registered"
                        and (issue != "no_independent_original_pair" or proof["substitutions"] != sub)):
                    trials[p, t] = "legacy_conflict", {}, dict(result, legacy=issue)
                elif state == "registered":
                    issue = "registered"
                proof.update(review=trials[p, t][0])
            prior[p, t] = issue, proof
    states = Counter()
    by_parent = defaultdict(Counter)
    for (p, t), (state, _, _) in trials.items():
        by_parent[p][state] += 1
    for p, detail in info.items():
        counts = by_parent[p]
        reason = detail.pop("reason")
        if counts:
            reason = "registered" if counts["registered"] else "no_confirmed_member"
        states[reason] += 1
        db.execute("INSERT INTO finite_wildcard VALUES(?,?,?)", (p, reason, dump(dict(detail, trials=dict(counts)))))
    db.executemany("INSERT INTO finite_legacy VALUES(?,?,?,?)",
                   ((p, t, issue, dump(proof)) for (p, t), (issue, proof) in prior.items()))
    db.executemany("INSERT INTO finite_family VALUES(?,?,?,?,?)",
                   ((p, t, state, dump(sub), dump(d)) for (p, t), (state, sub, d) in trials.items()))
    return dict(parents=dict(states), legacy=dict(Counter(v[0] for v in prior.values())),
                decisions=dict(Counter(v[0] for v in trials.values())),
                inputs={_RDF_FILE: _RDF_SHA, _AUDIT_FILE: _AUDIT_SHA, str(chebi): _FROZEN[_CHEBI]})
