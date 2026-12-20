"""Invert a finite catalogue against indexed mixed-radix spaces.

No EC, model reaction or membership is added. Source accession and assignment
address are distinct identities. Even a complete graph match cannot confer
membership without a previously checked, exact parent/child receipt.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
import json

from rdkit import Chem, rdBase

from .agd_domain_address import ordinal
from .agd_domain_indexed import relabel
from .agd_formula_join import signature
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_replay_forms import check_form
from .agd_union_catalogue import _encode_key, _scope, _typed_terms
from .agd_union_prepare import dump
from .agd_witness_retry import _labels, _retry


_SCHEMA = (
    """CREATE TABLE finite_inverse(
        parent TEXT PRIMARY KEY REFERENCES replay_space(parent),
        decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE finite_inverse_match(
        parent TEXT REFERENCES finite_inverse(parent), origin TEXT, accession TEXT, mapping INTEGER,
        decision TEXT NOT NULL, ordinal TEXT, chemical_key TEXT,
        detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(parent,origin,accession,mapping)) WITHOUT ROWID""",
)


@lru_cache(65536)
def _skeleton(graph):
    mol = Chem.MolFromSmiles(graph) if graph else None
    if mol is None:
        raise ValueError("Missing molecular graph")
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


def _key(terms):
    """Keep multiplicities: distinct stereoisomers can collapse to the same skeleton."""
    groups = defaultdict(list)
    unit = min(abs(Fraction(q)) for _, _, q, _ in terms)
    if not unit or {q > 0 for _, _, q, _ in terms} != {True, False}:
        raise ValueError("Invalid signed column")
    for _, k, q, graph in terms:
        groups[k].append((_skeleton(graph), q / unit))
    return min(tuple(sorted(tuple(sorted((g, sign * q) for g, q in rows))
                            for rows in groups.values())) for sign in (1, -1))


def _inputs(db):
    labels = _labels(db)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    forms = {m: json.loads(raw) for m, raw in db.execute("SELECT mid,detail FROM replay_form")}
    relabel(specs, forms, labels)
    spaces, columns = {}, {}
    for p, raw, size, partition in db.execute("""SELECT parent,detail,size,partition
            FROM replay_space JOIN annotation_equation ON id=parent WHERE mode='indexed' ORDER BY 1"""):
        desc = json.loads(raw)
        check_form(desc, specs, forms)
        weight = 1
        base = {}
        for mids, radix, common in desc["axes"]:
            weight *= radix
            for m in mids:
                if m in base:
                    raise ValueError("Duplicate axis member")
                base[m] = forms[m]["spec"][3] or common[0]
                if any(_skeleton(g) != _skeleton(base[m]) for g in common):
                    raise ValueError("Heterogeneous axis skeleton: " + m)
        if str(weight) != size or size != desc["size"] or desc["blockers"]:
            raise ValueError("Inconsistent replay space: " + p)
        columns[p] = [(m, k, Fraction(q), base.get(m, specs[m][3])) for m, k, q in desc["column"]]
        if partition != _partition(columns[p]):
            raise ValueError("Changed space partition: " + p)
        spaces[p] = desc
    return labels, specs, forms, spaces, columns


def _partition(terms):
    return "metabolic" if len({t[1] for t in terms}) == 1 else "transport"


def _locate(db, specs, columns):
    parents = defaultdict(list)
    for p, terms in columns.items():
        parents[_key(terms)].append(p)
    counts = Counter()
    hits = defaultdict(list)
    terminal = {p: {m: g for m, _, _, g in json.loads(raw)["terms"]} for p, raw in db.execute(
        "SELECT parent,detail FROM domain_terminal WHERE decision='verified'")}
    for rid, raw, partition, key in db.execute("""SELECT id,terms,partition,chemical_key
            FROM replay_equation WHERE strict_structure ORDER BY id"""):
        counts["registered"] += 1
        terms = [(m, k, Fraction(q), terminal.get(rid, {}).get(m, specs[m][3])) for m, k, q in json.loads(raw)]
        for p in parents.get(_key(terms), ()):
            if partition != _partition(terms):
                raise ValueError("Changed registered partition: " + rid)
            hits[p].append(("registered", rid, terms, dict(registered_key=key)))
            counts["registered_candidates"] += 1
    graphs = {(s, m): g for s, m, g in db.execute(
        "SELECT source,accession,graph FROM annotation_molecule WHERE graph!='' AND issue=''")}
    for src, code, raw, decision, target in db.execute("""SELECT source,accession,packet,decision,equation_id
            FROM annotation_source ORDER BY source,accession"""):
        counts["sources"] += 1
        packet = json.loads(raw)
        if (packet["source"], packet["id"]) != (src, code):
            raise ValueError("Inconsistent source: " + code)
        if any((src, m) not in graphs for m, _, _ in packet["terms"]):
            counts["missing_graph"] += 1
            continue
        issue, raw_terms = _typed_terms(packet)
        if issue:
            counts["invalid_terms"] += 1
            continue
        counts["complete_sources"] += 1
        terms = [(m, k, q, graphs[src, m]) for m, k, q in raw_terms]
        for p in parents.get(_key(terms), ()):
            hits[p].append((src, code, terms, dict(prior=decision, registered_target=target,
                                                    scope=_scope(packet), packet=packet)))
            counts["source_candidates"] += 1
    return hits, dict(counts)


def _mappings(left, right):
    """Enumerate every site bijection, sign, rational scale and matching slot permutation."""
    src = sorted({k for m, k, q, g in left})
    dst = sorted({k for m, k, q, g in right})
    if len(src) != len(dst) or len(left) != len(right):
        return
    scale = min(abs(Fraction(q)) for m, k, q, g in right) / min(abs(q) for m, k, q, g in left)
    by_target = defaultdict(list)
    for j, (_, k, q, graph) in enumerate(right):
        by_target[k, q, _skeleton(graph)].append(j)
    for roles in permutations(dst):
        sites = dict(zip(src, roles))
        for factor in (scale, -scale):
            buckets = defaultdict(list)
            for i, (_, k, q, graph) in enumerate(left):
                buckets[sites[k], q * factor, _skeleton(graph)].append(i)
            if any(len(rows) != len(by_target.get(key, ())) for key, rows in buckets.items()):
                continue
            for options in product(*(permutations(by_target[k]) for k in buckets)):
                order = [None] * len(left)
                for slots, choices in zip(buckets.values(), options):
                    for i, j in zip(slots, choices):
                        order[i] = j
                yield dict(sites=list(sites.items()), scale=str(factor), slots=order)


def _positions(specs, column):
    """Recheck local descriptors and joint carrier constraints on this actual mapping."""
    from .agd_domain_glycans import pair_check
    from .agd_domain_positions import _positions as test
    from .agd_position_rules import Unclear

    slots, targets, evidence, subset = [], {}, {}, {}
    for mid, k, q, graph in column:
        name, f, z, original = specs[mid]
        if graph == "[H+]":
            continue
        t = "mapped:" + mid
        subset[mid], subset[t] = specs[mid], (name, f, z, graph)
        targets[mid] = t
        slots.append(dict(mid=mid, target=t, coefficient=str(q), role=k))
        if original != graph:
            try:
                evidence[mid] = test(name, graph, original)
            except Unclear as exc:
                evidence[mid] = dict(state="unverified", reason=str(exc))
    joint = pair_check(dict(slots=slots), subset, targets)
    return dict(positions=evidence, joint=joint)


def _address(desc, specs, forms, labels, mapped, sig, info):
    choices = {}
    for m, k, q, graph in mapped:
        if choices.setdefault(m, graph) != graph:
            return "inconsistent_repeat"
        if m not in forms and specs[m][3] != graph:
            return "fixed_graph_changed"
    n = ordinal(desc, forms, choices)
    if n is None:
        return "no_inverse_witness"
    record, (state, uid, issues, raw, evidence) = _retry(desc, specs, forms, n, labels)
    replay = json.loads(raw)
    info.update(ordinal=str(n), replay=state, issues=json.loads(issues), terms=replay,
                assignment_id=uid, evidence=json.loads(evidence))
    if replay != [[m, k, str(q), g] for m, k, q, g in mapped]:
        return "changed_slots"
    if not record:
        return state
    if not sig or record[1] != _encode_key(sig) or signature(
            [(g, k, Fraction(q)) for _, k, q, g in replay]) != sig:
        raise ValueError("Inverse witness does not reproduce the full signed equation")
    info.update(_positions(specs, mapped))
    if any(t["state"] == "conflict" for t in info["positions"].values()):
        return "position_conflict"
    if info["joint"] and info["joint"]["state"] != "compatible":
        return "carrier_conflict"
    return "coupling_changed" if desc["coupling"] else "exact"


def _receipt(db, parent, child, key, info, confirmed):
    row = db.execute("""SELECT a.ordinal,a.detail,p.decision,p.detail
        FROM domain_address a JOIN domain_position p USING(parent,child)
        JOIN replay_active_instance i USING(parent,child)
        WHERE a.parent=? AND a.child=? AND a.decision='exact'""", (parent, child)).fetchone()
    if not row or row[0] != info["ordinal"] or row[2] != "registered":
        return None
    old, proof = json.loads(row[1]), json.loads(row[3])
    if (old != {k: info[k] for k in ("terms", "assignment_id", "evidence")}
            or old["assignment_id"] != "IA10_" + key or not proof["originals"]
            or proof.get("joint", {}) != info["joint"]
            or any(info["positions"].get(m) != data or data["state"] != "compatible"
                   for m, data in proof["positions"].items())):
        raise ValueError("Changed R16 membership proof: " + parent)
    return [pair for pair in proof["originals"] if tuple(pair) in confirmed]


def _classify(info, originals):
    reason = info["reason"]
    if reason in {"no_inverse_witness", "coupling_changed"}:
        return "unconfirmed"
    if reason != "exact":
        return "conflict"
    if not originals or info.get("source_status", "exact_column") != "exact_column":
        return "unconfirmed"
    return "verified"


def _matches(db, p, candidates, inputs, reader):
    labels, specs, forms, spaces, columns = inputs
    catalogue, confirmed, indexed = defaultdict(list), defaultdict(set), []
    for origin, code, target, prior in candidates:
        sig = signature([(g, k, q) for _, k, q, g in target])
        key = _encode_key(sig) if sig else None
        if origin == "registered":
            if not key or key != prior["registered_key"]:
                raise ValueError("Changed registered key: " + code)
            catalogue[key].append(code)
        else:
            prior = dict(prior, source_status=_original(prior["packet"], sig, reader))
            if prior["source_status"] == "exact_column":
                confirmed[key].add((origin, code))
        indexed.append((origin, code, target, prior, sig, key))
    for origin, code, target, prior, sig, key in indexed:
        children = catalogue[key]
        rows = list(_mappings(columns[p], target))
        if not rows:
            raise ValueError("Missing skeleton bijection: " + code)
        for index, mapping in enumerate(rows):
            column = [(m, k, q, target[j][3]) for (m, k, q, _), j in zip(columns[p], mapping["slots"])]
            info = dict(prior, mapping=mapping, mappings=len(rows), children=children,
                        source_terms=[[m, k, str(q), g] for m, k, q, g in target])
            reason = _address(spaces[p], specs, forms, labels, column, sig, info)
            info["reason"] = reason
            originals = None
            if reason == "exact" and len(children) == 1:
                originals = _receipt(db, p, children[0], key, info, confirmed[key])
                info["registered_originals"] = originals
            state = _classify(info, originals)
            yield p, origin, code, index, state, info.get("ordinal"), key, info


def _summary(rows):
    decisions = Counter(row[4] for row in rows)
    decision = next((s for s in ("verified", "unconfirmed", "conflict") if decisions[s]), "no_match")
    graphs = defaultdict(set)
    for *_, info in rows:
        for _, _, _, g in info["source_terms"]:
            key = Chem.MolToInchiKey(Chem.MolFromSmiles(g))
            if key:
                graphs[key].add(g)
    aliases = {k: sorted(gs) for k, gs in graphs.items() if len(gs) > 1}
    return decision, dict(decisions=dict(decisions), mappings=len(rows),
                          candidates=len({r[1:3] for r in rows}),
                          chemical_keys=sorted({r[6] for r in rows if r[6]}),
                          same_inchikey_different_graphs=aliases)


def audit(db):
    """Review a copy of the R17 catalogue; the two audit tables confer no new rights."""
    for sql in _SCHEMA:
        db.execute(sql)
    reader = _source_reader(db, {})
    parents, mappings, reasons = Counter(), Counter(), Counter()
    with rdBase.BlockLogs():
        inputs = _inputs(db)
        candidates, stats = _locate(db, inputs[1], inputs[-1])
        for parent in inputs[3]:
            rows = list(_matches(db, parent, candidates.get(parent, ()), inputs, reader))
            decision, detail = _summary(rows)
            db.execute("INSERT INTO finite_inverse VALUES(?,?,?)", (parent, decision, dump(detail)))
            db.executemany("INSERT INTO finite_inverse_match VALUES(?,?,?,?,?,?,?,?)",
                           [(*row[:-1], dump(row[-1])) for row in rows])
            parents[decision] += 1
            mappings.update(r[4] for r in rows)
            reasons.update(r[-1]["reason"] for r in rows)
    return dict(**stats, reviewed=sum(parents.values()), decisions=dict(parents),
                mappings=dict(mappings), reasons=dict(reasons))
