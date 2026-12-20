"""Audit R20 unlabelled strict equations against current complete primary clauses.

A skeleton indexes work; it never authorizes a label. Do not assign a physical
direction, infer substrate preference, change a graph, or reopen a bound.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path

from rdkit import rdBase

from . import agd_direct_scope as direct
from .agd_formula_join import balance, signature
from .agd_replay_descriptors import conflict
from .agd_replay_ec import _MARKED
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump


_SCHEMA = (
    """CREATE TABLE broad_gap(equation_id TEXT PRIMARY KEY REFERENCES direct_outcome,
            decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE broad_scope(equation_id TEXT REFERENCES broad_gap,
            ec TEXT,accession TEXT,decision TEXT NOT NULL,
            detail TEXT NOT NULL CHECK(json_valid(detail)),
            PRIMARY KEY(equation_id,ec,accession)) WITHOUT ROWID""",
)


def _scoped_slots(rid, terms, nodes, changes):
    """Use (equation, metabolite) as the repair key, including for shared IDs."""
    rows = []
    for m, role, q in terms:
        graph, f, z, name = nodes[m]
        graph = changes.get((rid, m), graph)
        rows.append(dict(mid=m, role=role, q=q, graph=graph, formula=f, charge=z, name=name))
    return rows


def _transport(rows):
    totals = Counter()
    for row in rows:
        totals[row["graph"]] += Fraction(row["q"])
    if any(totals.values()):
        return "coupled_transport_review"
    return "single_solute_relocation" if len(totals) == 1 else "multi_solute_relocation"


@lru_cache(None)
def _skeleton(graph):
    if graph == "[H+]":
        return ""
    key = direct._key(graph) if graph else ""
    return key.partition("-")[0] or None


def _index(slots):
    """Ignore H+ and invert only a complete signed column. Never omit unknowns."""
    terms = []
    for graph, q in slots:
        label = _skeleton(graph)
        if label is None:
            return None
        if label:
            terms.append((label, Fraction(q)))
    if not terms:
        return None
    return min(tuple(sorted((key, q * s) for key, q in terms)) for s in (-1, 1))


def _ledger(db):
    nodes = {m: (g, f, z, name) for m, name, f, z, g in db.execute("SELECT * FROM finite_compound")}
    changes = {(r, m): g for r, m, g in db.execute("SELECT * FROM direct_repair")}
    receipts = {r: json.loads(d) for r, d in db.execute("SELECT parent,detail FROM direct_receipt")}
    if changes != {(r, m): g for r, d in receipts.items() for m, g in d["changes"].items()}:
        raise ValueError("Changed equation-scoped repairs")
    all_rows, buckets, transport, previous = {}, defaultdict(set), {}, defaultdict(set)
    seen = set()
    for rid, part, kind, raw, key, ready, ec, handoff, info in db.execute("""
            SELECT e.id,e.partition,e.kind,e.terms,e.chemical_key,e.ez_ready,o.ec,o.handoff,o.detail
            FROM replay_equation e JOIN direct_outcome o USING(id)
            WHERE e.strict_structure AND o.strict_structure AND (o.ec='' OR o.handoff) ORDER BY 1"""):
        rows = _scoped_slots(rid, json.loads(raw), nodes, changes)
        if rid in receipts:
            applied = [[x["mid"], x["role"], x["q"], x["graph"]] for x in rows]
            if sorted(applied) != sorted(receipts[rid]["terms"]):
                raise ValueError("Inconsistent signed repair: " + rid)
        if not ec:
            seen.add(rid)
        if part == "transport":
            if ec:
                raise ValueError("Transport is not a ligand handoff")
            transport[rid] = _transport(rows)
            continue
        if part != "metabolic" or any(t["role"] != 0 for t in rows):
            raise ValueError("Unexpected metabolic roles: " + rid)
        idx = _index((v["graph"], v["q"]) for v in rows)
        all_rows[rid] = dict(terms=rows, chemical_key=key, partition=part, kind=kind,
                             ez_ready=bool(ready), assay_direction=None, flux_transfer=False)
        if not idx:
            continue
        if not ec:
            buckets[idx].add(rid)
        else:
            labels = json.loads(info)["handoff_ec"]
            if not labels or not handoff or not ready or not set(labels) <= set(ec.split(";")):
                raise ValueError("Inconsistent previous labels: " + rid)
            for label in labels:
                previous[label, idx].add(rid)
    if seen != {r for r, in db.execute("SELECT id FROM direct_outcome WHERE strict_structure AND ec=''")}:
        raise ValueError("Inconsistent R20 cohort")
    return all_rows, buckets, transport, previous, seen, changes


def _partial(slots):
    return Counter((_skeleton(g), Fraction(q)) for g, q in slots if g != "[H+]")


def _repeat_indices(graphs, count, buckets):
    """Only coarse matches to the fixed slots. R20 still proves both repeat lengths."""
    wanted = _partial(graphs)
    for idx in buckets:
        if len(idx) != sum(wanted.values()) + count:
            continue
        if any(wanted <= Counter((key, s * q) for key, q in idx) for s in (1, -1)):
            yield idx


def _candidates(db, definitions, clauses, buckets, polymers):
    sources = {m: json.loads(p) for m, p in db.execute(
        "SELECT accession,packet FROM annotation_molecule WHERE source='Rhea'")}
    reasons = Counter()
    hits = set()
    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND json_array_length(packet,'$.ec')>0 ORDER BY accession"""):
        packet = json.loads(raw)
        if packet["status"] != "Approved" or packet["transport"] or packet["issue"]:
            reasons["not_current_ordinary"] += 1
            continue
        labels = [ec for ec in packet["ec"] if direct._resolve(definitions, ec) == (ec, "current")
                  and not ec.startswith("7.") and packet["equation"] in clauses.get(ec, ())]
        if not labels:
            reasons["no_confirmed_main_clause"] += 1
            continue
        fixed, repeats = [], []
        for m, role, q in packet["terms"]:
            if role != "0":
                break
            if m in polymers:
                repeats.append(m)
                continue
            node = sources.get(m)
            if not node or not node.get("smiles") or _skeleton(node["smiles"]) is None:
                break
            if (m == "CHEBI:15378") != (node["smiles"] == "[H+]"):
                raise ValueError("Mismatched free proton: " + m)
            fixed.append((node["smiles"], q))
        else:
            if not repeats:
                keys = [_index(fixed)]
            elif len(repeats) == 2:
                keys = list(_repeat_indices(fixed, len(repeats), buckets))
            else:
                reasons["unsupported_repeat"] += 1
                continue
            matched = {rid for key in keys for rid in buckets.get(key, ())}
            for rid in matched:
                for ec in labels:
                    hits.add((rid, ec, code))
            reasons["indexed" if matched else "no_target_key"] += 1
            continue
        reasons["unresolved_publisher_drawing"] += 1
    return sorted(hits), dict(reasons)


def _verify(target):
    terms = target["terms"]
    if any(direct._strict(t["graph"], t["formula"], t["charge"]) != t["graph"] for t in terms):
        return "source_check_not_strict"
    sig = signature([(t["graph"], t["role"], Fraction(t["q"])) for t in terms])
    if (not sig or _encode_key(sig) != target["chemical_key"]
            or balance([(t["formula"], t["charge"], Fraction(t["q"])) for t in terms])):
        raise ValueError("Signed registered equation changed")
    if any(_MARKED.search(v["name"] or "") or conflict(v["name"], v["graph"], v["graph"])
           for v in terms):
        return "conflicting_target_description"
    return ""


def _adverse(db):
    blocked = defaultdict(set)
    for rid, ec, reason in db.execute("""
        SELECT equation_id,ec,decision FROM reconcile_ec
          WHERE decision IN ('contradicted','disputed_primary','different_principal_equation')
        UNION SELECT equation_id,ec,reason FROM r7_ec_exception
        UNION SELECT equation_id,ec,decision FROM replay_ec WHERE decision IN
            ('descriptor_conflict','negative_publisher_note','unverified_or_different_redox_pair')
        UNION SELECT equation_id,ec,decision FROM position_scope WHERE withheld"""):
        blocked[rid, ec].add(reason)
    return blocked


def _review(db, hits, primary, all_rows, records, notes):
    adverse, results = _adverse(db), {}
    ontology, polymers, context = records
    parents = defaultdict(set)
    for parent, child in db.execute("SELECT parent,child FROM replay_active_instance"):
        parents[child].add(parent)
    for rid, ec, code in hits:
        row, target = primary[code], all_rows[rid]
        comments = notes.get(ec, "")
        info = dict(equation=row["equation"], comments=comments, source="Rhea", accession=code,
                    chemical_key=target["chemical_key"], enzyme_specificity_inferred=False,
                    assay_direction=None, flux_transfer=False, represented_by=[], ready=False)
        vetoes = {k: sorted(adverse[k, ec]) for k in sorted({rid} | parents[rid]) if adverse.get((k, ec))}
        if vetoes:
            info.update(adverse=vetoes)
            verdict = "prior_counterevidence"
        elif any(_MARKED.search(p["name"] or "") for p in row["participants"]):
            verdict = "marked_source"
        elif issue := _verify(target):
            verdict = issue
        else:
            verdict = direct._review(db, row, ec, target, (ontology, polymers, comments, context), info)
        results[rid, ec, code] = verdict, info
    return results


def _equivalence(a, b):
    return direct._unique_pairs(
        direct._nonproton(a["terms"]), direct._nonproton(b["terms"]),
        lambda x, y: direct._chemical_form(x["graph"], y["graph"])
        or direct._guanidinium(x["graph"], y["graph"])
        or direct._guanidinium(y["graph"], x["graph"]))


def _resolve(results, all_rows, previous, sides, *, column_index=None, equivalent=_equivalence):
    """Choose a representative only among same-EC, independently usable columns."""
    groups = defaultdict(list)
    for key, (decision, _) in results.items():
        if decision == "registered":
            groups[key[:2]].append(key)
    current = defaultdict(set)
    for (rid, ec), keys in sorted(groups.items()):
        if len(keys) != 1:
            for key in keys:
                results[key] = "competing_main_clauses", results[key][1]
            continue
        key, = keys
        _, info = results[key]
        target = all_rows[rid]
        idx = (column_index(target["terms"]) if column_index else
               _index((t["graph"], t["q"]) for t in target["terms"]))
        existing = previous.get((ec, idx), set())
        matched = {}
        for other in sorted(existing | current[ec, idx]):
            proof = equivalent(all_rows[other], target)
            if proof:
                matched[other] = dict(proof=proof, terms=all_rows[other]["terms"],
                                      cohort="r20" if other in existing else "same_batch")
        roles = sides[rid]
        if set(roles) != {"negative", "positive"}:
            raise ValueError("Missing signed side: " + rid)
        for side, record in roles.items():
            slots = [[s["mid"], s["role"], s["q"]] for s in target["terms"]
                     if (Fraction(s["q"]) < 0) == (side == "negative")]
            if (sorted(record["terms"]) != sorted(slots) or not record["strict_structure"]
                    or record["assay_direction"] is not None):
                raise ValueError("Changed side: " + rid)
        ready = target["ez_ready"] and not matched and any(
            item["status"] == "materials_ready" for item in roles.values())
        if ready:
            current[ec, idx].add(rid)
        info.update(ready=bool(ready), represented_by=sorted(matched), equivalence_proof=matched,
                    target=target, active_side=roles)
    return results


def audit(root, db):
    """Append the complete R21 evidence and gap ledgers; no model edits."""
    root, pins = Path(root), dict(direct._PINS_EXTRA)
    text = direct._read(root, direct._ENZYME, pins[direct._ENZYME]).decode()
    definitions, clauses, notes = direct._definitions(text), direct._clauses(text), dict(direct._notes(text))
    with rdBase.BlockLogs():
        all_rows, buckets, transport, previous, seen, repairs = _ledger(db)
        polymers = direct._polymers(root, pins)
        hits, summary = _candidates(db, definitions, clauses, buckets, polymers)
        primary, _ = direct._originals(root, db, {a for r, e, a in hits})
        wanted = {p["accession"] for record in primary.values() for p in record["participants"]}
        wanted.update(p["chebi_accession"] for p in polymers.values())
        mids = {s["mid"] for rid, _, _ in hits for s in all_rows[rid]["terms"]}
        for m, raw in db.execute("SELECT id,annotations FROM metabolite"):
            if m in mids:
                wanted.update(json.loads(raw)["cross_references"].get("chebi", ()))
        ontology = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), wanted)
        context = definitions, direct._links(root), dict(db.execute("SELECT accession,decision FROM variant_kegg"))
        results = _review(db, hits, primary, all_rows, (ontology, polymers, context), notes)
        sides = defaultdict(dict)
        for rid, side, status, data in db.execute("SELECT * FROM direct_active_side"):
            if rid in seen and rid not in transport:
                sides[rid][side] = dict(status=status, **json.loads(data))
        _resolve(results, all_rows, previous, sides)
    checks, labels, ready = defaultdict(Counter), defaultdict(set), defaultdict(set)
    for (rid, ec, code), (decision, info) in results.items():
        checks[rid][decision] += 1
        if decision == "registered":
            labels[rid].add(ec)
            if info["ready"]:
                ready[rid].add(ec)
    gaps = []
    scoped = defaultdict(list)
    for rid, m in repairs:
        scoped[rid].append(m)
    for rid in sorted(seen):
        decision = ("registered" if rid in labels else transport.get(rid)
                    or ("comparisons_rejected" if rid in checks else "no_current_primary_key"))
        detail = dict(checks=dict(checks.get(rid, {})), labels=sorted(labels.get(rid, ())),
                      handoff_ec=sorted(ready.get(rid, ())), scoped_repairs=sorted(scoped[rid]))
        gaps.append((rid, decision, dump(detail)))
    for sql in _SCHEMA:
        db.execute(sql)
    db.executemany("INSERT INTO broad_gap VALUES(?,?,?)", gaps)
    db.executemany("INSERT INTO broad_scope VALUES(?,?,?,?,?)",
                   ((*key, decision, dump(info)) for key, (decision, info) in results.items()))
    return dict(reviewed=len(gaps), comparisons=len(hits), sources=summary,
                decisions=dict(Counter(v[0] for v in results.values())),
                gaps=dict(Counter(row[1] for row in gaps)), registered_equations=len(labels),
                registered=sum(map(len, labels.values())), new_handoffs=sum(map(len, ready.values())),
                sha256=pins)
