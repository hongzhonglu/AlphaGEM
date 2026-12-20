"""Reassess all previously unlabelled ionic children, independently of parent labels."""
from collections import Counter, defaultdict
import json
from pathlib import Path

from rdkit import rdBase

from . import agd_acid_scope as acid, agd_broad_scope as broad, agd_direct_scope as direct
from . import agd_clause_class, agd_clause_graph as graph, agd_clause_kegg, agd_clause_sources
from .agd_clause_repeat import PINS_REPEAT


def _barriers(db, entries, parents):
    adverse = broad._adverse(db)
    for rid, ec, reason in db.execute("""SELECT equation_id,ec,decision FROM original_locant WHERE withheld
            UNION SELECT equation_id,ec,'scope_conflict' FROM annotation_lookup WHERE scope_conflict
            UNION SELECT equation_id,ec,'contradicted' FROM annotation_lookup
            WHERE instr(evidence,',r9_contradicted')>0"""):
        adverse[rid, ec].add(reason)
    by_id = defaultdict(dict)
    for (rid, ec), states in adverse.items():
        if states:
            by_id[rid][ec] = sorted(states)
    blocks = defaultdict(dict)
    for rid, target in entries.items():
        if problem := broad._verify(target):
            raise ValueError("Invalid registered child: " + problem)
        for p in [rid, *parents[rid]]:
            for ec, states in by_id[p].items():
                blocks[rid, ec][p] = states
    return blocks


def _align(row, molecules, target):
    source = [dict(mid=m, role=role, q=q, **{k: molecules[m][k] for k in (
        "formula", "charge", "graph", "inchikey", "issue", "receipt", "reactions")}) for m, role, q in row["terms"]]
    if row["issue"]:
        return row["issue"], source, None
    if any(t["issue"] for t in source):
        return "unresolved_molecule", source, None
    if not target:
        return "no_verified_instance", source, None
    proof = graph.align(source, target["terms"], graph.published_slot)
    return "aligned" if proof else "different_complete_column", source, proof


def _decide(ec, code, rid, row, detail, hierarchy, context, blocks, candidates, entries):
    definitions, clauses, notes, links, versions = context
    if detail["alignment"] != "aligned":
        return detail["alignment"]
    if (direct._resolve(definitions, ec) != (ec, "current") or ec.startswith("7.")
            or ec not in links.get(code, ()) or versions.get(code, "confirmed") != "confirmed"
            or hierarchy["issue"] or hierarchy["code"] != code or hierarchy["ec"] != ec):
        return "unverified_current_ec_link"
    if blocks.get((rid, ec)):
        detail.update(adverse=blocks[rid, ec])
        return "prior_counterevidence"
    if direct._negative_scope(notes.get(ec, "")):
        return "negative_scope_note"
    if hierarchy["role"] == "step":
        return "partial_step"
    if hierarchy["role"] == "other":
        return "other_activity"
    related = {k: v for k, v in candidates.items() if k[:2] == (rid, ec)}
    detail["comparisons"] = {k[2]: v[0] for k, v in related.items()}
    accepted = [key for key, v in related.items() if v[0] == "registered"]
    if len(accepted) > 1:
        return "competing_main_clauses"
    if accepted:
        detail["activity"] = accepted[0][2]
        return "confirmed_main_clause"
    if hierarchy["relation"] == hierarchy["role"] == "child":
        from .agd_clause_member import decide

        state, record = decide(ec, clauses.get(ec, ()), detail["terms"], entries[rid]["terms"], hierarchy)
        detail["membership"] = record
        if state == "registered":
            if related:
                return "competing_direct_scope"
            candidates[rid, ec, code] = state, dict(
                parents=[detail["parent"]], parent_ec_transfer=False, source="KEGG", accession=code,
                chemical_key=entries[rid]["chemical_key"], basis="verified_hierarchy_member",
                proof=record, equation=row["equation"], source_terms=detail["terms"], hierarchy=hierarchy,
                alignment=detail["proof"], ready=False, represented_by=[], assay_direction=None, flux_transfer=False)
            detail["activity"] = code
            return "confirmed_hierarchy_member"
        return state
    return "different_primary_column" if related else "no_matching_main_clause"


def _archive(db, entries, stock, candidates, context, blocks):
    equations, molecules, classes = stock
    decisions = {}
    for parent, child, raw in db.execute("""SELECT o.parent,a.child,o.detail FROM acid_original o
            LEFT JOIN acid_added a USING(parent) WHERE json_extract(o.detail,'$.ledger.preferred')
            LIKE 'keggR:%' ORDER BY 1"""):
        code = json.loads(raw)["ledger"]["preferred"].split(":")[1]
        row = equations[code]
        state, terms, proof = _align(row, molecules, entries.get(child))
        item = dict(parent=parent, equation=row, alignment=state, terms=terms, proof=proof)
        for ec in row["complete_ec"] or [""]:
            detail = dict(item)
            if ec:
                hierarchy = classes[code, ec]
                detail["classification"] = hierarchy
                verdict = _decide(ec, code, child, row, detail, hierarchy, context, blocks, candidates, entries)
            else:
                verdict = "incomplete_ec" if row["ec"] else "missing_ec"
            decisions[parent, code, ec] = child, verdict, detail
    if ({(c, e) for p, c, e in decisions if e} != classes.keys()
            or {c for p, c, e in decisions} != equations.keys()):
        raise ValueError("Incomplete KEGG review")
    return decisions


def _resolve(db, entries, nodes, sides, candidates, decisions):
    # Each deposited fixed equation is an independent check. A parent EC
    # alone never promotes a child, and a failed direct cross-link is retained.
    evidence = defaultdict(list)
    for (_, code, ec), (rid, status, info) in decisions.items():
        if rid and ec:
            evidence[rid, ec].append((code, status, info))
    for key, (state, detail) in candidates.items():
        rid, ec, _ = key
        if state != "registered":
            continue
        reviews = evidence.get(key[:2], ())
        if len(reviews) > 1:
            detail["crosschecks"] = sorted((code, state) for code, state, _ in reviews)
            candidates[key] = "multiple_source_columns", detail
        elif reviews:
            (code, status, audit), = reviews
            detail.update(kegg=code, crosscheck=status)
            if not status.startswith("confirmed_") or audit["activity"] != key[2]:
                candidates[key] = "publisher_disagreement", detail
    # Need the earlier retrieval rows for the ECs supported by these trials.
    combined = dict(entries)
    previous = acid._previous(db, nodes, combined, candidates, column_index=graph.index)
    broad._resolve(candidates, combined, previous, sides, column_index=graph.index, equivalent=graph.equivalent)
    for _, info in candidates.values():
        for item in info.get("equivalence_proof", {}).values():
            if item["cohort"] == "r20":
                item["cohort"] = "r23"


def review(root, db):
    root = Path(root)
    pins = {path: direct._PINS_EXTRA[path] for path in (
        direct._ENZYME, direct._CHEBI, direct._SPROT, direct._AUDIT_FILE, direct._KEGG)}
    text = direct._read(root, direct._ENZYME, pins[direct._ENZYME]).decode()
    context = (direct._definitions(text), direct._clauses(text), dict(direct._notes(text)),
               direct._links(root), dict(db.execute("SELECT accession,decision FROM variant_kegg")))
    with rdBase.BlockLogs():
        nodes, entries, parents, _, _, _, sides = acid._inventory(db)
        blocks = _barriers(db, entries, parents)
        equations, molecules, kg = agd_clause_kegg.load(root, db)
        classes, hierarchy = agd_clause_class.load(root, equations)
        candidates, search = agd_clause_sources.compare_all(root, db, entries, parents, context, blocks)
        decisions = _archive(db, entries, (equations, molecules, classes), candidates, context, blocks)
        _resolve(db, entries, nodes, sides, candidates, decisions)
    summary = dict(reviewed=len(entries), search=search, kegg=kg, hierarchy=hierarchy,
                   trials=dict(Counter(v[0] for v in candidates.values())),
                   classification=dict(Counter(v[1] for v in decisions.values())),
                   sha256={**pins, **PINS_REPEAT, **kg["sha256"], **hierarchy["sha256"]})
    return decisions, candidates, summary
