"""R20: scoped structure repairs. Do not globally edit a shared AGD compound."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_expand_sides import _check, _classify, _currency
from .agd_expand_witness import _strict
from .agd_formula_join import balance
from .agd_ionic_assignments import _signature
from .agd_union_prepare import dump


def _verify(db, parent, info, currency):
    """Require the original signed slots, unchanged composition, and a screened R11 drawing."""
    ordinal, key, proof = info
    row = db.execute("""SELECT coalesce(r.terms,o.terms),w.assignment_id,s.coupling
        FROM witness_origin w LEFT JOIN replay_origin o USING(parent,ordinal)
        LEFT JOIN witness_retry r USING(parent,ordinal)
        JOIN (SELECT parent,json_extract(detail,'$.coupling') AS coupling FROM replay_space) s USING(parent)
        WHERE parent=? AND ordinal=?""", (parent, ordinal)).fetchone()
    terms = proof["terms"]
    if (not row or row[2] or sorted(json.loads(row[0])) != sorted(terms)
            or not _signature(terms) or _signature(terms)[:2] != (row[1], key)):
        raise ValueError("Drawing differs from screened address: " + parent)
    current = db.execute("""SELECT structure,strict_structure,children,partition FROM cross_outcome
                            WHERE id=?""", (parent,)).fetchone()
    if not current or current[1] or current[2]:
        raise ValueError("Not an unresolved parent: " + parent)
    if proof.get("match") == "reversible_ionic":
        if (proof["replay_chemical_key"] != key or len({k for m, k, q, g in terms}) != 1
                or any(not v["forward"]["delta"] or v["forward"]["delta"] != -v["reverse"]["delta"]
                       for v in proof["proofs"].values())):
            raise ValueError("Missing reversible local proton mapping: " + parent)
        # Use the published zwitterion for the original signed coefficients.
        # The replayed phosphate has its own key and a different H+ count.
        terms = proof["original_terms"]
        if _signature(terms)[1] != proof["source_chemical_key"]:
            raise ValueError("Inconsistent source charge form: " + parent)
    return _repair(db, parent, terms, current[3], currency)


def _repair(db, parent, terms, partition, currency):
    """Verify a source drawing against the unmodified signed original."""
    graphs = {}
    for m, role, q, graph in terms:
        if graphs.setdefault(m, graph) != graph:
            raise ValueError("Multiple drawings for the same solute")
    ledger, slots, changed, checks = [], [], {}, {}
    sides = {"negative": [], "positive": []}
    for mid, role, q, f, z, old in db.execute("""SELECT t.mid,t.role,t.q,c.formula,c.charge,c.smiles
            FROM annotation_term t JOIN finite_compound c ON t.mid=c.id
            WHERE t.equation_id=? ORDER BY t.slot""", (parent,)):
        graph = graphs[mid]
        if not graph or _strict(graph, f, z) != graph:
            raise ValueError("Non-strict repair: " + mid)
        if graph != old:
            changed[mid] = graph
        checks[mid] = _check(graph, f, z, currency)
        ledger.append((f, z, Fraction(q)))
        slots.append([mid, role, q, graph])
        sides["negative" if Fraction(q) < 0 else "positive"].append([mid, role, q])
    if not changed or sorted(slots) != sorted(terms) or balance(ledger):
        raise ValueError("Repaired drawing changes signed slots: " + parent)
    return changed, [(side, *_classify(rows, checks, partition)) for side, rows in sides.items()], slots


def _create(db):
    for sql in (
        """CREATE TABLE direct_receipt(
            parent TEXT PRIMARY KEY REFERENCES annotation_equation,
            ordinal INTEGER NOT NULL,chemical_key TEXT UNIQUE NOT NULL,
            detail TEXT NOT NULL CHECK(json_valid(detail)),
            FOREIGN KEY(parent,ordinal) REFERENCES witness_origin) WITHOUT ROWID""",
        """CREATE TABLE direct_repair(
            equation_id TEXT REFERENCES direct_receipt,mid TEXT REFERENCES annotation_compound,
            graph TEXT NOT NULL CHECK(graph!=''),PRIMARY KEY(equation_id,mid)) WITHOUT ROWID""",
        """CREATE TABLE direct_side(equation_id TEXT REFERENCES direct_receipt,side TEXT,status TEXT NOT NULL,
            detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,side)) WITHOUT ROWID""",
        """CREATE VIEW direct_active_side AS SELECT p.* FROM finite_active_side p
            WHERE NOT EXISTS(SELECT 1 FROM direct_receipt r WHERE p.equation_id=r.parent)
            UNION ALL SELECT * FROM direct_side""",
        """CREATE TABLE direct_added(
            parent TEXT REFERENCES annotation_equation,child TEXT REFERENCES annotation_equation,
            relation TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
            proof TEXT NOT NULL CHECK(json_valid(proof)),PRIMARY KEY(parent,child),
            CHECK(parent!=child)) WITHOUT ROWID""",
        """CREATE TABLE direct_label(equation_id TEXT REFERENCES annotation_equation,ec TEXT,
            ready INTEGER NOT NULL CHECK(ready IN (0,1)),evidence TEXT NOT NULL,
            PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""",
    ):
        db.execute(sql)


def _receipt(db):
    seen = defaultdict(list)
    children = defaultdict(list)
    for table in ("direct_original", "direct_parent"):
        for p, i, src, code, key, child, state, subs, raw in db.execute(f"""
                SELECT parent,ordinal,source,accession,chemical_key,child,decision,substitutions,detail
                FROM {table} WHERE decision IN ('verified_drawing','registered') ORDER BY 1,2,3,4"""):
            proof = json.loads(raw)
            if not proof["terms"] or not key or type(i) is not int:
                raise ValueError("Missing source receipt: " + p)
            receipt = dict(source=src, accession=code, table=table, ordinal=i)
            if state == "registered":
                if not child or not json.loads(subs):
                    raise ValueError("Missing registered child: " + p)
                children[p, child].append((i, key, proof, subs, receipt))
            else:
                if child is not None:
                    raise ValueError("An original cannot substitute for a child: " + p)
                seen[p].append((i, key, proof, receipt))
    currency = _currency(db)
    for p, entries in sorted(seen.items()):
        i, key, proof, _ = entries[0]
        if (any(r[:2] != (i, key) or sorted(r[2]["terms"]) != sorted(proof["terms"]) for r in entries)
                or db.execute("SELECT 1 FROM replay_equation WHERE strict_structure AND chemical_key=?",
                              (key,)).fetchone()):
            raise ValueError("Ambiguous or previously registered original: " + p)
        edits, sides, slots = _verify(db, p, (i, key, proof), currency)
        registered_key = _signature(slots)[1]
        if (any(e[2].get("source_chemical_key", key) != registered_key for e in entries)
                or db.execute("SELECT 1 FROM replay_equation WHERE strict_structure AND chemical_key=?",
                              (registered_key,)).fetchone()):
            raise ValueError("Inconsistent or already registered source form: " + p)
        evidence = dict(terms=slots, replay_terms=proof["terms"], replay_key=key,
                        originals=[r[-1] for r in entries], changes=edits)
        db.execute("INSERT INTO direct_receipt VALUES(?,?,?,?)", (p, i, registered_key, dump(evidence)))
        db.executemany("INSERT INTO direct_repair VALUES(?,?,?)", ((p, m, g) for m, g in sorted(edits.items())))
        for side, state, detail in sides:
            if not detail["strict_structure"]:
                raise ValueError("Non-strict side: " + p)
            db.execute("INSERT INTO direct_side VALUES(?,?,?,?)", (p, side, state, dump(detail)))
    for (p, c), entries in sorted(children.items()):
        i, key, proof, subs, _ = entries[0]
        if (p in seen or any((a, k, s) != (i, key, subs) for a, k, _, s, _ in entries)
                or not db.execute("""SELECT 1 FROM replay_equation a JOIN replay_equation b
                    ON a.partition=b.partition LEFT JOIN direct_receipt r ON b.id=r.parent
                    WHERE a.id=? AND b.id=? AND coalesce(r.chemical_key,b.chemical_key)=?
                    AND (b.strict_structure OR r.parent IS NOT NULL)""", (p, c, key)).fetchone()):
            raise ValueError("Ambiguous or invalid child: " + p)
        _verify(db, p, (i, key, proof), currency)
        evidence = dict(terms=proof["terms"], originals=[r[-1] for r in entries], ordinal=i, chemical_key=key)
        db.execute("INSERT INTO direct_added VALUES(?,?,?,?,?)", (p, c, "r20_original", subs, dump(evidence)))


def _labels(db):
    candidates = defaultdict(list)
    for rid, source, code, ec, raw in db.execute("""SELECT equation_id,source,accession,ec,detail
            FROM direct_scope WHERE decision='registered' ORDER BY 1,2,3,4"""):
        candidates[rid, ec].append(json.loads(raw))
    for (rid, ec), proofs in sorted(candidates.items()):
        item = db.execute("""SELECT o.ec,o.strict_structure,o.partition,e.ez_ready,o.handoff
                FROM cross_outcome o JOIN replay_equation e USING(id) WHERE id=?""", (rid,)).fetchone()
        if (not item or item[0] or not item[1] or item[4] or not ec
                or db.execute("SELECT 1 FROM annotation_lookup WHERE equation_id=?", (rid,)).fetchone()):
            raise ValueError("Not an unlabelled strict equation: " + rid)
        roles = list(db.execute("SELECT status FROM finite_active_side WHERE equation_id=?", (rid,)))
        if len(roles) != 2:
            raise ValueError("Missing signed side: " + rid)
        equivalent = sorted({t for proof in proofs for t in proof["represented_by"]})
        for target in equivalent:
            if not db.execute("""SELECT 1 FROM annotation_lookup WHERE equation_id=? AND ec=?
                    AND strict_structure AND ez_ready AND NOT scope_conflict AND NOT unverified_only""",
                              (target, ec)).fetchone():
                raise ValueError("Missing eligible counterpart: " + target)
        if (item[2] == "transport") != ec.startswith("7."):
            raise ValueError("Mismatched functional partition")
        ready = (item[2] == "metabolic" and item[3] and not equivalent
                 and any(v == "materials_ready" for v, in roles))
        bases = sorted({proof["basis"] for proof in proofs})
        db.execute("INSERT INTO direct_label VALUES(?,?,?,?)",
                   (rid, ec, int(ready), dump(dict(represented_by=equivalent, receipts=len(proofs),
                                                  bases=bases, direct="direct_main_clause" in bases))))


def _project(db, *, layer="direct"):
    if layer not in ("direct", "broad"):
        raise ValueError("Unknown evidence layer")
    revision = "r20" if layer == "direct" else "r21"
    for view in ("replay_active_instance", "annotation_lookup", "replay_equation"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        prefix = "CREATE VIEW " + view + " AS"
        if not sql.startswith(prefix):
            raise ValueError("Unrecognized R19 view: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(prefix, f"CREATE VIEW {layer}_prior_" + view + " AS", 1))
    db.execute(f"""CREATE VIEW replay_active_instance AS SELECT * FROM {layer}_prior_replay_active_instance
                UNION ALL SELECT * FROM {layer}_added""")
    db.execute(f"""CREATE VIEW replay_equation AS
        SELECT e.id,e.name,e.partition,e.kind,e.terms,
          (o.parent IS NOT NULL OR e.strict_structure) AS strict_structure,
          CASE WHEN o.parent IS NOT NULL THEN 0
               WHEN l.equation_id IS NOT NULL THEN l.ready ELSE e.ez_ready END AS ez_ready,
          e.flux_id,coalesce(o.chemical_key,e.chemical_key) AS chemical_key
        FROM {layer}_prior_replay_equation e LEFT JOIN {layer}_receipt o ON e.id=o.parent
        LEFT JOIN (SELECT equation_id,max(ready) ready FROM {layer}_label GROUP BY equation_id) l
          ON e.id=l.equation_id""")
    db.execute(f"""CREATE VIEW annotation_lookup AS
        SELECT a.ec,a.equation_id,a.name,a.partition,a.kind,
          (o.parent IS NOT NULL OR a.strict_structure) AS strict_structure,
          a.ez_ready,a.flux_id,a.terms,a.evidence,a.inherited_only,a.unverified_only,a.scope_conflict
        FROM {layer}_prior_annotation_lookup a LEFT JOIN {layer}_receipt o ON a.equation_id=o.parent
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
          e.terms,CASE WHEN json_extract(l.evidence,'$.direct') THEN '{revision}_main_clause'
                       ELSE '{revision}_verified_member' END,NOT json_extract(l.evidence,'$.direct'),0,0
        FROM {layer}_label l JOIN replay_equation e ON e.id=l.equation_id""")
    inventory, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_inventory'").fetchone()
    anchor = "UNION SELECT equation_id FROM domain_supplement"
    if inventory.count(anchor) != 1:
        raise ValueError("Unrecognized inventory")
    db.execute("DROP VIEW annotation_inventory")
    db.execute(inventory.replace(anchor, anchor + f" UNION SELECT equation_id FROM {layer}_label "
                                              "WHERE json_extract(evidence,'$.direct')"))
    if layer != "direct":
        return
    db.execute("""CREATE VIEW direct_source AS SELECT * FROM cross_source
        UNION ALL SELECT b.accession,b.child,b.detail,a.decision AS previous FROM direct_xml b
        JOIN annotation_source a USING(accession) WHERE a.source='BiGG' AND a.equation_id IS NULL
        AND b.decision='exact_column'""")


def _outcomes(db):
    db.execute("""CREATE TABLE direct_outcome(
        id TEXT PRIMARY KEY REFERENCES annotation_equation,name TEXT NOT NULL,kind TEXT NOT NULL,
        partition TEXT NOT NULL,structure TEXT NOT NULL,strict_structure INTEGER NOT NULL,
        ec TEXT NOT NULL,ec_decision TEXT NOT NULL,handoff INTEGER NOT NULL,
        children INTEGER NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        CHECK(handoff IN (0,1) AND strict_structure IN (0,1) AND children>=0),
        CHECK(NOT handoff OR (ec!='' AND strict_structure AND partition='metabolic'))) WITHOUT ROWID""")
    reviewed, added, labels = defaultdict(Counter), defaultdict(list), defaultdict(dict)
    for p, ec, status in db.execute("SELECT equation_id,ec,decision FROM direct_scope"):
        reviewed[p][status] += 1
    for p, ec, ready, raw in db.execute("SELECT * FROM direct_label ORDER BY 1,2"):
        labels[p][ec] = dict(ready=bool(ready), **json.loads(raw))
    for p, c, raw in db.execute("SELECT parent,child,proof FROM direct_added ORDER BY 1,2"):
        added[p].append(dict(child=c, ordinal=json.loads(raw)["ordinal"]))
    originals = {p: dict(ordinal=i, chemical_key=k, **json.loads(raw)) for p, i, k, raw in db.execute(
        "SELECT * FROM direct_receipt")}
    states, gaps, recovered = Counter(), Counter(), Counter()
    for row in db.execute("SELECT * FROM cross_outcome ORDER BY id"):
        rid, name, kind, part, state, strict, ec, reason, ready, count, raw = row
        info = json.loads(raw)
        if rid in reviewed:
            info["direct_scope"] = dict(reviewed[rid])
        if rid in labels:
            ec = ";".join(labels[rid])
            pairs = [e for e, d in labels[rid].items() if d["ready"]]
            reason = ("current_in_scope" if all(d["direct"] for d in labels[rid].values()) else "verified_member")
            ready = int(bool(pairs))
            hold = ("ready_for_preparation" if ready else "separate_transport" if part == "transport"
                    else "represented_ionic_form" if all(d["represented_by"] for d in labels[rid].values())
                    else "specific_scope_unconfirmed")
            info.update(direct_labels=labels[rid], prior_ec_review=row[7], handoff_ec=pairs,
                        lookup_ec=ec, handoff_reason=hold)
        if rid in added:
            info.update(prior_r19_structure=state, direct_registered=added[rid])
            state, count = "registered_instances", len(added[rid])
            if not ec and reason == "incomplete_structure":
                reason = "registered_child_without_primary_ec"
        if rid in originals:
            if not ec and reason == "incomplete_structure":
                reason = "verified_structure_without_primary_ec"
            hold = ("separate_transport" if part == "transport" else
                    "specific_scope_unconfirmed" if ec else "no_in_scope_ec")
            info = dict(prior_r19=info, direct_original=originals[rid], handoff_ec=[],
                        lookup_ec=info["lookup_ec"], handoff_reason=hold)
            state, strict = "verified_original_drawing", 1
        if rid in added or rid in originals:
            recovered["with_ec" if ec else "without_ec"] += 1
        states[state] += 1
        if not strict and not count:
            gaps[state] += 1
        db.execute("INSERT INTO direct_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (rid, name, kind, part, state, strict, ec, reason, ready, count, dump(info)))
    return dict(structure=dict(states), without_strict_instance=dict(gaps), total_unresolved=sum(gaps.values()),
                recovered=dict(recovered), new_links=sum(map(len, added.values())), originals=len(originals),
                added_labelled_equations=len(labels), added_pairs=sum(map(len, labels.values())),
                new_handoffs=sum(d["ready"] for pairs in labels.values() for d in pairs.values()))


def overlay(db):
    _create(db)
    with rdBase.BlockLogs():
        _receipt(db)
        _labels(db)
    _project(db)
    return _outcomes(db)


def attach(db, parent, item):
    """Only a verified origin may acquire the new decision, even for identical graph keys."""
    i = item["ordinal"]
    row = db.execute("""SELECT parent,chemical_key,detail FROM direct_receipt
                        WHERE parent=? AND ordinal=?""", (parent, i)).fetchone()
    if row:
        rid, key, raw = row
        proof = json.loads(raw)
        if (item["assignment_id"] != "IA10_" + proof["replay_key"]
                or sorted(item["terms"]) != sorted(proof["replay_terms"])
                or item.get("verified_child") or item.get("child")):
            raise ValueError("Inconsistent verified origin: " + parent)
        if key == proof["replay_key"]:
            item.update(verified_equation=rid, decision="verified_equation", prior_r19=item["decision"],
                        resolution="verified_equation", original_proof=proof["originals"])
        else:
            item.update(verified_ionic_equation=rid, registered_key=key,
                        resolution="verified_ionic_equation", original_proof=proof["originals"])
        return
    row = db.execute("""SELECT child,proof FROM direct_added WHERE parent=?
        AND json_extract(proof,'$.ordinal')=?""", (parent, i)).fetchone()
    if row:
        child, raw = row
        proof = json.loads(raw)
        if (item["assignment_id"] != "IA10_" + proof["chemical_key"]
                or not db.execute("""SELECT 1 FROM replay_active_instance a JOIN replay_equation e
                        ON a.child=e.id WHERE a.parent=? AND a.child=? AND e.strict_structure
                        AND e.chemical_key=?""", (parent, child, proof["chemical_key"])).fetchone()
                or sorted(item["terms"]) != sorted(proof["terms"])):
            raise ValueError("Unverified child origin: " + parent)
        item.update(verified_child=child, decision="registered", prior_r19=item["decision"],
                    resolution="registered", original_proof=proof["originals"])
