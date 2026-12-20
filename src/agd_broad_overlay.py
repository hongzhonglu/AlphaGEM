"""R21: project current EC evidence and independently witnessed indexed drawings."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_direct_overlay import _project, _repair, _verify
from .agd_expand_sides import _currency
from .agd_finite_domains import rank_of
from .agd_ionic_assignments import _signature
from .agd_union_prepare import dump


def _create(db):
    # The indexed ordinal may exceed the range of SQLite INTEGER.
    db.execute("""CREATE TABLE broad_receipt(
        parent TEXT PRIMARY KEY REFERENCES broad_inverse,ordinal TEXT NOT NULL,
        chemical_key TEXT NOT NULL UNIQUE,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    for name in ("added", "repair", "side", "label", "outcome"):
        original = "direct_" + name
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE type='table' AND name=?", (original,)).fetchone()
        db.execute(sql.replace(original, "broad_" + name).replace("REFERENCES direct_receipt",
                                                                  "REFERENCES broad_receipt"))
    db.execute("""CREATE VIEW broad_active_repair AS
        SELECT * FROM direct_repair UNION ALL SELECT * FROM broad_repair""")
    db.execute("""CREATE VIEW broad_active_side AS
        SELECT s.* FROM direct_active_side s WHERE NOT EXISTS(
            SELECT 1 FROM broad_receipt b WHERE b.parent=s.equation_id)
        UNION ALL SELECT * FROM broad_side""")


def _labels(db):
    for rid, ec, code, raw in db.execute("""SELECT equation_id,ec,accession,detail FROM broad_scope
            WHERE decision='registered' ORDER BY 1,2,3"""):
        packet = json.loads(raw)
        ready = packet["ready"]
        reps = packet["represented_by"]
        row = db.execute("""SELECT e.strict_structure,e.partition,e.ez_ready,e.chemical_key,o.ec
            FROM replay_equation e JOIN direct_outcome o USING(id) WHERE e.id=?""", (rid,)).fetchone()
        if (not row or not row[0] or row[1] != "metabolic" or row[3] != packet["chemical_key"]
                or row[4] or ec.startswith("7.") or not ec or code != packet["accession"]
                or type(ready) is not bool or (ready and (reps or not row[2]))
                or db.execute("SELECT 1 FROM annotation_lookup WHERE equation_id=?", (rid,)).fetchone()):
            raise ValueError("Invalid unlabelled metabolic equation: " + rid)
        evidence = dict(accession=code, basis=packet["basis"], direct=packet["basis"] == "direct_main_clause",
                        represented_by=reps)
        db.execute("INSERT INTO broad_label VALUES(?,?,?,?)", (rid, ec, int(ready), dump(evidence)))
    for rid, ec, raw in db.execute("SELECT equation_id,ec,evidence FROM broad_label"):
        for other in json.loads(raw)["represented_by"]:
            if not db.execute("""SELECT equation_id FROM annotation_lookup WHERE equation_id=? AND ec=?
                    AND strict_structure AND ez_ready AND NOT scope_conflict AND NOT unverified_only
                    UNION SELECT equation_id FROM broad_label WHERE equation_id=? AND ec=? AND ready""",
                              (other, ec, other, ec)).fetchone():
                raise ValueError("Missing representative for " + rid)


def _originals(db, currency):
    from .agd_replay_assignments import page

    groups = defaultdict(list)
    for parent, ordinal, src, code, key, state, raw in db.execute("SELECT * FROM broad_match ORDER BY 1,2,3,4"):
        if state != "verified_drawing" or src != "BiGG":
            raise ValueError("Unsupported issuer: " + code)
        groups[parent].append((ordinal, key, code, json.loads(raw)))
    for p, rows in sorted(groups.items()):
        i, key, _, _ = rows[0]
        row = db.execute("""SELECT d.detail,o.partition FROM broad_domain d JOIN direct_outcome o ON d.parent=o.id
            WHERE d.parent=? AND NOT o.strict_structure AND NOT o.children AND o.ec=''""", (p,)).fetchone()
        if (not row or rank_of(json.loads(row[0]), int(i)) is None
                or db.execute("SELECT 1 FROM replay_equation WHERE strict_structure AND chemical_key=?",
                              (key,)).fetchone()):
            raise ValueError("Duplicate or excluded indexed address: " + p)
        page_data = page(db, p, int(i), 1)
        item, = page_data["items"]
        terms = item["terms"]
        if (page_data["coupling"] or item["decision"] != "structural_hypothesis"
                or _signature(terms)[:2] != (item["assignment_id"], key)
                or any((a, k) != (i, key) or sorted(proof["terms"]) != sorted(terms)
                       or proof["assignment_id"] != item["assignment_id"] for a, k, code, proof in rows)):
            raise ValueError("Disagreeing indexed witnesses: " + p)
        edits, sides, slots = _repair(db, p, terms, row[1], currency)
        receipt = dict(terms=slots, evidence=item["evidence"], originals=[r[2] for r in rows], changes=edits)
        db.execute("INSERT INTO broad_receipt VALUES(?,?,?,?)", (p, i, key, dump(receipt)))
        db.executemany("INSERT INTO broad_repair VALUES(?,?,?)", ((p, m, g) for m, g in edits.items()))
        for side, status, detail in sides:
            if not detail["strict_structure"]:
                raise ValueError("Missing signed side: " + p)
            db.execute("INSERT INTO broad_side VALUES(?,?,?,?)", (p, side, status, dump(detail)))


def _packet(db, source, code):
    row = db.execute("SELECT packet FROM annotation_source WHERE source=? AND accession=?",
                     (source, code)).fetchone()
    data = json.loads(row[0])
    if (data["source"], data["id"]) != (source, code):
        raise ValueError("Changed source identity: " + code)
    return data


def _project_seed(db, parent, item, terms, original, broad):
    """Require reciprocal references and account for every ModelSEED slot."""
    a = item["refs"]
    b = original["refs"]
    shared = sorted(set(a.get("MNX", ())) & set(b.get("MNX", ())))
    if (original["id"] not in a.get("BiGG", ()) or item["id"] not in b.get("ModelSEED", ())
            or len(shared) != 1 or len(item["terms"]) != len(terms)
            or sorted(Fraction(t[2]) for t in item["terms"]) != sorted(Fraction(t[2]) for t in original["terms"])):
        return None
    verified = {m: graph for m, _, _, graph in broad["terms"]}
    slots = {}
    for mid, role, q, graph in terms:
        name, f, z, raw = db.execute("SELECT name,formula,charge,annotations FROM metabolite WHERE id=?",
                                     (mid,)).fetchone()
        refs = json.loads(raw)["cross_references"].get("seed.compound", ())
        options = [c for c, k, v in item["terms"] if c in refs and str(role) == k and Fraction(q) == Fraction(v)]
        if len(options) != 1 or options[0] in slots:
            return None
        code, = options
        raw, = db.execute("""SELECT packet FROM annotation_molecule
                WHERE source='ModelSEED' AND accession=?""", (code,)).fetchone()
        mol = json.loads(raw)
        if (mol["id"], mol["formula"], mol["charge"]) != (code, f, z):
            return None
        if mol["smiles"]:
            if mol["smiles"] != graph:
                return None
        elif (name != mol["name"] or mid not in broad["changes"] or verified.get(mid) != graph):
            return None
        slots[code] = dict(mid=mid, original_graph=bool(mol["smiles"]), role=role, coefficient=q)
    return dict(parent=parent, accession=item["id"], matched=original["id"], shared=shared, slots=slots)


def _seed(db, currency):
    # An address key alone is not a licence to propagate the new structure.
    for child, key, raw in db.execute("SELECT parent,chemical_key,detail FROM broad_receipt ORDER BY parent"):
        proof = json.loads(raw)
        for p, i, raw in db.execute("""SELECT w.parent,w.ordinal,coalesce(t.terms,r.terms)
                FROM witness_origin w JOIN direct_outcome o ON w.parent=o.id
                LEFT JOIN replay_origin r USING(parent,ordinal) LEFT JOIN witness_retry t USING(parent,ordinal)
                WHERE w.assignment_id=? AND NOT o.strict_structure AND NOT o.children AND o.ec=''
                AND o.partition='metabolic' ORDER BY 1,2""", ("IA10_" + key,)):
            terms = json.loads(raw)
            receipts = []
            for code, in db.execute("""SELECT accession FROM annotation_origin
                    WHERE prior_id=? AND source='ModelSEED' ORDER BY accession""", (p,)):
                item = _packet(db, "ModelSEED", code)
                for acc in proof["originals"]:
                    ref = _project_seed(db, p, item, terms, _packet(db, "BiGG", acc), proof)
                    if ref:
                        receipts.append(ref)
            if not receipts:
                continue
            subs, _, _ = _verify(db, p, (i, key, dict(terms=terms)), currency)
            detail = dict(terms=terms, originals=receipts, ordinal=i, chemical_key=key)
            db.execute("INSERT INTO broad_added VALUES(?,?,?,?,?)",
                       (p, child, "r21_projected_origin", dump(subs), dump(detail)))


def _outcomes(db):
    labels, added = defaultdict(dict), defaultdict(list)
    for rid, ec, ready, raw in db.execute("SELECT * FROM broad_label ORDER BY 1,2"):
        labels[rid][ec] = dict(ready=bool(ready), **json.loads(raw))
    for p, c, relation in db.execute("SELECT parent,child,relation FROM broad_added ORDER BY 1,2"):
        added[p].append(dict(child=c, relation=relation))
    originals = {p: dict(ordinal=i, chemical_key=k, **json.loads(raw)) for p, i, k, raw in db.execute(
        "SELECT * FROM broad_receipt")}
    domain = {p: (state, json.loads(raw), s) for p, state, raw, s in db.execute("""
        SELECT b.parent,b.decision,b.detail,i.decision FROM broad_domain b JOIN broad_inverse i USING(parent)""")}
    screens = {p: (status, json.loads(raw)) for p, status, raw in db.execute("SELECT * FROM broad_gap")}
    states, gaps = Counter(), Counter()
    for rid, name, kind, part, state, strict, ec, reason, ready, count, raw in db.execute(
            "SELECT * FROM direct_outcome ORDER BY id"):
        info = json.loads(raw)
        if rid in screens:
            decision, packet = screens[rid]
            info.update(broad_review=packet, prior_ec_review=reason)
            reason = decision
        if rid in labels:
            ec = ";".join(labels[rid])
            eligible = [e for e, item in labels[rid].items() if item["ready"]]
            reason = ("current_in_scope" if all(d["direct"] for d in labels[rid].values()) else "verified_member")
            ready = int(bool(eligible))
            hold = ("ready_for_preparation" if ready else
                    "represented_ionic_form" if all(d["represented_by"] for d in labels[rid].values())
                    else "specific_scope_unconfirmed")
            info.update(broad_labels=labels[rid], handoff_ec=eligible, lookup_ec=ec, handoff_reason=hold)
        if rid in domain:
            status, screen, inverse = domain[rid]
            info["prior_r20_factor"] = info["factor"]
            info["factor"] = dict(decision=status, **{k: screen[k] for k in (
                "size", "retained", "passed", "rejected", "undetermined", "exact_witnesses")})
            info["broad_inverse"] = inverse
            state = ("indexed_all_rejected" if status == "excluded" else
                     "indexed_partial" if status == "on_demand" else "indexed_hypotheses_only")
        if rid in originals:
            if strict or count or ec or ready or rid in added:
                raise ValueError("Original evidence would override prior registration: " + rid)
            info.update(prior_r20_structure=state, broad_original=originals[rid], prior_ec_review=reason)
            info["factor"]["exact_witnesses"] = [originals[rid]["ordinal"]]
            state, strict, reason = "verified_original_drawing", 1, "verified_structure_without_primary_ec"
        if rid in added:
            if strict or count:
                raise ValueError("Already resolved parent: " + rid)
            info.update(prior_r20_structure=state, broad_registered=added[rid])
            if "address_decisions" in info:
                info["prior_r20_address_decisions"] = info.pop("address_decisions")
                info["address_decisions"] = dict(db.execute("""SELECT decision,count(*)
                    FROM broad_origin WHERE parent=? GROUP BY decision""", (rid,)))
            state, count = "registered_instances", len(added[rid])
            if not ec and reason == "incomplete_structure":
                reason = "registered_child_without_primary_ec"
        states[state] += 1
        if not strict and not count:
            gaps[state] += 1
        db.execute("INSERT INTO broad_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (rid, name, kind, part, state, strict, ec, reason, ready, count, dump(info)))
    return dict(structure=dict(states), without_strict_instance=dict(gaps), total_unresolved=sum(gaps.values()),
                recovered_parents=len(added), new_links=sum(map(len, added.values())), originals=len(originals),
                added_labelled_equations=len(labels), added_pairs=sum(map(len, labels.values())),
                new_handoffs=sum(d["ready"] for pairs in labels.values() for d in pairs.values()))


def _forms(db):
    for p, c, raw in db.execute("""SELECT parent,child,detail FROM broad_form
            WHERE decision='registered' ORDER BY 1,2"""):
        info = json.loads(raw)
        target = db.execute("""SELECT b.chemical_key FROM replay_equation a JOIN replay_equation b
                    ON a.partition=b.partition WHERE a.id=? AND b.id=? AND b.strict_structure
                    AND NOT a.strict_structure""", (p, c)).fetchone()
        if (not target or not info["substitutions"] or _signature(info["terms"])[1] != target[0]
                or any(info["substitutions"].get(m, g) != g for m, k, q, g in info["terms"])):
            raise ValueError("Unverified tautomeric column: " + p)
        db.execute("INSERT INTO broad_added VALUES(?,?,?,?,?)",
                   (p, c, "r21_related_form", dump(info["substitutions"]), raw))
    for p, c, raw in db.execute("""SELECT parent,child,detail FROM broad_cargo
            WHERE decision='registered' ORDER BY 1,2"""):
        info = json.loads(raw)
        target = db.execute("""SELECT a.terms,b.terms,b.chemical_key FROM replay_equation a
            JOIN replay_equation b ON a.partition=b.partition WHERE a.id=? AND b.id=?
            AND NOT a.strict_structure AND a.partition='transport' AND b.strict_structure""",
                            (p, c)).fetchone()
        if (not target or not info["substitutions"]
                or sorted(json.loads(target[0])) != sorted([list(t[:3]) for t in info["parent_terms"]])
                or sorted(json.loads(target[1])) != sorted([list(t[:3]) for t in info["child_terms"]])
                or _signature(info["child_terms"])[1] != target[2]
                or _signature(info["parent_terms"])[1] != info["parent_chemical_key"]
                or target[2] == info["parent_chemical_key"]):
            raise ValueError("Changed PMF source or transport child: " + p)
        db.execute("INSERT INTO broad_added VALUES(?,?,?,?,?)",
                   (p, c, "r21_related_transport", dump(info["substitutions"]), raw))


def overlay(db):
    _create(db)
    with rdBase.BlockLogs():
        _labels(db)
        currency = _currency(db)
        _originals(db, currency)
        _seed(db, currency)
        _forms(db)
    _project(db, layer="broad")
    _catalogue_views(db)
    return _outcomes(db)


def attach(db, parent, item):
    """Bind only independently witnessed addresses; do not promote sibling isomers."""
    row = db.execute("""SELECT chemical_key,detail FROM broad_receipt
        WHERE parent=? AND ordinal=?""", (parent, str(item["ordinal"]))).fetchone()
    if row:
        key, raw = row
        proof = json.loads(raw)
        if (item["assignment_id"] != "IA10_" + key or sorted(item["terms"]) != sorted(proof["terms"])
                or item.get("verified_child") or item.get("child") or item.get("verified_equation")):
            raise ValueError("Changed indexed receipt: " + parent)
        item.update(verified_equation=parent, decision="verified_equation", prior_r20=item["decision"],
                    resolution="verified_equation", original_proof=proof["originals"])
        return
    row = db.execute("""SELECT a.child,a.proof,e.chemical_key FROM broad_added a
        JOIN replay_equation e ON a.child=e.id WHERE a.parent=? AND e.strict_structure
        AND a.relation='r21_projected_origin' AND cast(json_extract(a.proof,'$.ordinal') AS TEXT)=?""",
                     (parent, str(item["ordinal"]))).fetchone()
    if row:
        child, raw, key = row
        proof = json.loads(raw)
        if (item["assignment_id"] != "IA10_" + key or proof["chemical_key"] != key
                or sorted(item["terms"]) != sorted(proof["terms"])):
            raise ValueError("Changed projected origin: " + parent)
        item.update(verified_child=child, decision="registered", prior_r20=item["decision"],
                    resolution="registered", original_proof=proof["originals"])


def read_broad(db, uid, prior):
    """Unify stored and newly indexed origins without double-counting source aliases."""
    for p, i, key, canonical, decision, data, evidence in db.execute("""
            SELECT parent,ordinal,chemical_key,canonical,decision,terms,evidence
            FROM broad_sample WHERE assignment_id=? ORDER BY parent,length(ordinal),ordinal""", (uid,)):
        terms = json.loads(data)
        if _signature(terms) != (uid, key, canonical):
            raise ValueError("Changed indexed signature: " + p)
        if prior is None:
            prior = dict(id=uid, chemical_key=key, terms=json.loads(canonical), same_graph=None,
                         origins=[], verified_count=0, origin_count=0)
        if prior["chemical_key"] != key or prior["terms"] != json.loads(canonical):
            raise ValueError("Competing indexed signature: " + p)
        origin = dict(parent=p, ordinal=int(i), terms=terms, assignment_id=uid, child=None,
                      evidence=json.loads(evidence), detail=dict(indexed=True), decision=decision)
        prior["origins"].append(origin)
    if not prior:
        return None
    for o in prior["origins"]:
        o["assignment_id"] = uid
        attach(db, o["parent"], o)
        if "prior_r20" in o:
            rid = o.get("verified_child") or o["verified_equation"]
            if prior["same_graph"] not in (None, rid):
                raise ValueError("Competing registered drawings: " + uid)
            prior.update(verified_count=prior["verified_count"] + 1, same_graph=rid)
    prior["origin_count"] = len(prior["origins"])
    return prior


def _catalogue_views(db):
    """Link every stored structural alternative without changing the reaction pool."""
    db.execute("""CREATE VIEW broad_origin AS
        WITH changes AS (
            SELECT parent,cast(ordinal AS TEXT) AS ordinal,chemical_key AS registered,
                   json_extract(detail,'$.replay_key') AS replay FROM direct_receipt
        ), links AS (
            SELECT parent,cast(json_extract(proof,'$.ordinal') AS TEXT) AS ordinal,child
            FROM direct_added UNION ALL
            SELECT parent,cast(json_extract(proof,'$.ordinal') AS TEXT),child
            FROM broad_added WHERE relation='r21_projected_origin'
        )
        SELECT o.parent,o.ordinal,o.assignment_id,
            CASE WHEN c.registered=c.replay THEN 'verified_equation'
                 WHEN l.child IS NOT NULL THEN 'registered' ELSE o.decision END AS decision,
            coalesce(l.child,o.child) AS child,
            CASE WHEN c.registered=c.replay THEN o.parent ELSE o.verified_equation END AS verified_equation,
            CASE WHEN c.registered!=c.replay THEN o.parent END AS verified_ionic_equation,
            o.registered_form_child,o.form_review,o.detail
        FROM original_origin o LEFT JOIN changes c USING(parent,ordinal) LEFT JOIN links l USING(parent,ordinal)
        UNION ALL SELECT s.parent,s.ordinal,s.assignment_id,
            CASE WHEN r.parent IS NOT NULL THEN 'verified_equation' ELSE s.decision END,
            NULL,r.parent,NULL,NULL,NULL,coalesce(r.detail,'{"indexed":true}')
        FROM broad_sample s LEFT JOIN broad_receipt r USING(parent,ordinal,chemical_key)""")
    db.execute("""CREATE VIEW broad_drawing AS
        WITH graphs AS (
            SELECT id,chemical_key,terms FROM domain_drawing
            UNION SELECT assignment_id,chemical_key,canonical FROM broad_sample
        ), totals AS (
            SELECT assignment_id,count(*) AS origins,
                sum(child IS NOT NULL OR verified_equation IS NOT NULL) AS verified,
                min(coalesce(child,verified_equation)) AS target
            FROM broad_origin WHERE assignment_id IS NOT NULL GROUP BY assignment_id
        )
        SELECT g.id,g.chemical_key,g.terms,t.origins,t.verified,t.target,
               CASE WHEN t.verified>0 THEN 'verified_at_listed_origins'
                    ELSE 'not_registered_from_these_origins' END AS status
        FROM graphs g JOIN totals t ON g.id=t.assignment_id""")


def catalogue(db):
    for test in (
        "SELECT id FROM broad_drawing GROUP BY id HAVING count(*)>1",
        "SELECT parent,ordinal FROM broad_origin GROUP BY 1,2 HAVING count(*)>1",
        """SELECT assignment_id FROM broad_origin WHERE assignment_id IS NOT NULL
           EXCEPT SELECT id FROM broad_drawing""",
        """SELECT assignment_id,coalesce(child,verified_equation) FROM broad_origin
           WHERE coalesce(child,verified_equation) IS NOT NULL
           EXCEPT SELECT id,target FROM broad_drawing WHERE verified>0""",
        """SELECT parent,ordinal,chemical_key FROM broad_receipt
           EXCEPT SELECT parent,ordinal,chemical_key FROM broad_sample""",
    ):
        if row := db.execute(test + " LIMIT 1").fetchone():
            raise ValueError("Inconsistent structural catalogue: " + str(row))
    total, addresses, verified = db.execute("""SELECT count(*),sum(origins),sum(verified>0)
        FROM broad_drawing""").fetchone()
    count, unassigned = db.execute("SELECT count(*),sum(assignment_id IS NULL) FROM broad_origin").fetchone()
    if count != addresses + unassigned:
        raise ValueError("Missing structural origin")
    return dict(addresses=count, unassigned=unassigned, distinct_drawings=total, verified_drawings=verified)
