"""Recover exact R11 addresses and enforce publisher membership on large spaces."""
from collections import Counter
import json

from rdkit import rdBase

from .agd_domain_address import ordinal
from .agd_ionic_assignments import _signature
from .agd_position_columns import positions
from .agd_replay_forms import check_form
from .agd_union_prepare import dump
from .agd_witness_retry import _labels, _retry


def relabel(specs, forms, labels):
    """Only names change. Preserve all atom indices, shared digits and original constraints."""
    for m in specs.keys() & labels.keys():
        name = labels[m][0]
        specs[m] = (name, *specs[m][1:])
        if m in forms:
            forms[m]["spec"][0] = name


def _reverse(desc, specs, forms, labels, proof, target, expected):
    if desc["coupling"]:
        return None, "changed_coupling", {}
    terms = [[m, k, q, specs[m][3]] for m, k, q in target]
    record = _signature(terms)
    if not record or record[1] != expected:
        raise ValueError("Changed registered target")
    slots = proof.get("replay", proof)["slots"]
    choices = {s["mid"]: specs[s["target"]][3] for s in slots}
    if any(choices[s["mid"]] != specs[s["target"]][3] for s in slots):
        raise ValueError("Inconsistent repeated solute")
    different = sorted(m for m, g in choices.items()
                       if m not in forms and g != specs[m][3])
    if different:
        return None, "different_fixed_graph", dict(mids=different)
    i = ordinal(desc, forms, choices)
    if i is None:
        return None, "no_exact_digit", {}
    replay, (decision, uid, issues, raw, evidence) = _retry(desc, specs, forms, i, labels)
    if not replay:
        return None, "failed_replay", dict(ordinal=str(i), issues=json.loads(issues))
    column = json.loads(raw)
    if (replay != record or any(m in choices and g != choices[m] for m, _, _, g in column)
            or decision == "coupling_changed"):
        return None, "different_full_column", dict(ordinal=str(i))
    return str(i), "exact", dict(assignment_id=uid, terms=column, evidence=json.loads(evidence))


def _space(desc, forms, labels):
    # A missing witness on any digit rules out complete *archived* evidence
    # from this one route. It does not invalidate a separate original equation.
    missing, changed, shared = [], {}, []
    for mids, radix, common in desc["axes"]:
        witnesses = set.intersection(*(set(forms[m]["records"]) for m in mids))
        if common:
            witnesses.intersection_update(common)
        for m in mids:
            if m in labels and labels[m][1] is not None:
                witnesses.intersection_update(labels[m][1])
        if not witnesses:
            missing.append(mids)
        shared.append(dict(mids=mids, radix=str(radix), archived_choices=sorted(witnesses)))
    for m, _, _ in desc["column"]:
        if m in labels:
            n, allowed = labels[m]
            changed[m] = dict(screen_name=n, allowed_graphs=sorted(allowed) if allowed else None)
    return dict(axes=shared, missing_groups=missing, labels=changed, coupling=desc["coupling"])


def audit(db):
    db.executescript("""
        CREATE TABLE domain_space(parent TEXT PRIMARY KEY REFERENCES replay_space, size TEXT NOT NULL,
            detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
        CREATE TABLE domain_address(parent TEXT REFERENCES replay_space,child TEXT REFERENCES annotation_equation,
            ordinal TEXT,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
            CHECK((ordinal IS NOT NULL)=(decision='exact')),PRIMARY KEY(parent,child)) WITHOUT ROWID;
        CREATE UNIQUE INDEX domain_exact ON domain_address(parent,ordinal) WHERE ordinal IS NOT NULL;
    """)
    labels = _labels(db)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    forms = {m: json.loads(raw) for m, raw in db.execute("SELECT * FROM replay_form")}
    relabel(specs, forms, labels)
    changed = 0
    checked, missing = Counter(), Counter()
    for p, size, raw in db.execute("SELECT parent,size,detail FROM replay_space WHERE mode='indexed' ORDER BY 1"):
        desc = json.loads(raw)
        check_form(desc, specs, forms)
        info = _space(desc, forms, labels)
        changed += bool(info["labels"])
        missing[len(info["missing_groups"])] += 1
        db.execute("INSERT INTO domain_space VALUES(?,?,?)", (p, size, dump(info)))
    with rdBase.BlockLogs():
        for p, c, raw, proof, target, key in db.execute("""
                SELECT x.parent,x.child,s.detail,x.proof,e.terms,e.chemical_key FROM replay_active_instance x
                JOIN replay_space s USING(parent) JOIN replay_equation e ON e.id=x.child
                WHERE s.mode='indexed' OR x.relation='r16_member_positions' ORDER BY 1,2"""):
            n, status, info = _reverse(json.loads(raw), specs, forms, labels, json.loads(proof),
                                       json.loads(target), key)
            checked[status] += 1
            db.execute("INSERT INTO domain_address VALUES(?,?,?,?,?)", (p, c, n, status, dump(info)))
    return dict(spaces=sum(missing.values()), corrected_labels=changed, missing_groups=dict(missing),
                registered_columns=dict(checked))


def indexed_item(desc, specs, forms, labels, item):
    """Apply the same label, published-graph and position checks as the explicit retry."""
    i = item["ordinal"]
    record, (state, uid, issues, raw, evidence) = _retry(desc, specs, forms, i, labels)
    terms = json.loads(raw)
    item.update(decision=state, assignment_id=uid, issues=json.loads(issues), terms=terms,
                evidence=json.loads(evidence), chemical_key=record[1] if record else None,
                positions=positions(specs, terms) if state != "rejected" else {})
    item["resolution"] = ("no_joint_confirmation" if state == "witnessed_molecules" else
                          "no_complete_molecular_evidence" if state == "structural_hypothesis" else state)


def _terminal_source(db, parent, i, info):
    first = info.get("first_ordinal", i)
    row = db.execute("""SELECT t.detail FROM domain_terminal t JOIN replay_equation e ON t.parent=e.id
        WHERE t.parent=? AND t.ordinal=? AND t.decision='verified' AND e.strict_structure
        AND e.chemical_key=?""", (parent, first, info["chemical_key"])).fetchone()
    if not row:
        raise ValueError("Missing original terminal address")
    source = json.loads(row[0])
    if source["chemical_key"] != info["chemical_key"] or source["terms"] != info["terms"]:
        raise ValueError("Changed original terminal identity")
    originals = [[r["packet"]["source"], r["packet"]["id"]] for r in source["originals"]]
    if not originals:
        raise ValueError("Missing terminal source")
    return dict(source_ordinal=first, originals=originals)


def resolve(db, parent, item, children):
    """Require the exact parent and address. A graph key alone is never a link."""
    i = item["ordinal"]
    row = db.execute("""SELECT decision,detail FROM domain_terminal
        WHERE parent=? AND ordinal=?""", (parent, i)).fetchone() if i <= 2**63 - 1 else None
    if row and row[0] in {"verified", "duplicate_address"}:
        info = json.loads(row[1])
        receipt = _terminal_source(db, parent, i, info)
        key = info["chemical_key"]
        if (_signature(item["terms"])[1] != key
                or sorted(info["terms"]) != sorted(item["terms"]) or item["assignment_id"] is not None):
            raise ValueError("Changed verified terminal address")
        item.update(verified_equation=parent, chemical_key=key, assignment_id="IA10_" + key,
                    prior_decision=item["decision"],
                    decision="verified_equation", resolution=row[0], issues={},
                    resolution_detail=dict(receipt, prior=item.get("resolution_detail")))
        return
    row = db.execute("""SELECT child,detail FROM domain_address
        WHERE parent=? AND ordinal=? AND decision='exact'""", (parent, str(i))).fetchone()
    if row:
        child, raw = row
        info = json.loads(raw)
        if (not item["assignment_id"] or item["decision"] == "coupling_changed"
                or children.get(item["chemical_key"]) != child
                or any(info[k] != item[k] for k in ("terms", "assignment_id", "evidence"))):
            raise ValueError("Changed verified child address")
        item.update(verified_child=child, prior_decision=item["decision"], decision="registered",
                    resolution="registered", resolution_detail=dict(exact_ordinal=str(i)))


def register(db):
    """Materialize newly witnessed addresses only. Do not expand a Cartesian product."""
    db.execute("""CREATE TABLE domain_record(
        parent TEXT REFERENCES replay_space,ordinal TEXT,assignment_id TEXT NOT NULL,
        chemical_key TEXT NOT NULL,canonical TEXT NOT NULL,terms TEXT NOT NULL,evidence TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),decision TEXT NOT NULL,child TEXT REFERENCES annotation_equation,
        verified_equation TEXT REFERENCES annotation_equation, PRIMARY KEY(parent,ordinal),
        CHECK((child IS NULL)!=(verified_equation IS NULL)),
        CHECK(verified_equation IS NULL OR verified_equation=parent)) WITHOUT ROWID""")
    rows = db.execute("""SELECT parent,cast(ordinal AS TEXT),decision,detail,NULL,parent FROM domain_terminal
            WHERE decision IN ('verified','duplicate_address')
            UNION ALL SELECT parent,ordinal,'registered',detail,child,NULL FROM domain_address WHERE decision='exact'
            ORDER BY 1,2""")
    for p, i, status, raw, child, original in rows:
        info = json.loads(raw)
        terms = info["terms"]
        uid, key, column = _signature(terms)
        if not db.execute("SELECT 1 FROM replay_equation WHERE id=? AND strict_structure AND chemical_key=?",
                          (child or original, key)).fetchone():
            raise ValueError("Missing strict address target: " + p)
        if original:
            receipt = _terminal_source(db, p, int(i), info)
            evidence = {}
            for mid, _, _, graph in terms:
                form = db.execute("SELECT detail FROM replay_form WHERE mid=?", (mid,)).fetchone()
                if form:
                    evidence[mid] = json.loads(form[0])["records"].get(graph, [])
        else:
            receipt, evidence = dict(exact_ordinal=i), info["evidence"]
        db.execute("INSERT INTO domain_record VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                   (p, i, uid, key, column, dump(terms), dump(evidence), dump(receipt), status, child, original))
    db.executescript("""
        CREATE INDEX domain_by_drawing ON domain_record(assignment_id);
        CREATE VIEW domain_drawing AS
          SELECT * FROM witness_drawing UNION ALL
          SELECT assignment_id,chemical_key,canonical,coalesce(child,verified_equation),count(*),count(*)
          FROM domain_record GROUP BY assignment_id;
        CREATE VIEW domain_origin AS
          SELECT parent,cast(ordinal AS TEXT) AS ordinal,assignment_id,decision,child,detail,NULL AS verified_equation
          FROM witness_origin w WHERE NOT EXISTS(SELECT 1 FROM domain_record d
              WHERE d.parent=w.parent AND d.ordinal=cast(w.ordinal AS TEXT))
          UNION ALL SELECT parent,ordinal,assignment_id,decision,child,detail,verified_equation FROM domain_record;
    """)
    if (db.execute("SELECT assignment_id FROM domain_record INTERSECT SELECT id FROM witness_variant LIMIT 1").fetchone()
            or db.execute("""SELECT assignment_id FROM domain_record GROUP BY 1 HAVING count(DISTINCT canonical)!=1
                          OR count(DISTINCT coalesce(child,verified_equation))!=1 LIMIT 1""").fetchone()):
        raise ValueError("Conflicting or overlapping structural drawings")
    return dict(db.execute("SELECT decision,count(*) FROM domain_record GROUP BY decision"))


def read_record(db, uid):
    origins = []
    for p, i, key, raw, terms, evidence, detail, status, c, eq in db.execute("""SELECT parent,ordinal,chemical_key,
            canonical,terms,evidence,detail,decision,child,verified_equation FROM domain_record
            WHERE assignment_id=? ORDER BY parent,length(ordinal),ordinal""", (uid,)):
        if _signature(json.loads(terms)) != (uid, key, raw):
            raise ValueError("Changed R16 address record")
        origins.append(dict(parent=p, ordinal=int(i), decision=status, child=c, verified_equation=eq,
                            detail=json.loads(detail), terms=json.loads(terms),
                            evidence=json.loads(evidence)))
    if origins:
        return dict(id=uid, chemical_key=key, terms=json.loads(raw), same_graph=c or eq,
                    origin_count=len(origins), verified_count=len(origins), origins=origins)
