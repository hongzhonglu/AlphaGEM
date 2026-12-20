"""R11 address space; hypotheses are never EC labels or model reactions."""
from collections import Counter
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_replay_forms import _LIMIT, check_form, evaluate, forms, space
from .agd_union_prepare import dump


_SCHEMA = """
CREATE TABLE replay_form(mid TEXT PRIMARY KEY REFERENCES annotation_compound,
    detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE replay_space(parent TEXT PRIMARY KEY REFERENCES annotation_equation,
    mode TEXT NOT NULL, size TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)),
    profile TEXT NOT NULL, priority TEXT NOT NULL, prompt_sha256 TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE replay_assignment(id TEXT PRIMARY KEY, chemical_key TEXT NOT NULL UNIQUE,
    terms TEXT NOT NULL CHECK(json_valid(terms))) WITHOUT ROWID;
CREATE TABLE replay_trial(parent TEXT REFERENCES replay_space,ordinal INTEGER,decision TEXT NOT NULL,
    assignment_id TEXT REFERENCES replay_assignment, issues TEXT NOT NULL CHECK(json_valid(issues)),
    PRIMARY KEY(parent,ordinal)) WITHOUT ROWID;
CREATE TABLE replay_origin(parent TEXT,ordinal INTEGER,assignment_id TEXT NOT NULL REFERENCES replay_assignment,
    terms TEXT NOT NULL CHECK(json_valid(terms)),evidence TEXT NOT NULL CHECK(json_valid(evidence)),
    PRIMARY KEY(parent,ordinal), FOREIGN KEY(parent,ordinal) REFERENCES replay_trial) WITHOUT ROWID;
CREATE INDEX replay_by_id ON replay_origin(assignment_id);
"""


def _row(desc, specs, drawings, ordinal):
    terms, record, issues, evidence = evaluate(desc, specs, drawings, ordinal)
    decision = ("rejected" if issues else "coupling_changed" if desc["coupling"] else
                "witnessed_molecules" if all(evidence.values()) else "structural_hypothesis")
    return record, (decision, record[0] if record else None, dump(issues)), (dump(terms), dump(evidence))


def _store(db, parent, desc, specs, drawings, known, counts):
    for i in range(int(desc["size"])):
        record, trial, origin = _row(desc, specs, drawings, i)
        counts[trial[0]] += 1
        if record:
            uid, key, column = record
            if uid not in known:
                known[uid] = column
                db.execute("INSERT INTO replay_assignment VALUES(?,?,?)", record)
            elif known[uid] != column:
                raise ValueError("Chemical signature collision: " + uid)
        db.execute("INSERT INTO replay_trial VALUES(?,?,?,?,?)", (parent, i, *trial))
        if record:
            db.execute("INSERT INTO replay_origin VALUES(?,?,?,?,?)", (parent, i, uid, *origin))


def build(db, routes):
    db.executescript(_SCHEMA)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    parents = dict(db.execute("""SELECT parent,terms FROM ionic_decision i
        JOIN annotation_equation e ON i.parent=e.id"""))
    if set(routes) != parents.keys():
        raise ValueError("Missing R11 routing receipt")
    modes, counts, known = Counter(), Counter(), {}
    indexed = 0
    with rdBase.BlockLogs():
        drawings = forms(db, specs)
        proton, = [m for m, s in specs.items() if s[3] == "[H+]" and m not in drawings]
        for num, parent in enumerate(sorted(routes, key=lambda p: (routes[p][1], p)), 1):
            source = [(m, k, Fraction(q)) for m, k, q in json.loads(parents[parent])]
            desc = space(source, specs, drawings, proton)
            check_form(desc, specs, drawings)
            size = int(desc["size"])
            mode = "blocked" if not size else "indexed" if size > _LIMIT else "explicit"
            modes[mode] += 1
            db.execute("INSERT INTO replay_space VALUES(?,?,?,?,?,?,?)",
                       (parent, mode, desc["size"], dump(desc), *routes[parent]))
            if mode == "explicit":
                _store(db, parent, desc, specs, drawings, known, counts)
            elif mode == "indexed":
                indexed += size
                for i in (0, size - 1):
                    _row(desc, specs, drawings, i)
            if num % 2000 == 0:
                print("Replayed", num, "parents;", sum(counts.values()), "addresses", flush=True)
    return dict(forms=len(drawings), phosphate=sum(bool(d["edits"]) for d in drawings.values()),
                modes=dict(modes), trials=dict(counts), indexed_addresses=str(indexed),
                explicit=sum(counts.values()), unique=len(known))


def _unsupported(specs, drawings, evidence):
    from .agd_expand_witness import stereo_conflict

    result = {}
    for m, _, _, g in drawings:
        name, _, _, old = specs[m]
        if old == g:
            continue
        if not old:
            if not evidence.get(m):
                result[m] = "missing_source"
            continue
        label = stereo_conflict(name, g, old)
        # Orthogonal curated R7-R9 member evidence may resolve an earlier
        # positional warning. A crystal ligand alone does not establish it.
        if label and not (label.endswith("_unverified") and
                          set(evidence.get(m, ())) & {"R7", "R8", "R9"}):
            result[m] = label
    return result


def register(db):
    """Only link exact, already registered full columns. Do not transfer any EC."""
    from .agd_ionic_assignments import _signature
    from .agd_replay_forms import _screen

    db.executescript("""
        CREATE TABLE replay_match(parent TEXT,ordinal INTEGER,child TEXT REFERENCES annotation_equation,
            decision TEXT NOT NULL,substitutions TEXT NOT NULL,proof TEXT NOT NULL,
            PRIMARY KEY(parent,ordinal), FOREIGN KEY(parent,ordinal) REFERENCES replay_origin) WITHOUT ROWID;
        CREATE VIEW replay_active_instance AS
            SELECT x.* FROM expansion_instance x WHERE NOT EXISTS(
                SELECT 1 FROM replay_link_audit a WHERE a.parent=x.parent AND a.child=x.child AND a.issues!='')
            UNION ALL SELECT parent,child,'r11_registered_column',substitutions,proof FROM replay_match m
            WHERE decision='registered' AND ordinal=(SELECT min(ordinal) FROM replay_match t
                WHERE t.parent=m.parent AND t.child=m.child AND t.decision='registered');
    """)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    counts = Counter()
    for parent, n, uid, raw, evidence, terms, target, column, desc, part, other in db.execute("""
            SELECT o.parent,o.ordinal,o.assignment_id,o.terms,o.evidence,a.terms,
                c.id,c.terms,s.detail,p.partition,c.partition
            FROM replay_origin o JOIN replay_assignment a ON a.id=o.assignment_id
            JOIN annotation_equation c ON c.chemical_key=a.chemical_key
            JOIN annotation_equation p ON p.id=o.parent JOIN replay_space s USING(parent)
            WHERE c.strict_structure ORDER BY 1,2"""):
        drawings = [[m, k, q, specs[m][-1]] for m, k, q in json.loads(column)]
        checked = _signature(drawings)
        if not checked or checked[0] != uid or checked[2] != terms or _signature(json.loads(raw)) != checked:
            raise ValueError("Changed full registered column: " + target)
        vetoes = {m: issue for m, k, q, graph in drawings if (issue := _screen(specs[m], graph, True))}
        prior = db.execute("""SELECT decision FROM ionic_trial WHERE parent=? AND target=?""",
                           (parent, target)).fetchone()
        descriptor = json.loads(desc)
        unsupported = _unsupported(specs, json.loads(raw), json.loads(evidence))
        if vetoes or prior and prior[0] == "name_graph_conflict":
            decision = "name_graph_conflict"
        elif descriptor["coupling"] or part != other:
            decision = "topology_conflict"
        elif prior and prior[0] == "verified_column":
            decision = "existing"
        elif unsupported:
            decision = "unresolved_label"
        elif prior and prior[0] != "structure_or_sign":
            decision = "previous_veto"
        else:
            decision = "registered"
        counts[decision] += 1
        proof = dict(id=uid, address=n, conflicts=vetoes, unresolved=unsupported, prior=prior[0] if prior else None,
                     edits=descriptor["edits"], protons=descriptor["protons"], evidence=json.loads(evidence))
        changes = {m: g for m, k, q, g in json.loads(raw) if g != specs[m][-1]}
        db.execute("INSERT INTO replay_match VALUES(?,?,?,?,?,?)",
                   (parent, n, target, decision, dump(changes), dump(proof)))
    return dict(counts)


def page(db, parent, start=0, limit=100):
    """R11 addresses have their own namespace, independent of prior R8 ordinals."""
    if type(start) is not int or type(limit) is not int or start < 0 or limit <= 0:
        raise ValueError("Expected zero-based start and positive integer limit")
    row = db.execute("SELECT mode,size,detail FROM replay_space WHERE parent=?", (parent,)).fetchone()
    if row is None:
        raise KeyError(parent)
    mode, count, raw = row
    desc = json.loads(raw)
    size = int(count)
    specs, drawings = {}, {}
    for mid, k, q in desc["column"]:
        n, f, z, g, stored = db.execute("""SELECT name,formula,charge,smiles,detail
            FROM annotation_compound LEFT JOIN replay_form ON mid=id WHERE id=?""", (mid,)).fetchone()
        specs[mid] = (n, f, z, g)
        if stored:
            drawings[mid] = json.loads(stored)
    if desc["size"] != count or bool(size) == bool(desc["blockers"]):
        raise ValueError("Inconsistent R11 address space")
    check_form(desc, specs, drawings)
    direct = db.execute("SELECT 1 FROM sqlite_master WHERE name='direct_receipt'").fetchone()
    broad = db.execute("SELECT 1 FROM sqlite_master WHERE name='broad_outcome'").fetchone()
    acid = db.execute("SELECT 1 FROM sqlite_master WHERE name='acid_outcome'").fetchone()
    primary = acid and db.execute("SELECT 1 FROM sqlite_master WHERE name='primary_review'").fetchone()
    if broad:
        from .agd_broad_overlay import attach as broad_attach
    targets = "replay_equation" if direct else "annotation_equation"
    children = {key: child for key, child in db.execute(f"""
        SELECT e.chemical_key,e.id FROM replay_active_instance x
        JOIN {targets} e ON e.id=x.child WHERE x.parent=?""", (parent,))}
    items = []
    positional = db.execute("SELECT 1 FROM sqlite_master WHERE name='position_origin'").fetchone()
    registry = db.execute("SELECT 1 FROM sqlite_master WHERE name='witness_origin'").fetchone()
    domain = db.execute("SELECT 1 FROM sqlite_master WHERE name='domain_space'").fetchone()
    original = db.execute("SELECT 1 FROM sqlite_master WHERE name='original_form'").fetchone()
    if domain:
        from .agd_domain_indexed import indexed_item, relabel, resolve
        if mode == "indexed":
            from .agd_witness_retry import _labels

            labels = _labels(db)
            relabel(specs, drawings, labels)
    with rdBase.BlockLogs():
        for i in range(start, min(size, start + limit)):
            if domain and mode == "indexed":
                item = dict(id=f"R11:{parent}@{i}", ordinal=i)
                indexed_item(desc, specs, drawings, labels, item)
                resolve(db, parent, item, children)
                if broad:
                    broad_attach(db, parent, item)
                items.append(item)
                continue
            record, trial, origin = _row(desc, specs, drawings, i)
            if mode == "explicit":
                stored = db.execute("""SELECT t.decision,t.assignment_id,t.issues,o.terms,o.evidence,
                        a.chemical_key,a.terms FROM replay_trial t
                        LEFT JOIN replay_origin o USING(parent,ordinal,assignment_id)
                        LEFT JOIN replay_assignment a ON a.id=t.assignment_id
                        WHERE t.parent=? AND t.ordinal=?""", (parent, i)).fetchone()
                if not stored or tuple(stored) != trial + (origin + record[1:] if record else (None,) * 4):
                    raise ValueError(f"Changed R11 assignment: {parent}@{i}")
            key = record[1] if record else None
            item = dict(id=f"R11:{parent}@{i}", ordinal=i, decision=trial[0], assignment_id=trial[1],
                        chemical_key=key, issues=json.loads(trial[2]), terms=json.loads(origin[0]),
                        evidence=json.loads(origin[1]))
            if positional and record:
                from .agd_position_columns import positions
                checks = positions(specs, item["terms"])
                flags = sorted(m for m, (status, _) in checks.items() if status == "conflict")
                if mode == "explicit":
                    stored = db.execute("""SELECT detail FROM position_origin
                        WHERE parent=? AND ordinal=?""", (parent, i)).fetchone()
                    if stored is None or json.loads(stored[0]) != flags:
                        raise ValueError(f"Changed R12 position checks: {parent}@{i}")
                item["positions"] = checks
                if flags:
                    item.update(decision="position_conflict", assignment_id=None, chemical_key=None,
                                prior_assignment=record[0], issues={m: checks[m][1] for m in flags})
                    key = None
            if registry and mode == "explicit":
                state = db.execute("""SELECT o.decision,o.assignment_id,o.child,o.detail,r.decision,
                        r.terms,r.issues,r.evidence,coalesce(a.chemical_key,x.chemical_key)
                    FROM witness_origin o LEFT JOIN witness_retry r USING(parent,ordinal)
                    LEFT JOIN replay_assignment a ON o.assignment_id=a.id
                    LEFT JOIN witness_extra x ON o.assignment_id=x.id WHERE o.parent=? AND o.ordinal=?""",
                                   (parent, i)).fetchone()
                if state is None:
                    raise ValueError(f"Missing R15 address: {parent}@{i}")
                status, uid, verified, proof, retry, column, issues, evidence, current_key = state
                if retry:
                    if trial[0] != "rejected":
                        raise ValueError("Unexpected R15 review")
                    item.update(prior_decision=item["decision"], decision=retry, assignment_id=uid,
                                terms=json.loads(column), evidence=json.loads(evidence),
                                issues=json.loads(issues), chemical_key=current_key)
                    key = current_key
                if (item["assignment_id"], key) != (uid, current_key):
                    raise ValueError(f"R15 signature changed: {parent}@{i}")
                item.update(resolution=status, resolution_detail=json.loads(proof))
                if verified:
                    if desc["coupling"] or children.get(key) != verified:
                        raise ValueError(f"R15 origin mismatch: {parent}@{i}")
                    item["verified_child"] = verified
            elif key in children and not desc["coupling"]:
                item["verified_child"] = children[key]
            if domain:
                resolve(db, parent, item, children)
            if original and mode == "explicit":
                from .agd_original_outcomes import attach

                attach(db, parent, i, item)
            if direct and mode == "explicit":
                from .agd_direct_overlay import attach as direct_attach

                direct_attach(db, parent, item)
            if broad and mode == "explicit":
                broad_attach(db, parent, item)
            if acid and mode == "explicit":
                from .agd_acid_overlay import attach as acid_attach

                acid_attach(db, parent, item)
            items.append(item)
    return dict(parent=parent, release="R12" if positional else "R11", mode=mode, assignments=count,
                **({"review": "R23"} if primary else {"review": "R22"} if acid else
                   {"review": "R21"} if broad else {"review": "R20"} if direct else
                   {"review": "R17"} if original else {"review": "R16"} if domain else
                   {"review": "R15"} if registry and mode == "explicit" else {}),
                blockers=desc["blockers"],
                edits=desc["edits"], protons=desc["protons"], coupling=desc["coupling"],
                verified_children=sorted(children.values()), start=start, items=items,
                next=start+limit if start+limit < size else None)
