"""Resolve terminal wildcards against observed members of named acyl classes.

Only the original MNX or ModelSEED equation is replayed. A ChEBI subclass
and a complete stereochemical cut are both required. A family member is
not evidence for the specificity of a gene or for opening a reaction.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
import json

from rdkit import Chem, rdBase

from .agd_expand_witness import _CHEBI, _FROZEN, _check, _composition, _properties, _strict
from .agd_fatty_inventory import _linear
from .agd_formula_graph import _cuts, _query, pattern
from .agd_formula_join import balance, signature
from .agd_formula_scope import scope_conflict
from .agd_union_prepare import digest, dump
from .agd_variant_sources import _ontology


# Class constraints apply to the entire linear chain, including the carbonyl.
# A plain carboxylate/aldehyde, unspecified ester or acetyl donor is insufficient.
_ACIDS = {
    "CHEBI:57560": (13, 22, None),  # long chain
    "CHEBI:59558": (6, 12, None),   # medium chain
    "CHEBI:78049": (18, 18, 1),     # octadecenoate
}
_ACYL = Chem.MolFromSmarts("[#0]-[CX3](=[OX1])-[O,N]-[#6]")


def _in_scope(code, core, fragment, name=""):
    chain = _linear(Chem.MolFromSmiles(fragment))
    if not chain:
        return False
    length, positions = chain
    if positions and "alkanoyl" in name.casefold():
        return False
    if code in _ACIDS:
        lo, hi, unsaturation = _ACIDS[code]
        return (core == "*C(=O)[O-]" and lo <= length <= hi
                and (unsaturation is None or len(positions) == unsaturation))
    return length >= 4 and Chem.MolFromSmiles(core).HasSubstructMatch(_ACYL)


def _paths(parent, children):
    """A class edge needs a named, non-obsolete witness at every step."""
    queue, seen = [[parent]], {parent}
    for path in queue:
        for child in sorted(children.get(path[-1], ())):
            if child not in seen:
                seen.add(child)
                queue.append(path + [child])
                yield child, path + [child]


def _members(meta, records, children):
    code, core = meta["chebi"], meta["core"]
    entry = records.get(code, {})
    if pattern(entry.get("smiles_string", ""), meta["formula"], meta["charge"]) != ("ok", core):
        return "no_identical_class_graph", {}
    if not entry.get("charge") or int(entry["charge"]) != meta["charge"]:
        return "class_charge_conflict", {}
    # A formula can also describe an exact length/unsaturation class. That
    # formula is checked against each child, never assigned to the open core.
    f = entry.get("generalized_empirical_formula", "")
    if not f or ("R" in f and _composition(f) != _composition(meta["formula"])):
        return "class_formula_conflict", {}
    if code not in _ACIDS and not Chem.MolFromSmiles(core).HasSubstructMatch(_ACYL):
        return "outside_defined_acyl_classes", {}
    query, anchors = _query(core)
    hits, refused = {}, Counter()
    for child, path in _paths(code, children):
        row = records[child]
        key, inchi = row.get("inchi_key_string"), row.get("inchi_string")
        cf, cz = row.get("generalized_empirical_formula", ""), row.get("charge")
        g = _strict(row.get("smiles_string", ""), cf, cz, key) if key and inchi else None
        if (not g or int(cz) != meta["charge"] or Chem.MolToInchi(Chem.MolFromSmiles(g)) != inchi
                or ("R" not in f and _composition(f) != _composition(cf))):
            refused["not_strict_or_incompatible"] += 1
            continue
        cuts = set(_cuts(Chem.MolFromSmiles(g), core, query, anchors))
        if len(cuts) != 1:
            refused["no_unique_cut"] += 1
            continue
        sites, = cuts
        fragment = sites[0][0]
        if not _in_scope(code, core, fragment, meta["name"]) or scope_conflict(meta["name"], core, g, (fragment,)):
            refused["out_of_scope"] += 1
            continue
        item = hits.setdefault(g, dict(child=[], fragment=fragment, formula=cf, charge=int(cz)))
        item["child"].append(child)
        item.setdefault("paths", []).append(path)
    meta.update(rejected=dict(refused), graphs=len(hits))
    return ("verified_members" if hits else "no_verified_member"), hits


def _molecules(root, db):
    raw = root / "var/reaction-integration"
    origin = {}
    for m, name, f, z, payload in db.execute("""
            SELECT DISTINCT c.id,c.name,c.formula,c.charge,m.annotations
            FROM annotation_compound c JOIN metabolite m ON c.id=m.id
            JOIN expansion_molecule e ON e.mid=c.id WHERE e.reason='wildcard' ORDER BY c.id"""):
        obj = json.loads(payload)
        refs = obj["source_members"][obj["representative_legacy_id"]]["cross_references"]
        mnx, = refs["metanetx.chemical"]
        smi, = refs["smiles"]
        original, = refs["metanetx.formula_raw"]
        origin[m] = dict(name=name, mnx=mnx, smiles=smi, formula=original.replace("*", "R"),
                         charge=z, composition=f, seed=obj["cross_references"].get("seed.compound", []))
    props = {cid: (g, f, z, owner) for cid, g, f, z, _, owner
             in _properties(raw, {v["mnx"] for v in origin.values()})}
    wanted = {owner[1] for _, _, _, owner in props.values() if owner and owner[0] == "ChEBI"}
    records, children = _ontology(_check(raw / _CHEBI, _FROZEN[_CHEBI]), wanted, full=True)
    hits = {}
    for m, meta in origin.items():
        g, f, z, owner = props[meta["mnx"]]
        if (g != meta["smiles"] or f.replace("*", "R") != meta["formula"]
                or int(z) != meta["charge"] or _composition(f.replace("*", "")) !=
                _composition(meta["composition"])):
            raise ValueError("Changed MNX wildcard: " + m)
        reason, core = pattern(g, meta["formula"], meta["charge"])
        meta["core"] = core
        if reason == "ok":
            if core.count("*") != 1:
                reason = "multiple_sites"
            elif not owner or owner[0] != "ChEBI":
                reason = "no_preferred_chebi"
            else:
                meta["chebi"] = owner[1]
                reason, members = _members(meta, records, children)
                if members:
                    hits[m] = members
        db.execute("INSERT INTO variant_wildcard VALUES(?,?,?)", (m, reason, dump(meta)))
    return origin, hits


def _source(db, rid, terms, meta, compounds):
    """Compare the representative's entire signed, compartment-specific column."""
    rep, = db.execute("""SELECT json_extract(annotations,'$.representative_legacy_id')
                         FROM reaction WHERE id=?""", (rid,)).fetchone()
    if rep.startswith("mnxr") and rep.endswith("_c"):
        src, acc = "MNX", rep[:-2].upper()
    elif rep.startswith("modelseed:"):
        src, acc = "ModelSEED", rep.partition(":")[2]
    else:
        return None
    row = db.execute("""SELECT packet FROM annotation_source JOIN annotation_origin
                        USING(source,accession) WHERE source=? AND accession=? AND prior_id=?""",
                     (src, acc, rid)).fetchone()
    if not row:
        return None
    record = json.loads(row[0])
    if (record["issue"] or (src == "MNX" and record["balance_flag"] != "B")
            or (src == "ModelSEED" and record["status"] != "OK")):
        return None
    expected, observed = [], []
    for m, k, q in terms:
        if m in meta:
            if src == "MNX":
                cid = meta[m]["mnx"]
            elif len(meta[m]["seed"]) == 1:
                cid, = meta[m]["seed"]
            else:
                return None
            token = (cid, meta[m]["core"])
        else:
            token = ("", compounds[m][2])
        expected.append((token, k, q))
    for cid, k, q in record["terms"]:
        raw, g, issue = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
                                      WHERE source=? AND accession=?""", (src, cid)).fetchone()
        mol = json.loads(raw)
        if g and not issue:
            token = ("", g)
        else:
            status, core = pattern(mol["smiles"], mol["formula"].replace("*", "R"), mol["charge"])
            if status != "ok" or mol.get("obsolete"):
                return None
            token = (cid, core)
        observed.append((token, k, Fraction(q)))
    source_roles = sorted({k for _, k, _ in observed})
    roles = sorted({k for _, k, _ in expected})
    if len(source_roles) != len(roles):
        return None
    for order in permutations(roles):
        mapping = dict(zip(source_roles, order))
        if sorted(expected) == sorted((t, mapping[k], q) for t, k, q in observed):
            return dict(source=src, accession=acc, roles=mapping, terms=record["terms"])
    return None


def _project(terms, meta, hits, compounds, source):
    slots = [(m, k, q) for m, k, q in terms if m in meta]
    if len(slots) != 2 or slots[0][2] != -slots[1][2] or not slots[0][2]:
        return []
    a, b = (row[0] for row in slots)
    across = slots[0][1] != slots[1][1]
    if across and (meta[a]["mnx"] != meta[b]["mnx"] or meta[a]["chebi"] != meta[b]["chebi"]):
        return []
    results = {}
    for ga, gb in product(sorted(hits[a]), sorted(hits[b])):
        if hits[a][ga]["fragment"] != hits[b][gb]["fragment"] or (across and ga != gb):
            continue
        graphs, values, changes = {}, {}, []
        for m, g in sorted({a: ga, b: gb}.items()):
            item = hits[m][g]
            uid = "V8m_" + digest(g)[:24]
            graphs[uid] = [item["child"][0], item["formula"], item["charge"], g]
            values[m] = uid
            changes.append(dict(source_id=m, mid=uid, verified_member=g, core=meta[m]["core"],
                                chebi=meta[m]["chebi"], child=item["child"], paths=item.get("paths", []),
                                fragment=item["fragment"]))
        column = [(values.get(m, m), k, q) for m, k, q in terms]
        forms = {m: graphs[m][1:] if m in graphs else compounds[m] for m, _, _ in column}
        if (balance([(*forms[m][:2], q) for m, _, q in column])
                or not signature([(forms[m][2], k, q) for m, k, q in column])):
            continue
        payload = [[m, k, str(q)] for m, k, q in column]
        proof = dict(source=source, substitutions=changes)
        results[dump(payload)] = dict(terms=payload, graphs=graphs, proof=proof)
    return list(results.values())


def audit(root, db):
    """Write a decision for each unresolved wildcard and its parent equation."""
    db.execute("""CREATE TABLE variant_wildcard(
        mid TEXT PRIMARY KEY REFERENCES annotation_compound, reason TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.execute("""CREATE TABLE variant_wildcard_equation(
        parent TEXT PRIMARY KEY REFERENCES annotation_equation, reason TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    with rdBase.BlockLogs():
        meta, hits = _molecules(root, db)
        unresolved = {m for m, in db.execute("SELECT DISTINCT mid FROM expansion_molecule")}
        compounds = {m: (f, z, g) for m, f, z, g in db.execute(
            "SELECT id,formula,charge,smiles FROM annotation_compound")}
        projected, counts = {}, Counter()
        for rid, part, raw in db.execute("""
                SELECT id,partition,terms FROM annotation_equation WHERE id IN
                 (SELECT equation_id FROM annotation_term JOIN variant_wildcard USING(mid))
                ORDER BY id"""):
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
            missing = sorted({m for m, _, _ in terms if m in meta and m not in hits})
            fixed = sorted({m for m, _, _ in terms if m not in meta and
                            (m in unresolved or not compounds[m][2])})
            detail = dict(unresolved_wildcards=missing, unresolved_fixed=fixed)
            if missing:
                reason = "no_verified_member"
            elif fixed:
                reason = "unresolved_fixed_participant"
            elif not (source := _source(db, rid, terms, meta, compounds)):
                reason = "source_not_confirmed"
            elif not (items := _project(terms, meta, hits, compounds, source)):
                reason = "no_joint_column"
            else:
                reason = "verified_projections"
                projected[rid] = items
                detail.update(source=source, projections=len(items))
                counts[part] += len(items)
            db.execute("INSERT INTO variant_wildcard_equation VALUES(?,?,?)", (rid, reason, dump(detail)))
    return dict(molecules=dict(db.execute("SELECT reason,count(*) FROM variant_wildcard GROUP BY reason")),
                equations=dict(db.execute("SELECT reason,count(*) FROM variant_wildcard_equation GROUP BY reason")),
                projections=dict(counts), projected_graphs=len({m for rows in projected.values()
                    for row in rows for m in row["graphs"]})), projected
