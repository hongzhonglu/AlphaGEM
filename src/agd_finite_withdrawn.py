"""R18: replay withdrawn *registered* ionic links against original columns.

Only a fixed participant can have its display name superseded for screening.
Both molecular graphs and the historical descriptor warning remain on record.
No new addresses, ECs, direction, genes or transport permissions are inferred.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_ez_index import _compound
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check
from .agd_ionic_columns import match
from .agd_ionic_sites import prove
from .agd_position_rules import assess
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_replay_audit import _check as _warnings, _link_records
from .agd_replay_forms import _acid, _screen
from .agd_rescue_equations import _MNX, _MOLS, _PINS
from .agd_union_catalogue import _encode_key
from .agd_union_mnx import _AUDIT_FILE, _AUDIT_SHA, _CHEBI, _CHEBI_SHA, _mnx_record, _rhea_record
from .agd_union_prepare import dump
from .agd_variant_sources import _equal, _ontology
from .agd_witness_labels import _mnx, _same_owl, _source_molecule
from .agd_witness_matches import _raw


_SCHEMA = """CREATE TABLE finite_withdrawn(
    parent TEXT NOT NULL, child TEXT NOT NULL, decision TEXT NOT NULL,
    substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(parent,child)) WITHOUT ROWID"""
_INPUTS = {_MNX: _PINS[_MNX], _MOLS: _PINS[_MOLS], _AUDIT_FILE: _AUDIT_SHA, _CHEBI: _CHEBI_SHA}


def _published(root, db, equations):
    packets = defaultdict(list)
    codes = defaultdict(set)
    for rid, source, code, text in db.execute("""
            SELECT prior_id,source,accession,packet FROM annotation_origin
            JOIN annotation_source USING(source,accession)
            WHERE source IN ('MNX','Rhea') ORDER BY 1,2,3"""):
        if rid in equations:
            packet = json.loads(text)
            if packet["id"] != code or packet["source"] != source:
                raise ValueError("Changed source identity: " + code)
            packets[rid, source].append(packet)
            codes[source].add(code)
    directory = root / "var/reaction-integration"
    raw = _raw(_check(directory / _MNX, _PINS[_MNX]), codes["MNX"])
    rhea = {}
    with _check(root / _AUDIT_FILE, _AUDIT_SHA).open() as stream:
        for line in stream:
            row = json.loads(line)
            code = row["master_id"]
            if code in codes["Rhea"]:
                if code in rhea:
                    raise ValueError("Repeated Rhea record: " + code)
                rhea[code] = row
    wanted = defaultdict(set)
    for (rid, source), group in packets.items():
        for packet in group:
            code, refs = packet["id"], packet["raw_refs"]
            original = (_mnx_record(code, *raw[code], set(refs)) if source == "MNX"
                        else _rhea_record(rhea[code], refs))
            if packet != original:
                raise ValueError("Changed published equation: " + code)
            wanted[source].update(m for m, k, q in packet["terms"])
    molecules = _mnx(directory, wanted["MNX"])
    owl, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), wanted["Rhea"])
    return packets, molecules, owl, rhea


def _mnx_read(db, code, record, strict, allowed):
    if not record or code in {"MNXM01", "MNXM02", "MNXM03"}:
        return None
    text, issue = db.execute("""SELECT packet,issue FROM annotation_molecule
        WHERE source='MNX' AND accession=?""", (code,)).fetchone()
    packet = dict(source="MNX", id=code, **{k: v for k, v in record.items() if k != "inchi"})
    if json.loads(text) != packet:
        raise ValueError("Changed MNX compound: " + code)
    f, z, key = record["formula"], record["charge"], record["inchikey"]
    mol = Chem.MolFromSmiles(record["smiles"])
    if not mol:
        return None
    g = Chem.MolToSmiles(mol)
    if (not _source_molecule(record["smiles"], f, z, g, key)
            or Chem.MolToInchi(mol) != record["inchi"]):
        return None
    if not issue:
        return strict("MNX", code)
    if (issue == "graph_formula_charge_or_stereo" and g in allowed
            and any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mol))):
        return g, f, z


def _where(issues, modes):
    scopes = defaultdict(set)
    for item in issues:
        m = item["mid"]
        if (m in modes or item["graph"] != item["original"]
                or item["reason"] != "absolute_descriptor_conflict"):
            return set()
        scopes[m].add(item["scope"])
    return set(scopes) if all(v == {"parent_projection", "child"} for v in scopes.values()) else set()


def _label(db, m, spec, records, owl, primary, members):
    name, f, z, g = spec
    raw, = db.execute("SELECT annotations FROM metabolite WHERE id=?", (m,)).fetchone()
    _, rep, _, graph, status, _, _ = _compound(m, f, z, raw)
    entry = json.loads(raw)["source_members"][rep]
    if graph != g or status != "ok" or entry["original_name"] != name:
        raise ValueError("Changed representative: " + m)
    refs = entry["cross_references"]
    codes = refs.get("metanetx.chemical", ())
    if len(codes) != 1 or codes[0] not in members:
        return None
    code = codes[0]
    record = records[code]
    key, title = record["inchikey"], record["name"]
    cid = record["preferred"].upper()
    if cid not in refs.get("chebi", ()) or cid not in owl:
        return None
    participants = [p for p in primary["participants"] if p["accession"] == cid]
    if (not title or title == name or title not in owl[cid]["names"]
            or len(participants) != 1 or participants[0]["name"] != title
            or participants[0]["inchikey"] != key
            or not _equal(f, z, record["formula"], record["charge"])
            or not _source_molecule(record["smiles"], f, z, g, key)
            or not _same_owl(owl[cid], g, f, z, key)):
        return None
    return dict(representative=rep, original_name=name, screen_name=title, graph=g,
                mnx=code, chebi=cid, inchikey=key, publisher_names=sorted(owl[cid]["names"]))


def _column(db, rid, strict, specs):
    raw, key, partition, complete = db.execute("""SELECT terms,chemical_key,partition,strict_structure
        FROM replay_equation WHERE id=?""", (rid,)).fetchone()
    terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
    for m, k, q in terms:
        if m not in specs:
            specs[m] = tuple(db.execute("""SELECT name,formula,charge,smiles
                FROM annotation_compound WHERE id=?""", (m,)).fetchone())
    sig = signature([(specs[m][3], k, q) for m, k, q in terms])
    stored = sig if strict else signature([("id:" + m, k, q) for m, k, q in terms])
    if (strict != complete or not sig or _encode_key(stored) != key
            or balance([(*specs[m][1:3], q) for m, k, q in terms])):
        raise ValueError("Changed historical equation: " + rid)
    return terms, sig, partition


def _replay(left, right, specs, modes, options, historical, substitutions, detail):
    compounds = {m: (g, f, z) for m, (n, f, z, g) in specs.items()}

    def proof(m, new):
        if m not in modes and compounds[m] == compounds[new]:
            return dict(identical=True)
        result = prove(specs[m][0], compounds[m], compounds[new])
        if (not result or m not in modes and result["stereo"]
                or options.get(m) and result["projected"] not in options[m]):
            return None
        return result

    decision, replay = match(left, right, compounds, proof)
    detail.update(replay=replay, match=decision)
    if decision != "verified_column":
        return decision
    changes = {slot["mid"]: slot["target"] for slot in replay["slots"]}
    if changes != substitutions or dump(replay) != dump(historical):
        return "different_proof"
    names = {m: (n, g) for m, (n, f, z, g) in specs.items()}
    records = list(_link_records(left, right, replay, names))
    if _warnings(names, records):
        return "remaining_veto"
    ions = {slot["mid"]: slot["evidence"]["ionic"] for slot in replay["slots"]
            if slot["evidence"].get("ionic")}
    for scope, mid, role, q, graph in records:
        spec = specs[mid]
        if scope == "parent_projection" and mid in ions:
            # A neutral acid projection is a temporary drawing. Screen it
            # after the same reversible terminal-OH edit as the source.
            pre = _acid(spec)
            post = _acid((*spec[:3], graph))
            sites = sorted([a["center"], i] for a in ions[mid] for i in a["hydroxyl"])
            if (not pre or not post or sorted(pre[1]["sites"]) != sites
                    or pre[0][1:3] != post[0][1:3] or len(post[1]["sites"]) != len(sites)):
                return "unverified_phosphate"
            detail.setdefault("ionic_screen", {})[mid] = dict(before=pre, after=post)
            spec, graph = pre[0], post[0][3]
        if reason := _screen(spec, graph, True):
            return reason
        if assess(spec[0], spec[3], graph)[0] == "conflict":
            return "positional_conflict"
    return "registered"


def _review(db, pair, sources, modes, options, detail):
    parent, child, relation, subs, proof, issues = pair
    packets, mnx, owl, rhea = sources
    detail.update(prior_issues=issues, originals=[], labels={}, inputs=_INPUTS, transferred_ec=False)
    fixed = _where(issues, modes)
    if relation != "r10_registered_ionic" or not fixed or any(subs.get(m) != m for m in fixed):
        return "other_veto"
    specs = {}
    left, key, part = _column(db, parent, False, specs)
    right, target, to = _column(db, child, True, specs)
    if part != "metabolic" or to != part:
        return "requires_topology_review"
    names = {m: (n, g) for m, (n, f, z, g) in specs.items()}
    if _warnings(names, _link_records(left, right, proof, names)) != issues:
        raise ValueError("Changed descriptor history: " + parent)
    allowed = {specs[m][3] for m, k, q in left if modes.get(m) in {"stereo", "unsupported_centres"}}
    strict = _source_reader(db, {})
    members = None
    for rid, source, sig in ((parent, "MNX", key), (child, "MNX", target), (child, "Rhea", target)):
        if len(packets[rid, source]) != 1:
            return "missing_unique_published_column"
        packet, = packets[rid, source]
        codes = {code for code, k, q in packet["terms"]}
        if packet["transport"]:
            return "requires_topology_review"
        if source == "MNX":
            members = codes if members is None else members & codes
            permitted = allowed if rid == parent else set()
            data = {c: _mnx_read(db, c, mnx.get(c), strict, permitted) for c in sorted(codes)}
        else:
            primary = rhea[packet["id"]]
            data = {c: strict(source, c) for c in sorted(codes)}
            for p in primary["participants"]:
                cid = p["accession"]
                if (not data.get(cid) or cid not in owl
                        or not _same_owl(owl[cid], *data[cid], p["inchikey"])):
                    return "unverified_rhea_molecule"
        status = _original(packet, sig, lambda s, c: data.get(c) if s == source else None)
        detail["originals"].append(dict(id=rid, packet=packet, column=status, molecules=data))
        if status != "exact_column":
            return status
    for m in sorted(fixed):
        label = _label(db, m, specs[m], mnx, owl, primary, members)
        if not label:
            return "missing_joint_label"
        detail["labels"][m] = label
        specs[m] = (label["screen_name"], *specs[m][1:])
    return _replay(left, right, specs, modes, options, proof, subs, detail)


def audit(root, db):
    """Review every historical link of a still unresolved R17 equation."""
    pairs = [(p, c, r, json.loads(s), json.loads(d), json.loads(i or "[]"))
             for p, c, r, s, d, i in db.execute("""
             SELECT e.parent,e.child,e.relation,e.substitutions,e.proof,a.issues
             FROM expansion_instance e JOIN original_outcome o ON e.parent=o.id
             LEFT JOIN replay_link_audit a USING(parent,child)
             WHERE NOT o.strict_structure AND NOT o.children ORDER BY 1,2""")]
    modes = dict(db.execute("SELECT mid,mode FROM variant_axis"))
    options = defaultdict(set)
    for m, g in db.execute("""SELECT mid,smiles FROM expansion_molecule WHERE status='verified_member'
            UNION SELECT mid,smiles FROM variant_witness UNION SELECT mid,graph FROM reconcile_member"""):
        options[m].add(g)
    rows, counts = [], Counter()
    with rdBase.BlockLogs():
        sources = _published(Path(root), db, {r for pair in pairs for r in pair[:2]}) if pairs else None
        for pair in pairs:
            detail = {}
            status = _review(db, pair, sources, modes, options, detail)
            rows.append((*pair[:2], status, dump(pair[3]), dump(detail)))
            counts[status] += 1
    db.execute(_SCHEMA)
    db.executemany("INSERT INTO finite_withdrawn VALUES(?,?,?,?,?)", rows)
    return dict(total=len(rows), decisions=dict(counts), inputs=_INPUTS)
