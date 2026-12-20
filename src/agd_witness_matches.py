"""Audit R14 signature coincidences. A graph hit alone is never a class edge.

Compare independent, frozen source drawings and full signed equations.
A supported name is a display overlay only, not a graph change, EC or flux.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_stereo import refines
from .agd_expand_witness import _strict
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check, _rows
from .agd_ionic_assignments import _signature
from .agd_ionic_sites import prove
from .agd_reconcile_inorganic import _drawing, _original, _source_reader, _witness
from .agd_recovery_labels import _optical
from .agd_replay_forms import _screen
from .agd_rescue_equations import _MNX, _MOLS, _PINS, _SRC, _XREF, _column
from .agd_union_catalogue import _scope
from .agd_union_external import _DIR, _RAW, _parse
from .agd_union_prepare import dump
from .agd_variant_sources import _equal, _ontology, _registry


_SCHEMA = """
CREATE TABLE witness_name(mid TEXT PRIMARY KEY REFERENCES annotation_compound,name TEXT NOT NULL,
    detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE witness_match(parent TEXT,ordinal INTEGER,child TEXT NOT NULL REFERENCES annotation_equation,
    decision TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,ordinal),
    FOREIGN KEY(parent,ordinal) REFERENCES replay_match) WITHOUT ROWID;
"""
_KEGG_R = _DIR["KEGG"] + "/KEGG_reactions.tsv"
_KEGG_C = _DIR["KEGG"] + "/KEGG_compounds.tsv"
_STRUCT = _SRC + "KEGG/smiles.tsv"
_INPUTS = {k: _PINS[k] for k in (_MNX, _MOLS, _XREF, _STRUCT)}
_INPUTS.update({_KEGG_R: "3c0222b4de5f0e68a906173d7604140b1c93e99f3ede9a86bd72fa72dd92f819",
                _KEGG_C: "c83e5fa3b3975c1e6dd04ab5be623c4edd59e8d7d03b0d9ab5c82728aa1fb4d0"})


def _matches(db):
    strict = {key: rid for rid, key in db.execute("SELECT id,chemical_key FROM replay_equation WHERE strict_structure")}
    weak = {p for p, in db.execute("SELECT id FROM boundary_outcome WHERE structure='hypotheses_only'")}
    targets = {uid: strict[k] for uid, k in db.execute("SELECT id,chemical_key FROM replay_assignment") if k in strict}
    hits = [(p, n, uid, targets[uid]) for p, n, uid in db.execute(
        "SELECT parent,ordinal,assignment_id FROM position_active_origin") if p in weak and uid in targets]
    if len(hits) != 24 or len({p for p, *_ in hits}) != 17:
        raise ValueError("Unexpected R14 signature cohort")
    return sorted(hits)


def _raw(path, ids):
    rows = {}
    with path.open() as stream:
        for line in stream:
            code, _, rest = line.partition("\t")
            if code in ids:
                if code in rows:
                    raise ValueError("Ambiguous source ID: " + code)
                rows[code] = rest.rstrip("\n").split("\t")
    return rows


def _load(root, db, hits, refs):
    files = {f: _check(root / _RAW / f, sha) for f, sha in _INPUTS.items()}
    parents, targets = {p for p, *_ in hits}, {t for *_, t in hits}
    links = defaultdict(list)
    for p, source, sid in db.execute("SELECT prior_id,source,accession FROM annotation_origin"):
        if p in parents and source in ("MNX", "KEGG", "Rhea"):
            links[p, source].append(sid)
    for t, source, sid in db.execute("""SELECT equation_id,source,accession FROM annotation_source
            WHERE source IN ('MNX','KEGG') AND decision IN ('exact','new_closed')"""):
        if t in targets:
            links[t, source].append(sid)
    wanted = {code for (_, s), ids in links.items() if s == "MNX" for code in ids}
    reactions = _raw(files[_MNX], wanted)
    mids = {m for text, *_ in reactions.values() for m, k, q in _column(text)}
    mids.update(code for r in refs.values() for code in r.get("metanetx.chemical", []))
    molecules = _raw(files[_MOLS], mids)
    codes = {code for r in refs.values() for code in r.get("chebi", [])}
    entries, children = _ontology(_check(root / _CHEBI, _CHEBI_SHA), codes)
    registry = _registry(root, entries)
    verified = {}
    for code, data in entries.items():
        raw, f, z = (data.get(k) for k in ("smiles_string", "generalized_empirical_formula", "charge"))
        if not raw or not f or not re.fullmatch("-?[0-9]+", str(z)):
            continue
        mol = _drawing(raw, f, int(z))
        if mol:
            g, key, inchi = Chem.MolToSmiles(mol), Chem.MolToInchiKey(mol), Chem.MolToInchi(mol)
            result, evidence = _witness(data, registry.get(code, []), g, f, int(z), key, inchi)
            if result == "confirmed":
                verified[code] = dict(graph=g, key=key, inchi=inchi, formula=f, charge=int(z),
                                      names=sorted(data["names"]), registry=evidence)
    kegg = {code for (_, s), ids in links.items() if s == "KEGG" for code in ids}
    mapping = _raw(files[_XREF], {"keggR:" + code for code in kegg})
    equations = {r["id"]: r for r in _rows(files[_KEGG_R], csv.QUOTE_NONE) if r["id"] in kegg}
    ids = {m for row in equations.values() for m, _, _ in _parse(row["equation"], "history")[0]}
    compounds = {r["id"]: r for r in _rows(files[_KEGG_C], csv.QUOTE_NONE) if r["id"] in ids}
    return links, reactions, molecules, verified, children, (equations, compounds, _raw(files[_STRUCT], ids), mapping)


def _mnx_graph(row):
    name, owner, f, z, _, inchi, key, smiles = row
    if not key or not re.fullmatch("-?[0-9]+", z):
        return None
    mol = _drawing(smiles, f, int(z))
    if not mol or Chem.MolToInchi(mol) != inchi or Chem.MolToInchiKey(mol) != key:
        return None
    return Chem.MolToSmiles(mol)


def _rename(spec, refs, molecules, verified):
    """Require a single assigned carbon and two agreeing source names; never infer R/S from D/L."""
    old, f, z, g = spec
    if not g or _screen(spec, g, True) != "absolute_descriptor_conflict":
        return None
    mol = Chem.MolFromSmiles(g)
    rdCIPLabeler.AssignCIPLabels(mol)
    atoms = [a for a in mol.GetAtoms() if a.HasProp("_CIPCode")]
    if len(atoms) != 1 or atoms[0].GetAtomicNum() != 6:
        return None
    cip = atoms[0].GetProp("_CIPCode")
    ids = refs.get("metanetx.chemical", [])
    if cip not in ("R", "S") or len(ids) != 1 or ids[0] not in molecules:
        return None
    row = molecules[ids[0]]
    name, owner, ff, zz, _, inchi, key, raw = row
    code = owner.upper()
    entry = verified.get(code)
    if (code not in refs.get("chebi", []) or not entry or name not in entry["names"]
            or not name.startswith("(" + cip + ")-") or not _equal(f, z, ff, zz)
            or _mnx_graph(row) != g or entry["graph"] != g or entry["key"] != key
            or entry["inchi"] != inchi or _strict(raw, f, z, key) != g):
        return None
    return dict(original=old, name=name, cip=cip, mnx=ids[0], chebi=code, inchikey=key, inchi=inchi,
                graph=g, mnx_smiles=raw, registry=entry["registry"])


def _relative(name, base, target, refs, change, verified, children):
    """Document D/L using the named conjugate and a reversible single-proton edit."""
    label = re.fullmatch(r"(.+), \(([DL])\)-isomer", name)
    if not label:
        return None
    expected = (label[2] + "-" + label[1]).casefold()
    child = change["chebi"]
    if verified[child]["graph"] != target or not refines(base, target):
        return None
    roots = [c for c in refs.get("chebi", []) if c in verified]
    edges = [c for c in roots if verified[c]["graph"] == base and child in children.get(c, ())]
    if len(edges) != 1:
        return None
    proof = []

    def spec(record):
        return record["graph"], record["formula"], record["charge"]

    for root in roots:
        for cid in sorted(children.get(root, ())):
            leaf = verified.get(cid)
            if not leaf or expected not in {s.casefold() for s in leaf["names"]}:
                continue
            if not refines(verified[root]["graph"], leaf["graph"]):
                continue
            receipt = prove("", spec(leaf), spec(verified[child]))
            if receipt and not receipt["stereo"] and abs(receipt["delta"]) == 1:
                proof.append(dict(class_edge=[edges[0], child], named_edge=[root, cid], alias=expected,
                                  conjugate=receipt, named_key=leaf["key"]))
    return proof[0] if len(proof) == 1 else None


def _parent_original(db, ids, origin, root, entry, expected):
    """The one non-strict graph must itself be the documented ChEBI class."""
    fixed = _source_reader(db, {})

    def read(source, mid):
        if mid != root:
            return fixed(source, mid)
        row = db.execute("SELECT packet FROM annotation_molecule WHERE source=? AND accession=?",
                         (source, mid)).fetchone()
        if not row:
            return None
        rec = json.loads(row[0])
        mol = _drawing(rec.get("smiles"), entry["formula"], entry["charge"])
        if (mol and rec["source"] == source and rec["id"] == mid and rec.get("inchikey") == entry["key"]
                and _equal(entry["formula"], entry["charge"], rec.get("formula"), rec.get("charge"))
                and Chem.MolToSmiles(mol) == entry["graph"]):
            return entry["graph"], entry["formula"], entry["charge"]
        return None

    for sid in ids:
        if origin["owner"] != "rh:" + sid:
            continue
        rec = json.loads(db.execute("SELECT packet FROM annotation_source WHERE source='Rhea' AND accession=?",
                                    (sid,)).fetchone()[0])
        if (rec["source"] == "Rhea" and rec["id"] == sid and sum(m == root for m, _, _ in rec["terms"]) == 1
                and _original(rec, expected, read) == "exact_column"):
            return dict(source="Rhea", accession=sid, terms=rec["terms"], class_key=entry["key"])
    return None


def _mnx_proofs(db, ids, requested, reactions, molecules):
    proofs = []
    for sid in sorted(ids):
        packet = json.loads(db.execute("SELECT packet FROM annotation_source WHERE source='MNX' AND accession=?",
                                       (sid,)).fetchone()[0])
        if _scope(packet) or packet.get("projection") or sid not in reactions:
            continue
        text, owner, _, flag, transport = reactions[sid]
        terms = _column(text)
        if (not terms or flag != "B" or transport or packet["id"] != sid or packet["source"] != "MNX"
                or packet["equation"] != text or packet["preferred"] != owner
                or packet["terms"] != [[m, k, str(q)] for m, k, q in terms]):
            continue
        slots, ledger = [], []
        for m, k, q in terms:
            row = molecules.get(m)
            if not row or not (g := _mnx_graph(row)):
                break
            slots.append((g, k, q))
            ledger.append((row[2], int(row[3]), q))
        else:
            if not balance(ledger) and signature(slots) == requested:
                proofs.append(dict(id=sid, owner=owner, terms=packet["terms"], equation=text,
                                   molecule_keys={m: molecules[m][6] for m, _, _ in terms}))
    return proofs


def _kegg_column(sid, parent, code, label, target, expected, archive):
    """The archived KEGG equation, its MNX cross-reference and both drawings must agree."""
    equations, compounds, structures, mapping = archive
    xref = mapping.get("keggR:" + sid)
    if (not xref or xref[0] != parent["id"] or parent["owner"] != "keggR:" + sid or sid not in equations
            or not label):
        return None
    text = equations[sid]["equation"]
    terms, issue = _parse(text, "history")
    alt, other = _parse(xref[1].split("||")[-1], "xref")
    if (issue or other or len({k for _, k, _ in terms}) != 1 or len({k for _, k, _ in alt}) != 1
            or sorted((m, q) for m, _, q in terms) != sorted((m, q) for m, _, q in alt)):
        return None
    signed, ledger, keys = [], [], {}
    for m, k, q in terms:
        if m not in structures or m not in compounds:
            return None
        row = compounds[m]
        raw, f, z = structures[m]
        key = row["inchikey"]
        g = _strict(raw, f, z, key)
        if (not key or not g or row["formula"] != f or _strict(row["smiles"], f, z, key) != g
                or m == code and (g != target or label not in {_optical(n) for n in row["names"].split("|")})):
            return None
        signed.append((g, k, Fraction(q)))
        ledger.append((f, int(z), Fraction(q)))
        keys[m] = key
    if code not in keys or balance(ledger) or signature(signed) != expected:
        return None
    return dict(source="KEGG", accession=sid, equation=text, xref=xref[1], keys=keys, member=code)


def _audit_one(db, row, specs, refs, names, inputs):
    p, n, uid, child = row
    links, reactions, molecules, verified, children, archive = inputs
    trial = db.execute("""SELECT x.child,x.decision,x.substitutions,x.proof,o.terms,s.detail
        FROM replay_match x JOIN replay_origin o USING(parent,ordinal) JOIN replay_space s USING(parent)
        WHERE x.parent=? AND x.ordinal=?""", (p, n)).fetchone()
    if not trial or trial[0] != child:
        raise ValueError("Missing R14 match: " + p)
    _, prior, raw, proof, original, desc = trial
    sub, before, column, space = map(json.loads, (raw, proof, original, desc))

    def fetch(rid):
        part, terms = db.execute("SELECT partition,terms FROM annotation_equation WHERE id=?", (rid,)).fetchone()
        slots = [(m, k, Fraction(q), specs[m][3]) for m, k, q in json.loads(terms)]
        if balance([(*specs[m][1:3], q) for m, k, q, _ in slots]):
            raise ValueError("Unbalanced registered equation: " + rid)
        return part, slots

    part, source = fetch(p)
    other, target = fetch(child)
    sig = _signature(target)
    if (not sig or sig != _signature(column) or sig[0] != uid or before["id"] != uid or before["address"] != n
            or sub != {m: g for m, k, q, g in column if g != specs[m][3]}):
        raise ValueError(f"Changed signed assignment: {p}@{n}")
    detail = dict(key=sig[1], previous=prior, protons=space["protons"], unresolved=before["unresolved"],
                  conflicts=before["conflicts"])
    if space["coupling"] or part != other or prior == "topology_conflict":
        return "changed_coupling", sub, detail
    if space["edits"] or _signature([(m, k, q, sub.get(m, g)) for m, k, q, g in source]) != sig:
        return "changed_original_column", sub, detail
    result = db.execute("SELECT decision,detail FROM recovery_label WHERE parent=? AND ordinal=?",
                        (p, n)).fetchone()
    if result and result[0] == "source_specific":
        return "source_specific_only", sub, dict(detail, scope=json.loads(result[1])["scope"])
    if part != "metabolic":
        for sid in links[p, "MNX"]:
            packet = json.loads(db.execute("SELECT packet FROM annotation_source WHERE source='MNX' AND accession=?",
                                           (sid,)).fetchone()[0])
            if _scope(packet) == "only_boundary_references":
                return "boundary_only", sub, dict(detail, mnx=sid, references=packet["refs"])
        return "no_independent_transport", sub, detail
    if len(sub) != 1 or before["prior"] != "structure_or_sign":
        return "unsupported_membership", sub, detail
    m, graph = next(iter(sub.items()))
    name, f, z, base = specs[m]
    if not refines(base, graph) or _strict(graph, f, z) != graph or _screen(specs[m], graph, True):
        return "incompatible_member", sub, detail
    for t, k, q, g in target:
        expected_name = names[t]["name"] if t in names else specs[t][0]
        if _screen((expected_name, *specs[t][1:]), g, True):
            return "unresolved_name_graph_conflict", sub, detail
    parent_key = signature([(g, k, q) for _, k, q, g in source])
    target_key = signature([(g, k, q) for _, k, q, g in target])
    origins = _mnx_proofs(db, links[p, "MNX"], parent_key, reactions, molecules)
    mnx = refs[m].get("metanetx.chemical", [])
    if (len(mnx) != 1 or len(origins) != 1 or mnx[0] not in origins[0]["molecule_keys"]
            or _mnx_graph(molecules[mnx[0]]) != base):
        return "no_matching_parent_original", sub, detail
    parent = origins[0]
    detail.update(parent=parent, member=m, original_name=name)
    if prior == "name_graph_conflict":
        corrected = [t for t, k, q, g in target if g == graph and t in names]
        if len(corrected) != 1 or set(corrected) != before["conflicts"].keys():
            return "unresolved_name_graph_conflict", sub, detail
        change = names[corrected[0]]
        proof = _relative(name, base, graph, refs[m], change, verified, children)
        if not proof:
            return "relative_label_not_supported", sub, detail
        root = proof["class_edge"][0]
        receipt = _parent_original(db, links[p, "Rhea"], parent, root, verified[root], parent_key)
        if not receipt:
            return "no_matching_primary_class", sub, detail
        targets = _mnx_proofs(db, links[child, "MNX"], target_key, reactions, molecules)
        if len(targets) != 1 or change["mnx"] not in targets[0]["molecule_keys"]:
            return "no_matching_child_original", sub, detail
        detail.update(method="registered_conjugate", leaf=corrected[0], target=targets[0],
                      proof=proof, original=receipt)
        return "registered", sub, detail
    if prior != "unresolved_label" or before["conflicts"]:
        return "previous_veto", sub, detail
    if not result:
        raise ValueError("Missing source review: " + p)
    owl = json.loads(result[1])["sites"].get(m, {}).get("owl")
    if owl and owl["rule"] == "different_named_member":
        return "different_named_member", sub, dict(detail, evidence=owl)
    codes = refs[m].get("kegg.compound", [])
    label = _optical(name)
    molecule = molecules[mnx[0]]
    if not label:
        return "unverified_geometry", sub, detail
    if (len(codes) != 1 or _optical(molecule[0]) != label or molecule[1] != "keggC:" + codes[0]):
        return "unverified_optical_member", sub, detail
    proofs = [_kegg_column(code, parent, codes[0], label, graph, target_key, archive)
              for code in sorted(set(links[p, "KEGG"]) & set(links[child, "KEGG"]))]
    if len(proofs) != 1 or not proofs[0]:
        return "no_matching_archive", sub, detail
    detail.update(method="reciprocal_archive", target=proofs[0])
    return "registered", sub, detail


def audit(root, db):
    """Append evidence only. R14 graphs, source decisions and ECs are never rewritten."""
    hits = _matches(db)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    refs = {}
    for rid in sorted({x for p, _, _, t in hits for x in (p, t)}):
        for m, raw in db.execute("""SELECT mid,annotations FROM annotation_term JOIN metabolite ON id=mid
                WHERE equation_id=?""", (rid,)):
            data = json.loads(raw)
            refs[m] = data["source_members"][data["representative_legacy_id"]]["cross_references"]
    with rdBase.BlockLogs():
        inputs = _load(root, db, hits, refs)
        names = {m: proof for m, r in sorted(refs.items())
                 if (proof := _rename(specs[m], r, inputs[2], inputs[3]))}
        reviewed = [(p, n, t, *_audit_one(db, (p, n, u, t), specs, refs, names, inputs)) for p, n, u, t in hits]
    for stmt in _SCHEMA.split(";"):
        if stmt.strip():
            db.execute(stmt)
    db.executemany("INSERT INTO witness_name VALUES(?,?,?)",
                   ((m, d["name"], dump(d)) for m, d in names.items()))
    db.executemany("INSERT INTO witness_match VALUES(?,?,?,?,?,?)",
                   ((p, n, t, result, dump(sub), dump(d)) for p, n, t, result, sub, d in reviewed))
    return dict(reviewed=len(reviewed), names=len(names), decisions=dict(Counter(r[3] for r in reviewed)),
                methods=dict(Counter(r[5]["method"] for r in reviewed if r[3] == "registered")),
                inputs={_CHEBI: _CHEBI_SHA, **{str(_RAW / k): v for k, v in _INPUTS.items()}})
