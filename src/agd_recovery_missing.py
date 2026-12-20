"""R13: audit R12 missing graphs; restore only registry-backed lexical loss.

A full InChIKey identifies a record to inspect. It does not prove a particular
tautomer, ionization site or absolute configuration omitted by the original.
Only a single missing aromatic hydrogen, corroborated by the same ChEBI
accession's explicit registry graph and archived identifiers, is repairable here.
"""
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
from fractions import Fraction
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_expand_witness import _FROZEN, _MNX, _compatible, _strict
from .agd_formula_graph import unresolved_stereo
from .agd_formula_join import balance
from .agd_formula_trace import _check, _rows
from .agd_ionic_assignments import _signature
from .agd_position_rules import assess
from .agd_replay_forms import _screen
from .agd_union_prepare import dump
from .agd_variant_phosphate import _formula
from .agd_variant_sources import _ARCHIVE, _equal, _registry


_SEED = _ARCHIVE + "Unique_ModelSEED_Structures.txt"
_SEED_SHA = "b231f95ec5ff87bc5a2bb4d7a750f14daa84ec7317cb0055a6b9414312ef1a6a"
_SCHEMA = (
    """CREATE TABLE recovery_missing(mid TEXT PRIMARY KEY REFERENCES annotation_compound,
       decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE recovery_missing_member(mid TEXT PRIMARY KEY REFERENCES recovery_missing,
       graph TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE recovery_missing_parent(parent TEXT PRIMARY KEY REFERENCES annotation_equation,
       decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE recovery_missing_trial(parent TEXT REFERENCES recovery_missing_parent,
       child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
       substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
       detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(parent,child)) WITHOUT ROWID""",
)


def _sources(root, gaps):
    seed_ids = {d["accession"] for d in gaps.values() if d["source"] == "ModelSEED"}
    seed = defaultdict(dict)
    for row in _rows(_check(root / _SEED, _SEED_SHA), csv.QUOTE_NONE):
        cid = row["ID"]
        if cid in seed_ids:
            if row["Type"] in seed[cid]:
                raise ValueError("Repeated archived structure: " + cid)
            seed[cid][row["Type"]] = row["Structure"]
    keys = set()
    for d in gaps.values():
        cid, old = d["accession"], d["original"]
        if d["source"] == "ModelSEED":
            cached = seed[cid]
            if (cached.get("SMILE", "") != old["smiles"] or
                    cached.get("InChIKey", "") != old["inchikey"]):
                raise ValueError("Different archived structure for " + cid)
            old["inchi"] = cached.get("InChI", "")
        if old["inchikey"]:
            keys.add(old["inchikey"])
    mnx = defaultdict(list)
    path = _check(root / "var/reaction-integration" / _MNX, _FROZEN[_MNX])
    with path.open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            cid, _, owner, f, z, _, inchi, key, graph = line.rstrip("\n").split("\t")
            if key in keys:
                mnx[key].append((cid, owner, f, z, inchi, graph))
    registry = _registry(root, {d["accession"] for d in gaps.values() if d["source"] == "ChEBI"})
    return mnx, registry


def _reverse(spec, old, hits):
    """Diagnostics only; even a reversible InChI can select another tautomer."""
    _, f, z, _ = spec
    key, inchi = old["inchikey"], old["inchi"]
    if not re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", key) or not inchi:
        raise ValueError("Missing complete identifier")
    mol = Chem.MolFromInchi(inchi)
    graph = Chem.MolToSmiles(mol) if mol else ""
    checks = dict(key=key, inchi=inchi, graph=graph, key_match=Chem.InchiToInchiKey(inchi) == key,
                  roundtrip=bool(mol and Chem.MolToInchi(mol) == inchi and Chem.MolToInchiKey(mol) == key),
                  strict=bool(_strict(graph, f, z, key)),
                  compatible=bool(mol and _compatible(old["smiles"], graph)))
    if not checks["key_match"]:
        reason = "identifier_conflict"
    elif not mol:
        reason = "conversion_failed"
    elif not checks["roundtrip"]:
        reason = "roundtrip_failed"
    elif not _equal(f, z, _formula(mol), Chem.GetFormalCharge(mol)):
        reason = "composition_changed"
    elif "." in graph:
        reason = "disconnected"
    elif any(a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomMapNum() for a in mol.GetAtoms()):
        reason = "nonstandard"
    elif unresolved_stereo(mol):
        reason = "unspecified_stereo"
    elif not checks["strict"]:
        reason = "not_strict"
    elif not checks["compatible"]:
        reason = "original_not_confirmed"
    else:
        reason = "requires_source_identity"
    checks["result"] = reason
    matches = []
    for cid, owner, ff, zz, full, raw in hits:
        candidate = _strict(raw, f, z, key) if _equal(f, z, ff, zz) else None
        identical = bool(candidate and inchi == full == Chem.MolToInchi(Chem.MolFromSmiles(candidate)))
        matches.append(dict(id=cid, owner=owner, same_inchi=full == inchi, verified_key_graph=identical,
                            same_reconstruction=identical and candidate == graph))
    return dict(inchi_check=checks, mnx=matches)


def _aromatic(spec, old, registry):
    name, f, z, _ = spec
    raw, key, inchi = old["smiles"], old["inchikey"], old["inchi"]
    if (not raw or Chem.MolFromSmiles(raw) or not _equal(f, z, old["formula"], old["charge"])
            or not key or not inchi or Chem.InchiToInchiKey(inchi) != key):
        return "invalid_source", {}
    # A different tautomer may share the same InChI. Compare the exact
    # isomeric graph against an independently serialized registry record.
    registered = {}
    for graph, ff, zz, sid, status in registry:
        mol = Chem.MolFromSmiles(graph)
        if (mol and _equal(f, z, ff, zz) and Chem.MolToInchi(mol) == inchi
                and Chem.MolToInchiKey(mol) == key):
            registered[Chem.MolToSmiles(mol)] = dict(id=sid, status=status, original=graph)
    hits = []
    for i, token in enumerate(raw):
        if token != "n" or raw[:i].count("[") != raw[:i].count("]"):
            continue
        repaired = raw[:i] + "[nH]" + raw[i + 1:]
        mol = Chem.MolFromSmiles(repaired)
        if not mol or Chem.MolToInchi(mol) != inchi or Chem.MolToInchiKey(mol) != key:
            continue
        graph = Chem.MolToSmiles(mol)
        if graph in registered:
            hits.append(dict(offset=i, replacement="[nH]", original=raw, repaired=repaired,
                             graph=graph, registry=registered[graph], key=key, inchi=inchi))
    if len(hits) != 1 or len(registered) != 1:
        return "no_unique_registry_edit", dict(matches=hits, registry=registered)
    proof, = hits
    graph = proof["graph"]
    if not _strict(graph, f, z, key):
        return "edit_incomplete_graph", proof
    if issue := _screen(spec, graph, True):
        return issue, proof
    if assess(name, graph, graph)[0] == "conflict":
        return "position_conflict", proof
    return "verified_graph", proof

def _anchor(db, parent, terms, specs, changes, gaps):
    """Replay every registered slot, including spectators and explicit H+."""
    contacts = list(db.execute("""SELECT accession,packet FROM annotation_origin
        JOIN annotation_source USING(source,accession)
        WHERE prior_id=? AND source='Rhea' ORDER BY accession""", (parent,)))
    if len(contacts) != 1:
        return "nonunique_authority", {}
    sid, raw = contacts[0]
    packet = json.loads(raw)
    if (packet["id"] != sid or packet["source"] != "Rhea" or packet["status"] != "Approved"
            or packet["transport"] or packet.get("issue") or packet.get("replacements")):
        return "authority_not_supported", {}
    recovered = {gaps[m]["accession"]: m for m in changes}
    if len(recovered) != len(changes):
        return "ambiguous_ids", {}
    signed, slots, ledger = {}, [], []
    for m, role, q in terms:
        graph = changes.get(m, specs[m][3])
        if role != 0 or graph in signed or not Fraction(q) or _screen(specs[m], graph, True):
            return "parent_slot_conflict", dict(mid=m)
        signed[graph] = m, Fraction(q)
        ledger.append((*specs[m][1:3], Fraction(q)))
    if balance(ledger):
        return "unbalanced_parent", {}
    source = []
    for code, role, q in packet["terms"]:
        row = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
            WHERE source='Rhea' AND accession=?""", (code,)).fetchone()
        if not row or role != "0" or not Fraction(q):
            return "source_slot_missing", dict(code=code)
        raw_mol, graph, issue = row
        node = json.loads(raw_mol)
        if node["id"] != code or node["source"] != "Rhea" or not node.get("inchikey"):
            return "invalid_source_molecule", dict(code=code)
        if code in recovered:
            mid = recovered[code]
            orig = gaps[mid]["original"]
            if (issue != "graph_formula_charge_or_stereo" or node["smiles"] != orig["smiles"]
                    or node["inchikey"] != orig["inchikey"]):
                return "changed_missing_source", dict(code=code)
            graph = changes[mid]
        elif issue or not graph or _strict(node["smiles"], node["formula"], node["charge"],
                                          node["inchikey"]) != graph:
            return "invalid_source_molecule", dict(code=code)
        if graph not in signed:
            return "graph_conflict", dict(code=code)
        mid, coeff = signed.pop(graph)
        if ((mid in changes and recovered.get(code) != mid) or
                not _equal(*specs[mid][1:3], node["formula"], node["charge"])
                or _strict(graph, *specs[mid][1:3], node["inchikey"]) != graph):
            return "source_identity_conflict", dict(code=code)
        source.append((code, 0, q, graph))
        slots.append(dict(mid=mid, accession=code, parent_q=str(coeff), source_q=q,
                          graph=graph, key=node["inchikey"]))
    if signed or len({Fraction(s["source_q"]) / Fraction(s["parent_q"]) for s in slots}) != 1:
        return "changed_column", {}
    assigned = [(m, k, q, changes.get(m, specs[m][3])) for m, k, q in terms]
    sig = _signature(assigned)
    if not sig or sig != _signature(source):
        return "changed_signature", {}
    return "source_verified", dict(source="Rhea", source_id=sid, chemical_key=sig[1], terms=terms,
                                   proof=dict(slots=slots, signature=json.loads(sig[2]),
                                              equation=packet["equation"]))


def _parent(db, parent, blockers, specs, members, gaps):
    changes = {m: members[m] for m in blockers if m in members}
    remaining = {m: reason for m, reason in blockers.items() if m not in changes}
    detail = dict(substitutions=changes, remaining=remaining)
    if remaining:
        return "remaining_blockers", detail, None
    raw, partition = db.execute("SELECT terms,partition FROM annotation_equation WHERE id=?",
                                (parent,)).fetchone()
    terms = json.loads(raw)
    if partition != "metabolic" or changes.keys() - {m for m, _, _ in terms}:
        return "unsupported_column", detail, None
    decision, proof = _anchor(db, parent, terms, specs, changes, gaps)
    detail.update(proof)
    if decision != "source_verified":
        return decision, detail, None
    existing = db.execute("""SELECT id,terms,partition,strict_structure FROM annotation_equation
        WHERE chemical_key=?""", (detail["chemical_key"],)).fetchone()
    if not existing:
        return decision, detail, None
    child, raw, other, strict = existing
    child_terms = [(m, k, q, specs[m][3]) for m, k, q in json.loads(raw)]
    sig = _signature(child_terms)
    if (not strict or partition != other or parent == child or not sig
            or detail["proof"]["signature"] != json.loads(sig[2])
            or any(_screen(specs[m], g, True) for m, _, _, g in child_terms)):
        return "existing_column_conflict", dict(detail, target=child), None
    return "registered", dict(detail, target=child), child


@contextmanager
def _atomic(db):
    db.execute("SAVEPOINT recovery_missing_audit")
    try:
        yield
    except BaseException:
        db.execute("ROLLBACK TO recovery_missing_audit")
        raise
    finally:
        db.execute("RELEASE recovery_missing_audit")


def audit(root, db):
    """Add evidence ledgers on an R12 copy, without changing existing records."""
    parents = {}
    for pid, raw in db.execute("SELECT parent,detail FROM replay_space WHERE mode='blocked' ORDER BY parent"):
        blockers = json.loads(raw)["blockers"]
        if "missing_smiles" in blockers.values():
            parents[pid] = blockers
    wanted = {m for blockers in parents.values() for m, v in blockers.items() if v == "missing_smiles"}
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    gaps = {m: dict(json.loads(raw), reason=reason, r9=r9, r11=r11)
            for m, raw, reason, r9, r11 in db.execute("""SELECT g.mid,g.detail,g.reason,a.decision,c.decision
               FROM variant_gap g JOIN reconcile_alias a USING(mid) JOIN replay_ccd c USING(mid)
               ORDER BY g.mid""") if m in wanted}
    if len(parents) != 1173 or len(wanted) != 903 or gaps.keys() != wanted:
        raise ValueError("Incomplete R12 missing-graph inventory")
    mnx, registry = _sources(Path(root), gaps)
    members, counts, decisions, reverse = {}, Counter(), Counter(), Counter()
    with _atomic(db), rdBase.BlockLogs():
        for sql in _SCHEMA:
            db.execute(sql)
        for m, d in gaps.items():
            cid, old = d["accession"], d["original"]
            if specs[m][3] or not _equal(*specs[m][1:3], d["formula"], d["charge"]):
                raise ValueError("Changed missing-graph target: " + m)
            detail = dict(source=d["source"], accession=cid, r8=d["reason"], r9=d["r9"], r11=d["r11"])
            decision = "no_original_graph_or_key"
            if old["inchikey"]:
                detail.update(_reverse(specs[m], old, mnx[old["inchikey"]]))
                decision = detail["inchi_check"]["result"]
                reverse[decision] += 1
            if d["source"] == "ChEBI" and d["reason"] == "source_invalid_smiles":
                decision, detail["edit"] = _aromatic(specs[m], old, registry[cid])
            db.execute("INSERT INTO recovery_missing VALUES(?,?,?)", (m, decision, dump(detail)))
            if decision == "verified_graph":
                members[m] = detail["edit"]["graph"]
                db.execute("INSERT INTO recovery_missing_member VALUES(?,?,?)",
                           (m, members[m], dump(dict(detail["edit"], accession=cid, source="ChEBI"))))
            counts[decision] += 1
        for parent, blockers in parents.items():
            decision, detail, child = _parent(db, parent, blockers, specs, members, gaps)
            decisions[decision] += 1
            db.execute("INSERT INTO recovery_missing_parent VALUES(?,?,?)", (parent, decision, dump(detail)))
            if child:
                db.execute("INSERT INTO recovery_missing_trial VALUES(?,?,?,?,?)",
                           (parent, child, decision, dump(detail["substitutions"]), dump(detail)))
    return dict(molecules=len(gaps), decisions=dict(counts), parents=len(parents),
                parent_decisions=dict(decisions), members=len(members), inchi_checks=dict(reverse),
                archive_sha256=_SEED_SHA, mnx_sha256=_FROZEN[_MNX])
