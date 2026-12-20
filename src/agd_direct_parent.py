"""R20: verify a published BiGG column against its own R11 addresses.

Only full XML keys and independent drawings can complete a molecule. A
single-compartment protonation equivalent has two distinct signatures.
Keep both; never replace the original column, propagate EC, or open flux.
"""
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from rdkit import rdBase

from .agd_cross_bigg import _check_source, _packet
from .agd_expand_witness import _strict
from .agd_formula_trace import _check
from .agd_ionic_assignments import _signature
from .agd_ionic_sites import prove
from .agd_original_forms import _ledger
from .agd_replay_assignments import _row
from .agd_replay_forms import _screen, check_form, space
from .agd_union_catalogue import _typed_terms
from .agd_union_models import _PINS, _XML, _read_xml
from .agd_union_prepare import dump


_SCHEMA = (
    """CREATE TABLE direct_parent_source(accession TEXT PRIMARY KEY REFERENCES direct_xml,
        decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE direct_parent(parent TEXT,ordinal INTEGER,source TEXT NOT NULL CHECK(source='BiGG'),
        accession TEXT REFERENCES direct_parent_source,chemical_key TEXT NOT NULL,
        child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
        substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
        detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(parent,ordinal,source,accession),
        FOREIGN KEY(parent,ordinal) REFERENCES replay_origin,
        FOREIGN KEY(source,accession,parent) REFERENCES annotation_origin,
        CHECK(decision IN ('verified_drawing','registered')),
        CHECK((child IS NOT NULL)=(decision='registered'))) WITHOUT ROWID""",
)


def _source(db, acc, status, child, data, species, xml, strict):
    pkt, = db.execute("SELECT packet FROM annotation_source WHERE source='BiGG' AND accession=?",
                      (acc,)).fetchone()
    drawings = data["molecules"]
    state, rid, proof = _check_source(json.loads(pkt), xml, drawings.get, strict)
    if ((state, rid) != (status, child) or any(data[k] != v for k, v in proof.items())
            or acc != data["accession"] or {m for m, k, q in data["terms"]} != drawings.keys()):
        raise ValueError("Changed BiGG original: " + acc)
    unverified = []
    for mid, d in drawings.items():
        name, f, z, links = species[mid]
        g, key = d["graph"], d["inchikey"]
        if (not key or d["name"] != name or _strict(g, d["formula"], d["charge"], key) != g
                or (f and d["formula"] != f) or (z is not None and d["charge"] != z)):
            raise ValueError("Changed XML molecule: " + mid)
        packet = _packet(db, "BiGG", mid)
        if mid in data["crossed"]:
            state, raw = db.execute("SELECT decision,detail FROM direct_xml_member WHERE mid=?", (mid,)).fetchone()
            if state != "verified" or json.loads(raw) != d or d["original"] != packet:
                raise ValueError("Changed XML member: " + mid)
            external = any(e["source"] not in {"BiGG", "AGD", "MNX"} and e["accession"]
                           and (e["graph"], e["formula"], e["charge"], e["inchikey"]) == (g, f, z, key)
                           for e in d["evidence"])
        else:
            external = (packet.get("structure_source") == "publisher_key"
                        and _strict(packet["smiles"], f, z, key) == g)
        if not external or not name or links.get("inchikey") != {key} or packet["inchikey"] != [key]:
            unverified.append(mid)
    return sorted(unverified)


def _parent(db, parent):
    (raw,) = db.execute("SELECT terms FROM annotation_equation WHERE id=?", (parent,)).fetchone()
    col = list(db.execute("SELECT mid,role,q FROM annotation_term WHERE equation_id=? ORDER BY slot", (parent,)))
    if ([list(v) for v in col] != json.loads(raw)
            or col != list(db.execute("""SELECT metabolite_id,role,coefficient FROM reaction_term
                WHERE reaction_id=? ORDER BY slot""", (parent,)))):
        raise ValueError("Changed parent slots: " + parent)
    proton, = [m for m, in db.execute("""SELECT id FROM annotation_compound WHERE smiles='[H+]'
        AND id NOT IN (SELECT mid FROM replay_form)""")]
    specs, forms = {}, {}
    for mid in {m for m, _, _ in col} | {proton}:
        specs[mid] = db.execute("SELECT name,formula,charge,smiles FROM annotation_compound WHERE id=?",
                                (mid,)).fetchone()
        form = db.execute("SELECT detail FROM replay_form WHERE mid=?", (mid,)).fetchone()
        if form:
            forms[mid] = json.loads(form[0])
    source = [(m, k, Fraction(q)) for m, k, q in col]
    desc = space(source, specs, forms, proton)
    check_form(desc, specs, forms)
    mode, size, saved = db.execute("SELECT mode,size,detail FROM replay_space WHERE parent=?", (parent,)).fetchone()
    if dump(desc) != saved or size != desc["size"]:
        raise ValueError("Changed replay space: " + parent)
    return mode, desc, specs, forms, col


def _trial(db, parent, ordinal, desc, specs, forms):
    record, trial, origin = _row(desc, specs, forms, ordinal)
    old = db.execute("""SELECT t.decision,t.assignment_id,t.issues,a.id,a.chemical_key,a.terms,
        o.assignment_id,o.terms,o.evidence FROM replay_trial t LEFT JOIN replay_origin o USING(parent,ordinal)
        LEFT JOIN replay_assignment a ON t.assignment_id=a.id WHERE t.parent=? AND t.ordinal=?""",
                     (parent, ordinal)).fetchone()
    if not old or old[:3] != trial or (record and (old[3:6] != record or old[6:] != (record[0], *origin))):
        raise ValueError(f"Changed replay address: {parent}@{ordinal}")
    if not record or trial[0] == "coupling_changed":
        return trial[0], None, {}
    terms = json.loads(origin[0])
    if _signature(terms) != record:
        raise ValueError(f"Changed replay signature: {parent}@{ordinal}")
    return trial[0], record, terms


def _verify(data, record, terms, specs, forms, col):
    """Reconcile the XML, original AGD and replayed drawings, separately."""
    _, source = _typed_terms(data["packet"])
    target = [(m, k, Fraction(q)) for m, k, q, g in terms]
    equivalent = data["chemical_key"] != record[1]
    if equivalent and (len({k for m, k, q in target}) != 1 or not any(v["edits"] for v in forms.values())):
        return "distinct_column", {}
    compounds = {m: (d["graph"], d["formula"], d["charge"]) for m, d in data["molecules"].items()}
    if compounds.keys() & specs.keys():
        raise ValueError("Overlapping namespaces")
    changes, proofs = {}, {}
    for m, k, q, g in terms:
        _, f, z, _ = forms[m]["spec"] if m in forms else specs[m]
        if compounds.setdefault(m, (g, f, z)) != (g, f, z):
            return "inconsistent_repeat", {}
        if g != specs[m][3]:
            changes[m] = g
    status, ledger = _ledger(source, target, compounds)
    if status != "verified_column" or abs(Fraction(ledger["scale"])) != 1:
        return "column_or_scale_conflict", {}
    used = set()
    for slot in ledger["slots"]:
        cid, m = slot["mid"], slot["target"]
        if m not in changes:
            if compounds[m] != compounds[cid]:
                return "changed_fixed_member", {}
            continue
        name, f, z, g = specs[m]
        d = data["molecules"][cid]
        if (cid not in data["crossed"] or not name or d["provenance"] != "direct_xml_full_key"
                or (f, z) != compounds[cid][1:]
                or name.casefold() not in {n.casefold() for n in [d["name"]] +
                                            [s for e in d["evidence"] for s in e["names"]]}):
            return "no_original_label_or_key", {}
        original = prove(name, (g, f, z), compounds[cid])
        if not original or original["delta"] or _screen((name, f, z, ""), d["graph"], True):
            return "unsupported_original", {}
        if equivalent:
            if not original["ionic"] or original["stereo"] or not forms[m]["edits"]:
                return "not_internal_proton_transfer", {}
            forward = prove(name, compounds[cid], compounds[m])
            reverse = prove(name, compounds[m], compounds[cid])
            if (not forward or not reverse or forward["stereo"] or reverse["stereo"]
                    or not forward["delta"] or forward["delta"] != -reverse["delta"]
                    or sorted(forward["forward"]) != sorted(reverse["reverse"])):
                return "unverified_ionic_replay", {}
            proofs[m] = dict(original=original, forward=forward, reverse=reverse)
        elif compounds[m] != compounds[cid] or original["forward"] or not original["stereo"]:
            return "not_stereo_resolution", {}
        else:
            proofs[m] = dict(original=original)
        used.add(cid)
    if not changes or proofs.keys() != changes.keys() or used != set(data["crossed"]):
        return "incomplete_evidence", {}
    original_drawings = {m: p["original"]["target"] for m, p in proofs.items()}
    restored = [[m, k, q, original_drawings.get(m, specs[m][3])] for m, k, q in col]
    if not (checked := _signature(restored)) or checked[1] != data["chemical_key"]:
        return "original_stoichiometry_conflict", {}
    return "verified", dict(terms=terms, assignment_id=record[0], replay_chemical_key=record[1],
                            source_chemical_key=data["chemical_key"], original_terms=restored,
                            match="reversible_ionic" if equivalent else "exact_column",
                            substitutions=changes, proofs=proofs, ledger=ledger, annotation_transfer=False)


def _review(db, acc, data, unsupported, strict):
    origins = {p: json.loads(basis) for p, basis in db.execute("""SELECT prior_id,basis FROM annotation_origin
        WHERE source='BiGG' AND accession=?""", (acc,))}
    receipt = dict(origins=origins, unsupported=unsupported, source_chemical_key=data["chemical_key"], trials={})
    if sorted(origins) != data["prior_ids"]:
        raise ValueError("Changed source links: " + acc)
    if not origins:
        return "no_parent", receipt, None
    if len(origins) != 1 or data["prior_ids"] != data["unresolved_parents"]:
        return "no_unique_unresolved_parent", receipt, None
    parent, = origins
    if "reaction_accession" not in origins[parent]:
        return "indirect_reference", receipt, None
    mode, desc, specs, forms, col = _parent(db, parent)
    if mode != "explicit" or desc["coupling"]:
        receipt.update(blockers=desc["blockers"])
        return "coupling_changed" if desc["coupling"] else mode, receipt, None
    if unsupported:
        return "missing_independent_full_key", receipt, None
    hits = []
    for i in range(int(desc["size"])):
        status, record, terms = _trial(db, parent, i, desc, specs, forms)
        if record:
            status, proof = _verify(data, record, terms, specs, forms, col)
            if status == "verified":
                hits.append((i, record[1], proof))
        receipt["trials"][i] = status
    if len(hits) != 1:
        return "no_exact_address" if not hits else "ambiguous_address", receipt, None
    ordinal, key, proof = hits[0]
    child = strict.get(key)
    decision = "registered" if child else "verified_drawing"
    receipt.update(parent=parent, ordinal=ordinal, match=proof["match"], chemical_key=key)
    row = parent, ordinal, "BiGG", acc, key, child, decision, dump(proof["substitutions"]), dump(proof)
    return decision, receipt, row


def audit(root, db):
    """Append receipts, allowing multiple original publications per verified address."""
    species, xml = _read_xml(_check(Path(root) / _XML, _PINS[_XML]))
    strict = dict(db.execute("SELECT chemical_key,id FROM replay_equation WHERE strict_structure"))
    for sql in _SCHEMA:
        db.execute(sql)
    counts, matches, accepted = Counter(), Counter(), {}
    with rdBase.BlockLogs():
        for acc, status, child, raw in db.execute("""SELECT accession,decision,child,detail FROM direct_xml
            WHERE decision='no_strict_target' OR (decision='exact_column'
            AND json_array_length(detail,'$.unresolved_parents')>0) ORDER BY accession"""):
            data = json.loads(raw)
            unsupported = _source(db, acc, status, child, data, species, xml, strict)
            decision, receipt, row = _review(db, acc, data, unsupported, strict)
            db.execute("INSERT INTO direct_parent_source VALUES(?,?,?)", (acc, decision, dump(receipt)))
            if row:
                if accepted.setdefault(row[0], (row[1], row[4])) != (row[1], row[4]):
                    raise ValueError("Competing independent drawings: " + row[0])
                db.execute("INSERT INTO direct_parent VALUES(?,?,?,?,?,?,?,?,?)", row)
                matches[receipt["match"]] += 1
            counts[decision] += 1
    return dict(sources=sum(counts.values()), decisions=dict(counts), matches=dict(matches),
                unique_parents=len(accepted), unique_columns=len({k for i, k in accepted.values()}))
