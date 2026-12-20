"""Relate independently registered transfer columns with two-way cargo resonance.

The MNX marker and free hydrogen ion remain distinct. Recheck the original
R14 gates, the frozen publishers and unscaled slots, including explicit H+.
Only record a relationship to the existing column, never a parent rewrite.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_boundary_pmf import _definitions, _pair, _parent, _review, _same_molecule
from .agd_broad_forms import _resonance
from .agd_expand_witness import _strict
from .agd_finite_missing import _BASE
from .agd_formula_trace import _SEED_MANIFEST, _check, _snapshot
from .agd_ionic_assignments import _signature
from .agd_rescue_equations import _MNX, _PINS
from .agd_union_prepare import dump
from .agd_variant_sources import _equal
from .agd_witness_labels import _mnx


_DEPR = "full/modelseed-v27-review/b-mnx45-reac_depr.tsv"
_PIN = "d2357ff0efa0d9949f3a41220d515c6c2fa415816bd9b54fa4172885896eeb9f"
_SCHEMA = """CREATE TABLE broad_cargo(
    parent TEXT, child TEXT, decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(parent,child), CHECK(parent<>child),
    FOREIGN KEY(parent,child) REFERENCES boundary_pmf_trial(parent,child)) WITHOUT ROWID"""
_CASES = """SELECT t.parent,t.child,t.detail,r.detail FROM boundary_pmf_trial t
    JOIN boundary_pmf r USING(parent) JOIN direct_outcome o ON o.id=t.parent
    WHERE t.decision='rejected' AND o.structure='missing_required_evidence'
    AND EXISTS (SELECT 1 FROM json_each(t.detail,'$.witnesses') x
                WHERE json_extract(x.value,'$.result')='no_reversible_edit') ORDER BY 1,2"""


def _compare(a, b):
    """Identical InChI alone can mask proton moves or stereo differences."""
    left, right = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    if not left or not right or a == b:
        return "invalid_comparison", {}
    inchi, key = Chem.MolToInchi(left), Chem.MolToInchiKey(left)
    if not inchi or inchi != Chem.MolToInchi(right) or not key or key != Chem.MolToInchiKey(right):
        return "different_cargo_identity", {}
    forward, reverse = b in _resonance(a), a in _resonance(b)
    state = ("registered" if forward and reverse else
             "one_way_resonance" if forward or reverse else "no_resonance")
    return state, dict(source=a, target=b, inchi=inchi, inchikey=key, forward=forward, reverse=reverse)


def _shape(terms, carrier):
    """Compare absolute amounts as well as signed ratios; no rescaling."""
    pair = _pair(terms, carrier)
    if pair:
        return pair[1], next(abs(Fraction(q)) for m, _, q in terms if m == carrier)


def _material(root, cases):
    raw = root / "var/reaction-integration"
    base = root / _BASE
    receipt = json.loads(_check(base / "snapshot.json", _SEED_MANIFEST).read_bytes())
    seed = _snapshot(base, receipt, "compound", ("name", "formula", "charge", "smiles", "inchikey", "is_obsolete"))
    rxn = _snapshot(base, receipt, "reaction", ("name", "equation", "status", "is_obsolete"))
    records, moved = {}, defaultdict(set)
    ids = {r["mnx"] for _, _, _, r in cases}
    with _check(raw / _MNX, _PINS[_MNX]).open() as stream:
        for line in stream:
            code, _, rest = line.partition("\t")
            if code in ids:
                if code in records:
                    raise ValueError("Duplicate MNX reaction: " + code)
                records[code] = rest.rstrip("\n").split("\t")
    with _check(raw / _DEPR, _PIN).open() as stream:
        for line in stream:
            if line.startswith("MNXR"):
                old, new, *_ = line.split("\t")
                moved[old].add(new)
    mids = {m for _, _, _, r in cases for m, _, _ in r["mnx_terms"] if m != "MNXM01"}
    return seed, rxn, records, moved, _mnx(raw, mids)


def _packet(db, pid, source, code, target):
    row = db.execute("""SELECT packet,equation_id FROM annotation_source
        JOIN annotation_origin USING(source,accession)
        WHERE prior_id=? AND source=? AND accession=?""", (pid, source, code)).fetchone()
    data = json.loads(row[0]) if row else {}
    if (not row or row[1] != target or data.get("source") != source
            or data.get("id") != code or data.get("projection")):
        raise ValueError(f"Unverified publisher origin: {pid} {source} {code}")
    return data


def _column(db, rid, strict, markers, specs):
    row = db.execute("""SELECT e.terms,e.chemical_key FROM annotation_equation e
        JOIN replay_equation r USING(id,terms,partition,strict_structure,chemical_key)
        WHERE e.id=? AND e.partition='transport' AND e.strict_structure=?""", (rid, strict)).fetchone()
    terms = json.loads(row[0]) if row else []
    slots = list(db.execute("SELECT mid,role,q FROM annotation_term WHERE equation_id=? ORDER BY slot", (rid,)))
    if not row or list(map(tuple, terms)) != slots:
        raise ValueError("Changed transfer slots: " + rid)
    if not strict and slots != list(db.execute("""SELECT metabolite_id,role,coefficient FROM reaction_term
            WHERE reaction_id=? ORDER BY slot""", (rid,))):
        raise ValueError("Changed original slots: " + rid)
    data = []
    for mid, role, q in terms:
        spec = db.execute("SELECT name,formula,charge,smiles FROM finite_compound WHERE id=?", (mid,)).fetchone()
        marker = mid in markers
        if (not spec or spec != db.execute("SELECT name,formula,charge,smiles FROM annotation_compound WHERE id=?",
                                         (mid,)).fetchone() or marker != (spec[0] == "PMF") or strict and marker):
            raise ValueError("Changed participant: " + mid)
        specs[mid] = spec
        data.append([mid, role, q, "PMF" if marker else spec[3]])
    if not (sig := _signature(data)) or sig[1] != row[1]:
        raise ValueError("Changed transfer key: " + rid)
    return terms, data, row[1]


def _original(db, source, code, spec, raw):
    if not _same_molecule(db, source, code, spec):
        return False
    if source == "MNX":
        if not raw or raw["inchi"] != Chem.MolToInchi(Chem.MolFromSmiles(spec[3])):
            return False
        f, z, g, key = (raw[k] for k in ("formula", "charge", "smiles", "inchikey"))
    else:
        if not raw or raw[-1] != "0":
            return False
        _, f, z, g, key, _ = raw
    return bool(key and _equal(spec[1], spec[2], f, z) and _strict(g, f, z, key) == spec[3])


def _link(db, case, material):
    pid, child, trial, previous = case
    seed, rxn, records, moved, molecules = material
    info = dict(annotation_transfer=False, flux_transfer=False, parent_verified=False,
                substitutions={}, relation="independent_transport", mnx=previous["mnx"])
    witnesses = trial["witnesses"]
    if (len(witnesses) != 1 or witnesses[0]["source"] != "ModelSEED"
            or previous["children"] != 1 or previous["supported"]
            or db.execute("SELECT count(*) FROM boundary_pmf_trial WHERE child=?", (child,)).fetchone()[0] != 1):
        return "outside_unique_publisher_scope", info
    code, rid = witnesses[0]["code"], previous["mnx"]
    mnx = _packet(db, pid, "MNX", rid, None)
    rec = _packet(db, pid, "ModelSEED", code, child)
    info.update(publisher=code, publisher_name=rec["name"], mnx_equation=mnx["equation"],
                publisher_equation=rec["equation"], mnx_terms=mnx["terms"], publisher_terms=rec["terms"])
    if (records.get(rid) != [mnx["equation"], "seedR:" + code, mnx["classification"], "B", "T"]
            or mnx["preferred"] != "seedR:" + code or mnx["terms"] != previous["mnx_terms"]
            or rxn.get(code) != (rec["name"], rec["equation"], "OK", "0")):
        raise ValueError("Publisher record changed: " + code)
    aliases = rec["refs"].get("MNX", [])
    info.update(mnx_backlinks=aliases, retired_mnx={k: sorted(moved.get(k, ())) for k in aliases if k != rid})
    if any(k != rid and moved.get(k) != {rid} for k in aliases):
        return "competing_mnx_reference", info
    markers = {m for m, reason in previous["blockers"].items() if reason == "abstract_pmf"}
    specs = {}
    left, parent_terms, old = _column(db, pid, False, markers, specs)
    right, child_terms, key = _column(db, child, True, markers, specs)
    info.update(parent_terms=parent_terms, child_terms=child_terms, parent_chemical_key=old,
                chemical_key=key, markers=sorted(markers))
    if left != previous["terms"] or markers != {m for m, _, _, g in parent_terms if g == "PMF"}:
        raise ValueError("Changed parent/marker slots: " + pid)
    parent = _parent(left, markers, mnx)
    prior, _, _ = _review(db, parent, mnx, "ModelSEED", rec, child, markers, specs)
    if prior != "no_reversible_edit":
        raise ValueError("R14 could not be reproduced: " + pid + " " + prior)
    mid, mnxm, ratio = parent
    proton, = {m for m, _, _, g in child_terms if g == "[H+]"}
    target, _ = _pair(right, proton)
    sid, _ = _pair(rec["terms"], "cpd00067")
    abstract = [("PMF" if m in markers else m, k, q) for m, k, q in left]
    if len({_shape(abstract, "PMF"), _shape(mnx["terms"], "MNXM01"),
            _shape(rec["terms"], "cpd00067"), _shape(right, proton)}) != 1:
        return "scaled_or_changed_slots", info
    info.update(parent_cargo=[mid, mnxm], child_cargo=[target, sid], free_proton=[proton, "cpd00067"],
                ratio=str(ratio), publisher_cargo_name=seed[sid][0])
    if not (_original(db, "MNX", mnxm, specs[mid], molecules.get(mnxm))
            and _original(db, "ModelSEED", sid, specs[target], seed.get(sid))
            and _original(db, "ModelSEED", "cpd00067", specs[proton], seed.get("cpd00067"))):
        return "unverified_source_molecule", info
    replacement = specs[target][3]
    state, edit = _compare(specs[mid][3], replacement)
    info.update(edit=edit)
    if state == "registered":
        updated = [[m, k, q, replacement if m == mid else g] for m, k, q, g in parent_terms]
        related = _signature(updated)[1]
        if len({key, old, related}) != 3:
            raise ValueError("Conflated PMF and explicit ion: " + pid)
        info.update(related_pmf_key=related, substitutions={mid: replacement})
    return state, info


def audit(root, db):
    """Recheck the unsupported R14 cargo drawings without altering prior tables."""
    definitions = _definitions(root)
    cases = [(p, c, json.loads(t), json.loads(r)) for p, c, t, r in db.execute(_CASES)]
    material = _material(Path(root), cases)
    decisions = Counter()
    db.execute("SAVEPOINT cargo_forms")
    try:
        db.execute(_SCHEMA)
        with rdBase.BlockLogs():
            for case in cases:
                state, info = _link(db, case, material)
                decisions[state] += 1
                db.execute("INSERT INTO broad_cargo VALUES(?,?,?,?)", (*case[:2], state, dump(info)))
    except BaseException:
        db.execute("ROLLBACK TO cargo_forms")
        raise
    finally:
        db.execute("RELEASE cargo_forms")
    return dict(trials=len(cases), decisions=dict(decisions), definitions=definitions)
