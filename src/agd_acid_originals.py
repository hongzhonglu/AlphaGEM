"""R22: recover source-supported phosphate projections without changing the acid.

MNX supplies the signed source column. Its preferred ChEBI record may come
from the same lineage; this is a check against the primary drawing, not
evidence for an enzyme, a physiological ionization state or a flux bound.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_witness import _seq, _strict
from .agd_formula_join import balance
from .agd_formula_trace import _check
from .agd_ionic_assignments import _signature
from .agd_ionic_phosphate import _ledger, _phosphate
from .agd_replay_forms import _acid, _screen
from .agd_rescue_equations import _MNX, _MOLS, _PINS, _XREF
from .agd_union_catalogue import _scope, _typed_terms
from .agd_union_mnx import _ROOT, _mnx_record
from .agd_union_prepare import dump
from .agd_variant_phosphate import _project
from .agd_variant_sources import _ontology
from .agd_witness_labels import _mnx, _same_owl, _source_molecule


_TABLE = """CREATE TABLE acid_original(
    parent TEXT PRIMARY KEY REFERENCES annotation_equation,
    ordinal INTEGER NOT NULL,source TEXT,accession TEXT,
    source_chemical_key TEXT,chemical_key TEXT,child TEXT REFERENCES annotation_equation,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
    FOREIGN KEY(parent,ordinal) REFERENCES witness_origin,
    FOREIGN KEY(source,accession,parent) REFERENCES annotation_origin,
    CHECK((decision='registered')=(child IS NOT NULL)),
    CHECK(child IS NULL OR parent<>child),
    CHECK(decision NOT IN ('registered','verified_normalization') OR
           (source IS NOT NULL AND accession IS NOT NULL AND chemical_key IS NOT NULL
            AND source_chemical_key IS NOT NULL AND chemical_key<>source_chemical_key))) WITHOUT ROWID"""


def _inventory(db):
    """Only explicit single drawings with actual phosphate edits enter this audit."""
    rows = {}
    for p, ordinal, uid, origin, state, raw, spec, prior, old, partition in db.execute("""
            SELECT o.id,w.ordinal,w.assignment_id,coalesce(t.terms,r.terms),i.decision,i.detail,
                   s.detail,e.chemical_key,e.terms,o.partition
            FROM broad_outcome o JOIN replay_space s ON o.id=s.parent
            JOIN witness_origin w ON w.parent=o.id
            JOIN annotation_equation e ON e.id=o.id
            LEFT JOIN replay_origin r ON r.parent=w.parent AND r.ordinal=w.ordinal
            LEFT JOIN witness_retry t ON t.parent=w.parent AND t.ordinal=w.ordinal
            LEFT JOIN ionic_phosphate i ON i.parent=o.id
            WHERE o.structure='hypotheses_only' AND NOT o.strict_structure AND NOT o.children
              AND s.mode='explicit' AND json_extract(o.detail,'$.hypotheses')=1
              AND json_extract(s.detail,'$.edits')!='{}' AND w.assignment_id IS NOT NULL ORDER BY o.id"""):
        if p in rows or not origin or not uid:
            raise ValueError("Ambiguous replay origin: " + p)
        rows[p] = dict(ordinal=ordinal, uid=uid, terms=json.loads(origin), prior=state,
                       audit=json.loads(raw) if raw else {}, space=json.loads(spec), key=prior,
                       slots=json.loads(old), partition=partition)
    if not rows:
        raise ValueError("No phosphate origins")
    return rows


def _archive(root, db, parents):
    """Re-read all MNX coefficients and participant records from pinned originals."""
    raw = root / _ROOT
    wanted = {s["accession"] for row in parents.values() for s in row["audit"].get("originals", ())
              if s["source"] == "MNX"}
    refs = defaultdict(set)
    with _check(raw / _XREF, _PINS[_XREF]).open() as stream:
        for line in stream:
            if not line.startswith("#"):
                ref, rid, _ = line.rstrip("\n").split("\t", 2)
                if rid in wanted:
                    refs[rid].add(ref)
    data, mids = {}, set()
    with _check(raw / _MNX, _PINS[_MNX]).open() as stream:
        for line in stream:
            rid = line.partition("\t")[0]
            if rid not in wanted:
                continue
            item = _mnx_record(*line.rstrip("\n").split("\t"), refs[rid])
            packet, = db.execute("""SELECT packet FROM annotation_source
                    WHERE source='MNX' AND accession=?""", (rid,)).fetchone()
            if rid in data or item != json.loads(packet) or item["preferred"] not in refs[rid]:
                raise ValueError("Source equation record changed: " + rid)
            data[rid] = item
            mids.update(m for m, k, q in item["terms"])
    if set(data) != wanted:
        raise ValueError("Missing raw MNX equations")
    molecules = _mnx(raw, mids)
    if set(molecules) != mids:
        raise ValueError("Missing raw MNX participants")
    for mid, item in molecules.items():
        packet, = db.execute("""SELECT packet FROM annotation_molecule
                WHERE source='MNX' AND accession=?""", (mid,)).fetchone()
        if json.loads(packet) != dict(source="MNX", id=mid, **{k: v for k, v in item.items() if k != "inchi"}):
            raise ValueError("Source molecule record changed: " + mid)
    return data, molecules


def _literal(rec):
    """Every source slot, including water and H+, needs the actual archived graph."""
    g = rec["smiles"]
    mol = Chem.MolFromSmiles(g) if g else None
    if not mol:
        return None
    graph = Chem.MolToSmiles(mol)
    mol = _source_molecule(g, rec["formula"], rec["charge"], graph, rec["inchikey"])
    if not mol or rec["inchi"] != Chem.MolToInchi(mol):
        return None
    return graph, rec["formula"], rec["charge"]


def _align(raw, slots, compounds):
    """Unique signed whole-column match, including every explicit proton."""
    if len(raw) != len(slots) or not raw or len({r for _, r, _ in slots}) != 1:
        return None
    if len({r for _, r, _ in raw}) != 1:
        return None
    ratio = min(abs(q) for _, _, q in slots) / min(abs(q) for _, _, q in raw)
    matches = []
    for scale in (ratio, -ratio):
        used, proof = set(), []
        for sid, site, amount in raw:
            choices = [(m, role, q) for m, role, q in slots if compounds[sid] == compounds[m]
                       and q == scale * amount and (m, role) not in used]
            if len(choices) != 1:
                break
            mid, role, q = choices[0]
            used.add((mid, role))
            proof.append(dict(mid=mid, source_id=sid, site=site, role=role,
                              source_coefficient=str(amount), coefficient=str(q)))
        else:
            matches.append(dict(scale=str(scale), slots=proof))
    return matches[0] if len(matches) == 1 else None


def _crosscheck(record, molecules, slots, specs, acid):
    issue, source = _typed_terms(record)
    if (issue or _scope(record) or record["balance_flag"] != "B" or record["transport"]
            or record.get("projection")):
        return "unsupported_equation", {}
    compounds = {m: (specs[m][3], *specs[m][1:3]) for m, _, _ in slots}
    for code, role, q in source:
        if code in compounds or not (drawing := _literal(molecules[code])):
            return "missing_source_identity", {}
        if (drawing[0] == "[H+]") != (code == "MNXM1"):
            return "proton_identity_conflict", {}
        compounds[code] = drawing
    if balance([(*compounds[m][1:], q) for m, k, q in source]):
        return "unbalanced_publication", {}
    result = _align(source, slots, compounds)
    if not result:
        return "no_unique_slot_alignment", {}
    if result["scale"] != "1" or any(t["role"] != t["site"] for t in result["slots"]):
        return "changed_source_slots", {}
    for term in result["slots"]:
        m, sid = term["mid"], term["source_id"]
        rec = molecules[sid]
        g, f, z = compounds[sid]
        if m not in acid and _strict(g, f, z, rec["inchikey"]) != g:
            return "non_strict_fixed_molecule", {}
        term.update(graph=g, formula=f, charge=z, inchikey=rec["inchikey"], preferred=rec["preferred"])
    result.update(equation=record["equation"], source_terms=record["terms"], preferred=record["preferred"])
    return "exact_column", result


def _refs(db, mids):
    result = {}
    for m in sorted(mids):
        row = db.execute("SELECT annotations FROM metabolite WHERE id=?", (m,)).fetchone()
        if row is None:
            result[m] = {}
            continue
        data = json.loads(row[0])
        result[m] = data["source_members"][data["representative_legacy_id"]]["cross_references"]
    return result


def _primary(term, ion, refs, owl):
    """Validate the primary cited acid or an explicitly linked conjugate; never assign by name."""
    if term["source_id"] not in _seq(refs.get("metanetx.chemical")):
        return "unlinked_source_chemical", []
    acid, charged = ion["inchikeys"]
    checked = []
    for cid in sorted(set(_seq(refs.get("chebi")))):
        entry = owl.get(cid)
        if not entry:
            continue
        if (_same_owl(entry, ion["original"], term["formula"], term["charge"], acid)
                and term["preferred"].upper() == cid):
            form = "acid"
        elif _same_owl(entry, ion["intermediate"], ion["formula"], ion["charge"], charged):
            form = "ion"
        else:
            continue
        checked.append(dict(source="ChEBI", accession=cid, form=form,
                            shared_mnx_origin=term["preferred"].upper() == cid,
                            names=sorted(entry.get("names", ())),
                            graph=entry["smiles_string"], inchikey=entry["inchi_key_string"],
                            inchi=entry["inchi_string"], formula=entry["generalized_empirical_formula"],
                            charge=int(entry["charge"])))
    if not checked:
        return "no_corresponding_primary_graph", []
    return "verified", checked


def _projection(slots, specs, ions, proton):
    """Reproduce both R10 proton accounting and R11 addresses. Do not replace AGD IDs."""
    materials = {m: specs[m][1:] for m, _, _ in slots}
    materials[proton] = specs[proton][1:]
    for mid, ion in ions.items():
        fresh = _phosphate(specs[mid][1:])
        replay = _acid(specs[mid])
        if (not fresh or fresh != ion or not replay
                or replay[0][1:] != (ion["formula"], ion["charge"], ion["intermediate"])
                or any(replay[1][k] != ion[k] for k in ("forward", "reverse"))
                or replay[1]["keys"] != ion["inchikeys"]
                or _strict(ion["intermediate"], ion["formula"], ion["charge"],
                           ion["inchikeys"][1]) != ion["intermediate"]):
            raise ValueError("Invalid reversible phosphate edit: " + mid)
        new = ion["formula"], ion["charge"], ion["intermediate"]
        if materials.setdefault(ion["id"], new) != new:
            raise ValueError("Inconsistent normalized identity: " + mid)
    protons = _ledger(slots, materials, ions, proton)
    if protons["transport_coupling_changed"]:
        return "transport_coupling_changed", {}
    choices = {m: {"mid": ion["id"]} for m, ion in ions.items()}
    projection = _project(slots, choices, materials, proton)
    if (not projection or projection["proof"]["local_protons"] != protons["change"]
            or projection["proof"]["original_protons"] != protons["original"]):
        raise ValueError("Unbalanced phosphate projection")
    return "projected", dict(calculated_terms=projection["terms"], protons=protons,
                             projection=projection["proof"])


def _verify_replay(parent, row, slots, specs, proton, info):
    audit, desc, terms = row["audit"], row["space"], row["terms"]
    ions = audit["acid_edits"]
    if (not ions or set(ions) != set(desc["edits"]) or desc["coupling"] or desc["blockers"]
            or desc["size"] != "1" or row["ordinal"] != 0
            or any(n != 1 or common for _, n, common in desc["axes"])
            or {m for mids, _, _ in desc["axes"] for m in mids} != set(ions)):
        return "not_phosphate_only"
    state, proof = _projection(slots, specs, ions, proton)
    if state != "projected":
        return state
    if any(audit[k] != proof[k] for k in ("calculated_terms", "protons")):
        raise ValueError("Changed phosphate balance: " + parent)
    projected, signed = [], []
    for m, role, amount, graph in terms:
        n, f, z, raw = specs[m]
        if m in ions:
            ion = ions[m]
            f, z, raw = ion["formula"], ion["charge"], ion["intermediate"]
        if graph != raw or _screen((n, f, z, raw), graph, True):
            return "non_strict_replay"
        projected.append([ions[m]["id"] if m in ions else m, role, amount])
        signed.append((f, z, Fraction(amount)))
    record = _signature(terms)
    if (not record or record[:2] != (row["uid"], audit["chemical_key"])
            or sorted(projected) != sorted(proof["calculated_terms"])
            or [t[:3] for t in terms] != desc["column"] or balance(signed)):
        raise ValueError("Changed R11 address: " + parent)
    info.update(proof, terms=terms, assignment_id=row["uid"], chemical_key=record[1])
    return "verified_replay"


def _proofs(ledger, specs, ions, refs, owl):
    proofs, failures = {}, {}
    for term in ledger["slots"]:
        m = term["mid"]
        if m not in ions:
            continue
        ion = ions[m]
        name, formula, charge, graph = specs[m]
        status, evidence = _primary(term, ion, refs[m], owl)
        if status != "verified":
            failures[m] = status
        original = dict(name=name, formula=formula, charge=charge, graph=graph,
                        inchikey=ion["inchikeys"][0])
        proofs[m] = dict(id=ion["id"], graph=ion["intermediate"], formula=ion["formula"],
                         charge=ion["charge"], inchikey=ion["inchikeys"][1],
                         original=original, source_id=term["source_id"], evidence=evidence,
                         forward=ion["forward"], reverse=ion["reverse"], sites=ion["original_atom_sites"])
    if set(proofs) != set(ions):
        raise ValueError("Missing changed source molecule")
    return proofs, failures


def _review(db, p, row, stock, info):
    data, molecules, specs, refs, owl, proton, registered = stock
    if row["prior"] != "source_backed_normalization":
        return row["prior"] or "no_phosphate_receipt", None
    old = row["audit"]
    if row["partition"] != "metabolic" or old["partition"] != row["partition"]:
        return "non_metabolic", None
    receipts = [a for a in old["originals"] if a["source"] == "MNX"]
    if len(receipts) != 1:
        return "no_unique_mnx_equation", None
    receipt, = receipts
    code = receipt["accession"]
    record = data[code]
    link = db.execute("""SELECT basis FROM annotation_origin WHERE prior_id=?
                           AND source='MNX' AND accession=?""", (p, code)).fetchone()
    if not link or "reaction_accession" not in json.loads(link[0]):
        return "indirect_equation_reference", None
    info.update(source="MNX", accession=code, original_references=old["originals"])
    slots = [list(v) for v in db.execute("""SELECT mid,role,q FROM annotation_term
                                       WHERE equation_id=? ORDER BY slot""", (p,))]
    if slots != row["slots"] or slots != old["terms"] or record["terms"] != receipt["terms"]:
        raise ValueError("Changed original slots: " + p)
    original = [[m, k, q, specs[m][3]] for m, k, q in slots]
    key = _signature(original)
    if not key:
        raise ValueError("Degenerate original: " + p)
    slots = [(m, k, Fraction(q)) for m, k, q in slots]
    state, ledger = _crosscheck(record, molecules, slots, specs, old["acid_edits"])
    if state != "exact_column":
        return state, None
    info.update(original_terms=original, source_chemical_key=key[1], ledger=ledger)
    state = _verify_replay(p, row, slots, specs, proton, info)
    if state != "verified_replay":
        return state, None
    proofs, failures = _proofs(ledger, specs, old["acid_edits"], refs, owl)
    info.update(proofs=proofs, missing=failures)
    if failures:
        return "missing_primary_graph", None
    observed = [any(e["form"] == "ion" for e in item["evidence"]) for item in proofs.values()]
    info.update(ionic_graphs_published=all(observed),
                evidence_basis="published_ion" if all(observed) else
                "mixed_acid_and_ion" if any(observed) else "published_acid_reversible_projection")
    children = registered.get(info["chemical_key"], ())
    if len(children) > 1:
        return "competing_registered_equations", None
    if children:
        return "registered", children[0]
    return "verified_normalization", None


def audit(root, db):
    """Re-examine the single-address phosphate cases. Do not mutate the R21 ledger."""
    root = Path(root)
    rows = _inventory(db)
    db.execute(_TABLE)
    data, molecules = _archive(root, db, rows)
    mids = {m for r in rows.values() for m in r["audit"].get("acid_edits", {})}
    refs = _refs(db, mids)
    chebi = {code for item in refs.values() for code in _seq(item.get("chebi"))}
    owl, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), chebi)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM finite_compound")}
    # A force label can share the proton drawing. Use only the original
    # free-proton identity outside the set of ambiguous replay forms.
    proton, = [m for m, in db.execute("""SELECT id FROM finite_compound
        WHERE formula='H' AND charge=1 AND smiles='[H+]' AND name!='PMF'
          AND NOT EXISTS (SELECT 1 FROM replay_form WHERE mid=id)""")]
    registered = defaultdict(list)
    for rid, key in db.execute("""SELECT id,chemical_key FROM replay_equation
            WHERE strict_structure AND partition='metabolic' ORDER BY id"""):
        registered[key].append(rid)
    stock = data, molecules, specs, refs, owl, proton, registered
    decisions, bases, results, keys = Counter(), Counter(), {}, Counter()
    with rdBase.BlockLogs():
        for p, row in rows.items():
            info = dict(prior=row["prior"], prior_key=row["key"], ordinal=row["ordinal"],
                        annotation_transfer=False, flux_transfer=False)
            state, child = _review(db, p, row, stock, info)
            if state == "verified_normalization":
                keys[info["chemical_key"]] += 1
            results[p] = state, child, info
    for p, (state, child, info) in results.items():
        if state == "verified_normalization" and keys[info["chemical_key"]] != 1:
            state = "competing_normalizations"
        if state in {"registered", "verified_normalization"}:
            bases[info["evidence_basis"]] += 1
        db.execute("INSERT INTO acid_original VALUES(?,?,?,?,?,?,?,?,?)",
                   (p, info["ordinal"], info.get("source"), info.get("accession"),
                    info.get("source_chemical_key"), info.get("chemical_key"), child, state, dump(info)))
        decisions[state] += 1
    return dict(reviewed=len(rows), decisions=dict(decisions), basis=dict(bases),
                equations=len(data), source_molecules=len(molecules),
                inputs={_CHEBI: _CHEBI_SHA, **{_ROOT + f: _PINS[f] for f in (_MNX, _MOLS, _XREF)}})
