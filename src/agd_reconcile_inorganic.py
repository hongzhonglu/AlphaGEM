"""Read-only chemistry evidence for R8's mapped, radical and metal drawings.

These records are outside the strict structure catalogue. A one-atom ion is
not evidence of a particular spin state. The RDKit radical count on a
coordinated metal, carbene or neutral atom is not a monoradical assignment.
No source drawing, formula, EC label or reaction constraint is changed.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json

from rdkit import Chem, rdBase

from .agd_expand_stereo import checked
from .agd_expand_witness import _CHEBI, _FROZEN, _check, _seq
from .agd_ez_index import _molecule, _composition
from .agd_formula_graph import unresolved_stereo
from .agd_formula_join import balance, signature
from .agd_union_catalogue import _scope, _typed_terms, _encode_key
from .agd_union_prepare import dump
from .agd_variant_sources import _equal, _ontology, _registry
from .agd_variant_fragments import _problem_atoms


_ISSUE = "isotope_map_or_radical"
_VERIFIED = {"verified_monatomic_ion", "verified_monoradical"}
_NONMETALS = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}


def _drawing(smiles, formula, charge):
    """Preserve the complete drawing, including charge and electron markers."""
    mol, _ = _molecule(smiles)
    if not mol or Chem.GetFormalCharge(mol) != charge:
        return None
    atoms = Counter()
    for atom in mol.GetAtoms():
        atoms[atom.GetSymbol()] += 1
        if atom.GetTotalNumHs():
            atoms["H"] += atom.GetTotalNumHs()
    if atoms != _composition(formula):
        return None
    return mol


def _kind(mol):
    atoms = list(mol.GetAtoms())
    if any(a.GetIsotope() for a in atoms):
        return "isotope_identity_required"
    if any(a.GetAtomMapNum() for a in atoms):
        return "atom_map_present"
    if len(atoms) == 1 and not atoms[0].GetTotalNumHs():
        return "monatomic_ion" if atoms[0].GetFormalCharge() else "neutral_atomic_state"
    if any(a.GetAtomicNum() not in _NONMETALS for a in atoms):
        return "coordination_or_nonstandard_valence"
    if sum(a.GetNumRadicalElectrons() for a in atoms) != 1:
        return "not_single_radical"
    if unresolved_stereo(mol):
        return "incomplete_stereochemistry"
    return "monoradical"


def _witness(entry, records, graph, formula, charge, key, inchi):
    """Both archived OWL and CHECKED registry must reproduce the same graph."""
    if not entry:
        return "missing_owl_record", {}
    if not _equal(formula, charge, entry.get("generalized_empirical_formula"), entry.get("charge")):
        return "owl_composition_conflict", {}
    old = _drawing(entry.get("smiles_string"), formula, charge)
    if not old or Chem.MolToSmiles(old) != graph:
        return "owl_graph_conflict", {}
    if (not key or not inchi or entry.get("inchi_key_string") != key
            or entry.get("inchi_string") != inchi or Chem.InchiToInchiKey(inchi) != key):
        return "full_identifier_conflict", dict(owl_key=entry.get("inchi_key_string"),
                                                owl_inchi=entry.get("inchi_string"))
    accepted = [row for row in records if row[4] == "CHECKED"]
    if len(accepted) != 1:
        return "requires_one_checked_registry", dict(statuses=[r[4] for r in records])
    raw, f, z, sid, status = accepted[0]
    fresh = _drawing(raw, formula, charge)
    if (not _equal(formula, charge, f, z) or not fresh or Chem.MolToSmiles(fresh) != graph
            or Chem.MolToInchi(fresh) != inchi or Chem.MolToInchiKey(fresh) != key):
        return "registry_conflict", {}
    return "confirmed", dict(owl_smiles=entry["smiles_string"], registry_smiles=raw,
                             structure_id=sid, status=status)


def _inspect(raw, spec, codes, original_keys, records, registry):
    graph, formula, charge = spec
    mol = _drawing(raw, formula, charge)
    detail = dict(smiles=graph, formula=formula, charge=charge, candidates=sorted(codes),
                  strict_blocker=_ISSUE)
    if not mol or Chem.MolToSmiles(mol) != graph:
        return "original_drawing_conflict", detail
    kind = _kind(mol)
    detail.update(kind=kind, problem_atoms=_problem_atoms(mol))
    if kind not in {"monatomic_ion", "monoradical", "not_single_radical"}:
        return kind, detail
    key, inchi = Chem.MolToInchiKey(mol), Chem.MolToInchi(mol)
    detail.update(inchikey=key, inchi=inchi)
    if original_keys and {v.removeprefix("InChIKey=") for v in original_keys} != {key}:
        return "original_identifier_conflict", detail
    if not codes:
        return "no_original_chebi", detail
    checks, hits = {}, []
    for code in sorted(codes):
        reason, evidence = _witness(records.get(code), registry.get(code, ()),
                                    graph, formula, charge, key, inchi)
        checks[code] = dict(reason=reason, **evidence)
        if reason == "confirmed":
            hits.append(code)
    detail["checks"] = checks
    if len(hits) != 1:
        if hits:
            return "ambiguous_chebi", detail
        issues = {v["reason"] for v in checks.values()}
        return ("full_identifier_conflict" if "full_identifier_conflict" in issues
                else next(iter(issues)) if len(issues) == 1 else "no_confirmed_chebi"), detail
    detail["chebi"] = hits[0]
    if kind == "not_single_radical":
        return "registered_multielectron_drawing", detail
    return "verified_" + kind, detail


def _molecules(root, db, compounds):
    targets = {}
    for m, payload in db.execute("""SELECT mid,annotations FROM variant_axis
            JOIN metabolite ON mid=id WHERE mode=? ORDER BY mid""", (_ISSUE,)):
        data = json.loads(payload)
        rep = data["representative_legacy_id"]
        refs = data["source_members"][rep]["cross_references"]
        raw = _seq(refs.get("smiles"))
        targets[m] = (rep, raw[0] if len(raw) == 1 else None,
                      set(_seq(refs.get("chebi"))), _seq(refs.get("inchikey")))
    wanted = {code for _, _, codes, _ in targets.values() for code in codes}
    records, _ = _ontology(_check(root / "var/reaction-integration" / _CHEBI, _FROZEN[_CHEBI]), wanted)
    registry = _registry(root, wanted)
    issues, verified = {}, {}
    for mid, (rep, raw, codes, keys) in targets.items():
        status, detail = _inspect(raw, compounds[mid], codes, keys, records, registry)
        issues[mid] = status
        if status in _VERIFIED:
            verified[mid] = detail["chebi"]
        db.execute("INSERT INTO reconcile_inorganic VALUES(?,?,?)",
                   (mid, status, dump(dict(detail, representative=rep))))
    return issues, verified


def _source_reader(db, confirmed):
    @lru_cache(None)
    def read(source, code):
        row = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
                            WHERE source=? AND accession=?""", (source, code)).fetchone()
        if not row:
            return None
        payload, graph, issue = row
        obj = json.loads(payload)
        if (obj.get("obsolete") or obj.get("id") != code or obj.get("source") != source
                or source == "MNX" and code in {"MNXM01", "MNXM02", "MNXM03"}):
            return None
        f, z = obj.get("formula"), obj.get("charge")
        if z is None or not f:
            return None
        raw = obj.get("smiles")
        if not issue:
            return (graph, f, z) if graph and checked(raw, f, z) == graph else None
        if issue != "graph_formula_charge_or_stereo":
            return None
        mol = _drawing(raw, f, z)
        if not mol:
            return None
        graph = Chem.MolToSmiles(mol)
        cid = confirmed.get(graph)
        if not cid or (source == "Rhea" and code != cid):
            return None
        keys = _seq(obj.get("graph_inchikey") or obj.get("inchikey"))
        if keys and {k.removeprefix("InChIKey=") for k in keys} != {Chem.MolToInchiKey(mol)}:
            return None
        return graph, f, z
    return read


def _original(record, key, reader):
    source = record["source"]
    if issue := _scope(record):
        return issue
    if (record.get("projection")
            or source not in {"Rhea", "ModelSEED", "MNX", "KEGG", "MetaCyc", "BiGG"}
            or source == "Rhea" and record.get("status") != "Approved"
            or source == "MNX" and record.get("balance_flag") != "B"
            or source == "KEGG" and record.get("selected") != "rest"
            or source == "BiGG" and not record.get("xml_confirmed")
            or source == "ModelSEED" and record.get("status") != "OK"
            or record.get("selected") == "xref"):
        return "unverified_source"
    issue, terms = _typed_terms(record)
    if issue:
        return issue
    slots, ledger = [], []
    for code, k, q in terms:
        item = reader(source, code)
        if not item:
            return "unverified_source_participant"
        g, f, z = item
        slots.append((g, k, q))
        ledger.append((f, z, q))
    if balance(ledger):
        return "unbalanced_source"
    return "exact_column" if key and key == signature(slots) else "different_column"


def _equations(db, compounds, issues, verified):
    modes = dict(db.execute("SELECT mid,mode FROM variant_axis"))
    graph_ids = {compounds[m][0]: cid for m, cid in verified.items()}
    reader = _source_reader(db, graph_ids)
    total, counts, authorities, categories = Counter(), Counter(), Counter(), Counter()
    for rid, part, strict, ez, raw in db.execute("""
            SELECT id,partition,strict_structure,ez_ready,terms FROM annotation_equation
            WHERE id IN (SELECT equation_id FROM annotation_term JOIN reconcile_inorganic USING(mid))
            ORDER BY id"""):
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        if strict or ez or balance([(*compounds[m][1:], q) for m, k, q in terms]):
            raise ValueError("Unexpected strict flag or imbalance: " + rid)
        involved = sorted({m for m, _, _ in terms if m in issues})
        other = {m: modes[m] for m, _, _ in terms if m in modes and m not in involved}
        unknown = [m for m in involved if m not in verified]
        total["affected"] += 1
        total["only_original_issue"] += int(not other)
        detail = dict(partition=part, members={m: issues[m] for m in involved}, other_blockers=other,
                      balanced=True, strict_blocker=_ISSUE, terms=json.loads(raw))
        if other:
            decision = "other_unresolved_participants"
        elif unknown:
            decision = "unverified_member"
        else:
            graphs = [(compounds[m][0], k, q) for m, k, q in terms]
            key = signature(graphs)
            if not key or any(checked(*compounds[m]) != compounds[m][0]
                              for m, _, _ in terms if m not in verified):
                raise ValueError("R8 fixed structures changed: " + rid)
            total["all_identities_verified"] += 1
            sources, refused = [], []
            for source, sid, packet in db.execute("""SELECT source,accession,packet
                    FROM annotation_origin JOIN annotation_source USING(source,accession)
                    WHERE prior_id=? ORDER BY source,accession""", (rid,)):
                record = json.loads(packet)
                if record["source"] != source or record["id"] != sid:
                    raise ValueError("Changed publisher record: " + sid)
                result = _original(record, key, reader)
                if result == "exact_column":
                    sources.append(dict(source=source, accession=sid, terms=record["terms"]))
                    authorities[source] += 1
                else:
                    missing = {}
                    if result == "unverified_source_participant":
                        for code, _, _ in record["terms"]:
                            if not reader(source, code):
                                problem = db.execute("""SELECT issue FROM annotation_molecule
                                    WHERE source=? AND accession=?""", (source, code)).fetchone()
                                missing[code] = (problem[0] if problem else "absent") or "identity_not_replayed"
                    refused.append(dict(source=source, accession=sid, reason=result, missing=missing))
            detail.update(chemical_key=_encode_key(key), originals=sources, rejected=refused,
                          chebi={m: verified[m] for m in involved})
            if sources:
                decision = "confirmed_annotation"
                categories[part] += 1
            else:
                decision = "no_exact_original_column"
        counts[decision] += 1
        db.execute("INSERT INTO reconcile_inorganic_equation VALUES(?,?,?)", (rid, decision, dump(detail)))
    return dict(**total, decisions=dict(counts), confirmed_partitions=dict(categories),
                source_witnesses=dict(authorities))


def audit(root, db):
    """Append separate decision ledgers to a working copy; never change R8 rows."""
    db.execute("""CREATE TABLE reconcile_inorganic(
        mid TEXT PRIMARY KEY REFERENCES annotation_compound,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.execute("""CREATE TABLE reconcile_inorganic_equation(
        parent TEXT PRIMARY KEY REFERENCES annotation_equation,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    compounds = {m: (g, f, z) for m, g, f, z in db.execute(
        "SELECT id,smiles,formula,charge FROM annotation_compound")}
    with rdBase.BlockLogs():
        issues, verified = _molecules(root, db, compounds)
        stats = _equations(db, compounds, issues, verified)
    return dict(molecules=dict(Counter(issues.values())), verified_molecules=len(verified),
                equations=stats, scope="chemical_annotation_only")
