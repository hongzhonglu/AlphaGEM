"""R14: replay nonstandard molecular identities without changing any model.

A checked monatomic ion or monoradical can support a complete chemical
equation. It cannot waive the structural requirements of an embedding.
Never infer a spin state from valence, or turn an empirical S into S8.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import Chem, rdBase

from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_stereo import checked
from .agd_expand_witness import _KEYS, _seq, _strict
from .agd_ez_index import _composition, _compound, _molecule
from .agd_formula_graph import unresolved_stereo
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check
from .agd_reconcile_inorganic import (
    _ISSUE, _VERIFIED, _drawing, _inspect, _original, _source_reader,
)
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump
from .agd_variant_fragments import _formula, _problem_atoms
from .agd_variant_sources import _ontology, _registry


_SCHEMA = """
CREATE TABLE boundary_identity(parent TEXT PRIMARY KEY REFERENCES replay_space,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE boundary_identity_site(mid TEXT PRIMARY KEY REFERENCES annotation_compound,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
"""
_MISMATCH = "formula_mismatch"


def _classify(mol, kind):
    """Deleting a drawing label is only a diagnostic, never a structural repair."""
    if kind == "atom_map_present":
        stripped = Chem.Mol(mol)
        for atom in stripped.GetAtoms():
            atom.SetAtomMapNum(0)
        Chem.AssignStereochemistry(stripped, cleanIt=True, force=True)
        if _problem_atoms(stripped):
            return "mapped_special_atoms"
        return "mapped_missing_stereo" if unresolved_stereo(stripped) else "mapped_only"
    if kind == "monatomic_ion" and Chem.GetFormalCharge(mol) == 2:
        return "divalent_cation"
    return kind


def _references(db, refs, formula, charge):
    """Check original accessions; neither merged aliases nor names establish identity."""
    namespaces = dict(_KEYS, chebi="Rhea")
    links = {(ns, code.removeprefix("metacyc.compound:"))
             for key, ns in namespaces.items() for code in _seq(refs.get(key))}
    for source, code in sorted(links):
        row = db.execute("SELECT packet FROM annotation_molecule WHERE source=? AND accession=?",
                         (source, code)).fetchone()
        evidence = dict(source=source, accession=code, reason="absent")
        if row:
            record = json.loads(row[0])
            if (record["source"], record["id"]) != (source, code):
                raise ValueError("Mismatched molecular source: " + code)
            f, z, graph = record.get("formula"), record.get("charge"), record.get("smiles")
            key = record.get("graph_inchikey") or record.get("inchikey")
            keys = {k.removeprefix("InChIKey=") for k in _seq(key)}
            mol, reason = _molecule(graph)
            if record.get("obsolete"):
                reason = "obsolete"
            elif mol:
                calculated = Chem.MolToInchiKey(mol)
                if not _drawing(graph, f, z):
                    reason = "source_graph_conflict"
                elif _composition(f) != _composition(formula) or z != charge:
                    reason = "different_composition"
                elif keys and keys != {calculated}:
                    reason = "identifier_conflict"
                else:
                    reason = "strict_graph" if _strict(graph, f, z) else "nonstandard_graph"
                    evidence.update(graph=Chem.MolToSmiles(mol), inchi=Chem.MolToInchi(mol),
                                    verified_key=calculated if keys else "")
            evidence.update(reason=reason, formula=f, charge=z, keys=sorted(keys),
                            publisher=record.get("structure_source") == "publisher")
        yield evidence


def _bridge(evidence, verified):
    """An archived mismatch needs an explicit publisher link AND a checked identity.

    The representative's MNX and ModelSEED identifiers must agree with each
    other and the external registry even though the MNX graph was rejected.
    Ambiguous alternatives remain unresolved. The parent must additionally
    reproduce the whole publisher equation, including this same accession.
    """
    candidates = [r for r in evidence if r["reason"] in {"strict_graph", "nonstandard_graph"}]
    if len(candidates) != 1:
        return None
    entry = candidates[0]
    graph = entry["graph"]
    if graph not in verified or entry["source"] != "ModelSEED" or not entry["publisher"]:
        return None
    proof = verified[graph]
    if (not entry["verified_key"] or entry["verified_key"] != proof["inchikey"]
            or entry["inchi"] != proof["inchi"] or proof["kind"] != "monoradical"):
        return None
    mnx = [r for r in evidence if r["source"] == "MNX"]
    if (len(mnx) != 1 or mnx[0]["reason"] != "source_graph_conflict"
            or mnx[0]["keys"] != [entry["verified_key"]]
            or _composition(mnx[0]["formula"]) != _composition(entry["formula"])
            or mnx[0]["charge"] != entry["charge"]):
        return None
    return dict(source=entry["source"], accession=entry["accession"], graph=graph,
                mnx=mnx[0]["accession"], chebi=proof["chebi"], corroborated_by=proof["mid"])


def _sites(root, db, specs, mids):
    history = {m: (status, json.loads(raw)) for m, status, raw in db.execute(
        "SELECT mid,decision,detail FROM reconcile_inorganic")}
    codes = {cid for _, detail in history.values() for cid in detail["candidates"]}
    records, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), codes)
    registry = _registry(root, codes)
    sites, verified = {}, {}
    for m in sorted(mids):
        note, prev = db.execute("""SELECT annotations,detail FROM metabolite
            JOIN variant_fragment_molecule ON mid=id WHERE id=?""", (m,)).fetchone()
        fragment = json.loads(prev)
        g, f, z = specs[m]
        _, rep, raw, graph, state, _, _ = _compound(m, f, z, note)
        refs = json.loads(note)["source_members"][rep]["cross_references"]
        mol, _ = _molecule(raw)
        if (not mol or (graph or "") != g or rep != fragment["representative"]
                or fragment["source_graph"] != raw or fragment["original_issue"] != mids[m]
                or fragment["problem_atoms"] != _problem_atoms(mol)):
            raise ValueError("Changed representative structure: " + m)
        delta = _composition(_formula(mol))
        delta.subtract(_composition(f))
        delta["charge"] = Chem.GetFormalCharge(mol) - z
        diff = {key: n for key, n in delta.items() if n}
        if diff != fragment["graph_minus_registered"]:
            raise ValueError("Changed molecular residual: " + m)
        detail = dict(reason=mids[m], representative=rep, source_graph=raw, formula=f, charge=z,
                      graph_minus_registered=diff, references=list(_references(db, refs, f, z)))
        if mids[m] == _MISMATCH:
            if state != _MISMATCH or not diff or m in history:
                raise ValueError("Unexpected composition mismatch: " + m)
            sites[m] = _MISMATCH, detail
            continue
        status, proof = _inspect(raw, specs[m], set(_seq(refs.get("chebi"))),
                                 _seq(refs.get("inchikey")), records, registry)
        if state != "ok" or diff or history[m] != (status, dict(proof, representative=rep)):
            raise ValueError("ChEBI identity replay differs from R9: " + m)
        detail.update(registry=status, evidence=proof)
        if status in _VERIFIED:
            if g in verified:
                raise ValueError("Nonunique checked molecular identity: " + m)
            verified[g] = dict(proof, mid=m)
            detail.update(chebi=proof["chebi"], graph=g)
        sites[m] = _classify(mol, proof["kind"]), detail
    for m, (reason, detail) in sites.items():
        if reason == _MISMATCH and (bridge := _bridge(detail["references"], verified)):
            detail.update(bridge=bridge, graph=bridge["graph"], chebi=bridge["chebi"])
            sites[m] = "source_backed_monoradical", detail
    return sites, verified


def _originals(db, parent, column, read, bridges):
    accepted, rejected = [], []
    for src, sid, raw in db.execute("""SELECT source,accession,packet
            FROM annotation_origin JOIN annotation_source USING(source,accession)
            WHERE prior_id=? ORDER BY source,accession""", (parent,)):
        record = json.loads(raw)
        if (record["source"], record["id"]) != (src, sid):
            raise ValueError("Changed publisher record: " + sid)
        issue = _original(record, column, read)
        if issue == "exact_column":
            for bridge in bridges.values():
                if (src != bridge["source"] or not any(code == bridge["accession"]
                        and read(src, code)[0] == bridge["graph"] for code, _, _ in record["terms"])):
                    issue = "missing_publisher_link"
                    break
        if issue == "exact_column":
            accepted.append(dict(source=src, accession=sid, terms=record["terms"]))
        else:
            rejected.append(dict(source=src, accession=sid, reason=issue))
    return dict(originals=accepted, rejected=rejected)


def _parent(db, parent, blockers, sites, specs, read, prior):
    part, raw, stored, strict, ez = db.execute("""SELECT partition,terms,chemical_key,strict_structure,ez_ready
        FROM annotation_equation WHERE id=?""", (parent,)).fetchone()
    terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
    key = signature([("id:" + m, k, q) for m, k, q in terms])
    members = {m for m, _, _ in terms}
    if (strict or ez or not key or _encode_key(key) != stored or not blockers.keys() <= members
            or part != ("metabolic" if len({k for _, k, _ in terms}) == 1 else "transport")
            or balance([(*specs[m][1:], q) for m, _, q in terms])):
        raise ValueError("Changed chemical parent: " + parent)
    active = {m: sites[m][0] for m in sorted(members & sites.keys())}
    extra = {m: issue for m, issue in blockers.items() if m not in active}
    unverified = sorted(m for m in active if "graph" not in sites[m][1])
    invalid = sorted(m for m in members - active.keys() if not specs[m][0]
                     or checked(*specs[m]) != specs[m][0])
    previous, old = prior.get(parent, ("not_reviewed", {}))
    detail = dict(partition=part, terms=json.loads(raw), sites=active, extra=extra,
                  unverified=unverified, nonstrict_fixed=invalid, prior=previous, balanced=True)
    if unverified:
        return ("unresolved_composition" if any(active[m] == _MISMATCH for m in unverified)
                else "unverified_identity"), detail
    if extra or invalid:
        return "other_blockers", detail
    column = signature([(sites[m][1]["graph"] if m in active else specs[m][0], k, q) for m, k, q in terms])
    if not column:
        return "collapsed_column", detail
    bridges = {m: sites[m][1]["bridge"] for m in active if "bridge" in sites[m][1]}
    detail.update(graph_key=_encode_key(column), chebi={m: sites[m][1]["chebi"] for m in active},
                  bridges=bridges, **_originals(db, parent, column, read, bridges))
    if previous == "confirmed_annotation":
        if (old["chemical_key"] != detail["graph_key"] or old["chebi"] != detail["chebi"]
                or old["terms"] != detail["terms"] or old["originals"] != detail["originals"]):
            raise ValueError("Changed original receipts: " + parent)
    return ("chemical_only" if detail["originals"] else "no_exact_original"), detail


def _deduplicate(parents):
    """An independent source receipt can resolve a variant of an existing equation."""
    groups = defaultdict(list)
    for parent, (reason, detail) in parents.items():
        if reason == "chemical_only":
            groups[detail["graph_key"]].append(parent)
    for group in groups.values():
        if len(group) < 2:
            continue
        previous = [p for p in group if parents[p][1]["prior"] == "confirmed_annotation"]
        if len(previous) != 1:
            raise ValueError("No unique original equation: " + str(group))
        for parent in group:
            if parent != previous[0]:
                detail = parents[parent][1]
                detail.update(canonical_parent=previous[0])
                parents[parent] = "duplicate_chemical_column", detail


def audit(root, db):
    """Append two evidence tables only; source formulae, EC, EZ and flux flags remain frozen."""
    parents = {p: json.loads(raw)["blockers"] for p, raw in db.execute("""SELECT parent,detail
        FROM replay_space WHERE mode='blocked' AND EXISTS (
            SELECT 1 FROM json_each(detail,'$.blockers') WHERE value IN (?,?)) ORDER BY parent""",
        (_ISSUE, _MISMATCH))}
    mids = {m: issue for b in parents.values() for m, issue in b.items() if issue in {_ISSUE, _MISMATCH}}
    prior = {p: (code, json.loads(raw)) for p, code, raw in db.execute(
        "SELECT parent,decision,detail FROM reconcile_inorganic_equation")}
    confirmed = {p for p, (code, _) in prior.items() if code == "confirmed_annotation"}
    if (len(parents) != 505 or Counter(mids.values()) != {_ISSUE: 179, _MISMATCH: 9}
            or len(confirmed) != 95 or len(prior) != 447
            or prior.keys() != {p for p, b in parents.items() if _ISSUE in b.values()}
            or parents.keys() & {p for p, in db.execute("SELECT DISTINCT parent FROM replay_active_instance")}):
        raise ValueError("Incomplete or superseded R13 identity cohort")
    specs = {m: (g, f, z) for m, g, f, z in db.execute("SELECT id,smiles,formula,charge FROM annotation_compound")}
    with rdBase.BlockLogs():
        sites, verified = _sites(root, db, specs, mids)
        read = _source_reader(db, {g: receipt["chebi"] for g, receipt in verified.items()})
        results = {p: _parent(db, p, b, sites, specs, read, prior) for p, b in parents.items()}
    _deduplicate(results)
    if any(results[p][0] != "chemical_only" for p in confirmed):
        raise ValueError("R9 original equation no longer confirmed")
    for statement in _SCHEMA.split(";"):
        if statement.strip():
            db.execute(statement)
    db.executemany("INSERT INTO boundary_identity_site VALUES(?,?,?)",
                   ((m, reason, dump(detail)) for m, (reason, detail) in sites.items()))
    db.executemany("INSERT INTO boundary_identity VALUES(?,?,?)",
                   ((p, reason, dump(detail)) for p, (reason, detail) in results.items()))
    return dict(reviewed=len(results), decisions=dict(Counter(reason for reason, _ in results.values())),
                sites=dict(Counter(reason for reason, _ in sites.values())), reverified=len(confirmed),
                references=dict(Counter(r["reason"] for _, d in sites.values() for r in d["references"])),
                originals=dict(Counter(o["source"] for reason, d in results.values()
                                       if reason == "chemical_only" for o in d["originals"])),
                chebi_sha256=_CHEBI_SHA)
