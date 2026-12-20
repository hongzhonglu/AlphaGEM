"""R23: recheck unresolved phosphate source identities against frozen ChEBI.

An OWL export can lose explicit aromatic [nH]. Use the publisher's structure
registry to check the exact location, never a generated tautomer or an alias.
This supplies molecular evidence only; no EC, reaction direction or bounds.
"""
from collections import Counter, defaultdict
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_acid_originals import (
    _CHEBI, _CHEBI_SHA, _check, _refs, _seq, _source_molecule,
)
from .agd_formula_residual import _replay
from .agd_primary_kegg import _check_acid
from .agd_reconcile_stereo import _REL, _graph, _relations
from .agd_variant_sources import _PATH, PINS, _equal, _ontology, _registry, _table


def _owl_hydrogens(raw, mol):
    """Return zero-based aromatic N positions after H removal, or None on any conflict."""
    if not raw:
        return None
    graph = Chem.MolToSmiles(mol)
    parsed = Chem.MolFromSmiles(raw)
    if parsed:
        return [] if Chem.MolToSmiles(parsed) == graph else None
    owl = Chem.MolFromSmiles(raw, sanitize=False)
    if not owl or Chem.SanitizeMol(Chem.Mol(owl), catchErrors=True) != Chem.SanitizeFlags.SANITIZE_KEKULIZE:
        return None
    owl = Chem.RemoveHs(owl, sanitize=False)
    owl.UpdatePropertyCache(strict=False)
    if mol.GetNumAtoms() != owl.GetNumAtoms() or mol.GetNumBonds() != owl.GetNumBonds():
        return None
    # Mapping is only a proposed correspondence. Replay on the archived
    # drawing itself and compare the full stereochemical graph afterwards.
    for mapping in mol.GetSubstructMatches(owl, uniquify=False, maxMatches=128):
        trial = Chem.Mol(owl)
        fixed = []
        for i, j in enumerate(mapping):
            atom = trial.GetAtomWithIdx(i)
            if (atom.GetIsAromatic() and atom.GetAtomicNum() == 7 and not atom.GetFormalCharge()
                    and not atom.GetNumExplicitHs() and mol.GetAtomWithIdx(j).GetNumExplicitHs() == 1):
                atom.SetNumExplicitHs(1)
                fixed.append(i)
        if not fixed or Chem.SanitizeMol(trial, catchErrors=True):
            continue
        Chem.AssignStereochemistry(trial, cleanIt=True, force=True)
        if Chem.MolToSmiles(trial) == graph:
            return fixed
    return None


def _certificate(cid, entry, records):
    if not entry or not entry.get("names") or not entry.get("inchi_key_string"):
        return "missing_owl_identity", None
    if len(records) != 1:
        return "missing_or_ambiguous_registry", None
    raw, formula, charge, sid, status = records[0]
    if not sid or status not in {"CHECKED", "OK", "SUBMITTED"}:
        return "unusable_registry_state", None
    key = entry["inchi_key_string"]
    # Literal acids can have a localized P=O/OH depiction. Only the
    # reversible phosphate ion may pass the strict check in _check_acid.
    graph = _graph(raw, formula, charge)
    if not graph or not _equal(formula, charge, entry.get("generalized_empirical_formula"), entry.get("charge")):
        return "nonfinite_or_conflicting_composition", None
    mol = _source_molecule(raw, formula, int(charge), graph, key)
    inchi = entry.get("inchi_string")
    if not mol or not inchi or Chem.MolToInchi(mol) != inchi or Chem.InchiToInchiKey(inchi) != key:
        return "invalid_registry_identifier", None
    fixed = _owl_hydrogens(entry.get("smiles_string"), mol)
    if fixed is None:
        return "conflicting_owl_drawing", None
    return "verified", dict(source="ChEBI", accession=cid, names=sorted(entry["names"]),
                            graph=graph, inchikey=key, inchi=inchi, formula=formula, charge=int(charge),
                            structure_id=sid, chemical_data_status=status, registry_smiles=raw,
                            archived_smiles=entry["smiles_string"], aromatic_nh_positions=fixed)


def _xref(slot, refs):
    """Use the actual MNX preference *and* the representative AGD reference."""
    ns, _, code = slot["preferred"].partition(":")
    if ns == "keggC" and code in _seq(refs.get("kegg.compound")):
        return "KEGG COMPOUND", code
    if ns == "metacycM" and code in _seq(refs.get("metacyc")):
        return "MetaCyc", code
    return None


def _manual(root, wanted):
    sources = {r["id"]: r["name"] for r in _table(root, "source")}
    links = defaultdict(list)
    for row in _table(root, "database_accession"):
        token = sources.get(row["source_id"]), row["accession_number"]
        if token in wanted and row["type"] == "MANUAL_X_REF" and row["status_id"] == "1":
            links[token].append(("CHEBI:" + row["compound_id"], row["id"]))
    return links


def _bridge(origin, candidate):
    """A curated acid/base edge still needs atom-level evidence in both directions."""
    a, b = Chem.MolFromSmiles(origin["graph"]), Chem.MolFromSmiles(candidate["graph"])
    delta = candidate["charge"] - origin["charge"]
    record = _replay(a, b)
    if (not delta or not record or not record["forward"] or not record["reverse"]
            or any(delta * step[-1] <= 0 for step in record["forward"])
            or sum(step[-1] for step in record["forward"]) != delta
            or sum(step[-1] for step in record["reverse"]) != -delta):
        return None
    return dict(record, origin=origin, mapping=list(record["mapping"]))


def _compare(slot, proof, refs, manual, certificates, pairs):
    if slot["source_id"] not in _seq(refs.get("metanetx.chemical")):
        return "unlinked_mnx", []
    preferred = slot["preferred"].upper()
    direct = set(_seq(refs.get("chebi")))
    paths = {}
    if preferred.startswith("CHEBI:"):
        if preferred not in direct:
            return "unlinked_preferred_chebi", []
        paths[preferred] = dict(route="preferred")
        for cid in sorted(direct & pairs.get(preferred, set())):
            paths[cid] = dict(route="reciprocal_conjugate")
    else:
        token = _xref(slot, refs)
        links = manual.get(token, ())
        if not links:
            return "no_direct_or_manual_link", []
        if len(links) != 1:
            return "ambiguous_manual_link", []
        cid, rid = links[0]
        if direct and cid not in direct:
            return "manual_link_conflict", []
        paths[cid] = dict(route="manual_xref", xref=slot["preferred"], manual_id=rid)
    failures, hits = [], []
    for cid, path in paths.items():
        status, record = certificates[cid]
        if not record:
            failures.append(status)
            continue
        matches = [label for label, item in (("acid", slot), ("ion", proof))
                   if all(item[k] == record[k] for k in ("graph", "inchikey", "charge", "formula"))]
        if len(matches) != 1:
            failures.append("no_exact_acid_or_ion")
            continue
        if path["route"] == "reciprocal_conjugate":
            original = certificates[preferred][1]
            bridge = original and _bridge(original, record)
            if not bridge:
                failures.append("unverified_conjugate")
                continue
            path["bridge"] = bridge
        hits.append(dict(record, form=matches[0], shared_mnx_origin=preferred == cid, **path))
    if not hits:
        return failures[-1], []
    return "verified", sorted(hits, key=lambda h: h["accession"])


def _subjects(db):
    slots, missing = {}, {}
    for parent, raw in db.execute("""SELECT parent,detail FROM acid_original
            WHERE decision='missing_primary_graph' ORDER BY parent"""):
        info = json.loads(raw)
        pending = set(info["missing"])
        for slot in info["ledger"]["slots"]:
            mid = slot["mid"]
            if mid not in pending:
                continue
            if (parent, mid) in slots:
                raise ValueError("Ambiguous missing slot: " + parent)
            proof = info["proofs"][mid]
            _check_acid(slot, proof)
            slots[parent, mid] = slot, proof
        if not pending or not all((parent, m) in slots for m in pending):
            raise ValueError("Missing R22 ledger slot: " + parent)
        missing[parent] = pending
    return slots, missing


def collect(root, db):
    """Return molecular receipts keyed by unresolved (parent, mid); no database writes."""
    root = Path(root)
    with rdBase.BlockLogs():
        slots, missing = _subjects(db)
    refs = _refs(db, {mid for _, mid in slots})
    wanted = {_xref(t, refs[m]) for (_, m), (t, _) in slots.items()} - {None}
    manual = _manual(root, wanted)
    ids = {cid for ref in refs.values() for cid in _seq(ref.get("chebi"))}
    ids.update(cid for links in manual.values() for cid, rid in links)
    owl, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), ids)
    _, conjugates = _relations(root, {})
    registry = _registry(root, ids)
    hits, failures, decisions = {}, [], Counter()
    with rdBase.BlockLogs():
        certificates = {cid: _certificate(cid, owl.get(cid), registry.get(cid, ())) for cid in sorted(ids)}
        for (parent, mid), (slot, proof) in sorted(slots.items()):
            verdict, records = _compare(slot, proof, refs[mid], manual, certificates, conjugates)
            decisions[verdict] += 1
            if records:
                hits[parent, mid] = records
            else:
                links = manual.get(_xref(slot, refs[mid]), ())
                cited = set(_seq(refs[mid].get("chebi"))) | {cid for cid, _ in links}
                failures.append(dict(parent=parent, mid=mid, reason=verdict, preferred=slot["preferred"],
                                     source_id=slot["source_id"], manual_links=[list(link) for link in links],
                                     source_formula=slot["formula"], source_charge=slot["charge"],
                                     chebi={cid: {k: owl.get(cid, {}).get(k) for k in (
                                         "inchi_key_string", "generalized_empirical_formula", "charge")}
                                            for cid in sorted(cited)}))
    inputs = {_CHEBI: _CHEBI_SHA, _PATH + "relation.tsv.gz": _REL,
              **{k: v for k, v in PINS.items() if k.startswith(_PATH)}}
    entries = [r for records in hits.values() for r in records]
    return hits, dict(reviewed=len(slots), compounds=len(refs), parents=len(missing),
                      confirmed_slots=len(hits), confirmed_compounds=len({m for _, m in hits}),
                      covered_parents=len({p for p, _ in hits}),
                      complete_parents=sum(all((p, m) in hits for m in mids) for p, mids in missing.items()),
                      routes=dict(Counter(r["route"] for r in entries)),
                      statuses=dict(Counter(r["chemical_data_status"] for r in entries)),
                      recovered_nh_compounds=len({r["accession"] for r in entries if r["aromatic_nh_positions"]}),
                      decisions=dict(decisions), failures=failures, inputs=inputs, sha256=inputs)
