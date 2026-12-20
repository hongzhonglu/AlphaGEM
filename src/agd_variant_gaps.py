"""Explain every R7 missing-SMILES record still lacking a witnessed R8 structure.

This inventory is diagnostic. A cross-reference, a compatible molecular formula
or a matching name never creates an identity or enables a reaction.
"""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _composition, _molecule
from .agd_expand_witness import (
    _CHEBI, _FROZEN, _MNX, _SEED_ALIASES, _XREF, _compatible, _strict, stereo_conflict,
)
from .agd_formula_graph import unresolved_stereo
from .agd_formula_trace import _SEED_MANIFEST, _check, _rows, _snapshot
from .agd_union_prepare import dump
from .agd_variant_sources import _checked_registry, _equal, _literal, _ontology, _registry, _table


def _graph_checks(record, f, z):
    if not record:
        return {"status": "source_record_not_found"}
    smiles, key = record["smiles"], record["inchikey"]
    mol, status = _molecule(smiles)
    if mol is None:
        return {"status": "source_" + status}
    graph_key = Chem.MolToInchiKey(mol)
    formula = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
    charge = Chem.GetFormalCharge(mol)
    stereo = unresolved_stereo(mol)
    mismatch = bool(key and graph_key != key)
    if not _equal(f, z, record["formula"], record["charge"]) or not _equal(f, z, formula, charge):
        status = "formula_or_charge_conflict"
    elif any(atom.GetIsotope() or atom.GetNumRadicalElectrons() or atom.GetAtomMapNum()
             for atom in mol.GetAtoms()):
        status = "isotope_radical_or_atom_map"
    elif stereo:
        status = "stereo_and_key_mismatch" if mismatch else "unspecified_stereo"
    elif mismatch:
        status = "source_key_mismatch"
    elif not key:
        status = "missing_identity_key"
    elif not _strict(smiles, f, z, key):
        status = "strict_roundtrip_failed"
    else:
        status = "strict_graph"
    return dict(status=status, derived_key=graph_key, derived_formula=formula,
                derived_charge=charge, unspecified_stereo=stereo, key_mismatch=mismatch)


def _seed(raw, wanted):
    directory = raw / "modelseed-2026/raw"
    receipt = json.loads(_check(directory / "snapshot.json", _SEED_MANIFEST).read_bytes())
    fields = ("name", "formula", "charge", "smiles", "inchikey", "source", "is_obsolete")
    records = {cid: dict(zip(fields, row, strict=True))
               for cid, row in _snapshot(directory, receipt, "compound", fields).items() if cid in wanted}
    sha, = (item["sha256"] for item in receipt["files"] if item["path"] == _SEED_ALIASES)
    refs = defaultdict(lambda: defaultdict(set))
    for row in _rows(_check(directory / _SEED_ALIASES, sha), csv.QUOTE_NONE):
        if (cid := row["ModelSEED ID"]) in wanted:
            refs[cid][row["Source"]].add(row["External ID"])
    # The older alias list may not contain the current reverse mapping.
    reverse = defaultdict(set)
    with _check(raw / _XREF, _FROZEN[_XREF]).open() as stream:
        for line in stream:
            if line.startswith("seed.compound:"):
                key, code, note = line.rstrip("\n").split("\t", 2)
                if (cid := key.partition(":")[2]) in wanted and "secondary/obsolete/fantasy" not in note:
                    reverse[cid].add(code)
    ids = {m for cid in wanted for m in reverse[cid] | refs[cid].get("metanetx.chemical", set())}
    properties = {}
    with _check(raw / _MNX, _FROZEN[_MNX]).open() as stream:
        for line in stream:
            code, _, data = line.partition("\t")
            if code in ids:
                name, owner, f, z, _, _, key, g = data.rstrip("\n").split("\t")
                properties[code] = dict(name=name, preferred=owner, formula=f, charge=z,
                                        inchikey=key, smiles=g)
    return records, refs, reverse, properties


def _mnx(forward, reverse, properties, f, z):
    results = []
    for code in sorted(forward | reverse):
        record = properties.get(code)
        checks = _graph_checks(record, f, z)
        if record and record["smiles"]:
            # Only a diagnostic hypothesis, not a protonation proof.
            counts, actual = _composition(record["formula"]), _composition(f)
            if counts and actual and re.fullmatch(r"[+-]?\d+", record["charge"]):
                dq = int(record["charge"]) - z
                counts["H"] -= dq
                checks["only_h_plus_difference"] = bool(dq and counts == actual)
        if checks["status"] == "strict_graph" and code not in forward:
            checks["limitation"] = "reverse_mnx_link_only_no_seed_identity_confirmation"
        elif checks.get("only_h_plus_difference") and checks.get("unspecified_stereo"):
            checks["limitation"] = "proton_adjustment_does_not_resolve_unknown_stereochemistry"
        results.append(dict(accession=code, forward=code in forward, reverse=code in reverse,
                            original=record, checks=checks))
    return results


def _chebi(root, raw, wanted):
    records, children = _ontology(_check(raw / _CHEBI, _FROZEN[_CHEBI]), wanted)
    registry = _registry(root, records)
    sources = {r["id"]: r["name"] for r in _table(root, "source")}
    refs = defaultdict(lambda: defaultdict(set))
    for row in _table(root, "database_accession"):
        cid = "CHEBI:" + row["compound_id"]
        if (cid in wanted and row["status_id"] in {"1", "3"}
                and row["type"] in {"MANUAL_X_REF", "REGISTRY_NUMBER", "CAS"}):
            refs[cid][sources[row["source_id"]]].add(row["accession_number"])
    return records, children, registry, refs


def _chebi_checks(cid, name, f, z, records, children, registry):
    entry = records.get(cid)
    if not entry:
        return None, []
    record = dict(names=sorted(entry["names"]), formula=entry.get("generalized_empirical_formula"),
                  charge=entry.get("charge"), smiles=entry.get("smiles_string", ""),
                  inchikey=entry.get("inchi_key_string", ""), inchi=entry.get("inchi_string"))
    alternatives = []
    for child in sorted(children[cid] | {cid}):
        for item in registry[child]:
            graph = _checked_registry(records[child], item, f, z)
            if not graph:
                status = "registry_unverified"
            elif not _compatible(record["smiles"], graph):
                status = "parent_graph_conflict"
            else:
                status = stereo_conflict(name, graph, record["smiles"]) or "other_identity_check"
            alternatives.append(dict(accession=child, structure_id=item[3], status=status,
                                     chemical_data_status=item[4], relation="same" if child == cid else "subclass"))
    return record, alternatives

def _pairs(links):
    return {(ns, cid) for ns in ("KEGG", "MetaCyc", "ChEBI") for cid in links.get(ns, ())}


def _manual(root, pairs):
    """Only CHECKED, explicit manual accession links from the ChEBI release."""
    owners = {"KEGG COMPOUND": "KEGG", "MetaCyc": "MetaCyc"}
    source = {r["id"]: owners[r["name"]] for r in _table(root, "source") if r["name"] in owners}
    links = defaultdict(dict)
    for row in _table(root, "database_accession"):
        key = (source.get(row["source_id"]), row["accession_number"])
        if key in pairs and row["status_id"] == "1" and row["type"] == "MANUAL_X_REF":
            links[key]["CHEBI:" + row["compound_id"]] = row["id"]
    return links


def _members(record, f, z, name, parent, ontology, children, registry):
    """Full publisher graph with incomplete stereo and direct, named is-a children."""
    entry = ontology.get(parent, {})
    base = entry.get("smiles_string")
    mol, _ = _molecule(base)
    if (not mol or not unresolved_stereo(mol)
            or not _literal(name, [record["name"]]) or not _literal(name, entry["names"])
            or not _equal(f, z, record["formula"], record["charge"])
            or not _equal(f, z, entry.get("generalized_empirical_formula"), entry.get("charge"))
            or Chem.MolToInchiKey(mol) != entry.get("inchi_key_string")
            or Chem.MolToInchi(mol) != entry.get("inchi_string")):
        return
    for cid in sorted(children[parent]):
        for item in registry[cid]:
            child = ontology[cid]
            graph = _checked_registry(child, item, f, z)
            if (graph and _compatible(base, graph) and not stereo_conflict(name, graph, base)
                    and not stereo_conflict(record["name"], graph, base)):
                yield cid, graph, dict(parent=parent, child=cid, predicate="rdfs:subClassOf",
                                       parent_smiles=base, parent_key=entry["inchi_key_string"],
                                       source_smiles=item[0], source_key=child["inchi_key_string"],
                                       source_inchi=child["inchi_string"], structure_id=item[3],
                                       chemical_data_status=item[4])


def extra_verified(root, db):
    """Resolve only chemical members, not enzyme specificity, for blank SEED structures."""
    root = Path(root)
    raw = root / "var/reaction-integration"
    pending = {}
    for mid, name, f, z, metadata in db.execute("""
            SELECT g.mid,c.name,c.formula,c.charge,m.annotations FROM expansion_molecule g
            JOIN annotation_compound c ON c.id=g.mid JOIN metabolite m ON m.id=c.id
            WHERE g.status='unresolved' AND g.reason='missing_smiles' ORDER BY g.mid"""):
        data = json.loads(metadata)
        rep = data["representative_legacy_id"]
        ids = data["source_members"][rep]["cross_references"].get("seed.compound", [])
        if isinstance(ids, list) and len(ids) == 1:
            pending[mid] = (ids[0], name, f, z, rep)
    seed, refs, _, _ = _seed(raw, {r[0] for r in pending.values()})
    pairs = {pair for sid, *_ in pending.values() if sid in seed and not seed[sid]["smiles"]
             for pair in _pairs(refs[sid])}
    links = _manual(root, pairs)
    ontology, children = _ontology(_check(raw / _CHEBI, _FROZEN[_CHEBI]),
                                    {cid for options in links.values() for cid in options})
    registry = _registry(root, ontology)
    out = defaultdict(list)
    with rdBase.BlockLogs():
        for mid, (sid, name, f, z, rep) in pending.items():
            record = seed.get(sid)
            if not record or record["smiles"] or record["inchikey"] or record["is_obsolete"] != "0":
                continue
            paths = [(pair, parent, row) for pair in _pairs(refs[sid])
                     for parent, row in links[pair].items()]
            # A competing accession/class cannot be resolved by composition.
            if len(paths) != 1 or len(_pairs(refs[sid])) != 1:
                continue
            pair, parent, row = paths[0]
            for child, g, proof in _members(record, f, z, name, parent, ontology, children, registry):
                proof.update(relation="chebi_subclass", original=["ModelSEED", sid],
                             representative=rep, original_smiles="", formula=f, charge=z,
                             method="seed_alias_chebi_manual_class", intermediate=list(pair),
                             manual_xref=row)
                out[mid].append(dict(smiles=g, source="ChEBI", accession=child, proof=proof))
    return dict(out)


def _cross_checks(db, links, paths, records, f, z):
    """Distinguish an absent R7 packet from a source that published no graph."""
    from .agd_formula_residual import _form

    checked = []
    for ns, cid in sorted(_pairs(links)):
        key = ("Rhea", "CHEBI:" + cid.removeprefix("CHEBI:")) if ns == "ChEBI" else (ns, cid)
        row = db.execute("SELECT packet,issue FROM annotation_molecule WHERE source=? AND accession=?",
                         key).fetchone()
        packet = json.loads(row[0]) if row else None
        original = None
        if packet:
            original = dict(name=packet.get("name"), formula=packet.get("formula"),
                            charge=packet.get("charge"), smiles=packet.get("smiles") or "",
                            inchikey=packet.get("inchikey") or packet.get("historical_inchikey") or "")
        refs = []
        for chebi, xref in sorted(paths.get((ns, cid), {}).items()):
            entry = records.get(chebi)
            alt = None if not entry else dict(formula=entry.get("generalized_empirical_formula"),
                                              charge=entry.get("charge"), smiles=entry.get("smiles_string", ""),
                                              inchikey=entry.get("inchi_key_string", ""))
            refs.append(dict(accession=chebi, manual_xref=xref, original=alt, checks=_graph_checks(alt, f, z)))
        checked.append(dict(source=ns, accession=cid, scope="R7.annotation_molecule",
                            r7_packet=packet, r7_issue=row[1] if row else None,
                            checks=_graph_checks(original, f, z), manual_links=refs))
    # Never silently normalize away an incompatible counterpart in the direct aliases.
    for item in checked:
        p = item["r7_packet"]
        if not p or not p.get("smiles"):
            continue
        for other in checked:
            if other is item:
                continue
            q = other["r7_packet"]
            if not q or not q.get("smiles"):
                continue
            target = _strict(q["smiles"], f, z)
            if target and p.get("charge") is not None:
                status, _ = _form(p["smiles"], target, p.get("formula"), p["charge"])
                item.setdefault("form_checks", []).append(dict(target=other["accession"], status=status))
    return checked


def _follow_up(reason, mnx, links):
    if reason == "source_missing_smiles":
        reverse = [v["checks"] for v in mnx if v["reverse"]]
        if any(c["status"] == "strict_graph" for c in reverse):
            return "verify_mnx_accession_history_and_owner"
        if any(c.get("only_h_plus_difference") for c in reverse):
            return "verify_published_protonation_sites"
        if any(c["status"] not in {"source_missing_smiles", "source_record_not_found"} for c in reverse):
            return "recheck_mnx_original_and_identity"
        if set(links) & {"ChEBI", "KEGG", "MetaCyc"}:
            return "retrieve_original_compound_record"
        if set(links) - {"metanetx.chemical"}:
            return "check_original_model_or_workbook"
        return "request_primary_structure_or_class_definition"
    if reason == "name_or_stereo_veto":
        return "verify_original_nomenclature_and_stereodescriptors"
    if reason == "unspecified_stereo":
        return "search_publisher_stereoisomer_edges"
    if reason == "isotope_radical_or_atom_map":
        return "review_nonstandard_chemical_scope"
    return "retrieve_original_molfile_and_reconcile_identifiers"


def audit(root, db, extra):
    """Write a ledger to the caller's output DB. No change to the source tables."""
    root = Path(root)
    raw = root / "var/reaction-integration"
    pending, ids = {}, defaultdict(set)
    for mid, name, f, z, metadata in db.execute("""
            SELECT g.mid,c.name,c.formula,c.charge,m.annotations FROM expansion_molecule g
            JOIN annotation_compound c ON c.id=g.mid JOIN metabolite m ON m.id=c.id
            WHERE g.status='unresolved' AND g.reason='missing_smiles' ORDER BY g.mid"""):
        if extra.get(mid):
            continue
        data = json.loads(metadata)
        representative = data["representative_legacy_id"]
        refs = data["source_members"][representative]["cross_references"]
        (source, values), = [(ns, refs[key]) for key, ns in (
            ("seed.compound", "ModelSEED"), ("chebi", "ChEBI")) if key in refs]
        codes = [values] if isinstance(values, str) else values
        cid = codes[0] if len(codes) == 1 else representative.removeprefix("modelseed:")
        if cid not in codes:
            raise ValueError("No unambiguous primary accession: " + mid)
        pending[mid] = (name, f, z, representative, source, cid, sorted(set(codes) - {cid}))
        ids[source].update(codes)
    seed, seed_refs, reverse, properties = _seed(raw, ids["ModelSEED"])
    pairs = {p for sid in ids["ModelSEED"] for p in _pairs(seed_refs[sid])}
    paths = _manual(root, pairs)
    related = ids["ChEBI"] | {code for group in paths.values() for code in group}
    chebi, children, registry, chebi_refs = _chebi(root, raw, related)
    summary = {label: Counter() for label in ("by_source", "by_reason", "follow_up")}
    rows = []
    with rdBase.BlockLogs():
        for mid, (name, f, z, rep, source, cid, others) in pending.items():
            mnx, registry_checks, additional = [], [], {}
            if source == "ModelSEED":
                original, aliases = seed.get(cid), seed_refs[cid]
                mnx = _mnx(aliases.get("metanetx.chemical", set()), reverse[cid], properties, f, z)
                for code in others:
                    alt = seed_refs[code]
                    additional[code] = dict(
                        original=seed.get(code), checks=_graph_checks(seed.get(code), f, z),
                        cross_references={ns: sorted(v) for ns, v in alt.items()},
                        mnx=_mnx(alt.get("metanetx.chemical", set()), reverse[code], properties, f, z))
            else:
                aliases = chebi_refs[cid]
                original, registry_checks = _chebi_checks(cid, name, f, z, chebi, children, registry)
            links = {ns: sorted(values) for ns, values in aliases.items()}
            other_sources = _cross_checks(db, links, paths, chebi, f, z) if source == "ModelSEED" else []
            checks = _graph_checks(original, f, z)
            reason = checks["status"]
            if reason == "strict_graph":
                veto = stereo_conflict(name, original["smiles"], original["smiles"])
                checks["name_check"] = veto
                reason = "name_or_stereo_veto" if veto else "competing_identity_evidence"
            if any(item["status"].endswith(("_conflict", "_unverified"))
                   and item["status"] not in {"registry_unverified", "parent_graph_conflict"}
                   for item in registry_checks):
                reason = "name_or_stereo_veto"
            follow = _follow_up(reason, mnx, links)
            detail = dict(name=name, formula=f, charge=z, representative=rep, source=source,
                          accession=cid, original=original, cross_references=links, checks=checks,
                          additional_accessions=additional, cross_checks=other_sources,
                          mnx=mnx, registry_checks=registry_checks, follow_up=follow)
            rows.append((mid, reason, dump(detail)))
            summary["by_source"][source] += 1
            summary["by_reason"][reason] += 1
            summary["follow_up"][follow] += 1
    db.execute("""CREATE TABLE variant_gap(
        mid TEXT PRIMARY KEY REFERENCES annotation_compound(id), reason TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.executemany("INSERT INTO variant_gap VALUES(?,?,?)", rows)
    return dict(total=len(rows), **{k: dict(v) for k, v in summary.items()})
