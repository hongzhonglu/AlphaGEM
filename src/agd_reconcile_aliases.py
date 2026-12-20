"""Trace R8 missing graphs to frozen publisher aliases and non-obsolete structures.

A model accession or a split MetaNetX accession can identify an alternative,
never equivalence. Such alternatives require an independent whole-column match.
"""
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET

from rdkit import Chem, rdBase

from .agd_expand_witness import (
    _CHEBI, _FROZEN, _MNX, _check, _compatible, _properties, _protected_carbon, _strict, stereo_conflict,
)
from .agd_union_models import _METS, _PINS, _XML, _links, _read_xml
from .agd_union_prepare import dump
from .agd_variant_sources import (
    PINS as _CHEBI_PINS, _admissible, _checked_registry, _equal, _literal, _ontology, _registry,
)

_RAW = "var/reaction-integration/"
_DEPR = _RAW + "full/reference-snapshots/mnx45-chem_depr.tsv"
_DIR = _RAW + "full/v56-specific-transport-gaps/raw/"
_MODELS = {
    "iSynCJ816": "models/iSynCJ816.xml",
    "iYO844": _DIR + "iYO844_MODEL1507180013.xml",
    "iMM904": _DIR + "iMM904_MODEL1507180033.xml",
}
PINS = {
    _DEPR: "de0778d39df767eec7620f318e58e5828902795c48b8f8b388e6f17fdccc6d0d",
    _MODELS["iSynCJ816"]: "1336fc4d9d427c294bd399a85465e13f11f9dcdaa2097c03b03f9f2829d4f5fb",
    _MODELS["iYO844"]: "126a4b01e1d0aac7fc893f0a922df7005adcc70e5785d7c4b180dbeab58f6b9c",
    _MODELS["iMM904"]: "6f3d9808476192ef0400aa843024e190dae18cc4987eff90571d7981f778901d",
    _METS: _PINS[_METS], _XML: _PINS[_XML],
    _RAW + _MNX: _FROZEN[_MNX], _RAW + _CHEBI: _FROZEN[_CHEBI],
    **{k: v for k, v in _CHEBI_PINS.items()
       if k.endswith(("status.tsv.gz", "chemical_data.tsv.gz", "structure_registry.tsv.gz"))},
}


def _models(root):
    """Use original, compartment-bearing species IDs and author spellings."""
    records = defaultdict(list)
    for model, path in _MODELS.items():
        for _, node in ET.iterparse(_check(root / path, PINS[path])):
            if not node.tag.endswith("}species"):
                continue
            fields = {k.split("}")[-1]: v for k, v in node.attrib.items()}
            refs = _links(v for t in node.iter() for v in t.attrib.values() if "identifiers.org" in v)
            sid = fields["id"].removeprefix("M_")
            name = fields.get("name", "")
            entry = dict(model=model, id=sid, name=name, formula=fields.get("chemicalFormula", ""),
                         charge=fields.get("charge"), keys=sorted(refs["inchikey"] | refs["inchi_key"]))
            for value in {sid, sid.rsplit("_", 1)[0], re.sub(r"\[[^\]]+\]$", "", name)} - {""}:
                records[model, value].append(entry)
            node.clear()
    return records


def _bigg(root, db):
    xml, _ = _read_xml(_check(root / _XML, PINS[_XML]))
    packets = {sid: (json.loads(data), graph, issue) for sid, data, graph, issue in db.execute(
        "SELECT accession,packet,graph,issue FROM annotation_molecule WHERE source='BiGG'")}
    index, records = defaultdict(set), {}
    with _check(root / _METS, PINS[_METS]).open() as stream:
        next(stream)
        for line in stream:
            while line.count("\t") == 2:  # Three unquoted newlines in this release.
                line = line.rstrip("\n") + " " + next(stream)
            sid, base, name, models, refs, old = line.rstrip("\n").split("\t")
            if sid in records or base != sid.rsplit("_", 1)[0]:
                raise ValueError("BiGG metabolite ID mismatch: " + sid)
            links = _links([refs])
            for key in links["seed.compound"]:
                index["seed", key].add(sid)
            for key in {sid, base, *old.split("; ")} - {""}:
                index["alias", key].add(sid)
            records[sid] = (name, links, models.split("; "), xml.get(sid), packets.get(sid))
    return index, records


def _paths(edges, starts):
    """Follow every split; keep one shortest provenance path per start and end."""
    paths = defaultdict(list)
    for start in sorted(starts):
        todo, seen = [(start,)], {start}
        for path in todo:
            paths[path[-1]].append(path)
            for other in sorted(edges.get(path[-1], ())):
                if other not in seen:
                    seen.add(other)
                    todo.append((*path, other))
    return paths


def _search(record, cid, index, models):
    matches, originals = defaultdict(list), {}
    for sid in sorted(index.get(("seed", cid), ())):
        matches[sid].append(["BiGG.seed.compound", cid])
    for tag, values in sorted(record["cross_references"].items()):
        if tag in {"BiGG", "BiGG1"} or tag.startswith("i"):
            for value in values:
                for sid in sorted(index.get(("alias", value), ())):
                    matches[sid].append([tag, value])
                for model in models.get((tag, value), ()):
                    originals[tag, model["id"]] = model
    return matches, list(originals.values())


def _strict_mnx(record, f, z):
    if not record:
        return None
    raw, formula, charge, key, owner = record
    if not key or not _equal(f, z, formula, charge):
        return None
    return _strict(raw, formula, charge, key)


def _numbered_chain(name, mol):
    """Verify positional R/S and E/Z on one unbranched carboxylate chain."""
    pattern = r"\(((?:\d+[EZRS],)*\d+[EZRS])\)-"
    match = re.match(pattern, name)
    starts = mol.GetSubstructMatches(Chem.MolFromSmarts("[C](=O)[O-]"))
    if not match or len(starts) != 1 or mol.GetRingInfo().NumRings():
        return False
    chain = [starts[0][0]]
    while True:
        next_ = [n.GetIdx() for n in mol.GetAtomWithIdx(chain[-1]).GetNeighbors()
                 if n.GetAtomicNum() == 6 and n.GetIdx() not in chain]
        if not next_:
            break
        if len(next_) > 1:
            return False
        chain.extend(next_)
    if len(chain) != sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
        return False
    labels = {Chem.BondStereo.STEREOE: "E", Chem.BondStereo.STEREOZ: "Z"}
    actual = [str(i) + labels[b.GetStereo()] for i, (a, c) in enumerate(zip(chain, chain[1:]), 1)
              if (b := mol.GetBondBetweenAtoms(a, c)).GetStereo() in labels]
    actual += [str(chain.index(index) + 1) + tag for index, tag in Chem.FindMolChiralCenters(mol)
               if index in chain]
    return sorted(actual) == sorted(match[1].split(","))


def _paired_acyl(name, graph):
    """Verify C=C locants on both acyl tails before checking the CIP centers.

    RDKit's nonlegacy CIP assignment can change BondStereo E/Z to trans/cis.
    Use a separate molecule for CIP, rather than interpreting that mutation.
    """
    match = re.match(r"^\(([RS]),([RS])\)-", name)
    requested = re.findall(r"\((\d+)([EZ])-octadecenoyl\)", name)
    if not match or len(requested) != 2 or len(set(requested)) != 1:
        return False
    mol = Chem.MolFromSmiles(graph)
    starts = mol.GetSubstructMatches(Chem.MolFromSmarts("[O;D2]-[C](=O)-[C]"))
    if len(starts) != 2:
        return False
    expected = []
    labels = {Chem.BondStereo.STEREOE: "E", Chem.BondStereo.STEREOZ: "Z"}
    for _, start, _, first in starts:
        chain = [start, first]
        while True:
            next_ = [n.GetIdx() for n in mol.GetAtomWithIdx(chain[-1]).GetNeighbors()
                     if n.GetAtomicNum() == 6 and n.GetIdx() not in chain]
            if not next_:
                break
            if len(next_) != 1:
                return False
            chain.extend(next_)
        if len(chain) != 18:
            return False
        for i, (a, b) in enumerate(zip(chain, chain[1:]), 1):
            bond = mol.GetBondBetweenAtoms(a, b)
            if bond.GetBondType() == Chem.BondType.DOUBLE:
                expected.append((str(i), labels.get(bond.GetStereo())))
    cip = [v for _, v in Chem.FindMolChiralCenters(Chem.Mol(mol), useLegacyImplementation=False)]
    return expected == requested and len(set(match.groups())) == 1 and cip == list(match.groups())


def _named_members(d, records, children, registry):
    """The exact ChEBI parent must constrain every position except a free reducing end."""
    f, z, cid = d["formula"], d["charge"], d["accession"]
    original = d["original"]
    parent = records.get(cid, {})
    raw = original["smiles"]
    if (not raw or not _literal(d["name"], parent.get("names", ()))
            or parent.get("smiles_string") != raw
            or not _equal(f, z, parent.get("generalized_empirical_formula"), parent.get("charge"))):
        return
    for child in sorted(children.get(cid, set()) | {cid}):
        entry = records[child]
        for row in registry.get(child, ()):
            graph = _checked_registry(entry, row, f, z)
            if not graph or not _compatible(raw, graph):
                continue
            if child == cid:
                if not _paired_acyl(d["name"], graph):
                    continue
                method = "publisher_registry_acyl_positions_and_cip"
            else:
                mol = Chem.MolFromSmiles(raw)
                if (not _protected_carbon(raw, graph, False) or _protected_carbon(raw, graph, True)
                        or Chem.MolToInchiKey(mol) != original["inchikey"]
                        or Chem.MolToInchi(mol) != original["inchi"]):
                    continue
                method = "named_subclass_free_reducing_end"
            yield dict(smiles=graph, source="ChEBI", accession=child,
                       proof=dict(method=method, member_only=cid != child, parent=cid,
                                  source_key=entry["inchi_key_string"], registry=row[3], status=row[4],
                                  formula=f, charge=z, name=d["name"], original_smiles=raw))


def _name_recheck(name, graph):
    """Narrow exceptions to a text veto, only with a second full structure."""
    mol = Chem.MolFromSmiles(graph)
    clean = re.sub(r"<[^<>]*>", "", name)
    if re.search(r"(?i)\b(?:prostaglandin|protectin) D[1-9]\b", clean):
        if (not stereo_conflict(re.sub(r" D\d\b", "", clean), graph, graph)
                and not any(a.GetIsotope() for a in mol.GetAtoms())):
            return "lipid_series_not_isotope"
    if re.fullmatch(r"[^,]+, S-methyl-", clean) and mol.HasSubstructMatch(Chem.MolFromSmarts("C[SH0][CH3]")):
        return "sulfur_locant_not_cip"
    if _numbered_chain(clean, mol):
        return "numbered_chain_cip_and_alkenes_verified"
    return ""


def _publisher(d):
    original, f, z = d["original"], d["formula"], d["charge"]
    if (d["reason"] != "name_or_stereo_veto" or d["source"] != "ModelSEED"
            or original["is_obsolete"] != "0" or not original["inchikey"]
            or not _literal(d["name"], [original["name"]])
            or not _equal(f, z, original["formula"], original["charge"])):
        return None
    key = original["inchikey"]
    graph = _strict(original["smiles"], f, z, key)
    if not graph or not (interpretation := _name_recheck(d["name"], graph)):
        return None
    evidence = []
    for item in d["cross_checks"]:
        rec = item.get("r7_packet") or {}
        if (not item.get("r7_issue") and rec.get("source") in {"MetaCyc", "KEGG", "Rhea"}
                and (rec.get("inchikey") or rec.get("historical_inchikey")) == key
                and _equal(f, z, rec.get("formula"), rec.get("charge"))
                and _strict(rec.get("smiles"), f, z, key) == graph):
            evidence.append([rec["source"], rec["id"]])
    if not evidence:
        return None
    return dict(smiles=graph, source=d["source"], accession=d["accession"],
                proof=dict(method="publisher_and_external_full_graph", member_only=False,
                           interpretation=interpretation, verified_by=sorted(evidence), key=key,
                           name=d["name"], formula=f, charge=z))


def _bigg_check(d, sid, record, links, models, props):
    f, z = d["formula"], d["charge"]
    name, refs, model_list, xml, packet = record
    if not xml or not packet:
        return "missing_bigg_xml_or_archive", None
    title, formula, charge, xmlrefs = xml
    p, g, issue = packet
    if issue:
        return "bigg_" + issue, None
    key = p.get("graph_inchikey")
    if (not key or p["inchikey"] != [key] or p.get("structure_source") != "publisher_key"
            or {key} != refs["inchikey"] or {key} != xmlrefs["inchikey"]
            or xmlrefs["seed.compound"] != refs["seed.compound"]):
        return "publisher_key_or_link_mismatch", None
    if (not _equal(f, z, p["formula"], p["charge"]) or (charge is not None and int(z) != charge)
            or (formula and not _equal(f, z, formula, z))):
        return "composition_conflict", None
    graph = _strict(g, f, z, key)
    if (not graph or graph != _strict(p["smiles"], f, z, key)
            or not _compatible(d["original"]["smiles"], graph)):
        return "original_or_bigg_graph_conflict", None
    if not _admissible(d["name"], graph, d["original"]["smiles"], [title, name]):
        return "name_conflict", None
    checked = {}
    for token in p["structure_evidence"]:
        if token.startswith("MNX:"):
            mid = token.split(":", 1)[1]
            rec = props.get(mid)
            if rec and key == rec[3] and _strict_mnx(rec, f, z) == graph:
                checked[mid] = rec[4]
    if not checked:
        return "missing_independent_mnx_graph", None
    originals = [m for m in models if m["model"] in model_list and m["id"] == sid]
    if any((m["keys"] and m["keys"] != [key]) or (m["charge"] and int(m["charge"]) != int(z))
           or (m["formula"] and not _equal(f, z, m["formula"], z)) for m in originals):
        return "original_model_conflict", None
    proof = dict(method="bigg_xml_tsv_key_and_mnx_graph", key=key, name=name,
                 formula=f, charge=z, links=links, reverse=sorted(refs["seed.compound"]),
                 mnx=checked, member_only=True, originals=originals)
    return "member", dict(smiles=graph, source="BiGG", accession=sid, proof=proof)


def _chebi_check(d, mnx, paths, rec, entry, registry):
    f, z = d["formula"], d["charge"]
    graph = _strict_mnx(rec, f, z)
    if not graph:
        return "missing_or_incompatible_mnx_graph", None
    raw, formula, charge, key, owner = rec
    if not owner or owner[0] != "ChEBI" or not entry:
        return "no_live_chebi_owner", None
    # An obsolete ID can split to several different identities. The exact
    # publisher synonym and full registry structure must corroborate the path.
    names = sorted(n for n in entry["names"] if n.casefold() == d["name"].casefold())
    if not names:
        return "missing_exact_publisher_synonym", None
    if (key != entry.get("inchi_key_string") or not _compatible(d["original"]["smiles"], graph)
            or not _admissible(d["name"], graph, d["original"]["smiles"], [d["name"]])):
        return "source_or_name_conflict", None
    evidence = sorted(row[3] for row in registry if _checked_registry(entry, row, f, z) == graph)
    if not evidence:
        return "missing_same_registry_graph", None
    return "member", dict(smiles=graph, source="ChEBI", accession=owner[1],
                          proof=dict(method="mnx_path_and_chebi_synonym_registry", member_only=True,
                                     mnx=mnx, paths=paths, key=key, names=names, registry=evidence,
                                     formula=f, charge=z))


def _index(root, db, gaps):
    index, bigg = _bigg(root, db)
    models = _models(root)
    edges = defaultdict(set)
    with _check(root / _DEPR, PINS[_DEPR]).open() as stream:
        for line in stream:
            if not line.startswith("#"):
                old, new, release = line.rstrip("\n").split("\t")
                edges[old].add(new)
    search, wanted = {}, set()
    for mid, d in gaps.items():
        if d["source"] != "ModelSEED":
            continue
        for cid, data in [(d["accession"], d), *sorted(d["additional_accessions"].items())]:
            matches, originals = _search(data, cid, index, models)
            for sid in sorted(matches):
                packet = bigg[sid][4]
                if packet:
                    wanted.update(i[4:] for i in packet[0].get("structure_evidence", ()) if i.startswith("MNX:"))
                for model in bigg[sid][2]:
                    originals.extend(m for m in models.get((model, sid), ()) if m not in originals)
            paths = _paths(edges, {v["accession"] for v in data["mnx"]})
            wanted.update(paths)
            search[mid, cid] = matches, originals, paths
    props = {i: (g, f, z, k, o) for i, g, f, z, k, o in _properties(root / _RAW, wanted)}
    chebi = {o[1] for _, _, _, _, o in props.values() if o and o[0] == "ChEBI"}
    chebi.update(d["accession"] for d in gaps.values() if d["source"] == "ChEBI")
    ontology, children = _ontology(_check(root / _RAW / _CHEBI, PINS[_RAW + _CHEBI]), chebi)
    return bigg, search, props, ontology, children, _registry(root, ontology)


def _review(mid, d, bigg, search, props, ontology, children, registry):
    findings, events = [], {}
    if direct := _publisher(d):
        findings.append(direct)
    if d["source"] == "ChEBI":
        events[d["accession"]] = dict(checked_children=sorted(children.get(d["accession"], ())),
                                      registry=d["registry_checks"])
        findings.extend(_named_members(d, ontology, children, registry))
    if d["source"] == "ModelSEED":
        for cid, data in [(d["accession"], d), *sorted(d["additional_accessions"].items())]:
            matches, models, paths = search[mid, cid]
            review = events[cid] = dict(models=models, bigg={}, mnx={})
            original = data["original"]
            if (not original or original["is_obsolete"] != "0"
                    or not _equal(d["formula"], d["charge"], original["formula"], original["charge"])
                    or not _literal(d["name"], [original["name"]])):
                review["blocked"] = "seed_identity_or_composition_conflict"
                continue
            if d["original"]["smiles"] or original["smiles"] or original["inchikey"]:
                review["blocked"] = "preserve_publisher_structure_or_key"
                continue
            for sid, links in sorted(matches.items()):
                reason, hit = _bigg_check(d, sid, bigg[sid], links, models, props)
                review["bigg"][sid] = dict(reason=reason, links=links)
                if hit and (reverse := hit["proof"]["reverse"]) and cid not in reverse:
                    review["bigg"][sid].update(reason="reverse_identifier_conflict", reverse=reverse)
                    continue
                if hit:
                    hit["proof"]["seed"] = cid
                    findings.append(hit)
            for code, routes in sorted(paths.items()):
                rec = props.get(code)
                owner = rec[4] if rec and rec[4] else ("", "")
                reason, hit = _chebi_check(d, code, routes, rec, ontology.get(owner[1]), registry.get(owner[1], ()))
                review["mnx"][code] = dict(reason=reason, paths=routes, origin=owner)
                if hit:
                    hit["proof"]["seed"] = cid
                    findings.append(hit)
    graphs = {}
    for hit in findings:
        graph = hit["smiles"]
        if graph in graphs:
            graphs[graph]["proof"].setdefault("additional", []).append(hit)
        else:
            graphs[graph] = hit
    return [graphs[k] for k in sorted(graphs)], events


def audit(root: Path, db):
    """Add one disposition for each frozen R8 gap, without rewriting its evidence."""
    gaps = {mid: dict(json.loads(raw), reason=reason)
            for mid, reason, raw in db.execute("SELECT mid,reason,detail FROM variant_gap ORDER BY mid")}
    if len(gaps) != 948:
        raise ValueError("Expected all 948 R8 variant gaps")
    rows, hits, counts, methods = [], {}, Counter(), Counter()
    context = _index(root, db, gaps)
    with rdBase.BlockLogs():
        for mid, d in gaps.items():
            resolved, events = _review(mid, d, *context)
            if resolved:
                hits[mid] = resolved
                decision = "member_only" if all(h["proof"]["member_only"] for h in resolved) else "publisher"
                methods.update(h["proof"]["method"] for h in resolved)
            elif d["source"] == "ChEBI":
                decision = "retain_chebi_graph_veto"
            elif d["original"]["smiles"]:
                decision = "retain_seed_graph_veto"
            else:
                decision = "no_verified_member"
            counts[decision] += 1
            detail = dict(source=d["source"], accession=d["accession"], name=d["name"],
                          previous_reason=d["reason"], checked=events, verified=resolved)
            rows.append((mid, decision, dump(detail)))
    db.execute("""CREATE TABLE reconcile_alias(
        mid TEXT PRIMARY KEY REFERENCES variant_gap(mid),decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.executemany("INSERT INTO reconcile_alias VALUES(?,?,?)", rows)
    return dict(total=len(rows), verified=len(hits), graphs=sum(map(len, hits.values())),
                decisions=dict(counts), by_method=dict(methods)), hits
