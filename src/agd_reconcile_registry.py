"""R9: compare complete publisher graphs with the *specified* part of an AGD graph.

An exact, checked cross-reference or explicit wedges can refine a stereo-blank
site. Neither a display name nor an arbitrary member of a class is an identity.
An alias, labelling uncertainty or competing assignment always needs a second,
complete equation.  No ligand or reaction is synthesized from coordinates.
"""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
import re

from rdkit import Chem, rdBase

from .agd_expand_stereo import checked, refines
from .agd_expand_witness import (
    _CHEBI, _FROZEN, _R3, _R3_SHA, _SEED_ALIASES, _SEED_MANIFEST, _check, _compatible,
    _rows, _snapshot, _strict, _targets, stereo_conflict,
)
from .agd_union_prepare import dump
from .agd_variant_gaps import _manual
from .agd_variant_sources import (
    _ARCHIVE, _checked_registry, _equal, _ontology, _registry, PINS as _REGISTRY,
)


_RAW = "var/reaction-integration/"
_SEED = _RAW + "modelseed-2026/raw/"
_SDF = "outputs/agd-source-reconciliation-20261220/registry/metacyc.sdf"
_SMILES = _ARCHIVE + "MetaCyc/smiles.tsv"
PINS = {
    _SDF: "f2cd1b8b9e286781791a7361e69288f1ac7135ac918646ecb039f5cd86af4302",
    _SMILES: _REGISTRY[_SMILES], _RAW + _CHEBI: _FROZEN[_CHEBI], _R3: _R3_SHA,
    _SEED + "snapshot.json": _SEED_MANIFEST,
    _SEED + _SEED_ALIASES: "3f31bf95930a215113bef08264ab6d3eef8ff743587f055aecaa310b687fa4a1",
    **{k: v for k, v in _REGISTRY.items() if k.endswith(".tsv.gz")},
}


def _sdf(stream, wanted):
    """Check both BioCyc identifiers; preserve record hashes for replay."""
    parts = []
    for line in stream:
        if line.rstrip() != b"$$$$":
            parts.append(line)
            continue
        raw, parts = b"".join(parts), []
        header = raw.partition(b"\n")[0].strip(b'"\r').decode("latin1")
        if header not in wanted:
            continue
        frame = re.findall(rb"^> <FRAME-ID>\r?\n([^\r\n]+)", raw, re.M)
        if frame != [header.encode("latin1")]:
            raise ValueError("Conflicting BioCyc identifiers: " + header)
        yield header, raw.decode("latin1"), sha256(raw + line).hexdigest()
    if b"".join(parts).strip():
        raise ValueError("Incomplete BioCyc record")


def _metacyc(root, wanted):
    blocks, archived = defaultdict(list), defaultdict(list)
    with _check(root / _SDF, PINS[_SDF]).open("rb") as stream:
        for cid, text, digest in _sdf(stream, wanted):
            blocks[cid].append((text, digest))
    for item in _rows(_check(root / _SMILES, PINS[_SMILES]), csv.QUOTE_NONE):
        cid = item["external_id"]
        if cid in wanted:
            archived[cid].append((item["smiles"], item["formula"], item["charge"]))
    return blocks, archived


def _seed_aliases(root, wanted):
    manifest = json.loads(_check(root / _SEED / "snapshot.json", _SEED_MANIFEST).read_bytes())
    ids = _snapshot(root / _SEED, manifest, "compound", ("is_obsolete", "formula", "charge", "smiles"))
    sources = {cid: fields for cid, fields in ids.items() if cid in wanted and fields[0] == "0"}
    edges = defaultdict(set)
    for row in _rows(_check(root / _SEED / _SEED_ALIASES, PINS[_SEED + _SEED_ALIASES]), csv.QUOTE_NONE):
        cid = row["ModelSEED ID"]
        tag, value = row["Source"], row["External ID"]
        if cid not in sources or tag not in {"ChEBI", "KEGG", "MetaCyc"}:
            continue
        if tag == "ChEBI":
            value = "CHEBI:" + value.removeprefix("CHEBI:")
        edges[cid].add((tag, value))
    return sources, edges


def _routes(root, targets):
    seed, edges = _seed_aliases(root, {v for t in targets.values() for ns, v in t[4] if ns == "ModelSEED"})
    paths = defaultdict(lambda: defaultdict(set))
    for m, (f, z, old, _, links, _) in targets.items():
        for tag, value in links:
            if tag in {"ChEBI", "MetaCyc", "KEGG"}:
                paths[m][tag, value].add("")
            elif tag == "ModelSEED" and value in seed:
                _, formula, charge, graph = seed[value]
                if _equal(f, z, formula, charge) and (not graph or _compatible(graph, old)):
                    for token in edges[value]:
                        paths[m][token].add(value)
    tokens = {token for by_token in paths.values() for token in by_token}
    manual = _manual(root, tokens)
    by_chebi = defaultdict(lambda: defaultdict(list))
    by_mc = defaultdict(lambda: defaultdict(list))
    for m, links in paths.items():
        for (ns, code), seeds in sorted(links.items()):
            via = dict(source=ns, accession=code, direct="" in seeds, seed=sorted(seeds - {""}))
            if ns == "MetaCyc":
                by_mc[m][code].append(via)
            if ns == "ChEBI":
                by_chebi[m][code].append(via)
            for cid, link in sorted(manual.get((ns, code), {}).items()):
                by_chebi[m][cid].append(dict(via, manual_xref=link))
    return by_chebi, by_mc


def _explicit_sites(old, mol):
    """Require a wedge at every previously unassigned tetrahedral carbon.

    2D layout alone is not evidence for E/Z. A complete matching SMILES from
    another release can independently establish it, as can a checked registry.
    """
    parent = Chem.MolFromSmiles(old)
    unknown = []
    for site in Chem.FindPotentialStereo(parent):
        if site.specified == Chem.StereoSpecified.Specified:
            continue
        if site.type != Chem.StereoType.Atom_Tetrahedral:
            return []
        atom = parent.GetAtomWithIdx(site.centeredOn)
        if atom.GetAtomicNum() == 6:
            unknown.append(site.centeredOn)
        elif atom.GetAtomicNum() != 15:
            return []
    wedges = {b.GetBeginAtomIdx() for b in mol.GetBonds()
              if b.HasProp("_MolFileBondStereo") and b.GetIntProp("_MolFileBondStereo") in {1, 6}
              and b.GetBondType() == Chem.BondType.SINGLE}
    if not unknown or not wedges:
        return []
    mapping = mol.GetSubstructMatches(parent, useChirality=True, uniquify=False, maxMatches=1025)
    if not mapping or len(mapping) > 1024 or any(p[i] not in wedges for p in mapping for i in unknown):
        return []
    return sorted({p[i] + 1 for p in mapping for i in unknown})


def _from_sdf(old, f, z, text, archived):
    mol = Chem.MolFromMolBlock(text)
    if mol is None:
        return "invalid_mol_block", None
    key = Chem.MolToInchiKey(mol)
    graph = _strict(Chem.MolToSmiles(mol), f, z, key)
    if not key or not graph or not refines(old, graph) or checked(graph, f, z) != graph:
        return "sdf_not_strict_refinement", None
    mapped = _explicit_sites(old, mol)
    if len(archived) != 1:
        return "no_unique_archived_structure", None
    previous, formula, charge = archived[0]
    if (not previous or not _equal(f, z, formula, charge)
            or not _compatible(previous, graph) or not refines(previous, graph)):
        return "archive_identity_conflict", None
    repeated = _strict(previous, formula, charge, key) == graph
    if not (repeated or mapped):
        return "no_explicit_stereo_evidence", None
    acyclic_bond = any(s.type == Chem.StereoType.Bond_Double
                       and s.specified != Chem.StereoSpecified.Specified
                       for s in Chem.FindPotentialStereo(Chem.MolFromSmiles(old)))
    inchi = Chem.MolToInchi(mol)
    return "", dict(graph=graph, source_key=key, archived_smiles=previous,
                    same_graph=repeated, wedge_atoms=mapped, inchi=inchi,
                    geometry_not_in_key=acyclic_bond and "/b" not in inchi)


def _decide(name, old, results, failures):
    """Restrict conflicting/indirect assignments to witnessed columns only."""
    assignments = []
    for graph, witnesses in sorted(results.items()):
        veto = stereo_conflict(name, graph, old)
        if veto and not veto.endswith("_unverified"):
            failures[veto] += 1
            continue
        # Newly inferred graph identity requires two matching releases of
        # the same directly linked publisher, without competing graphs.
        direct = any(w["source"] == "MetaCyc" and w["same_graph"] and not w["geometry_not_in_key"]
                     and any(link["direct"] for link in w["links"]) for w in witnesses)
        member_only = bool(veto or not direct or len(results) != 1)
        preferred = min(witnesses, key=lambda w: (not w.get("same_graph"), w["source"], w["accession"]))
        proof = dict(method="publisher_registry_refinement", member_only=member_only,
                     original_smiles=old, name_check=veto or "compatible", witnesses=witnesses)
        assignments.append(dict(source=preferred["source"], accession=preferred["accession"],
                                smiles=graph, proof=proof))
    return assignments


def _review(target, name, chebi, metacyc, ontology, registry, blocks, archived):
    f, z, old, representative, _, keys = target
    if not old or (keys and set(keys) != {Chem.MolToInchiKey(Chem.MolFromSmiles(old))}):
        return [], {"original_key_or_structure_conflict": 1}
    results, failures = defaultdict(list), Counter()
    for cid, links in sorted(chebi.items()):
        entry = ontology.get(cid)
        if not entry or not registry.get(cid):
            failures["no_live_registry_entry"] += 1
            continue
        for item in registry[cid]:
            graph = _checked_registry(entry, item, f, z)
            if (item[4] != "CHECKED" or not graph or checked(graph, f, z) != graph
                    or not refines(old, graph) or not _compatible(old, graph)):
                failures["not_checked_registry_refinement"] += 1
                continue
            results[graph].append(dict(source="ChEBI", accession=cid, links=links,
                                      structure_id=item[3], status=item[4], source_smiles=item[0],
                                      source_key=entry["inchi_key_string"], inchi=entry["inchi_string"]))
    for cid, links in sorted(metacyc.items()):
        if len(blocks.get(cid, ())) != 1:
            failures["missing_or_repeated_frame"] += 1
            continue
        text, digest = blocks[cid][0]
        # A title is a veto only. (+) and (-) must not collapse to the first
        # structure in an alias list even when their skeletons are identical.
        signed = re.match(r"^\(([+-])\)", name)
        declared = re.search(r"^> <COMMON-NAME>\r?\n\(([+-])\)", text, re.M)
        if signed and declared and signed[1] != declared[1]:
            failures["opposite_optical_rotation"] += 1
            continue
        reason, proof = _from_sdf(old, f, z, text, archived.get(cid, ()))
        if not proof:
            failures[reason] += 1
            continue
        graph = proof.pop("graph")
        results[graph].append(dict(proof, source="MetaCyc", accession=cid, links=links, sdf_sha256=digest))
    assignments = _decide(name, old, results, failures)
    for hit in assignments:
        hit["proof"].update(formula=f, charge=z, representative=representative)
    return assignments, dict(failures)


def audit(root, db):
    """Audit only unresolved original AGD stereo axes, with one decision per ID."""
    existing = {mid for mid, in db.execute("""
        SELECT mid FROM reconcile_stereo WHERE decision IN ('verified','requires_equation')""")}
    axes = {m: name for m, name in db.execute("""
        SELECT mid,name FROM variant_axis JOIN annotation_compound ON id=mid
        WHERE mode IN ('stereo','unsupported_centres') ORDER BY mid""") if m not in existing}
    targets = {m: t for m, t in _targets(root, db) if m in axes}
    if not axes or axes.keys() != targets.keys() or any(not t[2] for t in targets.values()):
        raise ValueError("Incomplete unresolved stereo inventory")
    with rdBase.BlockLogs():
        chebi, mc = _routes(root, targets)
        wanted = {c for entries in chebi.values() for c in entries}
        ontology, _ = _ontology(_check(root / _RAW / _CHEBI, PINS[_RAW + _CHEBI]), wanted)
        registry = _registry(root, wanted)
        blocks, archived = _metacyc(root, {c for entries in mc.values() for c in entries})
        output, hits, counts, methods = [], {}, Counter(), Counter()
        for m, name in axes.items():
            rows, reasons = _review(targets[m], name, chebi[m], mc[m], ontology, registry, blocks, archived)
            decision = "no_verified_refinement"
            if rows:
                hits[m] = rows
                decision = "requires_equation" if all(r["proof"]["member_only"] for r in rows) else "verified"
                for row in rows:
                    methods["+".join(sorted({w["source"] for w in row["proof"]["witnesses"]}))] += 1
            counts[decision] += 1
            detail = dict(chebi=chebi[m], metacyc=mc[m], rejected=reasons, verified=rows)
            output.append((m, decision, dump(detail)))
    db.execute("""CREATE TABLE reconcile_registry(
        mid TEXT PRIMARY KEY REFERENCES annotation_compound(id),decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.executemany("INSERT INTO reconcile_registry VALUES(?,?,?)", output)
    return dict(axes=len(output), verified=len(hits), graphs=sum(map(len, hits.values())),
                decisions=dict(counts), methods=dict(methods), inputs=PINS), hits
