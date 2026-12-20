"""R9: reconcile underspecified AGD stereochemistry with published class members.

Membership is witnessed, not enumerated. A protonation bridge can identify a
class but must end at the original formula, charge and stereo constraints.
An ambiguous alias alone never licenses a newly constructed equation.
"""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
from hashlib import sha256
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_expand_stereo import checked, refines
from .agd_expand_witness import _CHEBI, _FROZEN, _check, _composition, _targets, stereo_conflict
from .agd_formula_residual import _edit
from .agd_union_prepare import digest, dump
from .agd_variant_sources import _PATH, _checked_registry, _equal, _links, _ontology, _registry
from .agd_variant_wildcards import _paths
from .plmsearch_pipeline import file_sha256


_REL = "6f43210724affdf7dad3bfcabdcd8764c65c29fa4a74c8c9e954148250ae4475"
_KEGG = "f1d125d1ce54073ad01f368b0a4d6c95622d07053e8b7c4c115b6bf6b6decaf5"
_FOLDERS = (
    "curation-verified-originals-v30-v31/alphagem-v30-named-kegg-originals",
    "modelseed-v35-review/rxn00537-kegg-originals", "modelseed-v36-fad-review/originals",
    "v51-missing-structure-followup/current_originals", "v54-unique-no-original/kegg/compounds",
    "v55-identity-or-site-conflict/kegg/compounds", "v57-kegg-single-slots/originals",
    "v57-ribulose-independent/current", "v58-carbon-author/raw", "v59-typed-metabolic/raw",
)


def _kegg(raw):
    files = sorted(p for folder in _FOLDERS for p in (raw / "full" / folder).glob("C*.entry")
                   if re.fullmatch(r"C\d{5}", p.stem))
    if digest([[str(p.relative_to(raw)), file_sha256(p)] for p in files]) != _KEGG:
        raise ValueError("Changed KEGG compound archive")
    links = defaultdict(lambda: defaultdict(list))
    for path in files:
        text = path.read_text()
        if text.startswith("{"):
            obj = json.loads(text)
            text = obj["body"]
            if obj.get("status") != 200 or obj.get("body_sha256") != sha256(text.encode()).hexdigest():
                continue
        if not text.startswith("ENTRY       " + path.stem + " ") or text.count("ENTRY       ") != 1:
            continue
        block = re.search(r"^DBLINKS +(.+(?:\n {12}.*)*)", text, re.M)
        if block:
            for line in re.findall(r"^\s*ChEBI: +([0-9 ]+)$", block[1], re.M):
                for code in line.split():
                    links[path.stem]["CHEBI:" + code].append(str(path.relative_to(raw)))
    return links


def _relations(root, children):
    """Require the named edge in both OWL and the December release (258)."""
    parents, acid, base = defaultdict(set), set(), set()
    path = _check(root / _PATH / "relation.tsv.gz", _REL)
    with gzip.open(path, "rt", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["status_id"] not in {"1", "3"}:  # CHECKED or OK; not submitted/deprecated
                continue
            a, b = "CHEBI:" + row["init_id"], "CHEBI:" + row["final_id"]
            kind = row["relation_type_id"]
            if kind == "5" and a in children.get(b, ()):
                parents[b].add(a)
            elif kind == "6":
                acid.add((a, b))
            elif kind == "7":
                base.add((b, a))
    conjugates = defaultdict(set)
    for a, b in acid & base:
        conjugates[a].add(b)
        conjugates[b].add(a)
    return parents, conjugates


@lru_cache(25000)
def _graph(smiles, f, z):
    """Check even partial class drawings, including their own protonation state."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if (not mol or len(Chem.GetMolFrags(mol)) != 1 or not _composition(f)
            or not re.fullmatch(r"[+-]?\d+", str(z)) or Chem.GetFormalCharge(mol) != int(z)
            or _composition(re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))) != _composition(f)
            or any(not a.GetAtomicNum() or a.GetIsotope() or a.GetAtomMapNum()
                   or a.GetNumRadicalElectrons() for a in mol.GetAtoms())):
        return None
    return Chem.MolToSmiles(mol)


def _original(entry):
    return _graph(entry.get("smiles_string"), entry.get("generalized_empirical_formula"), entry.get("charge"))


@lru_cache(4096)
def _protons(g, h):
    """A reversible H/Q-only edit; an unresolved carbon remains unresolved."""
    if not g or not h:
        return None
    a, b = Chem.MolFromSmiles(g), Chem.MolFromSmiles(h)
    delta = Chem.GetFormalCharge(b) - Chem.GetFormalCharge(a)
    if (not delta or a.GetNumAtoms() != b.GetNumAtoms() or a.GetNumBonds() != b.GetNumBonds()
            or Chem.MolToInchiKey(a)[:-1] != Chem.MolToInchiKey(b)[:-1]):
        return None
    query = Chem.RWMol(a)
    for atom in a.GetAtoms():
        query.ReplaceAtom(atom.GetIdx(), Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]"))
    for mapping in b.GetSubstructMatches(query, uniquify=False, maxMatches=0):
        edits = _edit(a, b, mapping)
        if not edits or any(delta * v[-1] <= 0 for v in edits):
            continue
        undo = _edit(b, a, sorted(range(len(mapping)), key=mapping.__getitem__))
        if undo and sum(v[-1] for v in edits) == delta and sum(v[-1] for v in undo) == -delta:
            return dict(forward=edits, reverse=undo, original=g, conjugate=h)
    return None


def _routes(cid, records, children, conjugates):
    """Either a direct class path or a closed square of conjugate forms."""
    yield cid, [cid], {}
    for child, path in _paths(cid, children):
        yield child, path, {}
    parent = _original(records[cid])
    for acid in sorted(conjugates.get(cid, ())):
        g = _original(records.get(acid, {}))
        first = _protons(parent, g)
        if not first:
            continue
        for sub, path in _paths(acid, children):
            h = _original(records[sub])
            if not h or not refines(g, h):
                continue
            for child in sorted(conjugates.get(sub, ())):
                second = _protons(_original(records.get(child, {})), h)
                if second:
                    yield child, path, dict(parent=first, child=second)


def _title(name):
    # Keep +/- and locants; change only hyphen/space and Greek spellings.
    return re.sub(r"[-\s]+", "-", name.strip().replace("α", "alpha").replace("β", "beta")).casefold()


def _label(name, old, graph, parent, member):
    """Never clear contradictory stereochemistry using an alias or a class."""
    if re.search(r"[(,]\s*\d*[ez](?=[,)])", name):
        # Ambiguous historical lower-case geometric descriptors are not
        # affirmative evidence, especially where the stored graph disagrees.
        return None
    reason = stereo_conflict(name, graph, old)
    if not reason:
        return "compatible"
    if reason not in {"anomeric_configuration_unverified", "relative_stereochemistry_unverified",
                      "double_bond_positions_unverified", "stereocenter_positions_unverified",
                      "optical_rotation_unverified"}:
        return None
    label = _title(name)
    if label in {_title(n) for n in member}:
        return "specific_synonym"
    if reason == "stereocenter_positions_unverified" and _single_center(name, old, graph, member):
        return "single_center_and_synonym"
    # An explicitly named family can leave an anomeric position open. The
    # complete recorded class graph must also equal the original AGD graph.
    labels = {_title(n) for n in parent}
    if reason == "relative_stereochemistry_unverified" and label in labels:
        return "same_named_class"
    if (reason == "optical_rotation_unverified" and re.match(r"^[dl]-\([+-]\)-", label)
            and re.sub(r"\([+-]\)-", "", label) in labels
            and not stereo_conflict(re.sub(r"\([+-]\)-", "", name), graph, old)):
        return "optical_requires_equation"
    return None


def _single_center(name, old, graph, member):
    """Check a leading (R)/(S) against the sole newly specified carbon."""
    def compact(label):
        return _title(label).replace("-", "").replace("coenzymea", "coa")

    match = re.match(r"^\(([RS])\)-", name)
    if not match or compact(name) not in {compact(n) for n in member}:
        return False
    a, b = Chem.MolFromSmiles(old), Chem.MolFromSmiles(graph)
    missing = [c.centeredOn for c in Chem.FindPotentialStereo(a)
               if c.specified != Chem.StereoSpecified.Specified
               and c.type == Chem.StereoType.Atom_Tetrahedral
               and a.GetAtomWithIdx(c.centeredOn).GetAtomicNum() == 6]
    if len(missing) != 1:
        return False
    names = dict(Chem.FindMolChiralCenters(b, includeUnassigned=True, useLegacyImplementation=False))
    return {names.get(mapping[missing[0]]) for mapping in b.GetSubstructMatches(
        a, useChirality=True, uniquify=False, maxMatches=0)} == {match[1]}


def _anchors(target, links, official, records, mnx):
    f, z, old, _, refs, keys = target
    if keys and set(keys) != {Chem.MolToInchiKey(Chem.MolFromSmiles(old))}:
        return {}
    paths = defaultdict(list)
    for token in sorted(refs):
        ns, acc = token
        for code, basis in sorted(links.get(token, {}).items()):
            parent = records.get(code, {})
            if _original(parent) != old or not parent.get("names"):
                continue
            receipt = dict(original=list(token), link=basis)
            if ns == "MNX" and _graph(*mnx[acc][:3]) != old:
                continue
            if ns == "KEGG" and code in official.get(acc, {}):
                receipt["kegg_dblinks"] = official[acc][code]
            paths[code].append(receipt)
    return paths


def _evaluate(target, name, anchors, records, registry, routes):
    f, z, old, representative, _, _ = target
    accepted, failures = defaultdict(list), Counter()
    for parent, via in sorted(anchors.items()):
        direct = any(r["link"] in ("original", "mnx_preferred") or r.get("kegg_dblinks")
                     for r in via)
        for child, path, bridge in routes[parent]:
            entry = records[child]
            if not _equal(f, z, entry.get("generalized_empirical_formula"), entry.get("charge")):
                failures["different_formula_or_charge"] += 1
                continue
            if not registry.get(child):
                failures["no_registered_structure"] += 1
            for record in registry.get(child, ()):
                graph = _checked_registry(entry, record, f, z)
                if not graph or checked(graph, f, z) != graph or not refines(old, graph):
                    failures["not_strict_refinement"] += 1
                    continue
                if bridge and bridge["child"]["original"] != graph:
                    failures["inconsistent_conjugate"] += 1
                    continue
                label = _label(name, old, graph, records[parent]["names"], entry["names"])
                if not label:
                    failures[stereo_conflict(name, graph, old) or "descriptor_unverified"] += 1
                    continue
                proof = dict(representative=representative, original_smiles=old,
                             method="chebi_stereo_reconciliation", formula=f, charge=z,
                             parent=parent, child=child, links=via, path=path, conjugates=bridge,
                             label=label, source_smiles=record[0], source_key=entry["inchi_key_string"],
                             source_inchi=entry["inchi_string"], structure_id=record[3], status=record[4],
                             relation="publisher" if child == parent else "chebi_subclass",
                             member_only=not direct or label == "optical_requires_equation")
                accepted[graph].append(dict(smiles=graph, source="ChEBI", accession=child, proof=proof))
    rows = []
    for graph, alternatives in sorted(accepted.items()):
        alternatives.sort(key=lambda r: (r["proof"]["member_only"], bool(r["proof"]["conjugates"]),
                                         len(r["proof"]["path"]), r["accession"]))
        best, *others = alternatives
        best["proof"]["also"] = [row["proof"] for row in others]
        rows.append(best)
    return rows, dict(failures)


def audit(root, db):
    """Audit the unresolved R8 axes only; no molecule or equation is edited."""
    raw = root / "var/reaction-integration"
    db.execute("""CREATE TABLE reconcile_stereo(
        mid TEXT PRIMARY KEY REFERENCES annotation_compound,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    axes = {m: (name, mode, json.loads(detail).get("blockers", []))
            for m, name, mode, detail in db.execute("""SELECT mid,name,mode,detail
                FROM variant_axis JOIN annotation_compound ON mid=id
                WHERE mode IN ('stereo','unsupported_centres') ORDER BY mid""")}
    targets = {m: t for m, t in _targets(root, db) if m in axes}
    witnessed = {m for m, in db.execute("""SELECT mid FROM expansion_molecule
        WHERE status='verified_member' UNION SELECT mid FROM variant_witness""")}
    if axes.keys() != targets.keys() or witnessed & axes.keys():
        raise ValueError("Incomplete or already witnessed R8 stereo axes")
    tokens = {token for target in targets.values() for token in target[4]}
    links, _, mnx = _links(root, raw, tokens)
    official = _kegg(raw)
    wanted = {code for paths in links.values() for code in paths}
    records, children = _ontology(_check(raw / _CHEBI, _FROZEN[_CHEBI]), wanted, full=True)
    children, conjugates = _relations(root, children)
    with rdBase.BlockLogs():
        anchors = {m: _anchors(t, links, official, records, mnx) for m, t in targets.items()}
        routes = {cid: list(_routes(cid, records, children, conjugates))
                  for cid in sorted({cid for paths in anchors.values() for cid in paths})}
        selected = {cid for paths in routes.values() for cid, _, _ in paths}
        registry = _registry(root, selected)
        hits, decisions, methods = {}, Counter(), Counter()
        for m, (name, mode, blockers) in axes.items():
            rows, reasons = _evaluate(targets[m], name, anchors[m], records, registry, routes)
            if rows:
                hits[m] = rows
                decision = "requires_equation" if all(r["proof"]["member_only"] for r in rows) else "verified"
                for r in rows:
                    p = r["proof"]
                    methods["conjugate" if p["conjugates"] else "named_depth_" + str(len(p["path"])-1)] += 1
            elif blockers:
                decision = "requires_ionic_replay" if blockers == ["requires_ionic_replay"] else "unsupported_centres"
            elif not anchors[m]:
                decision = "no_confirmed_class"
            elif any(k.endswith(("_unverified", "_conflict")) for k in reasons):
                decision = "unconfirmed_descriptor"
            else:
                decision = "no_registered_refinement"
            decisions[decision] += 1
            detail = dict(mode=mode, blockers=blockers, classes=anchors[m], rejected=reasons, verified=rows)
            db.execute("INSERT INTO reconcile_stereo VALUES(?,?,?)", (m, decision, dump(detail)))
    return dict(axes=len(axes), decisions=dict(decisions), methods=dict(methods),
                graphs=sum(map(len, hits.values())), multiple=sum(len(v)>1 for v in hits.values()),
                kegg_originals=len(official), kegg_manifest=_KEGG, relation_sha256=_REL), hits
