"""R15: verify ambiguous display labels against the original molecular graph.

This module does not alter molecular identities, choose an anomer or assign
function. The screening alias only disambiguates D tokens for the inherited
isotope guard. All other checks are still required for every proposed graph.
"""

from collections import Counter, defaultdict
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_stereo import refines
from .agd_expand_witness import _FROZEN, _MNX, _seed
from .agd_ez_index import _compound, _composition, _molecule
from .agd_formula_trace import _check
from .agd_replay_descriptors import _ALDEHYDE, _HEMIACETAL
from .agd_union_prepare import dump
from .agd_variant_sources import _checked_registry, _equal, _ontology, _registry

_ALD = "cyclic_instead_of_named_aldehyde"
_ISO = "labelled_isotope"
_MIX = "mixed_or_relative_stereochemistry"
_D = re.compile(r"\bd(\d+)\b", re.I)
_LABEL = re.compile(r"\b(?:13C|14C|15N|18O)\b|deuterat|tritiat|\[[23]H\]|²H|³H", re.I)
_LIPID = re.compile(r"\(d(\d+):(\d+)/(?:\d+[EZ]-)?(\d+):(\d+)\)", re.I)
_AMIDE = Chem.MolFromSmarts("[C;!R](~[O])~[N]-[CH;!R](-[CH2;!R]-[O])-[CH;!R](-[OH])")
_RING = Chem.MolFromSmarts("[C;r5](=O)[C;r5][C;r5]([OH])")
_TRIENE = Chem.MolFromSmarts("[CH2]=[C;r6]-[C;r6]=[CH]-[CH]=[C;r6]")


def _chain(mol, first):
    """Size and C=C count for an unbranched carbon component, ignoring the head group."""
    seen, todo, unsaturated = set(), [first], 0
    while todo:
        idx = todo.pop()
        atom = mol.GetAtomWithIdx(idx)
        neighbors = [n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 6]
        if atom.IsInRing() or len(neighbors) > 2:
            return None
        seen.add(idx)
        for nxt in neighbors:
            if nxt in seen:
                continue
            order = mol.GetBondBetweenAtoms(idx, nxt).GetBondTypeAsDouble()
            if order not in {1, 2}:
                return None
            unsaturated += order == 2
            todo.append(nxt)
    return len(seen), unsaturated


def _context(name, mol):
    """A structural class and an unambiguous token are both necessary."""
    hits = list(_D.finditer(name))
    if len(hits) != 1 or _LABEL.search(name) or any(a.GetIsotope() for a in mol.GetAtoms()):
        return None
    if lipid := _LIPID.search(name):
        if not re.search(r"ganglioside|sphingomyelin|ceramide", name, re.I):
            return None
        base, double, acyl, unsaturation = map(int, lipid.groups())
        matches = [a for a in mol.GetSubstructMatches(_AMIDE)
                   if _chain(mol, a[3]) == (base, double)
                   and _chain(mol, a[0]) == (acyl, unsaturation)]
        return "sphingoid_chain" if len(matches) == 1 else None
    if re.search(r"vitamin\s+D3\b", name, re.I) and mol.HasSubstructMatch(_TRIENE):
        return "vitamin_series"
    if mol.HasSubstructMatch(_RING):
        bonds = sum(b.GetBondType() == Chem.BondType.DOUBLE and
                    b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum() == 6
                    for b in mol.GetBonds())
        if bonds == 4 and re.search(r"\bD4-neuroprostane\b", name, re.I):
            return "neuroprostane_series"
        if bonds == 2 and re.search(r"prostaglandin\s+D2\b", name, re.I):
            return "prostaglandin_series"
    return None


def _source_molecule(smiles, formula, charge, graph, key):
    mol, _ = _molecule(smiles)
    if (not key or not mol or Chem.MolToSmiles(mol) != graph
            or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())
            or Chem.GetFormalCharge(mol) != charge
            or _composition(re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))) != _composition(formula)
            or Chem.MolToInchiKey(mol) != key):
        return None
    return mol


def _mnx(raw, codes):
    result = {}
    with _check(raw / _MNX, _FROZEN[_MNX]).open() as stream:
        for line in stream:
            code, _, rest = line.partition("\t")
            if code not in codes:
                continue
            name, link, f, z, _, inchi, key, g = rest.rstrip("\n").split("\t")
            if code in result:
                raise ValueError("Duplicate MNX identifier: " + code)
            result[code] = dict(name=name, preferred=link, formula=f, charge=int(z),
                                inchi=inchi, inchikey=key, smiles=g)
    return result


def _same_owl(entry, graph, f, z, key):
    if not _equal(f, z, entry.get("generalized_empirical_formula"), entry.get("charge")):
        return False
    mol = _source_molecule(entry.get("smiles_string"), f, z, graph, key)
    return bool(mol and entry.get("inchi_key_string") == key
                and entry.get("inchi_string") == Chem.MolToInchi(mol))


def _isotope(name, record, mol, chebi, detail):
    if not (context := _context(name, mol)):
        return "isotope_or_unresolved_token", name
    # A different spelling is allowed only when recorded for the same verified ChEBI graph.
    aliases = {record["name"], *chebi.get("names", ())}
    if not any(v.casefold().replace("-", "") == name.casefold().replace("-", "") for v in aliases):
        return "unconfirmed_class_name", name
    detail.update(context=context, screen_name=_D.sub(lambda m: m[0][0] + "-" + m[1], name))
    return "not_isotope", name


def _anomer_sites(mol):
    pending = [s for s in Chem.FindPotentialStereo(mol) if s.specified != Chem.StereoSpecified.Specified]
    return (len(pending) == 1 and pending[0].type == Chem.StereoType.Atom_Tetrahedral
            and not mol.HasSubstructMatch(_ALDEHYDE)
            and {pending[0].centeredOn} == {atoms[1] for atoms in mol.GetSubstructMatches(_HEMIACETAL)})


def _anomers(name, record, mol, refs, detail, seeds, owl, children, registry, witnessed):
    """Verify a display-name conflict, leaving the anomeric site explicitly open."""
    cid = detail.get("chebi")
    if (not cid or record["name"] not in owl[cid]["names"] or not name.casefold().startswith("aldehydo-")
            or record["name"].casefold().startswith("aldehydo-") or not _anomer_sites(mol)):
        return "unsupported_ring_identity", name
    g, f, z, key = detail["graph"], record["formula"], record["charge"], record["inchikey"]
    parent = registry.get(cid, [])
    if (len(parent) != 1 or parent[0][4] != "CHECKED" or not _equal(f, z, *parent[0][1:3])
            or not _source_molecule(parent[0][0], f, z, g, key)):
        return "unchecked_ring_registry", name
    seed = refs.get("seed.compound", ())
    if len(seed) != 1 or seed[0] not in seeds:
        return "missing_independent_ring_structure", name
    raw, sf, sz, skey = seeds[seed[0]]
    if skey != key or not _equal(f, z, sf, sz) or not _source_molecule(raw, f, z, g, key):
        return "conflicting_ring_structure", name
    detail.update(modelseed=seed[0], parent_registry=parent[0][3], members={}, allowed_graphs=[])
    for child in sorted(children.get(cid, ())):
        records = registry.get(child, [])
        if len(records) != 1 or records[0][4] != "CHECKED":
            detail["members"][child] = dict(decision="not_checked", status=[r[4] for r in records])
            continue
        graph = _checked_registry(owl[child], records[0], f, z)
        if not graph or not refines(g, graph) or graph not in witnessed:
            detail["members"][child] = dict(decision="not_verified_refinement")
            continue
        detail["members"][child] = dict(decision="verified_member", graph=graph,
                                        registry=records[0][3], key=owl[child]["inchi_key_string"])
        detail["allowed_graphs"].append(graph)
    if not detail["allowed_graphs"]:
        return "no_checked_anomer_graph", name
    return "corrected", record["name"]


def _subjects(db):
    reasons = defaultdict(set)
    for raw, in db.execute("""SELECT t.issues FROM replay_trial t JOIN boundary_outcome b ON t.parent=b.id
            WHERE b.structure='all_explicit_rejected' AND t.decision='rejected'"""):
        for mid, reason in json.loads(raw).items():
            if reason in {_ALD, _ISO, _MIX}:
                reasons[mid].add(reason)
    for m, history in sorted(reasons.items()):
        n, f, z, g, raw = db.execute("""SELECT a.name,a.formula,a.charge,a.smiles,m.annotations
            FROM annotation_compound a JOIN metabolite m USING(id) WHERE a.id=?""", (m,)).fetchone()
        if history == {_MIX} and not re.search(r"\bmeso\b", n, re.I):
            continue
        _, rep, _, source_graph, status, _, _ = _compound(m, f, z, raw)
        rec = json.loads(raw)["source_members"][rep]
        if source_graph != g or status != "ok" or rec["original_name"] != n:
            raise ValueError("Inconsistent source identity: " + m)
        yield m, (n, f, z, g, rep, rec["cross_references"], history)


def _review(db, m, item, mnx, seeds, owl, children, registry):
    name, f, z, g, rep, refs, history = item
    detail = dict(history=sorted(history), graph=g, original_name=name, representative=rep)
    if history != {_ISO} and history != {_ALD}:
        # A meso residue does not certify the rest of a partially specified polymer.
        detail["allowed_graphs"] = []
        return "unresolved_residue_stereochemistry", name, detail
    ids = refs.get("metanetx.chemical", [])
    if len(ids) != 1 or ids[0] not in mnx:
        return "missing_unique_original", name, detail
    record = mnx[ids[0]]
    key = record["inchikey"]
    detail.update(mnx=ids[0], source_name=record["name"], key=key, formula=f, charge=z)
    mol = _source_molecule(record["smiles"], f, z, g, key)
    if (not mol or not _equal(f, z, record["formula"], record["charge"])
            or Chem.MolToInchi(mol) != record["inchi"]):
        return "original_molecule_conflict", name, detail
    cid = record["preferred"].upper()
    if cid in refs.get("chebi", ()) and _same_owl(owl.get(cid, {}), g, f, z, key):
        detail["chebi"] = cid
    if history == {_ISO}:
        result = _isotope(name, record, mol, owl.get(detail.get("chebi"), {}), detail)
    else:
        witnessed = {row[0] for row in db.execute("""SELECT smiles FROM expansion_molecule
            WHERE mid=? AND status='verified_member'""", (m,))}
        result = _anomers(name, record, mol, refs, detail, seeds, owl, children, registry, witnessed)
    return result[0], result[1], detail


def audit(root, db):
    """Record screening evidence only. No structure, confidence, EC or flux is inherited."""
    raw = Path(root) / "var/reaction-integration"
    items = dict(_subjects(db))
    codes = {code for *_, refs, history in items.values() for code in refs.get("metanetx.chemical", ())}
    rings = [refs for *_, refs, history in items.values() if history == {_ALD}]
    seed_ids = {code for refs in rings for code in refs.get("seed.compound", ())}
    seeds = {c: (g, f, z, key) for (_, c), g, f, z, key, _ in _seed(raw, seed_ids) if g}
    mnx = _mnx(raw, codes)
    ids = {code for *_, refs, history in items.values() for code in refs.get("chebi", ())}
    owl, children = _ontology(_check(Path(root) / _CHEBI, _CHEBI_SHA), ids)
    ring_ids = {code for refs in rings for code in refs.get("chebi", ())}
    registry = _registry(root, ring_ids | {c for code in ring_ids for c in children.get(code, ())})
    rows = []
    with rdBase.BlockLogs():
        for m, item in items.items():
            decision, name, evidence = _review(db, m, item, mnx, seeds, owl, children, registry)
            rows.append((m, decision, name, dump(evidence)))
    db.execute("""CREATE TABLE witness_label(mid TEXT PRIMARY KEY REFERENCES annotation_compound,
        decision TEXT NOT NULL,name TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.executemany("INSERT INTO witness_label VALUES(?,?,?,?)", rows)
    return dict(reviewed=len(rows), decisions=dict(Counter(r[1] for r in rows)),
                mnx_sha256=_FROZEN[_MNX], chebi_sha256=_CHEBI_SHA)
