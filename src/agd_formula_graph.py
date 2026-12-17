"""Resolve AGD concrete molecules against the original ModelSEED R graphs.

A hit is a cut-and-rebuild proof, not an enzyme or a chemical-class claim.
The independent reaction join operates on these proofs, not SMARTS hits.
"""

from collections import Counter
import csv
from functools import lru_cache
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem import rdSubstructLibrary as library
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _composition, _compound


def unresolved_stereo(mol):
    """Do not mistake a localized phosphate resonance drawing for chirality.

    Both non-bridging, unlabelled oxygens must be demonstrably interchangeable
    as =O and [O-]. Do not erase real P stereochemistry or sulfonium stereo.
    """
    for stereo in Chem.FindPotentialStereo(mol):
        if stereo.specified == Chem.StereoSpecified.Specified:
            continue
        if stereo.type != Chem.StereoType.Atom_Tetrahedral:
            return True
        center = mol.GetAtomWithIdx(stereo.centeredOn)
        if (center.GetAtomicNum() not in (15, 16) or center.GetFormalCharge()
                or center.GetDegree() != 4 or center.GetTotalValence() !=
                (5 if center.GetAtomicNum() == 15 else 6)):
            return True
        terminals = {(bond.GetBondTypeAsDouble(), oxygen.GetFormalCharge())
                     for bond in center.GetBonds() for oxygen in [bond.GetOtherAtom(center)]
                     if oxygen.GetAtomicNum() == 8 and oxygen.GetDegree() == 1
                     and not (oxygen.GetTotalNumHs() or oxygen.GetIsotope() or oxygen.GetAtomMapNum()
                              or oxygen.GetNumRadicalElectrons())}
        if not {(2.0, 0), (1.0, -1)} <= terminals:
            return True
    return False


def _concrete(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
           for a in mol.GetAtoms()):
        return "isotope_map_or_radical"
    if unresolved_stereo(mol):
        return "unspecified_stereo"
    return "ok"


def inventory(db, path):
    """Inspect all AGD forms, including closed forms absent from the EZS index."""
    counts = Counter()
    with path.open("w", newline="") as stream, rdBase.BlockLogs():
        out = csv.writer(stream, delimiter="\t")
        out.writerow(["metabolite_id", "representative", "status", "smiles"])
        rows = db.execute("SELECT id,formula,charge,annotations FROM metabolite "
                          "WHERE formula IS NOT NULL ORDER BY id")
        for mid, rep, _, graph, status, _, _ in map(lambda r: _compound(*r), rows):
            if graph:
                status = _concrete(graph)
            counts[status] += 1
            out.writerow([mid, rep, status, graph])
    return dict(counts)


@lru_cache(None)
def pattern(smiles, formula, charge):
    if not smiles:
        return "no_graph", ""
    params = Chem.SmilesParserParams()
    params.parseName = params.allowCXSMILES = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles, params)
    if not mol or len(Chem.GetMolFrags(mol)) != 1:
        return "invalid_or_disconnected", ""
    stars = [a for a in mol.GetAtoms() if not a.GetAtomicNum()]
    if not stars or len(stars) == mol.GetNumAtoms():
        return "no_attachment_core", ""
    if any(a.GetDegree() != 1 or a.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE
           or a.GetFormalCharge() for a in stars):
        return "nonterminal_or_nonsingle", ""
    if any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
           for a in mol.GetAtoms()):
        return "isotope_map_or_radical", ""
    actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol)).replace("*", "R")
    if not _composition(formula) or _composition(actual) != _composition(formula):
        return "graph_formula_conflict", ""
    if charge in ("", None) or Chem.GetFormalCharge(mol) != float(charge):
        return "graph_charge_conflict", ""
    return "ok", Chem.MolToSmiles(mol, isomericSmiles=True)


def _query(graph):
    """Preserve valence at every fixed atom. Only the R endpoints may extend."""
    options = Chem.AdjustQueryParameters.NoAdjustments()
    options.makeDummiesQueries = options.adjustDegree = True
    options.adjustDegreeFlags = Chem.AdjustQueryWhichFlags.ADJUST_IGNOREDUMMIES
    mol = Chem.MolFromSmiles(graph)
    anchors = [(a.GetIdx(), a.GetNeighbors()[0].GetIdx())
               for a in mol.GetAtoms() if not a.GetAtomicNum()]
    return Chem.AdjustQueryProperties(mol, options), anchors


@lru_cache(None)
def _site_keys(graph):
    """Shortest rooted environments that distinguish inequivalent R sites."""
    mol = Chem.MolFromSmiles(graph)
    ids = [a.GetIdx() for a in mol.GetAtoms() if not a.GetAtomicNum()]
    rank = Chem.CanonicalRankAtoms(mol, breakTies=False)
    distance = Chem.GetDistanceMatrix(mol)
    for radius in range(1, mol.GetNumAtoms() + 1):
        keys = {}
        for i in ids:
            region = [j for j in range(mol.GetNumAtoms()) if distance[i, j] <= radius]
            keys[i] = Chem.MolFragmentToSmiles(mol, region, rootedAtAtom=i, isomericSmiles=True)
        if len({(keys[i], rank[i]) for i in ids}) == len(set(keys.values())):
            return keys
    raise ValueError("Indistinguishable attachment environments: " + graph)


def _cuts(mol, graph, query, anchors):
    """Return typed, position-aware fragments, never an unordered bag of R's."""
    seen = set()
    for mapping in mol.GetSubstructMatches(query, useChirality=True, maxMatches=0):
        bonds = [mol.GetBondBetweenAtoms(mapping[i], mapping[j]) for i, j in anchors]
        key = tuple(sorted(b.GetIdx() for b in bonds))
        if key in seen or any(b.IsInRing() for b in bonds):
            continue
        seen.add(key)
        split = Chem.FragmentOnBonds(mol, key, dummyLabels=[(0, 0)] * len(key))
        pieces = Chem.MolToSmiles(split, isomericSmiles=True).split(".")
        if len(pieces) != len(key) + 1 or graph not in pieces:
            continue
        pieces.remove(graph)
        if not all(piece.count("*") == 1 for piece in pieces):
            continue
        if len(anchors) == 1:
            yield ((pieces[0], query.GetAtomWithIdx(anchors[0][1]).GetAtomicNum(), "", ()),)
            continue
        # Fragment order in canonical SMILES need not equal attachment order.
        parts = Chem.GetMolFrags(split)
        by_atom = {idx: part for part in parts for idx in part}
        core = by_atom[mapping[anchors[0][1]]]
        if Chem.MolFragmentToSmiles(split, core) != graph:
            continue
        sites = {}
        for i, j in anchors:
            part = by_atom[mapping[i]]
            sites[i] = (Chem.MolFragmentToSmiles(split, part), query.GetAtomWithIdx(j).GetAtomicNum())
        if sorted(s[0] for s in sites.values()) != sorted(pieces):
            continue
        context = _site_keys(graph)
        yield tuple(sorted((*sites[i], context[i], tuple(sorted(
            (len(Chem.GetShortestPath(query, i, k)) - 1, *sites[k]) for k in sites if i != k
        ))) for i in sites))


def search(graphs, targets, threads):
    """No top-k, similarity cutoff or silent RDKit default truncation."""
    index = library.SubstructLibrary(library.MolHolder(), library.PatternHolder())
    with rdBase.BlockLogs():
        for graph in targets:
            index.AddMol(Chem.MolFromSmiles(graph))
    for pattern_graph in sorted(graphs):
        query, anchors = _query(pattern_graph)
        for n in sorted(index.GetMatches(query, useChirality=True, numThreads=threads, maxResults=-1)):
            for fragments in sorted(set(_cuts(index.GetMol(n), pattern_graph, query, anchors))):
                yield pattern_graph, targets[n], fragments


def match_files(terms, molecules, hits, threads):
    with molecules.open() as stream:
        targets = sorted({r["smiles"] for r in csv.DictReader(stream, delimiter="\t")
                          if r["status"] == "ok"})
    with terms.open() as stream:
        graphs = {pattern(r["smiles"], r["formula"], r["charge"])[1]
                  for r in csv.DictReader(stream, delimiter="\t") if r["kind"] == "R"}
    graphs.discard("")
    with hits.open("w", newline="") as stream:
        out = csv.writer(stream, delimiter="\t")
        out.writerow(["pattern", "smiles", "fragments"])
        for graph, target, pieces in search(graphs, targets, threads):
            out.writerow([graph, target, json.dumps(pieces)])
    return {"patterns": len(graphs), "concrete_graphs": len(targets)}
