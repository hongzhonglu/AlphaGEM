"""Restrict chemical subclass indexing by explicit substrate clauses."""
from collections import Counter
import re

from rdkit import Chem

from . import agd_class_lipids, agd_class_paths


_CHAIN = re.compile(r"chain length from C(\d+) to C(\d+)\b", re.I)


def _chain_length(smiles):
    """Count a single unbranched fatty acyl group, including its carbonyl only once."""
    mol = Chem.MolFromSmiles(smiles)
    if not mol:
        return
    hits = mol.GetSubstructMatches(Chem.MolFromSmarts("[#6][CX3](=[O;X1])[S;D2]C"))
    if len(hits) != 1:
        return
    current = hits[0][1]
    path = []
    while True:
        atom = mol.GetAtomWithIdx(current)
        if atom.GetIsAromatic() or atom.IsInRing():
            return
        path.append(current)
        beyond = [t.GetIdx() for t in atom.GetNeighbors() if t.GetAtomicNum() == 6 and t.GetIdx() not in path]
        if not beyond:
            return len(path)
        if len(beyond) != 1:
            return
        current, = beyond


def _amino_acid(graphs):
    amino = Chem.MolFromSmarts("[NH3+]-[C;X4]-C(=O)[O-]")
    hits = [mol for g in graphs if (mol := Chem.MolFromSmiles(g)) and mol.HasSubstructMatch(amino)]
    if len(hits) != 1:
        return
    mol, = hits
    return dict(graph=Chem.MolToSmiles(mol), charge=Chem.GetFormalCharge(mol),
                aromatic=any(t.GetIsAromatic() for t in mol.GetAtoms()),
                rings=mol.GetRingInfo().NumRings(), nitrogens=sum(t.GetAtomicNum() == 7 for t in mol.GetAtoms()))


def _limit(info):
    notes = info["parent_notes"]
    intervals = _CHAIN.findall(notes)
    if intervals:
        pair = info["proof"].get("pair", [])
        sizes = [_chain_length(t["graph"]) for t in pair]
        evidence = dict(intervals=intervals, carbon_counts=sizes)
        if len(intervals) != 1 or len(sizes) != 2 or None in sizes or len(set(sizes)) != 1:
            return "unresolved_chain_length", evidence
        lower, upper = map(int, intervals[0])
        if not lower <= sizes[0] <= upper:
            return "outside_published_chain_range", evidence
        return "verified", evidence
    if "neutral aliphatic N-acyl-alpha-amino acids" in notes:
        aa = _amino_acid([t["graph"] for t in info["identity"] if "graph" in t])
        if not aa or aa["charge"] or aa["aromatic"] or aa["rings"] or aa["nitrogens"] != 1:
            return "amino_acid_subtype_not_supported", dict(product=aa)
        return "verified", dict(product=aa)
    if "but not phenylacetyl-CoA or (indol-3-yl)acetyl-CoA" in notes:
        donors = [r["graph"] for r in info["proof"].get("pair", []) if r["signed_q"] == "-1"]
        length = _chain_length(donors[0]) if len(donors) == 1 else None
        if length is None:
            return "aromatic_donor_unresolved", dict(donor=donors)
        return "verified", dict(unbranched_aliphatic_carbons=length)
    return "verified", {}


def refine(rows, stats, originals):
    initial = stats.pop("decisions")
    for key, (state, info) in rows.items():
        info["path_decision"] = state
        if state == "unresolved_negative_clause":
            review = agd_class_lipids.verify(originals[key[1]], info)
            if review:
                info.update(note_review=review["note_review"], lipid_evidence=review)
                state = agd_class_paths._verdict(info["paths"], info)
                rows[key] = state, info
        if state == "verified":
            verdict, evidence = _limit(info)
            info["scope_evidence"] = evidence
            info["chemical_check"] = verdict
            rows[key] = verdict, info
    return rows, dict(stats, initial=initial, decisions=dict(Counter(s for s, _ in rows.values())))


def collect(root, db):
    rows, stats = agd_class_paths.collect(root, db)
    missing = {k[1] for k, (state, _) in rows.items() if state == "unresolved_negative_clause"}
    originals = {row["master_id"]: row for _, row, _ in agd_class_paths.primary.parent._edges(root)
                 if row["master_id"] in missing}
    return refine(rows, stats, originals)
