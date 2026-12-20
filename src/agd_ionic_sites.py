"""Verify a witnessed molecular refinement, without enumerating or choosing isomers.

All indices refer to RDKit's parsed input SMILES, not to a canonical reordering.
The projected graph is a replay intermediate at the original protonation state;
it is never a new compound or evidence of enzyme specificity.
"""
from functools import lru_cache
from collections import Counter
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_expand_stereo import checked
from .agd_ez_index import _composition, _molecule
from .agd_formula_residual import _edit
from .agd_reconcile_stereo import _label


@lru_cache(maxsize=16384)
def name_graph_conflict(name, graph):
    """Negative control only; matching counts do not assign double-bond positions."""
    text = re.sub(r"<[^>]+>", "", name or "").casefold().replace("−", "-")
    if re.search(r"pyrophosph|diphospho[- ]?inositol|triphospho[- ]?inositol", text):
        mol = Chem.MolFromSmiles(graph)
        if not mol or not mol.HasSubstructMatch(Chem.MolFromSmarts("[#15]-[#8]-[#15]")):
            return "missing_named_phosphoanhydride"
    expected = Counter(re.findall(r"(?:^|[(,\s-])(?:\d+['′]?)?([ez])(?=[,)-])", text))
    # Cis/trans counts have a direct E/Z reading on the repeated, acyclic
    # prenyl units, not in a ring or on an arbitrary substituted double bond.
    series = re.findall(r"\b(mono|di|tri|tetra|penta|hexa|hepta|octa|nona|deca)-(trans|cis)\b",
                        text) if "prenyl" in text else []
    if expected or series:
        mol = Chem.MolFromSmiles(graph)
        if not mol:
            return "unsupported_drawing"
        # Read a fresh molecule: finding tetrahedral centres can convert
        # RDKit's E/Z flags to relative cis/trans flags in place.
        actual = Counter(b.GetStereo() for b in mol.GetBonds())
        units = "mono di tri tetra penta hexa hepta octa nona deca".split()
        for prefix, kind in series:
            tag = Chem.BondStereo.STEREOE if kind == "trans" else Chem.BondStereo.STEREOZ
            if actual[tag] != units.index(prefix) + 1:
                return "named_prenyl_geometry_conflict"
        if (expected["e"] > actual[Chem.BondStereo.STEREOE]
                or expected["z"] > actual[Chem.BondStereo.STEREOZ]):
            return "named_double_bond_conflict"
    return ""


def _validated(record, strict):
    graph, formula, charge = record
    if not isinstance(formula, str) or not re.fullmatch(r"-?\d+", str(charge)):
        return None
    mol, _ = _molecule(graph)
    if not mol or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                      for a in mol.GetAtoms()):
        return None
    actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
    if Chem.GetFormalCharge(mol) != int(charge) or _composition(actual) != _composition(formula):
        return None
    if strict and checked(graph, formula, int(charge)) != Chem.MolToSmiles(mol):
        return None
    return mol


def _sites(mol):
    """Keys survive bond reordering: atom index or sorted double-bond endpoints."""
    sites = {}
    for item in Chem.FindPotentialStereo(mol):
        if item.type == Chem.StereoType.Atom_Tetrahedral:
            site = (item.centeredOn,)
        elif item.type == Chem.StereoType.Bond_Double:
            bond = mol.GetBondWithIdx(item.centeredOn)
            site = tuple(sorted([bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()]))
        else:
            return None
        sites[site] = item.specified == Chem.StereoSpecified.Specified
    return sites


def _resonant(mol, center):
    """Only an unlabelled terminal =O/[O-] pair can clear a P/S pseudo-centre."""
    atom = mol.GetAtomWithIdx(center)
    if (atom.GetSymbol() not in ("P", "S") or atom.GetDegree() != 4 or atom.GetFormalCharge()
            or atom.GetTotalValence() != (5 if atom.GetSymbol() == "P" else 6)):
        return False
    ends = {(b.GetBondTypeAsDouble(), a.GetFormalCharge()) for b in atom.GetBonds()
            for a in [b.GetOtherAtom(atom)] if a.GetAtomicNum() == 8 and a.GetDegree() == 1
            and not a.GetTotalNumHs()}
    return {(2., 0), (1., -1)} <= ends


def _stereo(source, aligned, projected, mapping):
    before, after, replay = map(_sites, (source, aligned, projected))
    if before is None or after is None or replay is None:
        return None
    # The known sites must also match in orientation under this exact map
    # (useChirality in prove), even when CIP priorities change with charge.
    known = {k for k, v in before.items() if v}
    final = {k for k, v in after.items() if v}
    if not known <= final <= before.keys() or final != {k for k, v in replay.items() if v}:
        return None
    added, ionic = [], []
    restored = Chem.Mol(projected)
    for site in sorted(before.keys() | after.keys()):
        if site in known:
            continue
        if site not in final:
            if len(site) != 1 or not _resonant(aligned, site[0]):
                return None
            if not _resonant(source, site[0]):
                # A neutral acid may become a resonance pair by loss of an
                # actual terminal proton; the reverse edit must restore it.
                terminal = [a.GetIdx() for a in source.GetAtomWithIdx(site[0]).GetNeighbors()
                            if a.GetAtomicNum() == 8 and a.GetDegree() == 1 and a.GetTotalNumHs() == 1
                            and not a.GetFormalCharge()
                            and aligned.GetAtomWithIdx(a.GetIdx()).GetFormalCharge() == -1]
                if not terminal:
                    return None
                ionic.append(dict(center=site[0], hydroxyl=terminal))
            continue
        if len(site) == 1:
            if _resonant(aligned, site[0]) or _resonant(source, site[0]):
                return None
            restored.GetAtomWithIdx(site[0]).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        else:
            restored.GetBondBetweenAtoms(*site).SetStereo(Chem.BondStereo.STEREONONE)
        added.append(dict(source=list(site), target=[mapping[i] for i in site]))
    # A neighbouring slash can silently reassign E/Z after sanitization.
    # Redraw using only the retained stereo descriptors, including conjugated bonds.
    if any(len(item["source"]) == 2 for item in added):
        for bond in restored.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
        Chem.SetDoubleBondNeighborDirections(restored)
    if Chem.MolToSmiles(restored) != Chem.MolToSmiles(source):
        return None
    return added, ionic


def _project(source, target, mapping):
    """Return the target stereochemistry in source order and protonation state."""
    aligned = Chem.RenumberAtoms(target, mapping)
    projected = Chem.Mol(aligned)
    for atom, old in zip(projected.GetAtoms(), source.GetAtoms(), strict=True):
        dh = old.GetTotalNumHs() - atom.GetTotalNumHs()
        if (old.GetFormalCharge() - atom.GetFormalCharge() != dh or abs(dh) > 1
                or old.GetIsAromatic() != atom.GetIsAromatic()):
            return None
        if dh:
            if atom.GetSymbol() not in ("N", "O", "P", "S"):
                return None
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(old.GetTotalNumHs())
            atom.SetFormalCharge(old.GetFormalCharge())
    try:
        Chem.SanitizeMol(projected)
    except ValueError:
        return None
    sites = _stereo(source, aligned, projected, mapping)
    if sites is None:
        return None
    inverse = [0] * len(mapping)
    for i, j in enumerate(mapping):
        inverse[j] = i
    forward, reverse = _edit(projected, target, mapping), _edit(target, projected, inverse)
    if forward is None or reverse != sorted([j, i, e, -n] for i, j, e, n in forward):
        return None
    return dict(mapping=list(mapping), projected=Chem.MolToSmiles(projected),
                forward=forward, reverse=reverse, delta=sum(row[-1] for row in forward),
                stereo=sites[0], ionic=sites[1])


def prove(name, original, target):
    """Check (SMILES, formula, charge) triples. No selection by name or InChI."""
    with rdBase.BlockLogs():
        a, b = _validated(original, False), _validated(target, True)
        if not a or not b or a.GetNumAtoms() != b.GetNumAtoms() or a.GetNumBonds() != b.GetNumBonds():
            return None
        query = Chem.RWMol(a)
        for atom in a.GetAtoms():
            loose = Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]")
            loose.SetChiralTag(atom.GetChiralTag())
            query.ReplaceAtom(atom.GetIdx(), loose)
        for mapping in b.GetSubstructMatches(query, useChirality=True, uniquify=False, maxMatches=0):
            proof = _project(a, b, mapping)
            if proof is None:
                continue
            label = _label(name or "", original[0], proof["projected"], (), ())
            if label == "compatible":
                return dict(proof, label=label, source=original[0], target=target[0])
    return None
