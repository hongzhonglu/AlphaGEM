"""Invert R11 stereochemical addresses, without scanning the assignment space.

A returned integer is a witness, not a uniqueness claim: a molecule with
symmetries can have several valid addresses. Forward replay must recover
the entire target graph, including every previously specified centre.
"""
from functools import lru_cache

from rdkit import Chem, rdBase

from .agd_expand_witness import _strict
from .agd_replay_forms import _draw
from .agd_variant_space import sites


def _atom_bit(atom, target, mapping):
    """RDKit CW/CCW is relative to bond order, not the absolute R/S label."""
    other = target.GetAtomWithIdx(mapping[atom.GetIdx()])
    chiral = other.GetChiralTag()
    if chiral == Chem.ChiralType.CHI_UNSPECIFIED:
        # Two ligands can become equivalent after assigning the remaining
        # centres. A zero bit is a witness only if this site is no longer
        # stereogenic AND the original R11 drawing replays exactly.
        for site in Chem.FindPotentialStereo(target):
            if (site.type == Chem.StereoType.Atom_Tetrahedral
                    and site.centeredOn == other.GetIdx()):
                return None
        return 0
    if chiral not in (Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW):
        return None
    neighbours = [a.GetIdx() for a in other.GetNeighbors()]
    order = [neighbours.index(mapping[a.GetIdx()]) for a in atom.GetNeighbors()]
    parity = sum(a > b for i, a in enumerate(order) for b in order[i + 1:]) % 2
    return int(chiral == Chem.ChiralType.CHI_TETRAHEDRAL_CW) ^ parity


def _bond_bit(bond, controls, target, mapping):
    """Transform each target reference substituent into R11's bond frame."""
    a, b = mapping[bond.GetBeginAtomIdx()], mapping[bond.GetEndAtomIdx()]
    other = target.GetBondBetweenAtoms(a, b)
    stereo = other.GetStereo()
    refs = tuple(other.GetStereoAtoms())
    if len(refs) != 2:
        return None
    if other.GetBeginAtomIdx() != a:
        refs = refs[::-1]
    if stereo in (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOE):
        flip = 1
    elif stereo in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ):
        flip = 0
    else:
        return None
    for control, reference in zip(controls, refs, strict=True):
        flip ^= int(mapping[control] != reference)
    return flip


@lru_cache(maxsize=16384)
def _inverse(spec, axes, goal, witnessed):
    _, formula, charge, old = spec
    if not old or not goal:
        return None
    with rdBase.BlockLogs():
        canonical = _strict(goal, formula, charge)
        if not canonical:
            return None
        base, target = Chem.MolFromSmiles(old), Chem.MolFromSmiles(canonical)
        if (base is None or base.GetNumAtoms() != target.GetNumAtoms()
                or base.GetNumBonds() != target.GetNumBonds()
                or Chem.MolToSmiles(base, isomericSmiles=False)
                != Chem.MolToSmiles(target, isomericSmiles=False)):
            return None
        # One full isomorphism is sufficient. Do not enumerate automorphisms.
        mapping = target.GetSubstructMatch(base, useChirality=True)
        if not mapping:
            return None
        actual, blockers = sites(old)
        actual = tuple(map(tuple, actual))
        if blockers or (actual != axes and not (witnessed and not axes)):
            return None
        # An explicit R11 witness list may replace the binary axes. Recover
        # their original order also in that case, solely to verify _draw.
        slot = 0
        for i, (kind, index, *controls) in enumerate(actual):
            if kind == "atom":
                value = _atom_bit(base.GetAtomWithIdx(index), target, mapping)
            elif kind == "bond":
                value = _bond_bit(base.GetBondWithIdx(index), controls, target, mapping)
            else:
                return None
            if value is None:
                return None
            slot |= value << i
        if _draw(spec, actual, slot) != canonical:
            return None
        return canonical, slot


def ordinal(desc, forms, choices):
    """Return a zero-based mixed-radix witness or None if not reproducible.

    The first group is least significant. All members of a group, including
    repeats across compartments, must recover the same drawing and digit.
    No acid/base conversion, name interpretation or EC decision is made.
    """
    if desc.get("blockers") or "axes" not in desc:
        return None
    offset, weight, seen = 0, 1, set()
    try:
        for mids, radix, common in desc["axes"]:
            if (not mids or type(radix) is not int or radix <= 0
                    or common and (len(common) != radix or len(set(common)) != radix)):
                return None
            recovered = set()
            for mid in mids:
                if mid in seen or forms[mid].get("reason"):
                    return None
                seen.add(mid)
                axes = tuple(map(tuple, forms[mid]["axes"]))
                spec = tuple(forms[mid]["spec"])
                if not common and radix != 1 << len(axes):
                    return None
                inverse = _inverse(spec, axes, choices[mid], bool(common))
                if not inverse:
                    return None
                graph, slot = inverse
                digit = common.index(graph) if common else slot
                recovered.add((graph, digit))
            if len(recovered) != 1:
                return None
            (_, digit), = recovered
            offset += digit * weight
            weight *= radix
        if weight != int(desc["size"]):
            return None
    except (IndexError, KeyError, TypeError, ValueError, RuntimeError):
        return None
    return offset
