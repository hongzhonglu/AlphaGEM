"""Formal membership in two broad acyl classes. No annotation is granted.

The caller authenticates published records. ChEBI identifiers are only
compared for fixed terms; class selection uses the complete signed template.
"""
from collections import Counter
import re

from rdkit import Chem, rdBase

from . import agd_shared_group as shared


def _canon(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=True)


_ARM = "SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])"
_NUCLEOTIDE = "OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]"
_COA = _ARM + "OP(=O)([O-])" + _NUCLEOTIDE
_ACYL = _canon("*C(=O)" + _COA)
_ACID = _canon("*C(=O)[O-]")
_PANT = _canon("*C(=O)" + _ARM + "[O-]")
_ADP = _canon("O=P([O-])([O-])" + _NUCLEOTIDE)
_TEMPLATES = {
    "acyl_diphosphate_cleavage": Counter([(-1, _ACYL), (-1, "O"), (1, _PANT), (1, _ADP), (2, "[H+]")]),
    "acyl_thioester_cleavage": Counter([(-1, _ACYL), (-1, "O"), (1, _ACID), (1, _canon(_COA)), (1, "[H+]")]),
}
# The broader and chain-specific statements can have identical wildcard
# graphs. A correct generic drawing alone cannot resolve that distinction.
_LABELS = {_ACYL: "acyl-coa", _ACID: "carboxylate", _PANT: "acyl-4'-phosphopantetheine"}


def _template(db, row, column):
    shape = Counter((q, g) for q, g, _ in column.values())
    family = next((name for name, signature in _TEMPLATES.items() if shape == signature), None)
    if not family:
        return None
    for t in row["participants"]:
        key = t["accession"]
        _, graph, generic = column[key]
        if not generic:
            continue
        name = shared.direct._material(db, "Rhea", key)["name"]
        if t["name"] != name or re.sub(r"^an? ", "", name.casefold()) != _LABELS.get(graph):
            return None
    return family


def _cuts(core, mol):
    """Retain every C--C cut, using full rooted, charged isomeric drawings."""
    for b in mol.GetBonds():
        if (b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE
                or b.GetBeginAtom().GetAtomicNum() != 6 or b.GetEndAtom().GetAtomicNum() != 6):
            continue
        broken = Chem.FragmentOnBonds(mol, [b.GetIdx()], dummyLabels=[(0, 0)])
        sides = Chem.MolToSmiles(broken, isomericSmiles=True).split(".")
        if len(sides) != 2 or sides.count(core) != 1:
            continue
        sides.remove(core)
        yield sides[0], b.GetIdx()


def _symmetry(mol, bonds):
    """An actual automorphism must interchange the two carboxylate ends."""
    if len(bonds) != 2 or bonds[0] == bonds[1]:
        return None
    ends = []
    for number in bonds:
        cut = mol.GetBondWithIdx(number)
        ends.append({cut.GetBeginAtomIdx(), cut.GetEndAtomIdx()})
    if ends[0] & ends[1]:
        return None
    for mapping in mol.GetSubstructMatches(mol, useChirality=True, uniquify=False, maxMatches=128):
        if ({mapping[i] for i in ends[0]} == ends[1] and {mapping[i] for i in ends[1]} == ends[0]):
            return dict(bonds=bonds, atom_permutation=list(mapping), exchange="whole_graph")
    return None


def _cut(core, whole):
    mol = Chem.MolFromSmiles(whole)
    if not mol:
        return None
    hits = list(_cuts(core, mol))
    if len(hits) not in (1, 2) or len({v[0] for v in hits}) != 1:
        return None
    tail, idx = hits[0]
    if shared._join(core, tail) != whole:
        return None
    witness = None
    if len(hits) == 2:
        if core != _ACID or mol.GetNumAtoms() < 2:
            return None
        witness = _symmetry(mol, [i for _, i in hits])
        if not witness:
            return None
    return dict(canonical_bond=idx, rooted_fragment=tail, symmetry=witness)


def check(db, outer, inner, sign):
    """Verify all raw signed slots and cross-rebuild the two variable molecules."""
    if (sign not in (-1, 1) or not inner["complete_structure"] or outer["complete_structure"]
            or any(len(r["participants"]) != 5 or r.get("replacement_links") for r in (outer, inner))
            or any(not t["signed_coefficient"] for r in (outer, inner) for t in r["participants"])):
        return None
    with rdBase.BlockLogs():
        broad = shared._column(db, outer, 1, True)
        if not broad or not (family := _template(db, outer, broad)):
            return None
        actual = shared._column(db, inner, sign, False)
        if not actual:
            return None
    return compare(family, broad, actual, sign)


def compare(family, broad, actual, sign):
    """Match authenticated terms already aligned to the generic column."""
    if (sign not in (-1, 1) or len(actual) != 5 or any(v[2] for v in actual.values())
            or Counter((q, g) for q, g, _ in broad.values()) != _TEMPLATES.get(family)):
        return
    fixed = {m: term for m, term in broad.items() if not term[2]}
    if set(broad) & set(actual) != fixed.keys() or any(actual[m] != v for m, v in fixed.items()):
        return None
    slots = {q: (m, g) for m, (q, g, generic) in broad.items() if generic}
    concrete = {q: (m, g) for m, (q, g, _) in actual.items() if m not in fixed}
    if slots.keys() != {-1, 1} or concrete.keys() != slots.keys():
        return None
    pair = []
    for q in (-1, 1):
        mid, core = slots[q]
        cid, graph = concrete[q]
        cut = _cut(core, graph)
        if not cut:
            return None
        pair.append(dict(parent=mid, child=cid, signed_q=str(q), core=core, graph=graph, **cut))
    x, y = pair
    if (x["rooted_fragment"] != y["rooted_fragment"]
            or shared._join(x["core"], y["rooted_fragment"]) != x["graph"]
            or shared._join(y["core"], x["rooted_fragment"]) != y["graph"]):
        return None
    return dict(method="conserved_acyl_fragment", family=family, parent_sign=sign,
                fixed={m: str(term[0]) for m, term in fixed.items()}, pair=pair,
                stereo_roundtrip=True, scope="chemical_class_only", direct_child_ec=False,
                parent_ec_transfer=False, specific_activity_inferred=False, flux_transfer=False)
