"""Read-only chemical class witness: one conserved, rooted substituent.

Input must be a signed edge from agd_parent_evidence._edges.  No new chemical
species, equation, EC label, biochemical direction or bound is inferred here.
"""
from fractions import Fraction
import re

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from . import agd_direct_scope as direct
from .agd_formula_join import balance


def _pattern(data):
    """Validate the entire one-dummy drawing, including charge and formula."""
    g = Chem.MolFromSmiles(data["smiles"] or "")
    if not g or len(Chem.GetMolFrags(g)) != 1 or g.GetNumHeavyAtoms() < 2:
        return None
    if any(a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons()
           for a in g.GetAtoms()):
        return None
    sites = [a for a in g.GetAtoms() if not a.GetAtomicNum()]
    if len(sites) != 1:
        return None
    r = sites[0]
    if (r.GetDegree() != 1 or r.GetFormalCharge() or r.GetTotalNumHs()
            or r.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE):
        return None
    actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(g)).replace("*", "R")
    if (direct._composition(actual) != direct._composition(data["formula"])
            or Chem.GetFormalCharge(g) != data["charge"]):
        return None
    return Chem.MolToSmiles(g, isomericSmiles=True)


def _join(core, tail):
    """Cross-attach the other side's fragment, preserving both sides' stereo."""
    a, b = map(Chem.MolFromSmiles, (core, tail))
    if a is None or b is None:
        return None
    for mol in (a, b):
        sites = [atom for atom in mol.GetAtoms() if not atom.GetAtomicNum()]
        if len(sites) != 1:
            return None
        sites[0].SetAtomMapNum(1)
    try:
        whole = Chem.molzip(a, b)
        Chem.SanitizeMol(whole)
    except (RuntimeError, ValueError):
        return None
    return Chem.MolToSmiles(whole, isomericSmiles=True)


def _cut(core, whole):
    """A single unambiguous bond must split the exact core from the rooted R."""
    mol = Chem.MolFromSmiles(whole)
    if not mol:
        return None
    candidates = []
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        parts = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
        halves = Chem.MolToSmiles(parts, isomericSmiles=True).split(".")
        if len(halves) != 2 or halves.count(core) != 1:
            continue
        halves.remove(core)
        if _join(core, halves[0]) == whole:
            candidates.append((halves[0], bond.GetIdx()))
    return candidates[0] if len(candidates) == 1 else None


def _column(db, row, sign, generic):
    if (row["rhea_status"] != "Approved" or row["known_source_locations"]
            or row["source_parse_issues"] or row["source_transport"] or not row["source_balance"]):
        return None
    column, materials = {}, []
    for t in row["participants"]:
        mid = t["accession"]
        if not mid.startswith("CHEBI:") or mid in column or t["location"]:
            return None
        q = Fraction(t["signed_coefficient"])
        if not q or abs(q) != Fraction(t["coefficient"]) or t["side"] != ("left" if q < 0 else "right"):
            return None
        f, z, key = t["formula"], t["charge"], t["inchikey"] or ""
        counts = direct._composition(f)
        if not counts or "X" in counts or counts.get("R", 0) > int(generic):
            return None
        data = direct._material(db, "Rhea", mid)
        if (f, z, key) != (data["formula"], str(data["charge"]), data["inchikey"]):
            return None
        if "R" in counts:
            if key or counts["R"] != 1:
                return None
            graph = _pattern(data)
        else:
            graph = key and direct._strict(data["smiles"], f, z, key)
        if not graph:
            return None
        materials.append((f, z, sign * q))
        column[mid] = (sign * q, graph, "R" in counts)
    if balance(materials) or len({v[1] for v in column.values()}) != len(column):
        return None
    return column


def check(db, outer, inner, sign):
    """Use the declared RDF orientation only; never retry its opposite."""
    if sign not in (-1, 1) or not inner["complete_structure"]:
        return None
    broad = _column(db, outer, 1, True)
    concrete = _column(db, inner, sign, False)
    if not broad or not concrete or len(broad) != len(concrete):
        return None
    fixed = {m: v for m, v in broad.items() if not v[2]}
    if any(concrete.get(m) != v for m, v in fixed.items()):
        return None
    slots = {q: (m, g) for m, (q, g, generic) in broad.items() if generic}
    variable = {q: (m, g) for m, (q, g, _) in concrete.items() if m not in fixed}
    if (len(broad) - len(fixed) != 2 or len(slots) != 2 or slots.keys() != variable.keys()
            or sum(slots) or set(broad) & set(concrete) != fixed.keys()):
        return None
    pair = []
    for q in sorted(slots):
        mid, core = slots[q]
        cid, graph = variable[q]
        cut = _cut(core, graph)
        if not cut:
            return None
        tail, bond = cut
        pair.append(dict(parent=mid, child=cid, signed_q=str(q), core=core, graph=graph,
                         rooted_fragment=tail, canonical_bond=bond))
    left, right = pair
    if left["rooted_fragment"] != right["rooted_fragment"]:
        return None
    for a, b in ((left, right), (right, left)):
        if _join(a["core"], b["rooted_fragment"]) != a["graph"]:
            return None
    return dict(mode="one_conserved_rooted_fragment", parent_sign=sign, pair=pair,
                fixed={m: str(v[0]) for m, v in fixed.items()}, stereo_roundtrip=True,
                scope="chemical_class_only")
