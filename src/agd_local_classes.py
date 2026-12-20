"""Signed chemical matches for epoxide and N-acyl amino acid hydrolysis.

No use of an EC, protein, organism, reaction or molecule identifier as a rule.
The caller validates the source relation and any enzyme-specific restrictions.
Matching a generic amide is not permission to assign a particular subtype.
"""
from collections import Counter
from fractions import Fraction
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

from .agd_expand_witness import _strict
from .agd_formula_join import balance


_EPOXIDE = "an epoxide + H2O = an ethanediol"
_AMIDE = "an N-acyl-L-amino acid + H2O = an L-alpha-amino acid + a carboxylate"
_AROMATIC = "an N-acyl-aromatic L-alpha-amino acid + H2O = an aromatic L-alpha-amino acid + a carboxylate"
_WATER = (-1, "O", "H2O", 0)
_RING = Counter([_WATER, (-1, "*C1(*)OC1(*)*", "C2OR4", 0), (1, "*C(*)(O)C(*)(*)O", "C2H2O2R4", 0)])
_ACYL = Counter([_WATER, (-1, "*C(=O)N[C@@H](*)C(=O)[O-]", "C3H2NO3R2", -1),
                 (1, "*C(=O)[O-]", "CO2R", -1), (1, "*[C@H]([NH3+])C(=O)[O-]", "C2H4NO2R", 0)])


def _column(db, row, sign):
    if (row["rhea_status"] != "Approved" or row["source_transport"] or row["known_source_locations"]
            or not row["source_balance"] or row["source_parse_issues"]):
        return None
    items = {}
    for t in row["participants"]:
        code, formula, charge = t["accession"], t["formula"], t["charge"]
        if (code in items or t["location"] or not t["signed_coefficient"] or not formula
                or not re.fullmatch(r"-?\d+", str(charge))):
            return None
        q = sign * Fraction(t["signed_coefficient"])
        found = db.execute("SELECT packet,graph FROM annotation_molecule WHERE source='Rhea' AND accession=?",
                           (code,)).fetchone()
        if abs(q) != 1 or not found:
            return None
        packet, graph = found
        src = json.loads(packet)
        if (src["id"] != code or src["formula"] != formula or src["charge"] != int(charge)
                or (src.get("inchikey") or None) != t["inchikey"] or not src["smiles"]):
            return None
        if t["inchikey"]:
            if not graph or _strict(src["smiles"], formula, int(charge), t["inchikey"]) != graph:
                return None
        elif row["complete_structure"]:
            return None
        else:
            mol = Chem.MolFromSmiles(src["smiles"])
            if not mol:
                return None
            graph = Chem.MolToSmiles(mol)
        items[code] = (int(q), graph, formula, int(charge))
    return items


def _replace_and_invert(mol, center, old, new):
    """Inversion at one tetrahedral centre, accounting for changed neighbour order."""
    atom = mol.GetAtomWithIdx(center)
    order = [n.GetIdx() for n in atom.GetNeighbors()]
    if atom.GetDegree() != 3 or atom.GetChiralTag() not in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        return False
    swaps = len(order) - 1 - order.index(old)
    mol.RemoveBond(center, old)
    mol.AddBond(center, new, Chem.BondType.SINGLE)
    if swaps % 2 == 0:
        mol.GetAtomWithIdx(center).InvertChirality()
    return True


def _profile(graph):
    mol = Chem.MolFromSmiles(graph)
    anchor = mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[O-]"))
    if len(anchor) != 1 or any(a.GetAtomicNum() not in {6, 8} for a in mol.GetAtoms()):
        return None
    chain = [anchor[0][0]]
    while True:
        adj = [n.GetIdx() for n in mol.GetAtomWithIdx(chain[-1]).GetNeighbors()
               if n.GetAtomicNum() == 6 and n.GetIdx() not in chain]
        if not adj:
            break
        if len(adj) != 1:
            return None
        chain.extend(adj)
    if len(chain) != sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
        return None
    rdCIPLabeler.AssignCIPLabels(mol)
    positions = {idx: k + 1 for k, idx in enumerate(chain)}
    centers = {positions[idx]: mol.GetAtomWithIdx(idx).GetProp("_CIPCode")
               for idx in chain if mol.GetAtomWithIdx(idx).HasProp("_CIPCode")}
    bonds = {}
    for bond in mol.GetBonds():
        u, v = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if u in positions and v in positions and bond.GetBondType() != Chem.BondType.SINGLE:
            if not bond.HasProp("_CIPCode") or bond.GetProp("_CIPCode") not in {"E", "Z"}:
                return None
            bonds[min(positions[u], positions[v])] = bond.GetProp("_CIPCode")
    return dict(positions=positions, centers=centers, geometry=bonds, graph=graph)


def _epoxide(graph, product):
    left, right = _profile(graph), _profile(product)
    if not left or not right or left["geometry"] != right["geometry"]:
        return None
    mol = Chem.MolFromSmiles(graph)
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[CH]1[O;H0][CH]1"))
    if len(sites) != 1:
        return None
    u, oxygen, v = sites[0]
    pair = {left["positions"][u], left["positions"][v]}
    if (max(pair) != min(pair) + 1 or set(left["centers"]) != pair or set(right["centers"]) != pair
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 3):
        return None
    hits = []
    for carbon in (u, v):
        edited = Chem.RWMol(mol)
        added = edited.AddAtom(Chem.Atom(8))
        if (not _replace_and_invert(edited, carbon, oxygen, added)
                or Chem.SanitizeMol(edited, catchErrors=True) or Chem.MolToSmiles(edited) != product):
            continue
        if not _replace_and_invert(edited, carbon, added, oxygen):
            continue
        edited.RemoveAtom(added)
        if Chem.SanitizeMol(edited, catchErrors=True) or Chem.MolToSmiles(edited) != graph:
            continue
        hits.append(left["positions"][carbon])
    if len(hits) != 1:
        return None
    return dict(family="epoxide", subtype="vicinal_diol", substrate=left, product=right,
                inversion_position=hits[0], pair=sorted(pair), reverse_reconstructed=True)


def _amide(graph, products, aromatic_only):
    mol = Chem.MolFromSmiles(graph)
    motif = Chem.MolFromSmarts("[CX3](=O)-[NH]-[C;X4]-C(=O)[O-]")
    matches = mol.GetSubstructMatches(motif)
    if len(matches) != 1:
        return None
    carbon, _, nitrogen, alpha = matches[0][:4]
    gly = mol.GetAtomWithIdx(alpha).GetTotalNumHs() == 2
    chiral = mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)N[C@@H](*)C(=O)[O-]"), useChirality=True)
    if gly == chiral:
        return None
    edited = Chem.RWMol(mol)
    edited.RemoveBond(carbon, nitrogen)
    n = edited.GetAtomWithIdx(nitrogen)
    original = n.GetNumExplicitHs()
    n.SetFormalCharge(1)
    n.SetNumExplicitHs(3)
    oxygen = Chem.Atom(8)
    oxygen.SetFormalCharge(-1)
    added = edited.AddAtom(oxygen)
    edited.AddBond(carbon, added, Chem.BondType.SINGLE)
    if Chem.SanitizeMol(edited, catchErrors=True):
        return None
    parts = Chem.GetMolFrags(edited, asMols=True)
    if len(parts) != 2 or sorted(Chem.MolToSmiles(p) for p in parts) != sorted(products):
        return None
    chain = Chem.MolFromSmarts("[NH3+]-[CX4]-C(=O)[O-]")
    acids = [p for p in parts if p.HasSubstructMatch(chain)]
    if len(acids) != 1:
        return None
    aa = acids[0]
    fatty = next(p for p in parts if p is not aa)
    if (Chem.GetFormalCharge(fatty) != -1 or any(a.GetAtomicNum() not in {6, 8} for a in fatty.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in fatty.GetAtoms()) != 2 or fatty.GetRingInfo().NumRings()):
        return None
    aromatic = any(a.GetIsAromatic() for a in aa.GetAtoms())
    charge = Chem.GetFormalCharge(aa)
    if gly:
        subtype = "glycine"
    elif charge:
        subtype = "nonneutral_L"
    elif aromatic:
        subtype = "aromatic_L"
    else:
        subtype = "neutral_nonaromatic_L"
    if aromatic_only and subtype != "aromatic_L":
        return None
    edited.RemoveAtom(added)
    n = edited.GetAtomWithIdx(nitrogen)
    n.SetFormalCharge(0)
    n.SetNumExplicitHs(original)
    edited.AddBond(carbon, nitrogen, Chem.BondType.SINGLE)
    if Chem.SanitizeMol(edited, catchErrors=True) or Chem.MolToSmiles(edited) != graph:
        return None
    return dict(family="amide", subtype=subtype, amide=graph, amino_acid=Chem.MolToSmiles(aa),
                fatty_carboxylate=Chem.MolToSmiles(fatty), charge=charge, aromatic=aromatic,
                alpha_nitrogen=nitrogen, alpha_carbon=alpha, carbonyl=carbon,
                reverse_reconstructed=True, parent_aromatic_only=aromatic_only,
                subtype_aligned=(subtype == "aromatic_L" if aromatic_only else subtype == "neutral_nonaromatic_L"))


def check(db, outer, inner, sign):
    """Return chemical evidence only. Consult subtype_aligned for amide subtypes.

    A generic amide may be chemically valid without qualifying for a neutral
    aliphatic substrate claim. No R/S descriptor is assigned to glycine.
    """
    eq = outer["equation"]
    if (eq not in {_EPOXIDE, _AMIDE, _AROMATIC} or sign not in (-1, 1)
            or outer["complete_structure"] or not inner["complete_structure"]):
        return None
    expected = _RING if eq == _EPOXIDE else _ACYL
    with rdBase.BlockLogs():
        parent, child = _column(db, outer, 1), _column(db, inner, sign)
        if (not parent or not child or Counter(parent.values()) != expected or len(child) != expected.total()
                or balance([(f, z, q) for q, g, f, z in child.values()])):
            return None
        water, = [mid for mid, t in parent.items() if t == _WATER]
        if child.get(water) != _WATER:
            return None
        inputs = [g for mid, (q, g, f, z) in child.items() if q < 0 and mid != water]
        outputs = [g for q, g, f, z in child.values() if q > 0]
        if len(inputs) != 1 or len(set(inputs + outputs)) != len(child) - 1:
            return None
        if eq == _EPOXIDE:
            proof = _epoxide(inputs[0], outputs[0])
        else:
            proof = _amide(inputs[0], outputs, eq == _AROMATIC)
    if not proof:
        return None
    return dict(proof, scope="chemical_only", direction_sign=sign, water=water,
                parent_column=parent, child_column=child)
