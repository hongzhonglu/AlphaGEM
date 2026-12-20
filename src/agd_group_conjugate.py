"""Read-only formal graph check for R-H + donor -> R-group + leaving group + H+.

Scope: a single deprotonated accepting N/O site and a transferred group with
one tetrahedral attachment site. Only a whole-graph replacement can pass.
No substrate specificity, activity or direction is inferred.
"""
from fractions import Fraction
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_expand_witness import _strict
from .agd_formula_join import balance


def _resonance(before, reference, pivot):
    """Allow only moving -1 between two aromatic nitrogens in the same ring."""
    initial = Chem.MolToSmiles(before)
    if initial == reference:
        return {"mode": "exact"}
    atom = before.GetAtomWithIdx(pivot)
    if not (atom.GetIsAromatic() and atom.GetAtomicNum() == 7 and atom.GetFormalCharge() == -1):
        return None
    for change in Chem.ResonanceMolSupplier(before, maxStructs=48):
        if Chem.SanitizeMol(change, catchErrors=True) or Chem.MolToSmiles(change) != reference:
            continue
        shifts = [(a.GetIdx(), b.GetFormalCharge() - a.GetFormalCharge())
                  for a, b in zip(before.GetAtoms(), change.GetAtoms(), strict=True)
                  if a.GetFormalCharge() != b.GetFormalCharge()]
        adjacent = [idx for idx, delta in shifts if delta == -1 and before.GetBondBetweenAtoms(idx, pivot)]
        if len(shifts) != 2 or (pivot, 1) not in shifts or len(adjacent) != 1:
            continue
        other = before.GetAtomWithIdx(adjacent[0])
        if (not other.GetIsAromatic() or other.GetAtomicNum() != 7 or other.GetFormalCharge()
                or not before.GetBondBetweenAtoms(pivot, adjacent[0]).GetIsAromatic()):
            continue
        replay = Chem.Mol(before)
        for idx, delta in shifts:
            a = replay.GetAtomWithIdx(idx)
            a.SetFormalCharge(a.GetFormalCharge() + delta)
        if Chem.SanitizeMol(replay, catchErrors=True) or Chem.MolToSmiles(replay) != reference:
            continue
        if any(a.GetTotalNumHs() != b.GetTotalNumHs() for a, b in
               zip(before.GetAtoms(), replay.GetAtoms(), strict=True)):
            continue
        return dict(mode="local_aromatic_n_resonance", source=initial, target=reference,
                    shifts=[list(row) for row in shifts], protons_moved=0)
    return None


def _detach(whole, residual, slot):
    """Find exactly one cut yielding the drawn substituent and the drawn anion."""
    mol = Chem.MolFromSmiles(whole)
    hits = []
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.SINGLE or bond.IsInRing():
            continue
        cut = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
        frags = Chem.GetMolFrags(cut, asMols=True)
        if len(frags) != 2:
            continue
        for cap, rest in (frags, frags[::-1]):
            if Chem.MolToSmiles(cap) != slot:
                continue
            dummies = [a for a in rest.GetAtoms() if not a.GetAtomicNum()]
            if len(dummies) != 1 or dummies[0].GetDegree() != 1:
                continue
            dummy = dummies[0]
            atom = dummy.GetNeighbors()[0]
            if atom.GetAtomicNum() not in {7, 8} or atom.GetFormalCharge() or atom.GetTotalNumHs():
                continue
            symbol, pos, pivot = atom.GetSymbol(), dummy.GetIdx(), atom.GetIdx()
            free = Chem.RWMol(rest)
            free.GetAtomWithIdx(pivot).SetFormalCharge(-1)
            free.RemoveAtom(pos)
            pivot -= int(pos < pivot)
            if Chem.SanitizeMol(free, catchErrors=True):
                continue
            match = _resonance(free, residual, pivot)
            if not match:
                continue
            params = Chem.MolzipParams()
            params.label = Chem.MolzipLabel.FragmentOnBonds
            restored = Chem.molzip(Chem.FragmentOnBonds(mol, [bond.GetIdx()]), params)
            if Chem.MolToSmiles(restored) != whole:
                continue
            hits.append(dict(cut=bond.GetIdx(), atoms=[bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()],
                             attached_atom=symbol, whole=whole, group=slot, rest=Chem.MolToSmiles(rest),
                             anion=residual, release=match, restored=whole))
    return hits[0] if len(hits) == 1 else None


def _pair(donor, leaving, substrate, product, slot):
    group = Chem.MolFromSmiles(slot)
    caps = [a for a in group.GetAtoms() if not a.GetAtomicNum()]
    if len(caps) != 1 or caps[0].GetDegree() != 1:
        return None
    pivot = caps[0].GetNeighbors()[0]
    if pivot.GetAtomicNum() != 6 or pivot.GetChiralTag() not in {
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW}:
        return None
    original = Chem.MolToSmiles(group)
    pivot.InvertChirality()
    donor_group = Chem.MolToSmiles(group)
    pivot.InvertChirality()
    if original == donor_group or Chem.MolToSmiles(group) != original:
        return None
    left = _detach(donor, leaving, donor_group)
    right = _detach(product, substrate, original)
    if not left or not right:
        return None
    return dict(group=original, donor_group=donor_group, change="inverted_attachment_only",
                donor_cut=left, product_cut=right)


def _read(db, record, sign):
    if (record["rhea_status"] != "Approved" or not record["source_balance"] or record["source_transport"]
            or record["known_source_locations"] or record["source_parse_issues"]):
        return None
    entries, formulas = {}, []
    for t in record["participants"]:
        mid = t["accession"]
        if (mid in entries or not t["signed_coefficient"] or t["location"] or not t["formula"]
                or t["charge"] is None or not re.fullmatch(r"-?\d+", str(t["charge"]))):
            return None
        row = db.execute("SELECT packet,graph FROM annotation_molecule WHERE source='Rhea' AND accession=?",
                         (mid,)).fetchone()
        if not row:
            return None
        raw, graph = row
        info = json.loads(raw)
        q, f, z = sign * Fraction(t["signed_coefficient"]), t["formula"], int(t["charge"])
        if (abs(q) != 1 or info["id"] != mid or info["formula"] != f or info["charge"] != z
                or (info.get("inchikey") or None) != t["inchikey"]):
            return None
        if t["inchikey"]:
            if not graph or _strict(info["smiles"], f, z, t["inchikey"]) != graph:
                return None
        else:
            mol = Chem.MolFromSmiles(info["smiles"])
            if not mol or Chem.GetFormalCharge(mol) != z or f.count("R") != 1:
                return None
            drawn = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
            if drawn.count("*") != 1 or drawn.replace("*", "") != f.removesuffix("R"):
                return None
            graph = Chem.MolToSmiles(mol)
        formulas.append((f.removesuffix("R"), z, q))
        entries[mid] = dict(q=int(q), graph=graph, charge=z, formula=f, variable=not t["inchikey"])
    return entries if not balance(formulas) else None


def check(db, outer, inner, sign):
    """Return the formal check or None; caller verifies the actual published edge."""
    if (sign not in (-1, 1) or len(outer["participants"]) != 5 or len(inner["participants"]) != 4
            or outer["complete_structure"] or not inner["complete_structure"]):
        return None
    with rdBase.BlockLogs():
        parent, child = _read(db, outer, 1), _read(db, inner, sign)
        if not parent or not child or any(v["variable"] for v in child.values()):
            return None
        fixed = parent.keys() & child.keys()
        if len(fixed) != 2 or any(parent[k] != child[k] for k in fixed):
            return None
        protons = [k for k, v in parent.items() if v["graph"] == "[H+]"]
        if len(protons) != 1 or parent[protons[0]]["q"] != 1 or protons[0] in fixed:
            return None
        variable = [k for k, v in parent.items() if v["variable"]]
        if (len(variable) != 2 or any(len({v[k]["q"] for k in ids}) != 2 for v, ids in (
                (parent, fixed), (parent, variable), (child, child.keys() - fixed)))):
            return None
        donor, leaving = sorted(fixed, key=lambda k: parent[k]["q"])
        rh, rg = sorted(variable, key=lambda k: parent[k]["q"])
        acceptor, product = sorted(child.keys() - fixed, key=lambda k: child[k]["q"])
        if (parent[rh]["graph"] != "*[H]" or parent[rh]["charge"] != 0
                or parent[rg]["charge"] != -1 or child[donor]["charge"] != child[leaving]["charge"]
                or child[product]["charge"] != child[acceptor]["charge"]):
            return None
        result = _pair(child[donor]["graph"], child[leaving]["graph"], child[acceptor]["graph"],
                       child[product]["graph"], parent[rg]["graph"])
        if not result:
            return None
        # With A- as the recorded acceptor, the formal R-H slot becomes A-H.
        # The resulting -1 signed H delta cancels the parent's explicit H+.
        return dict(result, donor=donor, leaving=leaving, acceptor=acceptor, product=product,
                    acceptor_class=rh, conjugate_class=rg, proton=protons[0],
                    formal_acceptor_h_delta=1, formal_acceptor_charge_delta=1,
                    signed_delta=-1, parent_protons=1, child_protons=0,
                    parent_column=parent, aligned_child_column=child,
                    direction_sign=sign, formal_protonation_only=True)
