"""Prove the scope of two lipid-specific exclusions by complete chemical graphs.

This verifier supplements an already calibrated parent-child comparison.
It cannot certify a missing intermediate, activate a label, or assign flux.
"""
from fractions import Fraction
import re

from rdkit import Chem, rdBase

from .agd_formula_join import balance


# sn-1 acyl carbonyl, sn-2 stereocentre, sn-3 phosphate, retained sn-2 ester.
_BACKBONE = "[CX3](=O)O[CH2][C@H]([CH2]OP(=O)([O-]){head})O[CX3](=O)[#6]"
_HEADS = {
    "phosphate": "[O-]",
    "inositol": "O[C@@H]1[C@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@H]1O",
    "N_acyl_ethanolamine": "O[CH2][CH2][NH][CX3](=O)[#6]",
}
_EQUATIONS = {
    "a 1,2-diacyl-sn-glycero-3-phosphate + H2O = a 2-acyl-sn-glycerol 3-phosphate + a fatty acid + H(+)":
        "phosphate",
    "a 1,2-diacyl-sn-glycero-3-phospho-(1D-myo-inositol) + H2O = "
    "a 2-acyl-sn-glycero-3-phospho-D-myo-inositol + a fatty acid + H(+)": "inositol",
    "an N-acyl-1,2-diacyl-sn-glycero-3-phosphoethanolamine + H2O = "
    "an N-acylethanolamine + a 1,2-diacyl-sn-glycero-3-phosphate + H(+)": "N_acyl_ethanolamine",
}
_SN2 = "It is not active toward acyl groups linked at the sn-2 position."
_PC_PE = "It does not hydrolyze phosphatidylcholine and phosphatidylethanolamine."
_NO_TRANSFER = "No transphosphatidation."


def _covered(notes, head):
    """Allow only the inspected exclusions and their known non-excluding context."""
    clauses = [x.strip() for x in notes.split("-!-") if x.strip()]
    if head == "N_acyl_ethanolamine":
        required = {_PC_PE, _NO_TRANSFER}
        context = {"This enzyme is involved in the biosynthesis of anandamide."}
    else:
        required = {_SN2}
        context = {"The human enzyme shows broad specificity, and has a preference for "
                   "phosphatidate over other phospholipids."}
        context.update(c for c in clauses if re.fullmatch(
            r"Unlike EC \d+\.\d+\.\d+\.\d+ it is also active against phosphatidylinositol\.", c))
    return required <= set(clauses) <= required | context


def _column(row, info):
    sign, orientation = info.get("sign"), info.get("registered_sign")
    identity = info.get("identity") or []
    if (sign not in (-1, 1) or orientation not in (-1, 1) or len(identity) != 5
            or row["source_transport"] or row["known_source_locations"] or row["source_parse_issues"]
            or row["rhea_status"] != "Approved" or not row["complete_structure"] or not row["source_balance"]):
        return None
    source = {x["accession"]: x for x in row["participants"]}
    if len(source) != 5 or set(source) != {x["chebi"] for x in identity}:
        return None
    sides, ledger = {-1: [], 1: []}, []
    for item in identity:
        ref = source[item["chebi"]]
        g, q = item["graph"], Fraction(item["source_q"])
        if (abs(q) != 1 or q != Fraction(ref["signed_coefficient"]) or ref["location"]
                or orientation * q != Fraction(item["registered_q"]) or not item["same_identity"]
                or not item["inchikey"] or item["inchikey"] != ref["inchikey"]
                or ref["formula"] != item["formula"] or int(ref["charge"]) != item["charge"]):
            return None
        mol = Chem.MolFromSmiles(g)
        if (not mol or len(Chem.GetMolFrags(mol)) != 1 or Chem.MolToSmiles(mol) != g
                or Chem.MolToInchiKey(mol) != item["inchikey"]):
            return None
        sides[int(q * sign)].append(g)
        ledger.append((item["formula"], item["charge"], q))
    if (balance(ledger) or len(sides[-1]) != 2 or sides[-1].count("O") != 1
            or len(sides[1]) != 3 or sides[1].count("[H+]") != 1):
        return None
    sides[-1].remove("O")
    sides[1].remove("[H+]")
    return sides[-1][0], sorted(sides[1])


def _replay(graph, products, head):
    mol = Chem.MolFromSmiles(graph)
    pattern = Chem.MolFromSmarts(_BACKBONE.format(head=_HEADS[head]))
    hits = mol.GetSubstructMatches(pattern, useChirality=True)
    if len(hits) != 1:
        return None
    match, = hits
    if sum(a.GetAtomicNum() == 15 for a in mol.GetAtoms()) != 1:
        return None
    nitrogens = sum(a.GetAtomicNum() == 7 for a in mol.GetAtoms())
    is_head = head == "N_acyl_ethanolamine"
    if nitrogens != int(is_head) or any(a.GetAtomicNum() not in {6, 7, 8, 15} for a in mol.GetAtoms()):
        return None
    center, oxygen = (match[7], match[10]) if is_head else (match[0], match[2])
    # Cutting P-O(ethanolamine) or C(=O)-O(sn1) gives a neutral hydroxyl.
    # Water provides the incoming O- plus the two hydrogens (OH and explicit H+).
    broken = Chem.RWMol(mol)
    broken.RemoveBond(center, oxygen)
    atom = Chem.Atom(8)
    atom.SetFormalCharge(-1)
    added = broken.AddAtom(atom)
    broken.AddBond(center, added, Chem.BondType.SINGLE)
    if Chem.SanitizeMol(broken, catchErrors=True):
        return None
    after = sorted(Chem.MolToSmiles(f) for f in Chem.GetMolFrags(broken, asMols=True))
    if after != products:
        return None
    reverse = Chem.RWMol(broken)
    reverse.RemoveAtom(added)
    reverse.AddBond(center, oxygen, Chem.BondType.SINGLE)
    if Chem.SanitizeMol(reverse, catchErrors=True) or Chem.MolToSmiles(reverse) != graph:
        return None
    return dict(head=head, substrate=graph, products=after, sn_carbon_indices=[match[i] for i in (3, 4, 5)],
                cut=[center, oxygen], retained_sn2=[match[-3], match[-4]], water_q=-1, proton_q=1,
                reverse_reconstructed=True, cleavage="phosphodiester" if is_head else "sn1_ester")


def verify(row, info):
    """Return only evidence for interpreting these exact comments; deny unknown context."""
    head = _EQUATIONS.get(info.get("parent_equation"))
    if not head or not _covered(info.get("parent_notes", ""), head):
        return None
    with rdBase.BlockLogs():
        args = _column(row, info)
        proof = _replay(*args, head) if args else None
    if proof is None:
        return None
    reasons = [(_PC_PE, "amide_substituted_N_not_unmodified_PC_or_PE"),
               (_NO_TRANSFER, "water_cleaves_phosphodiester_without_transfer")] if head == "N_acyl_ethanolamine" else [
                  (_SN2, "sn1_removed_sn2_retained")]
    return dict(method="signed_lipid_hydrolysis", proof=proof,
                note_review=[dict(block=block, reason=reason) for block, reason in reasons])
