"""Necessary class checks for *already reconstructed* R-group matches.

A matched functional group must occur at the cut, not elsewhere in the
molecule. Unknown names impose no extra constraint. Passing these vetoes does
not establish ontology membership, reaction specificity, or enzyme activity.
"""

from functools import lru_cache
import re
from typing import NamedTuple

from rdkit import Chem, rdBase


_CARBOXYL = Chem.MolFromSmarts("[#6]-[CX3](=[OX1])[OX2H1,OX1-]")
# Conservative witness, based on the 13 explicit carbons in the frozen
# Long-Chain-Alkanes core. It is not a definition of every lipid.
_CHAIN = Chem.MolFromSmarts("~".join(["[C;!R]"] * 13))
_HALOGENS = {"*F", "*Cl", "*Br", "*I"}
_SP3 = Chem.HybridizationType.SP3
_PROTEIN_CONTEXT = re.compile(
    r"\b(?:\w*proteins?|polypeptides?|acp|pcp|carriers?|enzymes?|cytochromes?|"
    r"\w*(?:lyase|transferase|synthetase|synthase|hydrolase|reductase|oxidase|"
    r"dehydrogenase|ligase|kinase|isomerase|mutase|peptidase))s?\b")
_RNA_CONTEXT = re.compile(r"\b(?:[tmr]?rna|polynucleotide)s?\b")


class _End(NamedTuple):
    element: int
    sp3: bool
    aryl: bool
    benzylic: bool
    hetero_pi: bool


@lru_cache(None)
def _end(piece):
    mol = Chem.MolFromSmiles(piece)
    star, = (a for a in mol.GetAtoms() if a.GetAtomicNum() == 0)
    atom, = star.GetNeighbors()
    carbon = atom.GetAtomicNum() == 6
    return _End(atom.GetAtomicNum(), carbon and atom.GetHybridization() == _SP3,
                carbon and atom.GetIsAromatic(),
                any(a.GetIsAromatic() and a.GetAtomicNum() == 6 for a in atom.GetNeighbors()),
                any(b.GetBondTypeAsDouble() >= 2 and b.GetOtherAtom(atom).GetAtomicNum() not in (0, 6)
                    for b in atom.GetBonds()))


@lru_cache(None)
def _alkane(smiles, halo=False):
    """Saturated acyclic carbon skeleton; allow the attachment stub on an alkyl R."""
    mol = Chem.MolFromSmiles(smiles)
    return all(a.GetAtomicNum() == 0 or
               (halo and a.GetAtomicNum() in (9, 17, 35, 53)) or
               (a.GetAtomicNum() == 6 and a.GetHybridization() == _SP3 and not a.IsInRing())
               for a in mol.GetAtoms())


@lru_cache(None)
def _aromatic(smiles):
    return any(a.GetIsAromatic() for a in Chem.MolFromSmiles(smiles).GetAtoms())


@lru_cache(None)
def _anchors(pattern):
    return tuple(a.GetNeighbors()[0].GetAtomicNum() for a in Chem.MolFromSmiles(pattern).GetAtoms()
                 if a.GetAtomicNum() == 0)


@lru_cache(None)
def _name(source_name):
    words = re.sub("[^a-z0-9]+", " ", source_name.casefold()).strip()
    return re.sub("^(?:a|an) ", "", words).removesuffix("s")


def _amino_identity(mol):
    # Compare entire single-residue structures, not just an alpha-amino motif.
    # Ignore only InChI's proton count layer, retaining stereo and isotope layers.
    with rdBase.BlockLogs():
        return re.sub(r"/p[+-]\d+", "", Chem.MolToInchi(mol))


@lru_cache(None)
def _standard_amino_acids():
    identities = {_amino_identity(Chem.MolFromSequence(c)) for c in "ACDEFGHIKLMNPQRSTVWY"}
    if "" in identities or len(identities) != 20:
        raise ValueError("Could not verify the 20 standard single-residue graphs")
    return identities


@lru_cache(None)
def _is_standard_amino_acid(smiles):
    return _amino_identity(Chem.MolFromSmiles(smiles)) in _standard_amino_acids()


@lru_cache(None)
def _free_phosphate(piece):
    """A phosphate chain can extend to another P, but not to a second organic arm."""
    return all(a.GetAtomicNum() in {0, 8, 15} for a in Chem.MolFromSmiles(piece).GetAtoms())


def scope_conflict(source_name: str, pattern: str, smiles: str, fragments: tuple[str, ...],
                   site_atoms: tuple[int, ...] = ()) -> str:
    """Return a contradiction code or ''. Fragments have one dummy apiece.

    Optional site_atoms are the atomic numbers on the *core* side of each
    cut, in fragment order. Do not guess attachment order for asymmetric cuts.
    """
    name = _name(source_name)
    if site_atoms and len(site_atoms) != len(fragments):
        raise ValueError("Mismatch between attachment sites and fragments")
    # A free small molecule does not demonstrate a named protein-bound or
    # polymer-bound state. Do not exclude ordinary peptides or coenzymes.
    if _PROTEIN_CONTEXT.search(name):
        return "scope_unverified_protein_or_carrier"
    if _RNA_CONTEXT.search(name):
        return "scope_unverified_rna_context"
    if name in ("amino acids 20", "amino acid 20") and not _is_standard_amino_acid(smiles):
        return "scope_not_standard_amino_acid"
    if "short chain fatty alcohol" in name:
        # Conservative short-chain scope: acyclic aliphatic C1-C6 monohydric alcohols.
        atoms = list(Chem.MolFromSmiles(smiles).GetAtoms())
        if (sum(a.GetAtomicNum() == 6 for a in atoms) > 6
                or sum(a.GetAtomicNum() == 8 for a in atoms) != 1
                or any(a.IsInRing() or a.GetAtomicNum() not in {6, 8} for a in atoms)):
            return "scope_not_short_chain_fatty_alcohol"
    if "long chain" in name or "lipid hydroperoxide" in name:
        mol = Chem.MolFromSmiles(smiles)
        chains = mol.GetSubstructMatches(_CHAIN, maxMatches=0)
        if not chains:
            return "scope_no_long_chain_witness"
        if "ketone" in name or "hydroperoxide" in name:
            group = "[CX3](=O)(C)C" if "ketone" in name else "[C]-O-[OH]"
            centers = {m[0] for m in mol.GetSubstructMatches(Chem.MolFromSmarts(group))}
            if not any(centers.intersection(chain) for chain in chains):
                return "scope_functional_group_outside_chain"
    if "nucleoside" in name or "nucleotide" in name:
        # Permit C-glycosides as well as N-glycosides; free ribose is neither.
        if not any(a.GetAtomicNum() == 7 and a.IsInRing() for a in Chem.MolFromSmiles(smiles).GetAtoms()):
            return "scope_missing_nucleobase"
        if name == "nucleotide":
            # CoA derivatives contain the ribose/adenine motif but their
            # phosphate is conjugated through to the pantetheine arm.
            phosphates = [p for p in fragments if _end(p).element == 15]
            if not phosphates and "P" not in pattern:
                return "scope_missing_nucleotide_phosphate"
            if not all(_free_phosphate(p) for p in phosphates):
                return "scope_conjugated_nucleotide_phosphate"
    if "halo" in name and ("haloalkane" in name or "haloacid" in name or
                           "haloacetate" in name or "halobenzoate" in name):
        if not _HALOGENS.intersection(fragments):
            return "scope_missing_halogen_at_cut"
        if "haloalkane" in name and not _alkane(smiles, halo=True):
            return "scope_not_haloalkane"
        return ""
    if name in ("alkane", "long chain alkane"):
        return "" if _alkane(smiles) else "scope_not_alkane"

    if any(word in name for word in ("aromatic", "aryl", "aralkyl")) and not _aromatic(smiles):
        return "scope_missing_aromatic_ring"
    if any(word in name for word in ("aliphatic", "fatty", "alkanate")) and _aromatic(smiles):
        return "scope_aromatic_in_aliphatic_class"

    ends = [_end(piece) for piece in fragments]
    carbon = all(e.element == 6 for e in ends)
    organic = carbon and not any(e.hetero_pi for e in ends)
    sp3 = all(e.sp3 for e in ends)

    if pattern == "*C(N)=O" and "amide" in name and not carbon:
        return "scope_not_carboxamide"
    if pattern == "*C#N" and not carbon:
        return "scope_not_organic_nitrile"
    if pattern == "*OO" and not organic:
        return "scope_not_organic_hydroperoxide"
    if pattern.startswith("*C(=O)S") and "acyl coa" in name and not carbon:
        return "scope_not_acyl_coa"
    if pattern in ("*C(=O)C(=O)[O-]", "*C(=O)C(=O)O") and "oxo" in name and not carbon:
        return "scope_not_alpha_keto_acid"
    if "alkyl" in name and ("glycer" in name or "o alkyl" in name or "s alkyl" in name):
        # R-O-glycerol must not be a new ester. A different R can legitimately
        # be attached to a carbonyl on the same glycerol.
        anchors = site_atoms or _anchors(pattern)
        if site_atoms or len(set(anchors)) == 1:
            if any(z in (8, 16) and not e.sp3 for z, e in zip(anchors, ends)):
                return "scope_not_alkyl_at_ether_or_thioether"
        elif sum(e.sp3 for e in ends) < sum(z in (8, 16) for z in anchors):
            return "scope_not_alkyl_at_ether_or_thioether"
    if ("acyl" in name and "glycer" in name or "phosphatidate" in name) and not carbon:
        return "scope_noncarbon_acyl_tail"

    if pattern == "*O" and ("alcohol" in name or name in ("roh", "monoterpenol")):
        if not sp3:
            return "scope_not_alcohol"
        if "aryl" in name and not ends[0].benzylic:
            return "scope_not_benzylic_alcohol"
    if pattern in ("*CO", "*C(*)O") and "alcohol" in name and not carbon:
        return "scope_wrong_alcohol_substitution"
    if pattern == "*C=O" and ("aldehyde" in name or name == "rcho"):
        if not carbon:
            return "scope_not_aldehyde"
        if "aryl" in name and not ends[0].aryl:
            return "scope_not_aryl_aldehyde"
    if pattern in ("*C(=O)O", "*C(=O)[O-]") and not carbon:
        return "scope_not_carboxylic_acid"
    if ("monocarboxyl" in name or "fatty acid" in name or name == "alkanate") and (
            "ester" not in name and "amide" not in name):
        if len(Chem.MolFromSmiles(smiles).GetSubstructMatches(_CARBOXYL)) != 1:
            return "scope_not_monocarboxylic"
    if pattern == "*C(*)=O" and "ketone" in name:
        if not carbon:
            return "scope_not_ketone"
        if "dialkyl" in name and not all(map(_alkane, fragments)):
            return "scope_not_dialkyl"

    if pattern in ("*OC(*)=O", "*COC(*)=O", "*NC(*)=O"):
        if not carbon:
            return "scope_noncarbon_ester_or_amide_end"
        # Distinguish anhydrides and imides from alpha-ketoesters/amides.
        if (any(z in (7, 8) and e.hetero_pi for z, e in zip(site_atoms, ends))
                or (not site_atoms and all(e.hetero_pi for e in ends))):
            return "scope_acyl_on_ester_or_amide_heteroatom"
    if pattern.startswith("*OC(=O)") and "ester" in name and not organic:
        return "scope_not_ester"
    if pattern.startswith("*C(=O)O") and "ester" in name and not carbon:
        return "scope_not_carboxylic_ester"
    if pattern in ("*S", "*S*", "*SS*", "*SC"):
        if ("thiol" in name or "thioether" in name or "disulfide" in name or name == "rsh"):
            if not organic:
                return "scope_wrong_sulfur_substituent"
            if "alkyl" in name and not sp3:
                return "scope_not_alkyl_thiol"
    if pattern == "*OS(=O)(=O)[O-]":
        if not organic or ("aryl" in name and not ends[0].aryl) or ("alkyl" in name and not sp3):
            return "scope_wrong_sulfate_substituent"
    if name.startswith("n terminal amino acid") and pattern == "*C(=O)[C@H](*)[NH3+]":
        if sorted(e.element for e in ends) != [6, 7]:
            return "scope_no_peptide_link"
    if "basic amino acid" in name and not any("N" in p or "n" in p for p in fragments):
        return "scope_missing_basic_side_chain_nitrogen"
    if pattern in ("*[NH3+]", "*[NH2+]*", "*[NH+](*)C", "*N(*)*", "*[N+](*)(*)*"):
        if "amine" in name and not organic:
            return "scope_not_amine"
        if "alkylamine" in name and not sp3:
            return "scope_not_alkylamine"
    if "arylethylamine" in name and pattern.startswith("*CC") and not ends[0].aryl:
        return "scope_not_arylethylamine"
    return ""
