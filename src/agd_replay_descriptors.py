"""Negative controls for R10 structure hypotheses. Silence is never confirmation.

Compare a projection at its original protonation state, not an enzyme label.
Unknown sites, mixtures, optical signs and ambiguous numbering are not vetoes.
"""
from collections import Counter
from functools import lru_cache
import html
import re

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

from .agd_ionic_sites import _resonant


@lru_cache(2048)
def _parse(smiles):
    with rdBase.BlockLogs():
        return Chem.MolFromSmiles(smiles) if smiles else None


def _incomplete(mol):
    return any(s.specified != Chem.StereoSpecified.Specified
               and not (s.type == Chem.StereoType.Atom_Tetrahedral and _resonant(mol, s.centeredOn))
               for s in Chem.FindPotentialStereo(mol))


def _original(parent, child):
    """Allow protonation changes; a reversed *known* centre must not disappear."""
    if parent.GetNumAtoms() != child.GetNumAtoms() or parent.GetNumBonds() != child.GetNumBonds():
        return "original_connectivity_conflict"
    if child.HasSubstructMatch(parent, useChirality=True):
        return ""
    query = Chem.RWMol(parent)
    for atom in parent.GetAtoms():
        element = Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]")
        element.SetChiralTag(atom.GetChiralTag())
        query.ReplaceAtom(atom.GetIdx(), element)
    if not child.HasSubstructMatch(query):
        return "original_connectivity_conflict"
    if not child.HasSubstructMatch(query, useChirality=True) and not _incomplete(child):
        return "original_stereo_conflict"
    return ""


# The stereospecific numbering convention fixes a *relative ordering* of the
# glycerol arms, not a universal CIP R or S. Anchor C3 by phosphate or free OH.
_P = "[O]-[CH2;!R]-[C@@H;!R](-[O])-[CH2;!R]-[O]-[P]"
_DAG = "[C](=[O])-[O]-[CH2;!R]-[C@@H;!R](-[O]-[C](=[O]))-[CH2;!R]-[OH]"
_AMINO = "[N]-[C@@H](-[#6])-[C](=[O])-[O]"
_GLYCEROL = re.compile(r"sn-glycero(?:l)?[ -]([13])[- ](?:\(dihydrogen )?(?:phosph|cdp)")
_RESIDUE = re.compile(r"([dl])-(?:alanin|arginin|asparagin|aspart|cystein|glutam|histidin|"
                      r"isoleucin|leucin|lysin|methionin|phenylalanin|prolin|serin|threonin|"
                      r"tryptophan|tyrosin|valin)\w*(?: zwitterion)?")
_ESTER = Chem.MolFromSmarts("[O]-[C](=[O])-[#6]")
_BRIDGE = Chem.MolFromSmarts("[#15]-[#8]-[#15]")
_ALDEHYDE = Chem.MolFromSmarts("[CH](=[O])")
_HEMIACETAL = Chem.MolFromSmarts("[O;R]-[CH;R](-[OH])-[C;R]")
_ACID = Chem.MolFromSmarts("[C;!R](=[O])-[O;D1]")
_THIOESTER = Chem.MolFromSmarts("[#6]-[S;D2]-[C](=[O])-[#6]")
_BETA_OH = Chem.MolFromSmarts("[#6]-[S;D2]-[C;!R](=[O])-[CH2;!R]-[CH;!R](-[OH])-[#6]")
_BETA_LABEL = re.compile(
    r"^(?:(?i:cis|trans)-)?(?:\(3([RS])\)|3\(([RS])\))-(?:3-)?(?i:hydroxy.*[- ](?:coa|coenzyme a))$"
)


@lru_cache(None)
def _opposite(pattern):
    return Chem.MolFromSmarts(pattern.replace("@@", "@"))


def _ordered_arms(text, mol):
    # D/L is not the CIP descriptor, e.g. L-cysteine has an R alpha carbon.
    if match := _RESIDUE.fullmatch(text):
        pattern = _AMINO if match[1] == "l" else _AMINO.replace("@@", "@")
        test = _AMINO
        index = 1
        reason = "amino_acid_series_conflict"
    elif match := _GLYCEROL.search(text):
        pattern = _P if match[1] == "3" else _P.replace("@@", "@")
        test, index = _P, 2
        reason = "sn_glycerol_configuration_conflict"
    elif match := re.fullmatch(r"([12]),[23]-di.*-sn-glycerol(?: \(.*\))?", text):
        if not text.startswith(("1,2-", "2,3-")):
            return ""
        pattern = _DAG if match[1] == "1" else _DAG.replace("@@", "@")
        test, index = _DAG, 4
        reason = "sn_glycerol_configuration_conflict"
    else:
        return ""
    forward = Chem.MolFromSmarts(test)
    slots = mol.GetSubstructMatches(forward)
    if test == _P and re.search(r"acyl|oyl", text):
        # A second non-acylated glycerol can be present in the head group.
        acyl = {s[0] for s in mol.GetSubstructMatches(_ESTER)}
        slots = [s for s in slots if acyl.intersection((s[0], s[3]))]
        position = re.search(r"\b([12])-acyl-sn-glycero", text)
        if len(slots) == 1 and position:
            actual = {i for i, o in enumerate((slots[0][0], slots[0][3]), 1) if o in acyl}
            if actual and int(position[1]) not in actual:
                return "sn_acyl_position_conflict"
    if len(slots) != 1:
        return ""
    reverse = _opposite(test) if pattern == test else forward
    if any(row[index] == slots[0][index] for row in mol.GetSubstructMatches(reverse, useChirality=True)):
        return reason
    return ""


def _acid_positions(name, mol, atoms, bonds):
    """Only number an unbranched, acyclic carbon chain with a unique acid end."""
    labels = re.match(r"^\((\d+[RSEZ](?:,\d+[RSEZ])*)\)-", name)
    if not labels or not re.search(r"(?:acid|ate)(?: anion)?$", name, re.I):
        return ""
    heads = mol.GetSubstructMatches(_ACID)
    if len(heads) != 1:
        return ""
    chain = [heads[0][0]]
    while True:
        atom = mol.GetAtomWithIdx(chain[-1])
        if atom.IsInRing():
            return ""
        neighbors = [n.GetIdx() for n in atom.GetNeighbors()
                     if n.GetAtomicNum() == 6 and n.GetIdx() not in chain]
        if not neighbors:
            break
        if len(neighbors) > 1:
            return ""
        chain.extend(neighbors)
    if len(chain) != sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
        return ""
    for locant in labels[1].split(","):
        i, code = int(locant[:-1]) - 1, locant[-1]
        if i < 0 or i >= len(chain):
            continue
        if code in "RS":
            actual = atoms.get(chain[i])
        elif i + 1 < len(chain):
            actual = bonds.get(mol.GetBondBetweenAtoms(chain[i], chain[i + 1]).GetIdx())
        else:
            continue
        if actual in {"R", "S", "E", "Z"} and actual != code:
            return "acid_locant_conflict"
    return ""


def _double_names(text, mol, geometry):
    """Avoid equating ring cis/trans (or a substituent face) with E/Z."""
    explicit = Counter(re.findall(r"(?:^|[(,\s-])(?:\d+['′]?)?([ez])(?=[,)-])", text))
    if explicit and explicit - Counter(label.lower() for label in geometry.values()):
        return "double_bond_descriptor_conflict"
    if "cis" not in text and "trans" not in text:
        return ""
    # cis/trans equals Z/E for two acyclic alkene CH groups flanked by carbon.
    double = [b for b in mol.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE and
              b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum() == 6]
    if "prenyl" in text and not any(b.IsInRing() for b in double):
        # Count only the trisubstituted methyl-branched alkenes of the chain.
        prenyl = Chem.MolFromSmarts("[#6;!H3]-[C;!R](-[CH3])=[CH;!R]-[#6]")
        units = {mol.GetBondBetweenAtoms(s[1], s[3]).GetIdx()
                 for s in mol.GetSubstructMatches(prenyl)}
        if units and units == geometry.keys():
            numbers = "mono di tri tetra penta hexa hepta octa nona deca".split()
            for prefix, tag in re.findall(r"\b(\w+)-(trans|cis)\b", text):
                label = "E" if tag == "trans" else "Z"
                count = sum(geometry[i] == label for i in units)
                if prefix in numbers and count != numbers.index(prefix) + 1:
                    return "prenyl_geometry_conflict"
                if prefix == "all" and count != len(units):
                    return "prenyl_geometry_conflict"
    if (not double or any(b.IsInRing() or b.GetIdx() not in geometry for b in double)
            or any(a.GetTotalNumHs() != 1 or any(x.GetAtomicNum() != 6 for x in a.GetNeighbors())
                   for b in double for a in (b.GetBeginAtom(), b.GetEndAtom()))):
        return ""
    if any(a.IsInRing() for a in mol.GetAtoms()) and not re.search(r"coenzyme a|coa\b", text):
        return ""
    if not re.search(r"(?:enoic acid|enoate|enoyl|dienoic|trienoic|tetraenoic|hexenoic)", text):
        return ""
    for desc, label in (("cis", "Z"), ("trans", "E")):
        count = len(re.findall(r"(?<![a-z])" + desc + r"(?![a-z])", text))
        if "all-" + desc in text:
            count = len(double)
        if count > sum(geometry[b.GetIdx()] == label for b in double):
            return "acyclic_alkene_geometry_conflict"
    return ""


def _descriptors(name, mol):
    text = name.casefold()
    if re.search(r"pyrophosph|(?:di|tri)phospho[- ]?inositol", text) and not mol.HasSubstructMatch(_BRIDGE):
        return "missing_named_phosphoanhydride"
    if (text.startswith("aldehydo-") and mol.HasSubstructMatch(_HEMIACETAL)
            and not mol.HasSubstructMatch(_ALDEHYDE)):
        return "cyclic_instead_of_named_aldehyde"
    if reason := _ordered_arms(text, mol):
        return reason
    # The sulfur prefix S- and the Latin letters in a compound name are not
    # absolute descriptors. Read only explicit R/S notation. Never resolve a
    # locant from ordinal atom indices or compare optical rotation with CIP.
    absolute = re.findall(r"(?:\(|,)\s*(?:\d+[′']?)?([RS])(?=[,)])", name)
    if not absolute and not re.search(r"cis|trans|(?:^|[(,\s-])(?:\d+['′]?)?[ez](?=[,)-])", text):
        return ""
    if _incomplete(mol):
        return ""
    # RDKit writes relative flags to the input molecule during CIP assignment.
    clone = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(clone)
    atoms = {a.GetIdx(): a.GetProp("_CIPCode") for a in clone.GetAtoms() if a.HasProp("_CIPCode")}
    if absolute and atoms and Counter(absolute) - Counter(atoms.values()):
        return "absolute_descriptor_conflict"
    # A cofactor stereocentre can satisfy the global count even when C3
    # is inverted. Count from a unique thioester carbonyl (C1) only.
    if (label := _BETA_LABEL.fullmatch(name)) and len(mol.GetSubstructMatches(_THIOESTER)) == 1:
        sites = mol.GetSubstructMatches(_BETA_OH)
        if len(sites) == 1:
            actual = atoms.get(sites[0][5])
            if actual in {"R", "S"} and actual != (label[1] or label[2]):
                return "acyl_coa_c3_conflict"
    geometry = {b.GetIdx(): b.GetProp("_CIPCode") for b in clone.GetBonds() if b.HasProp("_CIPCode")}
    if issue := _acid_positions(name, mol, atoms, geometry):
        return issue
    return _double_names(text, mol, geometry) if geometry else ""


@lru_cache(65536)
def conflict(name, original, graph):
    """Return an explicit contradiction, or '' if undecidable or compatible."""
    mol = _parse(graph)
    if mol is None:
        return ""
    if original and original != graph:
        parent = _parse(original)
        if parent is not None and (reason := _original(parent, mol)):
            return reason
    label = re.sub(r"</?[a-zA-Z][^>]*>", "", html.unescape(name or "")).replace("−", "-").strip()
    if not label or re.search(r"\b(?:racemic|mixture|racemate|rac|meso)\b|±|\+/-|[RS]\*|\s/\s", label, re.I):
        return ""
    return _descriptors(label, mol)
