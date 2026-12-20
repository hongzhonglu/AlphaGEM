"""Compare position-specific labels against an R11 stereochemical projection.

Only the stated positions are assessed. Compatibility does not imply a unique
member, source authority, catalytic activity, reaction direction or model use.
"""

from functools import lru_cache
import html
import re

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_expand_stereo import refines
from .agd_replay_descriptors import _incomplete
from .agd_replay_forms import _acid


class Unclear(ValueError):
    pass


def unique(rows):
    rows = list(rows)
    if len(rows) != 1:
        raise Unclear("expected one assignment, found %d" % len(rows))
    return rows[0]


def find(mol, pattern):
    return unique(mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)))


def code(site):
    if not site.HasProp("_CIPCode"):
        raise Unclear("no CIP code")
    return site.GetProp("_CIPCode")


def check(kind, expected, observed):
    return dict(rule=kind, state="compatible" if expected == observed else "conflict",
                expected=expected, observed=observed)


def face(atom, ordered):
    """Tetrahedral parity in supplied neighbour order; implicit H goes last."""
    actual = [other.GetIdx() for other in atom.GetNeighbors()]
    if set(actual) != set(ordered) or len(ordered) != 3 or atom.GetTotalNumHs() != 1:
        raise Unclear("need CH stereocentre")
    sign = {Chem.ChiralType.CHI_TETRAHEDRAL_CW: 1,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW: -1}.get(atom.GetChiralTag())
    if not sign:
        raise Unclear("unspecified tetrahedral parity")
    perm = [actual.index(i) for i in ordered]
    inv = sum(x > y for j, x in enumerate(perm) for y in perm[j + 1:])
    return sign if inv % 2 == 0 else -sign


def diol(mol, label):
    """No E/Z substitution for ring cis/trans; require a single adjacent pair."""
    def pairs():
        for ring in mol.GetRingInfo().AtomRings():
            if len(ring) != 6 or any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in ring):
                continue
            sides = {}
            for j, idx in enumerate(ring):
                a = mol.GetAtomWithIdx(idx)
                oh = [n.GetIdx() for n in a.GetNeighbors()
                      if n.GetAtomicNum() == 8 and n.GetTotalNumHs() == 1]
                if oh and a.GetTotalNumHs() == 1:
                    sides[j] = face(a, [ring[j - 1], ring[(j + 1) % 6], unique(oh)])
            for k, side in sides.items():
                if (k + 1) % 6 in sides:
                    yield "cis" if side == sides[(k + 1) % 6] else "trans"

    return check("ring_diol_faces", label, unique(pairs()))


def chain(mol, start, include_all=True):
    path = [start]
    while True:
        nxt = [x.GetIdx() for x in mol.GetAtomWithIdx(path[-1]).GetNeighbors()
               if x.GetAtomicNum() == 6 and x.GetIdx() not in path]
        if not nxt:
            break
        path.append(unique(nxt))
    if include_all and len(path) != sum(x.GetAtomicNum() == 6 for x in mol.GetAtoms()):
        raise Unclear("not one carbon chain")
    n_edges = sum(b.GetBeginAtomIdx() in path and b.GetEndAtomIdx() in path for b in mol.GetBonds())
    if n_edges != len(path) - 1:
        raise Unclear("carbon ring")
    return path


def unsaturation(mol, path):
    labels = {}
    for k, (i, j) in enumerate(zip(path, path[1:]), 1):
        bond = mol.GetBondBetweenAtoms(i, j)
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            labels[k] = code(bond)
        elif bond.GetBondType() != Chem.BondType.SINGLE:
            raise Unclear("unsupported C-C bond")
    return {str(k): v for k, v in labels.items()}


def fatty(mol, name):
    head = find(mol, "[CX3](=O)[O;D1]")[0]
    path = chain(mol, head)
    if any(a.GetAtomicNum() not in (6, 8) for a in mol.GetAtoms()):
        raise Unclear("unsupported fatty-acid substituent")
    double_bonds = re.findall(r"(\d+)([EZ])", name)
    labels = dict(double_bonds)
    suffix = unique(re.findall(r"(di|tri|tetra|penta)eno", name.lower()))
    count = {"di": 2, "tri": 3, "tetra": 4, "penta": 5}[suffix]
    if len(double_bonds) != len(labels) or len(labels) != count:
        raise Unclear("missing or repeated double-bond locant")
    explicit = re.search(r"(?:octadeca|eicosa)-([\d,]+)-", name.lower())
    if explicit and sorted(explicit[1].split(",")) != sorted(labels):
        raise Unclear("two inconsistent locant lists")
    size = 18 if "octadeca" in name.lower() else 20
    expected = {"length": size, "bonds": labels}
    observed = {"length": len(path), "bonds": unsaturation(mol, path)}
    for prefix, query in (("hydroperoxy", "[CH]-[O]-[OH]"), ("hydroxy", "[CH]-[OH]")):
        expected[prefix] = sorted(map(int, re.findall(r"(\d+)-" + prefix, name, re.I)))
        observed[prefix] = sorted(path.index(row[0]) + 1 for row in
                                  mol.GetSubstructMatches(Chem.MolFromSmarts(query)))
    if "epoxy" in name.lower():
        expected["epoxy"] = dict(re.findall(r"(\d+)([RS])", name))
        if len(expected["epoxy"]) != 2:
            raise Unclear("two explicit epoxide positions required")
        ring = find(mol, "[CH]1O[CH]1")
        observed["epoxy"] = {str(path.index(i) + 1): code(mol.GetAtomWithIdx(i)) for i in (ring[0], ring[2])}
    elif re.search(r"\d+[RS]", name):
        raise Unclear("requires additional absolute centres")
    if not labels or sum(len(expected[x]) for x in ("hydroxy", "hydroperoxy")) != 1:
        raise Unclear("no explicit carbon locants")
    ox_count = sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms())
    if ox_count != 2 + 2 * len(observed["hydroperoxy"]) + len(observed["hydroxy"]) + int("epoxy" in observed):
        raise Unclear("unexpected oxygen functions")
    return check("fatty_acid_numbering", expected, observed)


def letter(mol, idx, order):
    atom = mol.GetAtomWithIdx(idx)
    if len(order) == 3:
        parity = face(atom, order)
    else:
        neighbors = [x.GetIdx() for x in atom.GetNeighbors()]
        if set(neighbors) != set(order) or len(order) != 4:
            raise Unclear("invalid ketose centre")
        tag = atom.GetChiralTag()
        if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            raise Unclear("unknown ketose configuration")
        perm = [neighbors.index(i) for i in order]
        parity = (-1) ** sum(x > y for k, x in enumerate(perm) for y in perm[k + 1:])
        parity *= 1 if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW else -1
    return "r" if parity == 1 else "l"


def projection(mol, path, positions):
    """Fischer left/right of polar arm, not a global CIP-to-D/L conversion."""
    letters = ""
    for k in positions:
        j = k - 1
        if not 0 < j < len(path) - 1:
            raise Unclear("sugar path incomplete for named positions")
        a = mol.GetAtomWithIdx(path[j])
        arms = [path[j - 1], path[j + 1]]
        third = unique(n.GetIdx() for n in a.GetNeighbors()
                       if n.GetIdx() not in arms and n.GetAtomicNum() in (7, 8))
        letters += letter(mol, path[j], arms + [third])
    return letters


def cycle(mol, size=6, keto=False, linked=False):
    """Number a cyclic sugar by its anomeric atom and the ring oxygen."""
    def matches():
        for ring in mol.GetRingInfo().AtomRings():
            if len(ring) != size or sorted(mol.GetAtomWithIdx(i).GetAtomicNum()
                                           for i in ring) != [6] * (size - 1) + [8]:
                continue
            oxygen = unique(i for i in ring if mol.GetAtomWithIdx(i).GetAtomicNum() == 8)
            for direction in (-1, 1):
                path = [ring[(ring.index(oxygen) + k * direction) % size] for k in range(1, size)]
                a = mol.GetAtomWithIdx(path[0])
                exo = [n for n in a.GetNeighbors() if n.GetIdx() not in ring]
                if sorted(n.GetAtomicNum() for n in exo) != ([6, 8] if keto else [8]):
                    continue
                ext = unique(n for n in exo if n.GetAtomicNum() == 8)
                if linked and ext.GetDegree() != 2:
                    continue
                arms = [oxygen, path[1], ext.GetIdx()]
                if keto:
                    arms.append(unique(n.GetIdx() for n in exo if n.GetAtomicNum() == 6))
                anomer = letter(mol, path[0], arms)
                path += [unique(n.GetIdx() for n in mol.GetAtomWithIdx(path[-1]).GetNeighbors()
                                if n.GetIdx() not in ring and n.GetAtomicNum() == 6)]
                nxt = [n.GetIdx() for n in mol.GetAtomWithIdx(path[-1]).GetNeighbors()
                       if n.GetAtomicNum() == 6 and n.GetIdx() not in path]
                if nxt:
                    path.append(unique(nxt))
                yield anomer, path, ext.GetIdx()
    return unique(matches())


def sugars(mol, text):
    def cyclic(label, slots, expected, anomer="", keto=False):
        arm, path, _ = cycle(mol, keto=keto)
        observed = projection(mol, path, slots)
        return check(label, anomer + expected, (arm if anomer else "") + observed)

    if text in ("a d-hexopyranose", "a d-aldose"):
        find(mol, "[OH][CH2][CH]1O[CH]([OH])[CH]([OH])[CH]([OH])[CH]1[OH]")
        return cyclic("aldohexose_C5", [5], "r")
    if (re.fullmatch(r"[dl]-glycero-d-?manno-heptopyranose 1-\(dihydrogen phosphate\)", text)
            or re.fullmatch(r"adenine 5'-\[3-\([dl]-glycero-d-manno-heptopyranosyl\) "
                            r"dihydrogen diphosphate\]", text)):
        # D-manno is C2..5, D/L-glycero C6.
        side = unique(re.findall(r"([dl])-glycero-d", text))
        return cyclic("aldoheptose_C2_6", range(2, 7), "llrr" + ("r" if side == "d" else "l"))
    if text == "gdp-l-fucose":
        find(mol, "[CH3][CH]1O[CH](OP)[CH]([OH])[CH]([OH])[CH]1[OH]")
        return cyclic("L_fucose_C2_5", range(2, 6), "lrrl")
    if text == "guanosine 5'-[3-(6-deoxy-beta-l-xylo-hexopyranosyl-4-ulose) dihydrogen diphosphate]":
        return cyclic("L_xylo_C1_2_3_5", [2, 3, 5], "lrl", "r")
    if text == "dtdp-4-amino-4,6-dideoxy-d-galactose":
        find(mol, "[CH3][CH]1O[CH](OP)[CH]([OH])[CH]([OH])[CH]1[N;D1]")
        return cyclic("amino_D_galactose_C2_5", range(2, 6), "rllr")
    if text == "cmp-3-deoxy-d-manno-octulosonate":
        find(mol, "[O;D1]C(=O)C1(OP)[CH2]C(O)C(O)C(C(O)CO)O1")
        return cyclic("Kdo_C4_7", range(3, 7), "llrr", keto=True)
    if text == "4-hydroxycinnamyl alcohol 4-beta-d-glucoside":
        return cyclic("beta_D_glucose_C1_5", range(2, 6), "rlrr", "l")
    if text == "2(alpha-d-mannosyl)-d-glycerate":
        find(mol, "[OH][CH2][CH]1O[CH](O[CH])[CH]([OH])[CH]([OH])[CH]1[OH]")
        arm, path, link = cycle(mol, linked=True)
        a, _, _, b, c, _, bridge = find(mol, "[CX3](=O)([O;D1])[CH]([CH2][OH])[O;D2]")
        if link != bridge:
            raise Unclear("mannose linkage not shown")
        return check("mannose_C1_5_glycerate_C2", "rllrr/r",
                     arm + projection(mol, path, range(2, 6)) + "/" + projection(mol, [a, b, c], [2]))
    if text == "alpha-d-aldosyl beta-d-fructoside":
        find(mol, "[OH][CH2]C1OC(OC2OC(CO)C(O)C(O)C2O)(CO)C(O)C1O")
        a, ald, bridge = cycle(mol, linked=True)
        b, fru, other = cycle(mol, size=5, keto=True, linked=True)
        if bridge != other:
            raise Unclear("anomeric linkage not shown")
        return check("aldose_C1_5_fructose_C2_5", "rr/llrr", a + projection(mol, ald, [5])
                     + "/" + b + projection(mol, fru, [2, 3, 4]))
    if text == "d-fructose 6-phosphate":
        a, _, b, _, c, _, d, _, e, f, _, _ = find(mol, "[CH2]([OH])C(=O)C(O)C(O)C[CH2]OP")
        return check("D_fructose_C3_5", "lrr", projection(mol, [a, b, c, d, e, f], [3, 4, 5]))
    if text == "2-dehydro-3-deoxy-d-galactonate 6-phosphate":
        a, _, _, b, _, c, d, _, e, _, f, _, _ = find(mol, "C(=O)([O;D1])C(=O)[CH2]C(O)C(O)[CH2]OP")
        return check("deoxy_D_galactonate_C4_5", "lr", projection(mol, [a, b, c, d, e, f], [4, 5]))
    if text == "6-phospho-n-acetyl-beta-d-muramate-(1->4)-n-acetyl-d-glucosamine":
        arm, path, link = cycle(mol, linked=True)
        end = cycle_by_oh(mol)
        if not mol.GetBondBetweenAtoms(link, end[3]):
            raise Unclear("glycan linkage not shown")
        return check("linked_glucosamines_C1_5_C2_5", "lrlrr/rlrr", arm +
                     projection(mol, path, range(2, 6)) + "/" + projection(mol, end, range(2, 6)))
    raise Unclear("no validated positional numbering")


def cycle_by_oh(mol):
    a, _, b, c, d, e, f, _ = find(mol, "[CH]1([OH])[CH][CH][CH][CH]([CH2])O1")
    return [a, b, c, d, e, f]



# The position grammar is intentionally narrow. Unsupported locants, omitted
# alkene geometries and optical signs cannot be interpreted as positive labels.
_GEOMETRY = r"\d+[ez](?:,\d+[ez])*"
_CHAIN = r"(?:octadeca|eicosa)"
_ACID = r"(?:di|tri|tetra|penta)eno(?:ate|ic acid)"
_FATTY = re.compile(
    rf"(?:\d+-hydroperoxy-\({_GEOMETRY}\)-{_CHAIN}|"
    rf"\({_GEOMETRY}\)-\d+-hydroperoxy{_CHAIN}(?:-\d+(?:,\d+)*-)?|"
    rf"\d+-hydroperoxy{_CHAIN}-{_GEOMETRY}-|"
    rf"\d+-hydroxy-\d+[rs],\d+[rs]-epoxy-{_GEOMETRY}-{_CHAIN}){_ACID}"
)
_RING = re.compile(r"(cis|trans)-3-\(3-carboxy(ethenyl|ethyl)\)-3,5-cyclohexadiene-1,2-diol")
_FUSED = re.compile(r"1,2-dihydroxy-1,2-dihydronaphthalene, \((cis|trans)\)-isomer")


def _relative(mol, text):
    if label := _RING.fullmatch(text):
        side = "C=C" if label[2] == "ethenyl" else "CC"
        find(mol, "[O;D1]C(=O)" + side + "C1=CC=CC([OH])C1[OH]")
        return diol(mol, label[1])
    if label := _FUSED.fullmatch(text):
        find(mol, "[OH]C1C=Cc2ccccc2C1[OH]")
        return diol(mol, label[1])
    raise Unclear("unknown ring descriptor")


def _absolute(mol, name):
    text = name.casefold()

    def absolute(rule, pattern, indices, expected):
        match = find(mol, pattern)
        return check(rule, expected, "".join(code(mol.GetAtomWithIdx(match[j])) for j in indices))

    # Fixed CIP ordering applies only to the explicit side chains below.
    if text == "glutamic acid, (d)-isomer":
        return absolute("D_glutamate_C2", "[N;D1][CH]([CH2][CH2]C(=O)[O;D1])C(=O)[O;D1]", [1], "R")
    if text == "alpha-hydroxyglutarate, (d)-isomer":
        return absolute("D_hydroxyglutarate_C2", "[OH][CH]([CH2][CH2]C(=O)[O;D1])C(=O)[O;D1]", [1], "R")
    if text == "4,5-dehydro-l-arginine":
        return absolute("L_amino_acid_C2", "[N;D1][CH](CC=CNC(=N)N)C(=O)O", [1], "S")
    if text == "n-(4-coumaroyl)-l-homoserine lactone":
        return absolute("L_homoserine_C2", "NC1CCOC1=O", [1], "S")
    if label := re.fullmatch(r"(?:a )?\(4([RS])\)-limonene-1,2-epoxide", name):
        return absolute("limonene_C4", "C=C(C)[CH]1CCC2(C)OC2C1", [3], label[1])
    if label := re.fullmatch(r"\(3([RS]),4([RS]),5([RS])\)-5-\(hydroxymethyl\)oxolane-2,3,4-triol", name):
        return absolute("oxolane_C3_4_5", "[O;R]1C(O)C(O)C(O)C1CO", [3, 5, 7], "".join(label.groups()))
    if label := re.fullmatch(r"25\(([RS])\)-[Tt]rihydroxycoprostanoyl-(?:coenzyme A|CoA)", name):
        return absolute("cholestane_C25", "SC(=O)[CH]([CH3])[CH2][CH2][CH2][CH](C)[C;R]", [3], label[1])
    if label := re.fullmatch(r"\(22([RS]),23([RS])\)-28-Homocastasterone(?: 22-O-sulfate)?", name):
        return absolute("sterol_C22_23", "[C;R][CH](C)[CH](O)[CH](O)[CH](CC)C(C)C", [3, 5],
                        "".join(label.groups()))
    if label := re.fullmatch(r"2,3-dihydroxypropyl \(2([RS])\)-3-\(hexadecanoyloxy\)-2-hydroxypropyl phosphate",
                             name):
        return absolute("acyl_glycerol_C2", "C(=O)O[CH2][CH]([OH])[CH2]OP", [4], label[1])
    if (name.startswith("{[(2R,3S,4R,5R)-5-(6-amino-9H-purin-9-yl)-3,4-dihydroxyoxolan-2-yl]methoxy}")
            and name.endswith("({[5-(1,2-dithiolan-3-yl)pentanoyl]oxy})phosphinic acid")):
        return absolute("oxolane_C2_3_4_5", "POCC1C(O)C(O)C(n)O1", [3, 4, 6, 8], "RSRR")
    if (name.startswith("(2R)-4-[({[(2R,3S,4R,5R)-5-(6-aminopurin-9-yl)-4-hydroxy-3-")
            and "3-hydroxytetracosa-6,9,12,15,18-pentaenoyl" in name
            and re.findall(r"\d+[RS]", name) == ["2R", "2R", "3S", "4R", "5R"]):
        ribose = absolute("oxolane_C2_3_4_5", "POCC1C(O)C(O)C(n)O1", [3, 4, 6, 8], "RSRR")
        acyl = find(mol, "SC(=O)[CH2][CH](O)")[1]
        path = chain(mol, acyl, include_all=False)
        tail = absolute("pantothenate_C2", "NC(=O)[CH](O)C(C)(C)COP", [3], "R")
        labels = dict(re.findall(r"(\d+)([EZ])", name))
        if set(labels) != {"6", "9", "12", "15", "18"}:
            raise Unclear("incomplete cofactor name")
        return check("CoA_ribose_pantothenate_acyl", [ribose["expected"], "R", 24, labels],
                     [ribose["observed"], tail["observed"], len(path), unsaturation(mol, path)])
    if name == ("[(1S,2R,10R,11S,14R,15S)-14-acetyl-14-hydroxy-2,15-dimethyltetracyclo"
                "[8.7.0.0²,⁷.0¹¹,¹⁵]heptadec-7-en-5-yl]oxidanesulfonic acid"):
        # Parent path 1..17; additional paths connect 2-7, 1-10, and 11-15.
        return absolute("tetracyclo_C1_2_10_11_14_15",
                        "C12C3(C)CCC(OS)CC3=CCC1C4CCC(C(=O)C)(O)C4(C)CC2",
                        [0, 1, 12, 13, 16, 21], "SRRSRS")
    raise Unclear("unsupported absolute label")



def _nucleoside(mol, text, sugar):
    """A compatible attached sugar is not enough if the nucleotide is inverted."""
    deoxy = text.startswith("dtdp-")
    pattern = "[CH]1([#7])[CH2]C[CH]([CH2])O1" if deoxy else "[CH]1([#7])[CH]C[CH]([CH2])O1"
    a, n, b, c, d, e, ox = find(mol, pattern)
    expected = "lrr" if deoxy else "lrrr"
    observed = letter(mol, a, [ox, b, n]) + projection(mol, [a, b, c, d, e], range(3 if deoxy else 2, 5))
    return check(sugar["rule"] + "_nucleoside", [sugar["expected"], expected], [sugar["observed"], observed])


@lru_cache(maxsize=8192)
def _family(name):
    text = name.casefold()
    if re.search(r"\([+-]\)", name):
        return "optical_rotation"
    if _RING.fullmatch(text) or _FUSED.fullmatch(text):
        return "ring"
    if _FATTY.fullmatch(text):
        return "fatty"
    if re.search(r"aldose|hexopyranose|glycero-d|gdp-l-fucose|guanosine|dtdp-|cmp-3-deoxy|"
                 r"4-beta-d-glucoside|mannosyl\)-d-glycerate|aldosyl beta-d-fructoside|"
                 r"fructose 6-phosphate|galactonate 6-phosphate|acetyl-beta-d-muramate", text):
        return "sugar"
    if re.search(r"glutamic acid, \(d\)|hydroxyglutarate, \(d\)|dehydro-l-arginine|homoserine lactone|"
                 r"limonene-1,2-epoxide|oxolane-2,3,4-triol|trihydroxycoprostanoyl|homocastasterone|"
                 r"dihydroxypropyl \(2[rs]\)-3-\(hexadecanoyloxy\)|dithiolan-3-yl|"
                 r"3-hydroxytetracosa|1s,2r,10r,11s,14r,15s", text):
        return "absolute"
    return "unsupported"


@lru_cache(maxsize=4096)
def _phosphate(original):
    mol = Chem.MolFromSmiles(original)
    if mol is not None:
        formula = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
        result = _acid(("", formula, Chem.GetFormalCharge(mol), original))
        if result:
            return result[0][-1]
    return ""


def _position(name, mol, family):
    text = name.casefold()
    if family == "ring":
        return _relative(mol, text)
    if family == "fatty":
        return fatty(mol, name)
    if family == "absolute":
        return _absolute(mol, name)
    sugar = sugars(mol, text)
    if text.startswith(("gdp-", "cmp-", "dtdp-", "adenine ", "guanosine ")):
        return _nucleoside(mol, text, sugar)
    return sugar


def _other_centres(original, rule):
    """A single side-chain label cannot justify an unspecified steroid core."""
    if rule not in {"sterol_C22_23", "cholestane_C25"}:
        return False
    mol = Chem.MolFromSmiles(original)
    allowed = set()
    if rule == "cholestane_C25":
        allowed.add(find(mol, "SC(=O)[CH]([CH3])[CH2][CH2][CH2][CH](C)[C;R]")[3])
    else:
        match = find(mol, "[C;R][CH](C)[CH](O)[CH](O)[CH](CC)C(C)C")
        allowed.update([match[3], match[5]])
    return any(s.specified != Chem.StereoSpecified.Specified
               and s.type == Chem.StereoType.Atom_Tetrahedral
               and mol.GetAtomWithIdx(s.centeredOn).GetAtomicNum() == 6
               and s.centeredOn not in allowed for s in Chem.FindPotentialStereo(mol))


def assess(name, original, graph):
    """Return status and JSON evidence. Undecidable positions are never vetoes.

    The caller must independently verify identities, equations, proton edits,
    authorities and topology. Only an R11 terminal phosphate normalization
    may change the original graph before checking its known stereo centres.
    """
    name = html.unescape(name or "").strip()
    family = _family(name)
    if family in {"unsupported", "optical_rotation"}:
        return "unresolved", dict(rule=family, reason="no validated positional descriptor")
    if not original or not graph:
        return "unresolved", dict(rule=family, reason="missing graph")
    try:
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(graph)
            if mol is None or len(Chem.GetMolFrags(mol)) != 1 or any(
                    a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons() or not a.GetAtomicNum()
                    for a in mol.GetAtoms()):
                raise Unclear("invalid or unsupported graph")
            if _incomplete(Chem.Mol(mol)):
                raise Unclear("incomplete stereochemistry")
            baseline = "original"
            if not refines(original, graph):
                normalized = _phosphate(original)
                if not normalized or not refines(normalized, graph):
                    raise Unclear("source refinement not verified")
                baseline = "terminal_phosphate"
            rdCIPLabeler.AssignCIPLabels(mol)
            detail = _position(name, mol, family)
        detail["reference"] = baseline
        status = detail.pop("state")
        if status == "compatible" and _other_centres(original, detail["rule"]):
            detail["reason"] = "unverified steroid or cofactor centres beyond named locants"
            status = "unresolved"
        return status, detail
    except Unclear as exc:
        return "unresolved", dict(rule=family, reason=str(exc))
