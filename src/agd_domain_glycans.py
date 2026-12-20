"""Positional and shared-graph checks on archived glycan drawings, not EC evidence."""
from fractions import Fraction
from functools import lru_cache
import re

from rdkit import Chem

from .agd_expand_stereo import refines
from .agd_position_rules import Unclear, check, letter, projection, unique
from .agd_replay_descriptors import _incomplete


_NAMES = {
    "undecaprenyl-phosphate-4-amino-4-deoxy-l-arabinose": "ara",
    "undecaprenyl-diphospho-n-acetylglucosamine-n-acetylmannosaminuronate": "di",
    "undecaprenyl-diphospho-n-acetylglucosamine-n-acetylmannosaminuronate-"
    "n-acetamido-4,6-dideoxy-d-galactose": "tri",
}

# Map numbers are local query labels, never indices of atoms in the database.
# Units of ten: C1..Cn, exocyclic O at C1 (7), ring oxygen (8).
_TAIL = "[CH2][CH]=C([CH3])[CH2]" * 10 + "[CH2][CH]=C([CH3])[CH3]"
_FUC = "[CH:21]3[O:28][CH:25]([CH3:26])[CH:24](NC(=O)C)[CH:23]([OH])[CH:22]3[OH]"
_MAN = "[CH:11]2[O:18][CH:15]([C:16](=O)[O-])[CH:14]({})[CH:13]([OH])[CH:12]2NC(=O)C"
_GLC = ("[CH:1]1([O:7]P(=O)([O-])OP(=O)([O-])O" + _TAIL + ")"
        "[O:8][CH:5]([CH2:6][OH])[CH:4]([O:17]{})[CH:3]([OH])[CH:2]1NC(=O)C")
_PATTERNS = {
    "ara": ("[CH:1]1([O:7]P(=O)([O-])O" + _TAIL + ")"
            "[O:8][CH2:5][CH:4]([NH3+])[CH:3]([OH])[CH:2]1[OH]"),
    "di": _GLC.format(_MAN.format("[OH]")),
    "tri": _GLC.format(_MAN.format("[O:27]" + _FUC)),
    "donor": "P[O:27]" + _FUC,
}
_EXPECTED = {"ara": ["rll"], "di": ["rlrr", "llrr"], "tri": ["rlrr", "llrr", "rllr"]}


def _kind(name):
    return _NAMES.get(re.sub(r"[- ]+", "-", (name or "").casefold().strip()))


@lru_cache(None)
def _query(kind):
    return Chem.MolFromSmarts(_PATTERNS[kind])


def _parse(graph):
    mol = Chem.MolFromSmiles(graph) if graph else None
    if (not mol or len(Chem.GetMolFrags(mol)) != 1 or _incomplete(Chem.Mol(mol))
            or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                   for a in mol.GetAtoms())):
        raise Unclear("missing complete single-molecule graph")
    return mol


def _labels(mol, kind):
    query = _query(kind)
    if kind != "donor" and (mol.GetNumAtoms() != query.GetNumAtoms()
                            or mol.GetNumBonds() != query.GetNumBonds()):
        raise Unclear("unexpected substitution or carrier length")
    hit = unique(mol.GetSubstructMatches(query))
    return {a.GetAtomMapNum(): hit[a.GetIdx()] for a in query.GetAtoms() if a.GetAtomMapNum()}


def _ring(mol, labels, offset, length):
    path = [labels[offset + n] for n in range(1, length + 1)]
    face = letter(mol, path[0], [labels[offset + 8], path[1], labels[offset + 7]])
    return face, projection(mol, path, range(2, length))


def glycan(name, graph, original):
    """Check the stated D/L series and attachment sites; no inference of anomer."""
    kind = _kind(name)
    if not kind:
        raise Unclear("unsupported positional description")
    mol = _parse(graph)
    if not original or Chem.MolFromSmiles(original) is None or not refines(original, graph):
        raise Unclear("original graph not recovered")
    labels = _labels(mol, kind)
    expected = _EXPECTED[kind]
    rings = [_ring(mol, labels, 10 * i, len(series) + 2) for i, series in enumerate(expected)]
    result = check("undecaprenyl_" + kind, expected, [v for _, v in rings])
    result["anomeric_faces"] = [face for face, _ in rings]
    return result


def _core(mol, kind):
    """Read the complete retained component after cutting just the terminal C1-O bond."""
    labels = _labels(mol, kind)
    sugar = _ring(mol, labels, 20, 6)
    c1, oxygen = labels[21], labels[27]
    cut = Chem.RWMol(mol)
    cut.RemoveBond(c1, oxygen)
    if kind == "donor":
        # Compare the released phosphate as the archived anion, not as a radical.
        cut.GetAtomWithIdx(oxygen).SetFormalCharge(-1)
    fragments = Chem.GetMolFrags(cut)
    if len(fragments) != 2:
        raise Unclear("terminal glycoside not separated")
    retained = unique(fragment for fragment in fragments if oxygen in fragment)
    return sugar, Chem.MolFragmentToSmiles(cut, list(retained), isomericSmiles=True)


def _same_unit(slots, specs, targets):
    data = []
    for slot in slots:
        mid = slot["mid"]
        if slot["target"] != targets[mid]:
            raise Unclear("inconsistent target")
        name, _, _, original = specs[mid]
        graph = specs[targets[mid]][3]
        kind = _kind(name)
        if kind and glycan(name, graph, original)["state"] != "compatible":
            raise Unclear("sugar projection conflict")
        data.append((kind, Fraction(slot["coefficient"]), slot["role"], _parse(graph)))
    if not all(q for _, q, _, _ in data):
        raise Unclear("zero coefficient")
    if len(data) == 2:
        (a, x, left, before), (b, y, right, after) = data
        if not a or a != b or left == right or x != -y:
            raise Unclear("not a one-to-one compartment change")
        return check("identical_transport_graph", Chem.MolToSmiles(before), Chem.MolToSmiles(after))
    if (len(data) != 4 or {kind for kind, *_ in data} != {"di", "tri", None}
            or len({site for _, _, site, _ in data}) != 1):
        raise Unclear("unsupported_carrier_pair")
    q, tri = unique((q, mol) for k, q, _, mol in data if k == "tri")
    di = unique(mol for k, amount, _, mol in data if k == "di" and amount == -q)
    donor = unique(mol for k, amount, _, mol in data if k is None and amount == -q)
    nucleotide = unique(mol for k, amount, _, mol in data if k is None and amount == q)
    head, retained = _core(tri, "tri")
    transferred, released = _core(donor, "donor")
    return check("retained_glycan_and_nucleotide",
                 [Chem.MolToSmiles(di), Chem.MolToSmiles(nucleotide), list(transferred)],
                 [retained, released, list(head)])


def pair_check(info, specs, targets):
    """A local member is insufficient if its counterpart cannot be verified."""
    mids = {row.get("mid") for row in info.get("slots", ())}
    known = (mids | set(targets) | set(info.get("issues", ()))) & specs.keys()
    if not any(_kind(specs[m][0]) for m in known):
        return {}
    try:
        if mids != targets.keys() or not set(info.get("issues", ())) <= mids:
            raise Unclear("incomplete carrier alignment")
        return _same_unit(info["slots"], specs, targets)
    except (Unclear, KeyError, ZeroDivisionError, ValueError) as exc:
        return dict(rule="glycan_pair", state="conflict", reason=str(exc))
