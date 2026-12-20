"""Chemical checks for signed, already-authenticated direct Rhea subclass edges.

No EC decision is made here. The caller supplies the _edges proof and handles
publisher scope. A class member is accepted only after exact graph replay.
"""
from collections import Counter
from fractions import Fraction

from rdkit import Chem, rdBase

from . import agd_direct_scope as direct
from .agd_formula_join import balance


_HALOGENS = (9, 17, 35, 53)
# Each fingerprint covers the whole generic column including fixed terms.
# A star alone does not identify an X site or give permission to pool R groups.
_HYDROLYSIS = (("O", "H2O", 0, -1), ("[H+]", "H", 1, 1), ("[*-]", "X", -1, 1))
_ACETATE = _HYDROLYSIS + (("*CC(=O)[O-]", "C2H2O2X", -1, -1), ("O=C([O-])CO", "C2H3O3", -1, 1))
_ALKANE = _HYDROLYSIS + (("*C*", "CH2RX", 0, -1), ("*CO", "CH3OR", 0, 1))
_DIPEPTIDE = (("O", "H2O", 0, -1),
              ("*[C@H]([NH3+])C(=O)N[C@@H](*)C(=O)[O-]", "C4H6N2O3R2", 0, -1),
              ("*[C@H]([NH3+])C(=O)[O-]", "C2H4NO2R", 0, 2))


def _read(db, record, sign, generic):
    slots = []
    for slot in record["participants"]:
        mid = slot["accession"]
        if (slot.get("location") or not mid.startswith("CHEBI:") or not slot.get("formula")
                or not slot.get("signed_coefficient") or slot["side"] not in ("left", "right")):
            return
        data = direct._material(db, "Rhea", mid)
        raw, key, f, z = (data[k] for k in ("smiles", "inchikey", "formula", "charge"))
        if (not raw or f != slot["formula"] or str(z) != slot.get("charge")
                or key != (slot.get("inchikey") or "")):
            return
        q = Fraction(slot["signed_coefficient"])
        if (q.denominator != 1 or not q or Fraction(slot["coefficient"]) != abs(q)
                or (slot["side"] == "left") != (q < 0)):
            return
        if "*" in raw and generic and not key:
            mol = Chem.MolFromSmiles(raw)
            graph = Chem.MolToSmiles(mol) if mol and Chem.GetFormalCharge(mol) == z else None
        else:
            graph = direct._strict(raw, f, z, key) if key else None
        if not graph:
            return
        slots.append(dict(mid=mid, graph=graph, formula=f, charge=z, q=sign * int(q)))
    if not slots or len({s["graph"] for s in slots}) != len(slots) or len({s["mid"] for s in slots}) != len(slots):
        return
    if not generic and balance([(s["formula"], s["charge"], s["q"]) for s in slots]):
        return
    return slots


def _shape(rows):
    return Counter((t["graph"], t["formula"], t["charge"], t["q"]) for t in rows)


def _replace(mol, site, number):
    out = Chem.RWMol(mol)
    out.ReplaceAtom(site, Chem.Atom(number))
    if not Chem.SanitizeMol(out, catchErrors=True):
        return Chem.MolToSmiles(out)


def _halo(rows, family):
    # Exchange the actual neutral terminal X for OH; all other atoms, including
    # any other covalently bound halogens, must survive on the same graph.
    anions = [t for t in rows if t["q"] == 1 and t["graph"] in ("[F-]", "[Cl-]", "[Br-]", "[I-]")]
    left = [t for t in rows if t["q"] == -1 and t["graph"] != "O"]
    right = [t for t in rows if t["q"] == 1 and t["graph"] != "[H+]" and t not in anions]
    if len(rows) != 5 or len(anions) != 1 or len(left) != 1 or len(right) != 1:
        return
    x, start, end = anions[0], left[0], right[0]
    element = Chem.MolFromSmiles(x["graph"]).GetAtomWithIdx(0)
    z = element.GetAtomicNum()
    mol = Chem.MolFromSmiles(start["graph"])
    if family == "haloalkane" and any(
            a.GetAtomicNum() not in _HALOGENS and (a.GetAtomicNum() != 6 or a.IsInRing()
            or a.GetHybridization() != Chem.HybridizationType.SP3) for a in mol.GetAtoms()):
        return
    sites = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != z or atom.GetDegree() != 1 or atom.GetFormalCharge():
            continue
        c, = atom.GetNeighbors()
        if (c.GetAtomicNum() != 6 or c.GetFormalCharge() or c.GetHybridization() != Chem.HybridizationType.SP3
                or c.GetTotalNumHs() not in (2, 3)
                or any(a.GetAtomicNum() != 6 for a in c.GetNeighbors() if a.GetIdx() != atom.GetIdx())):
            continue
        i = atom.GetIdx()
        if family == "haloacetate" and _replace(mol, i, 0) != "*CC(=O)[O-]":
            continue
        if _replace(mol, i, 8) == end["graph"]:
            sites.append([i, c.GetIdx()])
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=True)
    if len({ranks[i] for i, _ in sites}) != 1:
        return
    product = Chem.MolFromSmiles(end["graph"])
    back = [a.GetIdx() for a in product.GetAtoms() if a.GetAtomicNum() == 8 and a.GetDegree() == 1
            and a.GetTotalNumHs() == 1 and not a.GetFormalCharge()
            and _replace(product, a.GetIdx(), z) == start["graph"]]
    if len(back) != 1:
        return
    methyl = mol.GetAtomWithIdx(sites[0][1]).GetTotalNumHs() == 3
    return dict(family=family, halogen=element.GetSymbol(), halide=x["mid"], organic=start["mid"],
                hydroxyl=end["mid"], equivalent_x_sites=sites, reverse_oxygen=back[0],
                methyl_limit_r_is_h=methyl, retained_halogen_count=sum(
                    a.GetAtomicNum() in _HALOGENS for a in product.GetAtoms()))


_L_ALPHA = Chem.MolFromSmarts("[NH3+;D1]-[C@@H](-[#6])-[C;D3](=[O;D1])-[O-;D1]")
_BACKBONE = Chem.MolFromSmarts(
    "[NH3+;D1]-[C;X4]-[C;D3](=[O;D1])-[N;D2;H1;+0]-[C;X4]-[C;D3](=[O;D1])-[O-;D1]")
_PEPTIDE = Chem.MolFromSmarts("[N]-[C;X4]-C(=O)-[N]-[C;X4]-C(=O)")
_GLY = "[NH3+]CC(=O)[O-]"


def _alpha(mol):
    if Chem.MolToSmiles(mol) == _GLY:
        n, _, c, _, o = mol.GetSubstructMatch(Chem.MolFromSmarts("[NH3+]-[CH2]-C(=O)[O-]"))
        return n, c, o, "achiral_glycine_r_is_h"
    matches = mol.GetSubstructMatches(_L_ALPHA, useChirality=True)
    if len(matches) == 1:
        n, _, _, c, _, o = matches[0]
        return n, c, o, "L_alpha_geometry"


def _join(first, second):
    """Rebuild the original amide independently from the two free monomers."""
    a, b = (Chem.MolFromSmiles(t["graph"]) for t in (first, second))
    left, right = _alpha(a), _alpha(b)
    if not left or not right:
        return
    _, c, o, first_geometry = left
    n = a.GetNumAtoms() + right[0]
    joined = Chem.RWMol(Chem.CombineMols(a, b))
    nitrogen = joined.GetAtomWithIdx(n)
    nitrogen.SetFormalCharge(0)
    nitrogen.SetNumExplicitHs(1)
    joined.AddBond(c, n, Chem.BondType.SINGLE)
    joined.RemoveAtom(o)
    if not Chem.SanitizeMol(joined, catchErrors=True):
        return Chem.MolToSmiles(joined), [first_geometry, right[3]]


def _dipeptide(rows):
    substrate = [t for t in rows if t["q"] < 0 and t["graph"] != "O"]
    products = [t for t in rows if t["q"] > 0]
    if (len(substrate) != 1 or substrate[0]["q"] != -1 or sum(t["q"] for t in products) != 2):
        return
    mol = Chem.MolFromSmiles(substrate[0]["graph"])
    cuts = mol.GetSubstructMatches(_BACKBONE)
    if len(cuts) != 1 or len(mol.GetSubstructMatches(_PEPTIDE)) != 1:
        return
    _, _, c, _, n, *_ = cuts[0]
    cut = Chem.RWMol(mol)
    cut.RemoveBond(c, n)
    nitrogen = cut.GetAtomWithIdx(n)
    nitrogen.SetFormalCharge(1)
    nitrogen.SetNumExplicitHs(3)
    oxygen = Chem.Atom(8)
    oxygen.SetFormalCharge(-1)
    cut.AddBond(c, cut.AddAtom(oxygen), Chem.BondType.SINGLE)
    if Chem.SanitizeMol(cut, catchErrors=True):
        return
    indices = []
    fragments = Chem.GetMolFrags(cut, asMols=True, fragsMolAtomMapping=indices)
    if len(fragments) != 2:
        return
    # Sort by the actual N-terminal residue, never by the product names or IDs.
    order = sorted(range(2), key=lambda i: c not in indices[i])
    drawings = [Chem.MolToSmiles(fragments[i]) for i in order]
    if Counter(drawings) != Counter({t["graph"]: t["q"] for t in products}):
        return
    members = {t["graph"]: t for t in products}
    pair = [members[g] for g in drawings]
    reverse = _join(*pair)
    if not reverse or reverse[0] != substrate[0]["graph"]:
        return
    return dict(family="L_dipeptide", peptide=substrate[0]["mid"], cut=[c, n],
                ordered_members=[t["mid"] for t in pair], geometry=reverse[1],
                multiplicity={t["mid"]: t["q"] for t in products})


def check(db, outer, inner, sign):
    """Return only a serializable chemical proof or None; never infer an EC."""
    if (sign not in (-1, 1) or not inner.get("complete_structure")
            or any(r["rhea_status"] != "Approved" or r["source_transport"] or r["known_source_locations"]
                   or r["source_parse_issues"] or not r["source_balance"] for r in (outer, inner))
            or inner.get("chemistry_issues") != []
            or set(outer.get("chemistry_issues", ["absent"])) - {
                "missing_or_unsupported_composition", "nonconcrete_participant"}):
        return
    if not {"X", "C4H6N2O3R2"} & {t.get("formula") for t in outer["participants"]}:
        return
    with rdBase.BlockLogs():
        template = _read(db, outer, 1, True)
        if not template:
            return
        shapes = (("haloacetate", _ACETATE), ("haloalkane", _ALKANE), ("L_dipeptide", _DIPEPTIDE))
        family = next((name for name, pattern in shapes if Counter(pattern) == _shape(template)), None)
        if not family:
            return
        rows = _read(db, inner, sign, False)
        fixed = [t for t in template if "*" not in t["graph"]]
        if not rows or not all(t in rows for t in fixed):
            return
        proof = _dipeptide(rows) if family == "L_dipeptide" else _halo(rows, family)
        if proof:
            return dict(proof, sign=sign, fixed=fixed, template=template, terms=rows,
                        balanced=True, graph_replay="both_directions")
