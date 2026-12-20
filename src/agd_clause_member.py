"""Class membership of two phosphate chemistries, not inheritance of an EC.

Every parent must be the primary KEGG clause and reverse-linked to this child.
Check the chemistry on the published drawing; only a proven whole-column
protonation replay can carry that result to a differently charged AGD graph.
"""
from fractions import Fraction
import re

from rdkit import Chem

from . import agd_clause_class as classes, agd_clause_graph as columns
from .agd_position_rules import Unclear, cycle, projection
from .agd_reconcile_stereo import _graph


_TRANSFER = "ATP + nucleoside diphosphate = ADP + nucleoside triphosphate"
_HYDROLYSIS = "ADP-sugar + H2O = AMP + alpha-D-aldose 1-phosphate"
_SUGARS = {
    "ribonucleoside": "[C@H]([OH])",
    "2'-deoxyribonucleoside": "[CH2]",
}
_ADENOSINE = Chem.MolToSmiles(Chem.MolFromSmiles("Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O"))
_BASES = [Chem.MolFromSmarts(s) for s in ("n1cnccc1", "n1cnc2cncnc12")]


def _parent(ec, h):
    """Check both BRITE paths, not just a flattened ALL_REAC or the word 'child'."""
    if (h.get("relation") != "child" or h.get("role") != "child" or h.get("issue") != ""
            or h.get("ec") != ec or not re.fullmatch(r"\d+(?:\.\d+){3}", ec)):
        return None
    code, parent = h.get("code"), h.get("parent")
    if not code or not parent or code == parent or h.get("bases") != [parent]:
        return None
    brite, paths = h.get("brite", ()), h.get("iubmb", ())
    if (len(brite) != 1 or len(paths) != 1 or brite[0][:1] != ["br08201"]
            or brite[0][-2:] != [ec, code] or paths[0][:1] != ["br08202"]
            or paths[0][-3:] != [ec, parent, code]):
        return None
    bases, children, _ = classes._listing(h["all_reac"])
    if bases != [parent] or code not in children:
        return None
    clauses = classes._clauses(h["reaction"])
    if set(clauses) != {parent} or clauses[parent][0] != "main":
        return None
    return clauses[parent][1].removesuffix(f" [RN:{parent}]")


def _cut(mol, p, o):
    """Hydrolyse exactly one specified P-O bond for graph comparison only."""
    copy = Chem.RWMol(mol)
    copy.RemoveBond(p, o)
    copy.AddBond(p, copy.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
    return sorted(Chem.MolToSmiles(m) for m in Chem.GetMolFrags(copy, asMols=True))


def _nucleotide(mol):
    """Recover an intact beta-D nucleoside and its entire linear 5' phosphate chain."""
    n = sum(a.GetAtomicNum() == 15 for a in mol.GetAtoms())
    if n not in (1, 2, 3):
        return None
    phosphate = Chem.MolToSmiles(Chem.MolFromSmiles("O" + "P(=O)(O)O" * n))
    for kind, second in _SUGARS.items():
        query = Chem.MolFromSmarts(
            "P-[O;D2]-[CH2][C@H]1O[C@@H]([n;R])" + second + "[C@@H]1[OH]")
        hits = mol.GetSubstructMatches(query, useChirality=True)
        if len(hits) != 1:
            continue
        p, o, c5, _, _, _, base, *_ = hits[0]
        if not any(base == match[0] for motif in _BASES
                   for match in mol.GetSubstructMatches(motif, uniquify=False)):
            continue
        parts = _cut(mol, p, o)
        if len(parts) == 2 and phosphate in parts:
            parts.remove(phosphate)
            return dict(kind=kind, length=n, core=parts[0], attachment=[p, o, c5])
    return None


def _transfer(rows, statements, info):
    parsed = {}
    for mid, (mol, _) in rows.items():
        value = _nucleotide(mol)
        if not value or value["length"] not in (2, 3):
            return "not_linear_5_prime_nucleotide"
        parsed[mid] = value
    info["fragments"] = parsed
    roles = {}
    for mid, item in parsed.items():
        key = item["core"] == _ADENOSINE, item["length"]
        if key in roles:
            return "ambiguous_nucleotide_roles"
        roles[key] = mid
    donor, spent = roles[True, 3], roles[True, 2]
    before, after = roles[False, 2], roles[False, 3]
    if parsed[before]["core"] != parsed[after]["core"]:
        return "nucleoside_not_conserved"
    scale = rows[donor][1]
    if any(rows[m][1] != -scale for m in (spent, after)) or rows[before][1] != scale:
        return "incompatible_transfer_sides"
    kind = parsed[before]["kind"]
    clause = f"a {kind} 5'-diphosphate + ATP = a {kind} 5'-triphosphate + ADP"
    if clause not in statements:
        return "no_matching_nucleoside_clause"
    info.update(statement=clause, phosphate_position="5'", donor=donor, donor_product=spent,
                acceptor=before, acceptor_product=after, orientation=int(-scale))
    return "registered"


def _aldose(mol):
    """Require a cyclic alpha-D aldopentose or aldohexose linked through C1."""
    for size in (5, 6):
        try:
            arm, path, oxygen = cycle(mol, size=size, linked=True)
            if (len(path) != size or arm != "r" or projection(mol, path, [size - 1]) != "r"
                    or not any(n.GetAtomicNum() == 15 for n in mol.GetAtomWithIdx(oxygen).GetNeighbors())):
                continue
            head = "P(=O)([OH])([OH])-O-[CH]1O[CH]([CH2][OH])"
            pattern = Chem.MolFromSmarts(head + "[CH]([OH])" * (size - 4) + "[CH]1[OH]")
            if mol.GetNumAtoms() == pattern.GetNumAtoms() and mol.HasSubstructMatch(pattern):
                return dict(ring=size, carbon=path[0], oxygen=oxygen, anomer="alpha", series="D")
        except Unclear:
            continue
    return None


def _hydrolysis(rows, statements, info):
    if _HYDROLYSIS not in statements:
        return "no_matching_aldose_clause"
    graphs = {m: Chem.MolToSmiles(mol) for m, (mol, _) in rows.items()}
    water = [m for m, g in graphs.items() if g == "O"]
    if len(water) != 1:
        return "missing_hydrolysis_water"
    scale = rows[water[0]][1]
    substrate, = [m for m, (_, q) in rows.items() if m != water[0] and q == scale]
    products = [m for m, (_, q) in rows.items() if q == -scale]
    amp = [m for m in products if (part := _nucleotide(rows[m][0]))
           and part["length"] == 1 and part["core"] == _ADENOSINE]
    if len(amp) != 1:
        return "no_adenosine_5_prime_monophosphate"
    sugar, = [m for m in products if m not in amp]
    configuration = _aldose(rows[sugar][0])
    if not configuration:
        return "not_alpha_d_aldose_1_phosphate"
    mol = rows[substrate][0]
    bridges = mol.GetSubstructMatches(Chem.MolFromSmarts("P-[O;D2]-P"))
    if len(bridges) != 1:
        return "missing_unique_diphosphate"
    p, o, _ = bridges[0]
    parts = _cut(mol, p, o)
    expected = sorted(graphs[m] for m in products)
    info.update(statement=_HYDROLYSIS, substrate=substrate, water=water[0], amp=amp[0], sugar=sugar,
                cleavage=[p, o], hydrolysed=parts, observed=expected, product_configuration=configuration,
                orientation=int(-scale))
    if parts != expected:
        return "sugar_phosphate_linkage_not_conserved"
    return "registered"


def _acid(graph):
    """Compare localized phosphate drawings in the same protonation state."""
    mol = Chem.MolFromSmiles(graph)
    for oxygen, _ in mol.GetSubstructMatches(Chem.MolFromSmarts("[O-;D1]-P")):
        atom = mol.GetAtomWithIdx(oxygen)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(1)
    Chem.SanitizeMol(mol)
    return mol


def decide(ec, statements, source, target, hierarchy):
    """Test one already aligned KEGG child against an ENZYME catalytic clause."""
    info = dict(ec=ec, parent=hierarchy.get("parent"), child=hierarchy.get("code"))
    try:
        reaction = _parent(ec, hierarchy)
    except (KeyError, TypeError, ValueError):
        reaction = None
    if not reaction:
        return "unverified_class_hierarchy", info
    rule = {_TRANSFER: _transfer, _HYDROLYSIS: _hydrolysis}.get(reaction)
    if not rule:
        return "unsupported_parent_chemistry", info
    info["parent_clause"] = reaction
    if any("reactions" in t and hierarchy["code"] not in t["reactions"] for t in source):
        return "unlinked_source_compound", info
    if any(t.get("issue") or not _graph(t["graph"], t["formula"], t["charge"])
           for terms in (source, target) for t in terms):
        return "unverified_molecule", info
    proof = columns.align(source, target, columns.published_slot)
    if not proof:
        return "different_complete_column", info
    rows = {t["mid"]: (_acid(t["graph"]), Fraction(t["q"])) for t in source if t["graph"] != "[H+]"}
    if sorted(q for _, q in rows.values()) != [-1, -1, 1, 1]:
        return "incompatible_member_stoichiometry", info
    info["scale"] = proof["scale"]
    decision = rule(rows, statements, info)
    if decision == "registered":
        info["basis"] = "verified_class_member"
    return decision, info
