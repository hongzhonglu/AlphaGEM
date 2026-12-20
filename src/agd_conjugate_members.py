"""Read-only, whole-column membership for inverted O-conjugates.

The caller checks the published path. Here the two original Rhea audit rows
are compared at the supplied orientation only. The formal protonated form
is a graph witness, never a new chemical record or evidence of activity.
"""
from rdkit import Chem, rdBase

from . import agd_group_conjugate as transfer
from . import agd_shared_group as rooted


def _sites(mol, charge):
    """Terminal O-H or O- attached to carbon through one single bond."""
    for atom in mol.GetAtoms():
        if (atom.GetAtomicNum() == 8 and atom.GetDegree() == 1
                and atom.GetFormalCharge() == charge and atom.GetTotalNumHs() == 1 + charge
                and atom.GetNeighbors()[0].GetAtomicNum() == 6
                and atom.GetBonds()[0].GetBondType() == Chem.BondType.SINGLE):
            yield atom.GetIdx()


def _state(mol, site, charge):
    copy = Chem.RWMol(mol)
    if site is not None:
        oxygen = copy.GetAtomWithIdx(site)
        oxygen.SetNoImplicit(True)
        oxygen.SetFormalCharge(charge)
        oxygen.SetNumExplicitHs(1 + charge)
    if not Chem.SanitizeMol(copy, catchErrors=True):
        return copy


def _forward(acceptor, group, product, delta):
    """Find the unique protonation and attachment in the original atom order."""
    start = Chem.MolFromSmiles(acceptor)
    sites = _sites(start, -1) if delta else [None]
    for proton in sites:
        formal = _state(start, proton, 0)
        if formal is None:
            continue
        for link in _sites(formal, 0):
            fragment = Chem.RWMol(formal)
            fragment.GetAtomWithIdx(link).SetNumExplicitHs(0)
            fragment.AddBond(link, fragment.AddAtom(Chem.Atom(0)), Chem.BondType.SINGLE)
            if Chem.SanitizeMol(fragment, catchErrors=True):
                continue
            rest = Chem.MolToSmiles(fragment)
            if rooted._join(group, rest) == product:
                yield dict(link_o=link, protonated_o=proton, rooted=rest, original=acceptor,
                           formal=Chem.MolToSmiles(formal), restored_product=product)


def _reverse(acceptor, group, product, delta):
    """Cut only the drawn, stereospecific group. Never assume the ion site."""
    cut = rooted._cut(group, product)
    if not cut:
        return
    rest, bond = cut
    mol = Chem.RWMol(Chem.MolFromSmiles(rest))
    dummy, = [a for a in mol.GetAtoms() if not a.GetAtomicNum()]
    atom, = dummy.GetNeighbors()
    if (atom.GetAtomicNum() != 8 or atom.GetFormalCharge() or atom.GetTotalNumHs()
            or atom.GetDegree() != 2):
        return
    pos, link = dummy.GetIdx(), atom.GetIdx()
    mol.RemoveAtom(pos)
    link -= int(pos < link)
    formal = _state(mol, link, 0)
    if formal is None or link not in _sites(formal, 0):
        return
    sites = _sites(formal, 0) if delta else [None]
    matches = []
    for site in sites:
        original = _state(formal, site, -1)
        if original is not None and Chem.MolToSmiles(original) == acceptor:
            matches.append(site)
    if len(matches) == 1:
        return dict(cut=bond, rooted=rest, link_o=link, deprotonated_o=matches[0],
                    formal=Chem.MolToSmiles(formal), restored_acceptor=acceptor)


def _donor(donor, leaving, group):
    """Match the identical group at the donor with just its attachment inverted."""
    mol = Chem.MolFromSmiles(group)
    caps = [a for a in mol.GetAtoms() if not a.GetAtomicNum()]
    if (len(caps) != 1 or caps[0].GetDegree() != 1
            or caps[0].GetBonds()[0].GetBondType() != Chem.BondType.SINGLE
            or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons()
                   for a in mol.GetAtoms())):
        return
    pivot = caps[0].GetNeighbors()[0]
    if pivot.GetAtomicNum() != 6 or pivot.GetChiralTag() not in {
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW}:
        return
    pivot.InvertChirality()
    inverted = Chem.MolToSmiles(mol)
    if inverted != group:
        proof = transfer._detach(donor, leaving, inverted)
        if proof and proof["attached_atom"] == "O" and proof["release"]["mode"] == "exact":
            return proof


def _column(db, row, sign):
    for item in row["participants"]:
        q = item["signed_coefficient"]
        if (str(q) not in {"-1", "1"} or str(item["coefficient"]) != "1"
                or item["side"] != ("left" if str(q) == "-1" else "right")):
            return
    column = transfer._read(db, row, sign)
    if column and len({v["graph"] for v in column.values()}) == len(column):
        return column


def _compare(parent, child, sign):
    if not parent or not child or any(v["variable"] for v in child.values()):
        return
    variable = {k for k, v in parent.items() if v["variable"]}
    protons = [k for k, v in parent.items() if v["graph"] == "[H+]"]
    if len(variable) != 2 or len(protons) != 1:
        return
    proton, = protons
    fixed = parent.keys() - variable - {proton}
    members = child.keys() - fixed - {proton}
    if (parent[proton]["q"] != 1 or parent.keys() & members or len(members) != 2
            or any(child.get(k) != parent[k] for k in fixed)
            or (proton in child and child[proton] != parent[proton])
            or any(v["graph"] == "[H+]" for k, v in child.items() if k != proton)
            or any({col[k]["q"] for k in ids} != {-1, 1} for col, ids in
                   ((parent, fixed), (parent, variable), (child, members)))):
        return
    donor, leaving = sorted(fixed, key=lambda k: parent[k]["q"])
    rh, rg = sorted(variable, key=lambda k: parent[k]["q"])
    a, b = sorted(members, key=lambda k: child[k]["q"])
    delta = int(proton not in child)
    if (parent[rh]["graph"] != "*[H]" or parent[rh]["charge"] or parent[rg]["charge"] != -1
            or parent[donor]["charge"] != parent[leaving]["charge"]
            or child[b]["charge"] != child[a]["charge"] + delta - 1):
        return
    group = parent[rg]["graph"]
    left = _donor(parent[donor]["graph"], parent[leaving]["graph"], group)
    if not left:
        return
    args = child[a]["graph"], group, child[b]["graph"], delta
    reverse = _reverse(*args)
    if not reverse:
        return
    hits = list(_forward(*args))
    if len(hits) != 1:
        return
    forward, = hits
    same = forward["link_o"] == forward["protonated_o"]
    if (same != (reverse["link_o"] == reverse["deprotonated_o"])
            or any(forward[k] != reverse[k] for k in ("rooted", "formal"))):
        return
    mode = "direct_RH" if not delta else "attached_O_minus" if same else "remote_O_minus"
    return dict(mode=mode, scope="chemical_class_only", direction_sign=sign,
                acceptor_class=rh, conjugate_class=rg, donor=donor, leaving=leaving,
                acceptor=a, product=b, proton=proton, parent_protons=1, child_protons=1-delta,
                formal_acceptor_h_delta=delta, formal_acceptor_charge_delta=delta,
                signed_delta=-delta, parent_column=parent, aligned_child_column=child,
                donor_cut=left, forward=forward, reverse=reverse, group=group,
                atom_order="zero-based: forward original; reverse rooted after dummy removal; cut on product")


def check(db, outer, inner, sign):
    """Return a bidirectional chemical witness or None, never try the opposite sign."""
    if (type(sign) is not int or sign not in (-1, 1) or outer["complete_structure"]
            or not inner["complete_structure"] or len(outer["participants"]) != 5
            or len(inner["participants"]) not in (4, 5) or inner.get("chemistry_issues")
            or set(outer.get("chemistry_issues", ())) - {
                "missing_or_unsupported_composition", "nonconcrete_participant"}):
        return
    with rdBase.BlockLogs():
        return _compare(_column(db, outer, 1), _column(db, inner, sign), sign)
