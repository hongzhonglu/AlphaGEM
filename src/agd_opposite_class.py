"""Read-only diagnostic for edges from agd_parent_evidence._edges.

The original four RDF links and sign remain authoritative as source records.
A chemical fit in the opposite orientation never grants a direction or a label.
"""
from rdkit import Chem, rdBase

from . import agd_shared_group as shared


_SUGARS = {
    "*[C@@H]1O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]1O": ("ribo", -1),
    "*[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O": ("ribo", 1),
    "*[C@H]1C[C@H](O)[C@@H](CO)O1": ("deoxyribo", -1),
    "*[C@H]1C[C@H](O)[C@@H](COP(=O)([O-])[O-])O1": ("deoxyribo", 1),
}
_STEROIDS = {
    "*C1CCC2C3CCC4C[C@H](O)CCC4(C)C3CCC12C": "3alpha",
    "*C1CCC2C3CCC4C[C@@H](O)CCC4(C)C3CCC12C": "3beta",
}
_OXO = "*C1CCC2C3CCC4CC(=O)CCC4(C)C3CCC12C"


def _edit_heterocycle(source, target):
    """Exactly one local [OH]-c:n <=> O=c:[nH]; no mobile H elsewhere."""
    found = []
    for enol, smarts in ((True, "[OH;D1;+0]-[c;+0]:[nH0;D2;+0]"),
                         (False, "[OH0;D1;+0]=[c;+0]:[nH;D2;+0]")):
        for o, c, n in source.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            mol = Chem.Mol(source)
            for site, h in ((o, int(not enol)), (n, int(enol))):
                atom = mol.GetAtomWithIdx(site)
                atom.SetNoImplicit(True)
                atom.SetNumExplicitHs(h)
            mol.GetBondBetweenAtoms(o, c).SetBondType(Chem.BondType.DOUBLE if enol else Chem.BondType.SINGLE)
            if not Chem.SanitizeMol(mol, catchErrors=True) and Chem.MolToSmiles(mol) == target:
                found.append(dict(ocn=[o, c, n], source_form="enol" if enol else "keto"))
    if len(found) == 1:
        return found[0]


def _compare(rebuilt, expected):
    if not rebuilt:
        return
    if rebuilt == expected:
        return dict(mode="exact", graph=expected)
    left, right = map(Chem.MolFromSmiles, (rebuilt, expected))
    key = Chem.MolToInchiKey(left)
    if not key or key != Chem.MolToInchiKey(right):
        return
    forward, backward = _edit_heterocycle(left, expected), _edit_heterocycle(right, rebuilt)
    if forward and backward and forward["source_form"] != backward["source_form"]:
        return dict(mode="one_reversible_aromatic_ocn_proton_shift", key=key,
                    rebuilt=rebuilt, graph=expected, forward=forward, reverse=backward)


def _nucleosides(broad, concrete, parents):
    from .agd_primary_classes import _path

    if len(broad) != 4 or {v[1] for v in broad.values()} != _SUGARS.keys():
        return
    slots, restored = [], []
    for mid, (q, core, _) in sorted(broad.items()):
        family, required = _SUGARS[core]
        if q != required:
            return
        hits = []
        for cid, (n, graph, _) in concrete.items():
            if n != q or not (path := _path(cid, mid, parents)):
                continue
            if cut := shared._cut(core, graph):
                hits.append(dict(parent=mid, child=cid, path=path, core=core, graph=graph,
                                 family=family, signed_q=str(q), rooted_fragment=cut[0], canonical_bond=cut[1]))
        if len(hits) != 1:
            return
        slots.extend(hits)
    if len({v["child"] for v in slots}) != 4:
        return
    for dest in slots:
        other, = [x for x in slots if x["family"] == dest["family"] and x != dest]
        image = shared._join(dest["core"], other["rooted_fragment"])
        proof = _compare(image, dest["graph"])
        if not proof:
            return
        restored.append(dict(tail_from=other["child"], target=dest["child"], **proof))
    return dict(method="opposite_nucleoside_phosphate", slots=slots, cross_join=restored, fixed={})


def _site(core, molecule, alcohol):
    """Match the chiral C3 site on the C19 skeleton, not a literal R substitution."""
    base = Chem.RWMol(Chem.MolFromSmiles(core))
    dummy, = [t for t in base.GetAtoms() if not t.GetAtomicNum()]
    base.RemoveAtom(dummy.GetIdx())
    Chem.SanitizeMol(base)
    oxygen, = [t for t in base.GetAtoms() if t.GetAtomicNum() == 8]
    carbon, = oxygen.GetNeighbors()
    params = Chem.AdjustQueryParameters()
    params.adjustDegree = False
    params.makeBondsGeneric = True
    query = Chem.AdjustQueryProperties(base, params)
    matches = molecule.GetSubstructMatches(query, useChirality=True, uniquify=False)
    if len(matches) != 1:
        return
    order, = matches
    c, o = order[carbon.GetIdx()], order[oxygen.GetIdx()]
    for atom in base.GetAtoms():
        actual = molecule.GetAtomWithIdx(order[atom.GetIdx()])
        if actual.GetAtomicNum() != atom.GetAtomicNum() or actual.GetIsAromatic() or actual.GetFormalCharge():
            return
    unsaturation = []
    for edge in base.GetBonds():
        x, y = order[edge.GetBeginAtomIdx()], order[edge.GetEndAtomIdx()]
        typ = molecule.GetBondBetweenAtoms(x, y).GetBondType()
        if typ != edge.GetBondType():
            if o in (x, y) or typ != Chem.BondType.DOUBLE:
                return
            unsaturation.append([x, y])
    for site, degree in ((c, 3), (o, 1)):
        atom = molecule.GetAtomWithIdx(site)
        if atom.GetDegree() != degree or atom.GetTotalNumHs() != int(alcohol):
            return
    return dict(carbon=c, oxygen=o, skeleton_atoms=list(order), extra_double_bonds=unsaturation,
                other_atoms=sorted(set(range(molecule.GetNumAtoms())) - set(order)))


def _convert(mol, site, stereo=None):
    altered = Chem.Mol(mol)
    c, o = site["carbon"], site["oxygen"]
    for idx in (c, o):
        atom = altered.GetAtomWithIdx(idx)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(int(stereo is not None))
    altered.GetAtomWithIdx(c).SetChiralTag(stereo or Chem.ChiralType.CHI_UNSPECIFIED)
    altered.GetBondBetweenAtoms(c, o).SetBondType(Chem.BondType.SINGLE if stereo else Chem.BondType.DOUBLE)
    if not Chem.SanitizeMol(altered, catchErrors=True):
        return Chem.MolToSmiles(altered)


def _steroids(broad, concrete, parents):
    from .agd_primary_classes import _path

    fixed = {m: v for m, v in broad.items() if not v[2]}
    if (len(broad) != 5 or {m: v[0] for m, v in fixed.items()} != {
            "CHEBI:58349": -1, "CHEBI:57783": 1, "CHEBI:15378": 1}
            or any(concrete.get(m) != v for m, v in fixed.items())):
        return
    x = {q: (m, g) for m, (q, g, r) in broad.items() if r}
    y = {q: (m, g) for m, (q, g, _) in concrete.items() if m not in fixed}
    if (set(x) != {-1, 1} or x.keys() != y.keys()
            or x[-1][1] not in _STEROIDS or x[1][1] != _OXO):
        return
    slots, mols = [], []
    for q in (-1, 1):
        mid, core = x[q]
        cid, graph = y[q]
        mol = Chem.MolFromSmiles(graph)
        site = _site(core, mol, q == -1)
        if not site:
            return
        slots.append(dict(parent=mid, child=cid, path=_path(cid, mid, parents),
                          signed_q=str(q), core=core, graph=graph, site=site))
        mols.append(mol)
    alcohol, ketone = slots
    if not ketone["path"] or _convert(mols[0], alcohol["site"]) != ketone["graph"]:
        return
    # Independently read the ketone, require exactly one C3 epimer to reconstruct
    # the full hydroxysteroid. No other bond, hydrogen count or stereo is edited.
    recovered = [str(tag) for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
                 if _convert(mols[1], ketone["site"], tag) == alcohol["graph"]]
    if len(recovered) == 1:
        return dict(method="opposite_c3_steroid", slots=slots, literal_single_R=False,
                    stereo=_STEROIDS[x[-1][1]], reverse_c3_tag=recovered[0],
                    missing_paths=[v["child"] for v in slots if not v["path"]],
                    fixed={m: str(v[0]) for m, v in fixed.items()})


def _fit(db, outer, inner, sign, parents, broad, concrete):
    # Restrict the shared fragment check to the two enoyl thioester cores.
    if len(broad) == 2:
        suffix = "SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]"
        if {v[0]: v[1] for v in broad.values()} == {-1: "*/C=C\\CC(=O)" + suffix, 1: "*C/C=C/C(=O)" + suffix}:
            if proof := shared.check(db, outer, inner, sign):
                return dict(method="opposite_enoyl_coa", slots=proof["pair"], fixed=proof["fixed"])
    signed = {mid: (sign*q, g, generic) for mid, (q, g, generic) in concrete.items()}
    return _nucleosides(broad, signed, parents) or _steroids(broad, signed, parents)


def check(db, outer, inner, sign, parents):
    """Document only a discordant fit; leave the four original RDF edges untouched."""
    if sign not in (-1, 1) or not inner["complete_structure"]:
        return
    for row in (outer, inner):
        aliases = row["direction_aliases"]
        if len(aliases) != 4 or len(set(aliases)) != 4 or aliases[0] != row["master_id"]:
            return
    with rdBase.BlockLogs():
        broad = shared._column(db, outer, 1, True)
        concrete = shared._column(db, inner, 1, False)
        if not broad or not concrete or len(broad) != len(concrete):
            return
        if _fit(db, outer, inner, sign, parents, broad, concrete):
            return
        proof = _fit(db, outer, inner, -sign, parents, broad, concrete)
    if proof:
        order = (0, 1, 2, 3) if sign == 1 else (0, 2, 1, 3)
        links = [[inner["direction_aliases"][i], outer["direction_aliases"][j]] for i, j in enumerate(order)]
        return dict(proof, scope="chemical_class_only", sign=sign, comparison_sign=-sign,
                    direction_links=links, direction_conflict=True, direction_authorized=False,
                    stereo_roundtrip=True)
