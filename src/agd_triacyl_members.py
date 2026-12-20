"""Verify a triester hydrolysis as chemistry only, with no EC inference.

The Rhea diester drawing has three oxygen slots. Its formula requires two
acyl arms plus one OH, not three interchangeable hydrocarbon groups. A
symmetric triester has no labelled sn-1 endpoint; both cuts must replay.
Only the product drawing may supply a newly distinguished stereocentre.
"""
from collections import Counter
import json
import re

from rdkit import Chem, rdBase

from . import agd_direct_scope as direct
from . import agd_group_slots as slots


_PARENT = (
    ("O", "H2O", 0, -1),
    ("*C(=O)OCC(COC(*)=O)OC(*)=O", "C6H5O6R3", 0, -1),
    ("[H+]", "H", 1, 1),
    ("*OCC(CO*)O*", "C5H6O5R2", 0, 1),
    ("*C(=O)[O-]", "CO2R", -1, 1),
)
# The relative order of the two CH2 arms, not a universal CIP label, fixes sn.
_SN = "[O]-[CH2;!R]-[C@@H;!R](-[O])-[CH2;!R]-[O]"
_ESTER = Chem.MolFromSmarts("[O;D2;H0]-[CX3](=[O;X1])-[#6]")
_ACID = Chem.MolFromSmarts("[O-;D1]-[CX3](=[O;X1])-[#6]")
_TAGS = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


def _column(db, row, sign, generic):
    """Require both original packets and the same signed, balanced audit row."""
    if (row["rhea_status"] != "Approved" or row["source_transport"] or not row["source_balance"]
            or row["known_source_locations"] or row["source_parse_issues"] or row["replacement_links"]
            or row["complete_structure"] == generic or len(row["participants"]) != 5):
        return
    for term in row["participants"]:
        if (term.get("side") not in {"left", "right"} or term.get("coefficient") != "1"
                or term.get("signed_coefficient") != ("-1" if term["side"] == "left" else "1")
                or not term.get("name") or term.get("location")):
            return
    found = db.execute("SELECT packet FROM annotation_source WHERE source='Rhea' AND accession=?",
                       (row["master_id"],)).fetchone()
    if not found:
        return
    packet = json.loads(found[0])
    if packet.get("issue") or packet != direct._rhea_record(row, packet["raw_refs"]):
        return
    registered = {}
    for term in row["participants"]:
        key = term["accession"]
        record = db.execute("SELECT packet,graph,issue FROM annotation_molecule "
                            "WHERE source='Rhea' AND accession=?", (key,)).fetchone()
        if not record:
            return
        raw, graph, issue = record
        item = json.loads(raw)
        if (item["id"] != key or item["source"] != "Rhea" or item["name"] != term["name"]
                or not item["smiles"] or (not graph and not generic)):
            return
        if graph and not issue:
            registered[key] = graph
        elif not generic or graph or issue != "missing_or_generic_structure":
            return
    terms = slots._read(db, row, sign, generic)
    if not terms or any(t["mid"] in registered and registered[t["mid"]] != t["graph"] for t in terms):
        return
    if generic and (len(registered) != 2 or slots._shape(terms) != Counter(_PARENT)):
        return
    return terms


def _arm(mol, middle, end):
    """Compare the entire rooted terminal groups including all alkene geometry."""
    bond = mol.GetBondBetweenAtoms(middle, end)
    cut = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
    indices = []
    fragments = Chem.GetMolFrags(cut, asMols=True, fragsMolAtomMapping=indices)
    return next(Chem.MolToSmiles(f) for f, ids in zip(fragments, indices) if end in ids)


def _backbone(mol, count):
    if (any(a.GetAtomicNum() not in (6, 8) or a.IsInRing() or a.GetFormalCharge()
            or a.GetIsotope() or a.GetAtomMapNum() for a in mol.GetAtoms())
            or sum(a.GetAtomicNum() == 8 for a in mol.GetAtoms()) != 3 + count
            or len(Chem.GetMolFrags(mol)) != 1):
        return
    pattern = Chem.MolFromSmarts(_SN)
    raw = mol.GetSubstructMatches(pattern)
    oriented = mol.GetSubstructMatches(pattern, useChirality=True)
    if len(raw) != 1 or len(oriented) > 1:
        return
    o1, c1, center, o2, c3, o3 = (oriented or raw)[0]
    arms = [_arm(mol, center, end) for end in (c1, c3)]
    symmetric = arms[0] == arms[1]
    if symmetric == bool(oriented):
        return
    ester = {o: c for o, c, _, _ in mol.GetSubstructMatches(_ESTER)}
    os = [o1, o2, o3]
    if len(ester) != count or not ester.keys() <= set(os):
        return
    for o in os:
        if mol.GetAtomWithIdx(o).GetTotalNumHs() != int(o not in ester):
            return
    return dict(symmetric=symmetric, carbons=[c1, center, c3], oxygens=os, arms=arms,
                carbonyls=[ester.get(o) for o in os], oriented=bool(oriented))


def _locants(name):
    pair = re.match(r"^([12]),([23])-", name)
    if not pair:
        pair = re.match(r"^([12])-.+?oyl-([23])-", name)
    if pair and "glycerol" in name:
        return [int(n) for n in pair.groups()]


def _hydrolyze(mol, center, oxygen, carbonyl, tag):
    trial = Chem.RWMol(mol)
    trial.RemoveBond(carbonyl, oxygen)
    acid_o = Chem.Atom(8)
    acid_o.SetFormalCharge(-1)
    trial.AddBond(carbonyl, trial.AddAtom(acid_o), Chem.BondType.SINGLE)
    if tag is not None:
        trial.GetAtomWithIdx(center).SetChiralTag(tag)
    if not Chem.SanitizeMol(trial, catchErrors=True):
        return sorted(Chem.MolToSmiles(f) for f in Chem.GetMolFrags(trial, asMols=True))


def _reverse(dag, acid, frame, free, newborn, expected):
    """Start afresh from both original products, not a saved hydrolysis graph."""
    matches = acid.GetSubstructMatches(_ACID)
    if len(matches) != 1:
        return
    leaving, carbonyl, _, _ = matches[0]
    oxygen = frame["oxygens"][free]
    combined = Chem.RWMol(Chem.CombineMols(dag, acid))
    offset = dag.GetNumAtoms()
    combined.AddBond(oxygen, offset + carbonyl, Chem.BondType.SINGLE)
    combined.RemoveAtom(offset + leaving)
    if Chem.SanitizeMol(combined, catchErrors=True):
        return
    if newborn:
        # The only centre which can disappear must again have identical arms.
        a, center, b = frame["carbons"]
        if _arm(combined, center, a) != _arm(combined, center, b):
            return
        combined.GetAtomWithIdx(center).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    if Chem.MolToSmiles(combined) == expected:
        return dict(dag_oh=oxygen, carboxylate_o=leaving, acid_carbonyl=carbonyl,
                    equivalent_arms_restored=newborn, restored=expected)


def _replay(start, product, fatty, name):
    tri, dag, acid = map(Chem.MolFromSmiles, (start, product, fatty))
    before, after = _backbone(tri, 3), _backbone(dag, 2)
    if not before or not after:
        return
    free = after["carbonyls"].index(None)
    retained = [i+1 for i in range(3) if i != free]
    if _locants(name) != retained or ("-sn-glycerol" in name) != after["oriented"]:
        return
    newborn = before["symmetric"] and free != 1
    if (not before["symmetric"] or newborn) != after["oriented"]:
        return
    candidates = (0, 2) if newborn else (free,)
    target = sorted([product, fatty])
    center = before["carbons"][1]
    cuts = []
    for i in candidates:
        o, c = before["oxygens"][i], before["carbonyls"][i]
        tags = _TAGS if newborn else (None,)
        hits = [tag for tag in tags if _hydrolyze(tri, center, o, c, tag) == target]
        if len(hits) != 1:
            return
        cuts.append(dict(ester_o=o, carbonyl=c, new_tag=str(hits[0]) if newborn else None,
                         retained_oxygens=[k for k in before["oxygens"] if k != o]))
    if newborn and cuts[0]["new_tag"] == cuts[1]["new_tag"]:
        return
    reverse = _reverse(dag, acid, after, free, newborn, start)
    if not reverse:
        return
    mode = "new_center_from_symmetric_ends" if newborn else (
        "symmetric_center_unchanged" if before["symmetric"] else "configuration_retained")
    return dict(mode=mode, retained_sn=retained, cleaved_sn=free+1, equivalent_cuts=cuts,
                backbone=before, diester_backbone=after, reverse=reverse,
                sn_basis="published_diester", atom_order="zero-based in the respective canonical SMILES",
                products=target, water_q=-1, proton_q=1)


def check(db, outer, inner, sign):
    """Return a serializable chemical proof or None, never classify the enzyme."""
    if (not outer or not inner or type(sign) is not int or sign not in (-1, 1) or inner["chemistry_issues"]
            or set(outer["chemistry_issues"]) - {"missing_or_unsupported_composition",
                                                 "nonconcrete_participant"}):
        return
    with rdBase.BlockLogs():
        parent = _column(db, outer, 1, True)
        child = _column(db, inner, sign, False) if parent else None
        if not child:
            return
        fixed = [row for row in parent if row["graph"] in {"O", "[H+]"}]
        if any(row not in child for row in fixed):
            return
        organic = {(t["q"], t["charge"]): t for t in child if t not in fixed}
        if set(organic) != {(-1, 0), (1, 0), (1, -1)}:
            return
        tri, dag, acid = (organic[key] for key in ((-1, 0), (1, 0), (1, -1)))
        name = next(t["name"] for t in inner["participants"] if t["accession"] == dag["mid"])
        proof = _replay(tri["graph"], dag["graph"], acid["graph"], name)
        if proof:
            return dict(proof, method="signed_triacyl_hydrolysis", scope="chemical_class_only",
                        direction_sign=sign, parent_column=parent, aligned_child_column=child,
                        triester=tri["mid"], diester=dag["mid"], carboxylate=acid["mid"])
