"""Exhaustive stereochemical assignments, isolated from reaction and EC evidence.

The integer addresses assignments, not unique molecules. Equivalent or invalid
assignments have an explicit disposition. Large products are random-access
rather than silently sampled. Neither a molecular graph nor a matched equation
in this layer is a claim that the parent enzyme accepts that structure.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import prod

from rdkit import Chem, rdBase

from .agd_expand_stereo import checked, refines
from .agd_expand_witness import stereo_conflict
from .agd_formula_join import signature
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump


_SCHEMA = """
CREATE TABLE variant_axis(
 mid TEXT PRIMARY KEY REFERENCES annotation_compound,
 mode TEXT NOT NULL, size TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))
) WITHOUT ROWID;
CREATE TABLE variant_space(
 parent TEXT PRIMARY KEY REFERENCES annotation_equation,
 mode TEXT NOT NULL, size TEXT NOT NULL, axes TEXT NOT NULL, blockers TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE variant_assignment(
 parent TEXT NOT NULL REFERENCES variant_space, ordinal INTEGER NOT NULL,
 decision TEXT NOT NULL, chemical_key TEXT, terms TEXT NOT NULL,
 PRIMARY KEY(parent,ordinal)
) WITHOUT ROWID;
"""
_EAGER_MOLECULE = 64
_EAGER_EQUATION = 256


def sites(smiles):
    """Describe binary choices on the original graph; never guess metal geometry."""
    mol = Chem.MolFromSmiles(smiles)
    axes, issues = [], set()
    for c in Chem.FindPotentialStereo(mol):
        if c.specified == Chem.StereoSpecified.Specified:
            continue
        idx = c.centeredOn
        if c.type == Chem.StereoType.Bond_Double:
            a, b = (int(c.controllingAtoms[i]) for i in (0, 2))
            if max(a, b) >= mol.GetNumAtoms():
                issues.add("unsupported_double_bond")
            else:
                axes.append(["bond", idx, a, b])
        elif c.type == Chem.StereoType.Atom_Tetrahedral:
            atom = mol.GetAtomWithIdx(idx)
            if atom.GetAtomicNum() in (15, 16):
                ends = {(b.GetBondTypeAsDouble(), a.GetFormalCharge(), a.GetTotalNumHs())
                        for b in atom.GetBonds() for a in [b.GetOtherAtom(atom)]
                        if a.GetAtomicNum() == 8 and a.GetDegree() == 1 and not a.GetIsotope()}
                if atom.GetDegree() == 4 and (2., 0, 0) in ends:
                    if (1., -1, 0) in ends:
                        continue
                    if (1., 0, 1) in ends:
                        issues.add("requires_ionic_replay")
                        continue
            if atom.GetAtomicNum() not in (6, 7, 14, 15, 16, 33, 34):
                issues.add("coordination_geometry")
            else:
                axes.append(["atom", idx])
        else:
            issues.add(str(c.type))
    return axes, sorted(issues)


def assign(compound, axes, ordinal):
    """Check that signed composition, connectivity and all fixed centres survive."""
    name, f, z, original = compound
    if not 0 <= ordinal < 1 << len(axes):
        raise IndexError(ordinal)
    mol = Chem.MolFromSmiles(original)
    for bit, (kind, index, *neighbors) in enumerate(axes):
        flip = (ordinal >> bit) & 1
        if kind == "bond":
            b = mol.GetBondWithIdx(index)
            b.SetStereoAtoms(*neighbors)
            b.SetStereo((Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)[flip])
        else:
            mol.GetAtomWithIdx(index).SetChiralTag((
                Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW)[flip])
    Chem.SetDoubleBondNeighborDirections(mol)
    mol.ClearComputedProps(includeRings=False)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    graph = Chem.MolToSmiles(mol, isomericSmiles=True)
    if checked(graph, f, z) != graph or not refines(original, graph):
        return graph, "graph_check_failed"
    conflict = stereo_conflict(name, graph, original)
    return graph, conflict or "unconfirmed_stereo"


def axis(compound, known, issue):
    # A scoped publisher witness takes precedence over unconstrained stereo
    # enumeration. An excluded sulfur configuration must not be reintroduced.
    if known:
        return "witnessed", len(known), {"items": [[g, "witnessed"] for g in sorted(known)]}
    if issue != "unspecified_stereo":
        return issue, 0, {}
    axes, blockers = sites(compound[-1])
    if blockers or not axes:
        return "unsupported_centres", 0, dict(axes=axes, blockers=blockers or ["no_binary_sites"])
    n = 1 << len(axes)
    detail = dict(axes=axes)
    if n <= _EAGER_MOLECULE:
        detail["items"] = [assign(compound, axes, i) for i in range(n)]
    return "stereo", n, detail


def assignment(parent, terms, axes, ordinal, compounds, descriptors):
    """One mixed-radix address. The same molecule in two compartments shares a digit."""
    index = ordinal
    mapping, labels = {}, {}
    for group, radix, common in axes:
        index, slot = divmod(index, radix)
        for mid in group:
            desc = descriptors[mid]
            if common:
                graph = common[slot]
                if "axes" in desc:
                    name, f, z, old = compounds[mid]
                    status = (stereo_conflict(name, graph, old) or "unconfirmed_stereo"
                              if checked(graph, f, z) == graph and refines(old, graph)
                              else "graph_check_failed")
                else:
                    status = "witnessed"
            else:
                graph, status = (desc["items"][slot] if "items" in desc else
                                 assign(compounds[mid], desc["axes"], slot))
            mapping[mid], labels[mid] = graph, status
    if index or ordinal < 0:
        raise IndexError(ordinal)
    result = [[m, k, q, mapping.get(m, compounds[m][-1])] for m, k, q in terms]
    rejected = set(labels.values()) - {"witnessed", "unconfirmed_stereo"}
    key = signature([(g, k, Fraction(q)) for m, k, q, g in result])
    if not key:
        rejected.add("collapsed_slots")
    if rejected:
        status = "rejected:" + ",".join(sorted(rejected))
    elif "unconfirmed_stereo" in labels.values():
        status = "unconfirmed_stereo"
    else:
        status = "witnessed_members_only"
    return dict(id=f"{parent}@{ordinal}", parent=parent, ordinal=ordinal, decision=status,
                chemical_key=_encode_key(key) if key else None, terms=result, evidence=labels)


def materialize(db, compounds, options, states):
    """Store every small product; retain a lossless address space for larger products."""
    db.executescript(_SCHEMA)
    descriptors, sizes, modes = {}, {}, {}
    counts, results = Counter(), Counter()
    with rdBase.BlockLogs():
        for mid in sorted(options):
            mode, size, desc = axis(compounds[mid], options[mid], states[mid])
            db.execute("INSERT INTO variant_axis VALUES(?,?,?,?)", (mid, mode, str(size), dump(desc)))
            modes[mid], descriptors[mid], sizes[mid] = mode, desc, size
        for parent, raw in db.execute("""
                SELECT id,terms FROM annotation_equation WHERE NOT strict_structure ORDER BY id"""):
            terms = json.loads(raw)
            mids = sorted({m for m, k, q in terms if m in options})
            if not mids:
                raise ValueError("Unaccounted weak equation: " + parent)
            blockers = {m: modes[m] for m in mids if not sizes[m]}
            axes, groups = [], defaultdict(list)
            for mid in mids:
                groups[compounds[mid][-1] or ("missing", mid)].append(mid)
            for group in groups.values():
                known = [set(options[m]) for m in group if options[m]]
                common = sorted(set.intersection(*known)) if known else []
                if known and not common:
                    blockers.update({m: "incompatible_membrane_identity" for m in group})
                elif all(sizes[m] for m in group):
                    axes.append((group, len(common) if known else sizes[group[0]], common))
            size = 0 if blockers else prod(s for group, s, _ in axes)
            mode = "blocked" if blockers else "explicit" if size <= _EAGER_EQUATION else "indexed"
            counts[mode] += 1
            db.execute("INSERT INTO variant_space VALUES(?,?,?,?,?)",
                       (parent, mode, str(size), dump(axes), dump(blockers)))
            if mode == "blocked":
                continue
            # Audit both endpoints of every lazy range. They do not stand in
            # for the number of chemically distinct or admissible structures.
            for i in (range(size) if mode == "explicit" else (0, size - 1)):
                item = assignment(parent, terms, axes, i, compounds, descriptors)
                if mode == "explicit":
                    results[item["decision"]] += 1
                    db.execute("INSERT INTO variant_assignment VALUES(?,?,?,?,?)",
                               (parent, i, item["decision"], item["chemical_key"], dump(item["terms"])))
    return dict(equations=dict(counts), axes=dict(Counter(modes.values())),
                explicit_assignments=sum(results.values()), decisions=dict(results))


def variants(db, parent, start=0, limit=100):
    """Return the exact requested page, including failures. No ECs, GPR or direction."""
    if type(start) is not int or type(limit) is not int or start < 0 or limit <= 0:
        raise ValueError("Expected zero-based start and positive integer limit")
    record = db.execute("""SELECT s.mode,s.size,s.axes,s.blockers,r.terms FROM variant_space s
        JOIN annotation_equation r ON r.id=s.parent WHERE s.parent=?""", (parent,)).fetchone()
    if not record:
        raise KeyError(parent)
    mode, count, raw, blockers, column = record
    axes, terms, size = json.loads(raw), json.loads(column), int(count)
    descriptors = {mid: json.loads(db.execute("SELECT detail FROM variant_axis WHERE mid=?",
                                             (mid,)).fetchone()[0]) for group, _, _ in axes for mid in group}
    compounds = {mid: db.execute("SELECT name,formula,charge,smiles FROM annotation_compound WHERE id=?",
                                 (mid,)).fetchone() for mid, k, q in terms}
    items = []
    with rdBase.BlockLogs():
        for i in range(start, min(size, start + limit)):
            item = assignment(parent, terms, axes, i, compounds, descriptors)
            if mode == "explicit":
                stored = db.execute("""SELECT decision,chemical_key,terms FROM variant_assignment
                    WHERE parent=? AND ordinal=?""", (parent, i)).fetchone()
                if stored is None or tuple(stored) != (item["decision"], item["chemical_key"], dump(item["terms"])):
                    raise ValueError("Changed assignment: " + item["id"])
            if item["chemical_key"] and not item["decision"].startswith("rejected:"):
                match = db.execute("""SELECT e.id FROM annotation_equation e JOIN expansion_instance x
                    ON x.child=e.id WHERE x.parent=? AND e.chemical_key=? LIMIT 1""",
                                   (parent, item["chemical_key"])).fetchone()
                if not match and item["decision"] == "witnessed_members_only":
                    change = dump({m: g for m, k, q, g in item["terms"] if m in descriptors})
                    match = db.execute("""SELECT child FROM expansion_instance
                        WHERE parent=? AND substitutions=? AND relation LIKE '%proton_form'""",
                                       (parent, change)).fetchone()
                if match:
                    item["verified_child"] = match[0]
            items.append(item)
    ions = [r[0] for r in db.execute("""SELECT DISTINCT child FROM variant_trial
        WHERE parent=? AND child IS NOT NULL AND method='ion' ORDER BY 1""", (parent,))]
    linked = [r[0] for r in db.execute("""SELECT DISTINCT child FROM expansion_instance
        WHERE parent=? ORDER BY 1""", (parent,))]
    return dict(parent=parent, mode=mode, assignments=count, blockers=json.loads(blockers),
                verified_ionic_children=ions, verified_children=linked,
                start=start, items=items, next=start+limit if start+limit < size else None)
