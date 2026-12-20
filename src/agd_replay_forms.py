"""Build addressable structure spaces without guessing acid form stereocentres."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from math import prod

from rdkit import Chem

from .agd_expand_stereo import refines
from .agd_expand_witness import _strict, stereo_conflict
from .agd_formula_join import balance
from .agd_formula_residual import _edit
from .agd_ionic_sites import name_graph_conflict
from .agd_ionic_sites import _validated
from .agd_union_prepare import dump
from .agd_variant_phosphate import _formula
from .agd_variant_space import assign, sites


_LIMIT = 1024


def _acid(spec):
    """Normalize only neutral phosphate OH, retaining all other unresolved sites.

    The drawing is an intermediate. Both atom edits have to replay even on
    a partially specified original; the final molecule is checked separately.
    """
    name, formula, charge, graph = spec
    mol = _validated((graph, formula, charge), False)
    if not mol:
        return None
    edited = Chem.RWMol(mol)
    changes = []
    for entry in Chem.FindPotentialStereo(mol):
        if (entry.specified == Chem.StereoSpecified.Specified or
                entry.type != Chem.StereoType.Atom_Tetrahedral):
            continue
        atom = mol.GetAtomWithIdx(entry.centeredOn)
        if (atom.GetAtomicNum() != 15 or atom.GetFormalCharge() or atom.GetDegree() != 4
                or atom.GetTotalValence() != 5):
            continue
        ends = defaultdict(list)
        for bond in atom.GetBonds():
            other = bond.GetOtherAtom(atom)
            if other.GetAtomicNum() == 8 and other.GetDegree() == 1:
                ends[bond.GetBondTypeAsDouble(), other.GetFormalCharge(),
                     other.GetTotalNumHs()].append(other.GetIdx())
        if not ends[2, 0, 0] or ends[1, -1, 0] or len(ends[1, 0, 1]) != 1:
            continue
        idx, = ends[1, 0, 1]
        hydroxyl = edited.GetAtomWithIdx(idx)
        hydroxyl.SetNoImplicit(True)
        hydroxyl.SetNumExplicitHs(0)
        hydroxyl.SetFormalCharge(-1)
        changes.append([atom.GetIdx(), idx])
    if not changes:
        return None
    Chem.SanitizeMol(edited)
    indices = range(mol.GetNumAtoms())
    forward = _edit(mol, edited, indices)
    reverse = _edit(edited, mol, indices)
    if (not forward or len(forward) != len(changes)
            or any(row[2:] != ["O", -1] for row in forward)
            or reverse != [[j, i, sym, -n] for i, j, sym, n in forward]):
        return None
    ids = [Chem.MolToInchiKey(m) for m in (mol, edited)]
    if not all(ids) or ids[0].rsplit("-", 1)[0] != ids[1].rsplit("-", 1)[0]:
        return None
    updated = (name, _formula(edited), Chem.GetFormalCharge(edited), Chem.MolToSmiles(edited))
    if balance([(formula, charge, -1), (*updated[1:3], 1), ("H", 1, len(changes))]):
        raise ValueError("Unbalanced phosphate conversion")
    return updated, dict(sites=changes, forward=forward, reverse=reverse, keys=ids)


def forms(db, compounds):
    """Each alternative must have the same registered formula, charge and fixed graph."""
    members = defaultdict(lambda: defaultdict(list))
    for mid, graph, source in db.execute("""SELECT mid,smiles,'R7' FROM expansion_molecule
            WHERE status='verified_member' UNION SELECT mid,smiles,'R8' FROM variant_witness
            UNION SELECT mid,graph,'R9' FROM reconcile_member
            UNION SELECT mid,graph,'CCD' FROM replay_ccd_member ORDER BY 1,2,3"""):
        members[mid][graph].append(source)
    result = {}
    for mid, mode, raw in db.execute("SELECT mid,mode,detail FROM variant_axis ORDER BY mid"):
        spec = compounds[mid]
        reason, axes, records, edits = "", [], members.get(mid, {}), {}
        for graph in records:
            if (_strict(graph, *spec[1:3]) != graph or
                    (spec[3] and not refines(spec[3], graph))):
                raise ValueError("Inconsistent archived graph: " + mid)
        if mode == "stereo":
            axes = json.loads(raw)["axes"]
        elif records:
            pass  # The original graph was absent or not drawable independently.
        elif mode == "unsupported_centres" and json.loads(raw)["blockers"] == ["requires_ionic_replay"]:
            update = _acid(spec)
            if update:
                spec, edits = update
                axes, blockers = sites(spec[-1])
                if blockers:
                    reason = ",".join(blockers)
            else:
                reason = "unverified_phosphate"
        else:
            reason = mode
        item = dict(spec=spec, mode=mode, axes=axes, records=records, edits=edits, reason=reason)
        result[mid] = item
        db.execute("INSERT INTO replay_form VALUES(?,?)", (mid, dump(item)))
    return result


def space(terms, specs, forms, proton):
    """Normalize each occurrence in its own compartment. Equal solutes share one digit."""
    source, changes, by_graph, blockers = Counter(), Counter(), defaultdict(set), {}
    targets, edits = [], {}
    for m, k, q in terms:
        if m == proton:
            source[k] += q
            continue
        targets.append((m, k, q))
        if m not in forms:
            continue
        desc = forms[m]
        if desc["reason"]:
            blockers[m] = desc["reason"]
            continue
        if desc["edits"]:
            changes[k] -= q * (desc["spec"][2] - specs[m][2])
            edits[m] = desc["edits"]
        by_graph[desc["spec"][3] or ("no_graph", m)].add(m)
    roles = sorted({k for m, k, q in terms})
    for k in roles:
        value = source[k] + changes[k]
        if value:
            targets.append((proton, k, value))
    if {k for m, k, q in targets} != set(roles):
        blockers[proton] = "site_collapsed"
    axes = []
    for group in by_graph.values():
        mids = sorted(group)
        # A newly witnessed CCD drawing does not exhaust the original stereo space.
        records = [{g for g, hits in forms[m]["records"].items() if set(hits) - {"CCD"}}
                   if forms[m]["axes"] else set(forms[m]["records"]) for m in mids]
        records = [choices for choices in records if choices]
        shared = sorted(set.intersection(*records)) if records else []
        if records and not shared:
            blockers.update({m: "disjoint_member_evidence" for m in mids})
        radix = len(shared) if records else 1 << len(forms[mids[0]]["axes"])
        axes.append((mids, radix, shared))
    size = 0 if blockers else prod(count for group, count, common in axes)
    return dict(column=[[m, k, str(q)] for m, k, q in targets], blockers=blockers, axes=axes,
                size=str(size), edits=edits, coupling=len(roles) > 1 and any(changes.values()),
                protons={k: [str(source[k]), str(changes[k])] for k in roles})


@lru_cache(65536)
def _draw(spec, axes, slot):
    return assign(spec, axes, slot)[0] if axes else spec[3]


@lru_cache(131072)
def _screen(spec, graph, witnessed):
    from .agd_replay_descriptors import conflict

    name, _, _, old = spec
    if not graph or _strict(graph, *spec[1:3]) != graph:
        return "invalid_or_incomplete_graph"
    if old and graph != old and not refines(old, graph):
        return "original_connectivity_or_stereo_conflict"
    reason = name_graph_conflict(name, graph) or conflict(name, old, graph)
    if reason:
        return reason
    if not old:
        return "" if witnessed else "no_identity"
    if graph != old:
        # Old positional warnings and optical signs are not contradictions.
        # Never use this relaxation to infer membership or a reaction label.
        tag = stereo_conflict(name, graph, old)
        if tag in {"mixed_or_relative_stereochemistry", "labelled_isotope"}:
            return tag
    return ""


def evaluate(desc, specs, forms, ordinal):
    """One complete assignment. Repeated solutes are constrained across roles."""
    from .agd_ionic_assignments import _signature

    if type(ordinal) is not int or not 0 <= ordinal < int(desc["size"]):
        raise IndexError(ordinal)
    selected, evidence, issues = {}, {}, {}
    for mids, radix, common in desc["axes"]:
        ordinal, slot = divmod(ordinal, radix)
        for m in mids:
            form = forms[m]
            axes = tuple(tuple(axis) for axis in form["axes"])
            spec = tuple(form["spec"])
            graph = common[slot] if common else _draw(spec, axes, slot)
            verified = form["records"].get(graph, [])
            if reason := _screen(spec, graph, bool(verified)):
                issues[m] = reason
            selected[m] = graph
            evidence[m] = verified
    if ordinal:
        raise ValueError("Incomplete mixed-radix assignment")
    terms = []
    repeated = {}
    for m, k, q in desc["column"]:
        if m in selected:
            g = selected[m]
        else:
            g = specs[m][3]
            if reason := _screen(specs[m], g, True):
                issues[m] = reason
        original = specs[m][3]
        if original and repeated.setdefault(original, g) != g:
            issues[m] = "inconsistent_repeat"
        terms.append([m, k, q, g])
    record = None if issues else _signature(terms)
    if not record and not issues:
        issues["column"] = "collapsed_slots"
    return terms, record, issues, evidence


def check_form(desc, specs, forms):
    if desc["blockers"]:
        return
    ledger = []
    for m, k, q in desc["column"]:
        n, f, z, g = forms[m]["spec"] if m in forms else specs[m]
        ledger.append((f, z, Fraction(q)))
    if balance(ledger):
        raise ValueError("Unbalanced normalized form")
