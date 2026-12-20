"""Audit R7 split structures and unsupported graphs without adding reactions.

A disconnected drawing can be compared to a *pre-existing* signed equation.
It does not establish dissociation, co-transport, catalysis, EC, or flux.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _composition
from .agd_expand_stereo import checked
from .agd_formula_graph import unresolved_stereo
from .agd_formula_join import balance, signature
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump


_MOLECULE = """CREATE TABLE variant_fragment_molecule(
    mid TEXT PRIMARY KEY REFERENCES annotation_compound(id),
    reason TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID"""
_EQUATION = """CREATE TABLE variant_fragment_equation(
    parent TEXT PRIMARY KEY REFERENCES annotation_equation(id),
    decision TEXT NOT NULL, target TEXT REFERENCES annotation_equation(id),
    detail TEXT NOT NULL CHECK(json_valid(detail)),
    CHECK((target IS NOT NULL)=(decision='independent_exact_equation'))) WITHOUT ROWID"""


def _formula(mol):
    return re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))


def _problem_atoms(mol):
    return [dict(atom=a.GetIdx(), element=a.GetSymbol(), isotope=a.GetIsotope(),
                 atom_map=a.GetAtomMapNum(), radical_electrons=a.GetNumRadicalElectrons())
            for a in mol.GetAtoms()
            if a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()]


def _component(mol, ids, strict):
    graph = Chem.MolToSmiles(mol)
    formula, charge = _formula(mol), Chem.GetFormalCharge(mol)
    verified = checked(graph, formula, charge) == graph
    targets = sorted(strict.get(graph, ())) if verified else []
    reason = ("r7_exact_graph" if targets else "strict_graph_missing_from_r7" if verified
              else "unsupported_atoms" if _problem_atoms(mol)
              else "unspecified_stereo" if unresolved_stereo(mol) else "failed_strict_graph_check")
    return dict(smiles=graph, formula=formula, charge=charge, source_atoms=list(ids),
                strict=verified, matched_ids=targets, status=reason)


def _inspect(reason, raw, f, z, strict):
    params = Chem.SmilesParserParams()
    params.allowCXSMILES = params.parseName = False
    mol = Chem.MolFromSmiles(raw, params) if raw else None
    detail = dict(original_issue=reason, source_graph=raw, registered_formula=f,
                  registered_charge=z, components=[])
    if not mol:
        return "unreadable_representative", detail
    graph_formula, graph_charge = _formula(mol), Chem.GetFormalCharge(mol)
    diff = _composition(graph_formula)
    diff.subtract(_composition(f))
    diff["charge"] = graph_charge - z
    atoms = _problem_atoms(mol)
    mapping = []
    fragments = Chem.GetMolFrags(mol, asMols=True, fragsMolAtomMapping=mapping)
    parts = [_component(frag, ids, strict) for frag, ids in zip(fragments, mapping, strict=True)]
    detail.update(graph_formula=graph_formula, graph_charge=graph_charge,
                  graph_minus_registered={k: n for k, n in sorted(diff.items()) if n},
                  problem_atoms=atoms, components=parts)
    if any(diff.values()):
        return "representative_composition_conflict", detail
    if reason == "isotope_map_or_radical":
        if any(a["isotope"] for a in atoms):
            return "isotope_identity_required", detail
        if any(a["radical_electrons"] for a in atoms):
            return "radical_or_metal_spin", detail
        if any(a["atom_map"] for a in atoms):
            # Removing a map label is a diagnostic, never a choice of isomer.
            unmapped = Chem.Mol(mol)
            for atom in unmapped.GetAtoms():
                atom.SetAtomMapNum(0)
            Chem.AssignStereochemistry(unmapped, cleanIt=True, force=True)
            stripped = _component(unmapped, range(mol.GetNumAtoms()), strict)
            detail["without_map_labels"] = stripped
            return "atom_map_only:" + stripped["status"], detail
        return "unverified_atom_flags", detail
    if reason != "disconnected" or len(parts) < 2:
        return "not_a_confirmed_split", detail
    if any(not p["strict"] for p in parts):
        return "component_not_strict", detail
    if any(not p["matched_ids"] for p in parts):
        return "component_missing_from_r7", detail
    return "all_components_verified", detail


def _alignment(net, native):
    """All topology-preserving bijections, allowing one signed scale only."""
    roles = sorted({r for g, r in net})
    others = sorted({r for g, r in native})
    if len(roles) != len(others) or len(net) != len(native) or not net:
        return []
    matches = []
    for perm in permutations(others):
        role_map = dict(zip(roles, perm, strict=True))
        scales = {native.get((g, role_map[r]), 0) / q for (g, r), q in net.items()}
        if len(scales) == 1 and 0 not in scales:
            matches.append(dict(relative_roles=role_map, target_over_projection=str(scales.pop())))
    return matches


def _crosscheck(terms, part, components, compositions, graphs, lookup):
    """Sum only identical graphs on the same side of the membrane."""
    contributions, blockers = defaultdict(list), {}
    for slot, (m, role, q) in enumerate(terms):
        if m in components:
            reason, record = components[m]
            if reason != "all_components_verified":
                blockers[m] = reason
                continue
            pieces = [c["smiles"] for c in record["components"]]
        elif m in graphs:
            pieces = [graphs[m]]
        else:
            blockers[m] = "other_unresolved_participant"
            continue
        for i, g in enumerate(pieces):
            contributions[g, role].append([slot, m, i, q])
    source = balance([(*compositions[m], Fraction(q)) for m, _, q in terms])
    detail = dict(partition=part, original_terms=terms, source_residual=source,
                  blockers=blockers, annotation_transfer=False)
    if blockers:
        return "unresolved_components", None, detail
    if source:
        return "source_imbalance", None, detail
    net = {}
    merges = []
    for key, group in sorted(contributions.items()):
        q = sum(Fraction(item[-1]) for item in group)
        if len(group) > 1:
            merges.append(dict(smiles=key[0], role=key[1], contributions=group, net=str(q)))
        if q:
            net[key] = q
    detail.update(merges=merges, projection=[[g, role, str(q)] for (g, role), q in net.items()])
    key = signature([(g, role, q) for (g, role), q in net.items()])
    if not key or {r for g, r in net} != {r for _, r, _ in terms}:
        return "collapsed_or_lost_compartment", None, detail
    residual = balance([(_formula(mol), Chem.GetFormalCharge(mol), q)
                        for (g, role), q in net.items() for mol in [Chem.MolFromSmiles(g)]])
    detail["projection_residual"] = residual
    if residual:
        return "projection_imbalance", None, detail
    encoded = _encode_key(key)
    detail["chemical_key"] = encoded
    if encoded not in lookup:
        return "no_independent_strict_equation", None, detail
    target, target_part, raw = lookup[encoded]
    target_terms = json.loads(raw)
    native = {(graphs[m], role): Fraction(q) for m, role, q in target_terms}
    matches = _alignment(net, native)
    if (part != target_part or len(native) != len(target_terms) or not matches
            or balance([(*compositions[m], Fraction(q)) for m, _, q in target_terms])):
        return "target_equation_conflict", None, detail
    detail.update(target_terms=target_terms, alignments=matches)
    return "independent_exact_equation", target, detail


def audit(db):
    """Read the R7 catalogue and add only the two non-authorizing audit tables."""
    weak = {m for m, in db.execute("SELECT DISTINCT mid FROM expansion_molecule")}
    strict, graphs, compositions = defaultdict(list), {}, {}
    for m, f, z, g in db.execute(
            "SELECT id,formula,charge,smiles FROM annotation_compound ORDER BY id"):
        compositions[m] = f, z
        if m not in weak and not m.startswith("V8m_") and g:
            strict[g].append(m)
            graphs[m] = g
    lookup = {key: (rid, part, raw) for key, rid, part, raw in db.execute("""
        SELECT chemical_key,id,partition,terms FROM annotation_equation
        WHERE strict_structure=1 AND substr(id,1,4)<>'V8r_'""")}
    components, decisions = {}, Counter()
    with rdBase.BlockLogs():
        for mid, reason, annotations in db.execute("""
                SELECT x.mid,x.reason,m.annotations FROM expansion_molecule x
                JOIN metabolite m ON m.id=x.mid WHERE x.reason IN
                ('disconnected','isotope_map_or_radical','formula_mismatch') ORDER BY x.mid"""):
            source = json.loads(annotations)
            rep = source["representative_legacy_id"]
            member = source["source_members"][rep]
            raw = member["cross_references"].get("smiles")
            if isinstance(raw, list):
                raw = raw[0] if len(raw) == 1 else None
            status, record = _inspect(reason, raw, *compositions[mid], strict)
            record.update(representative=rep, original_name=member.get("original_name"))
            if mid in components:
                raise ValueError("Repeated molecular decision: " + mid)
            components[mid] = status, record
        original = Counter(row["original_issue"] for _, row in components.values())
        if original != {"disconnected": 216, "isotope_map_or_radical": 179, "formula_mismatch": 9}:
            raise ValueError("Incomplete R7 fragment cohort")
        db.execute(_MOLECULE)
        db.execute(_EQUATION)
        db.executemany("INSERT INTO variant_fragment_molecule VALUES(?,?,?)",
                       ((m, code, dump(detail)) for m, (code, detail) in components.items()))
        for rid, part, raw in db.execute("""
                SELECT id,partition,terms FROM annotation_equation
                WHERE strict_structure=0 ORDER BY id"""):
            terms = json.loads(raw)
            if not any(m in components for m, r, q in terms):
                continue
            decision, target, detail = _crosscheck(terms, part, components, compositions, graphs, lookup)
            decisions[decision] += 1
            db.execute("INSERT INTO variant_fragment_equation VALUES(?,?,?,?)",
                       (rid, decision, target, dump(detail)))
    return dict(molecules=len(components), original_issues=dict(original),
                reasons=dict(Counter(code for code, detail in components.values())),
                equations=sum(decisions.values()), decisions=dict(decisions))
