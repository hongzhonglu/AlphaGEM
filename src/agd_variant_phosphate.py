"""Re-express ionizable R7 phosphate/sulfate centres as witnessed ionic forms.

The neutral drawing is *not* silently declared achiral. Only terminal hydroxyl
edits that create an interchangeable =O/[O-] pair are attempted. The published
target must already exist in R7 and every subsequent proton edit must replay in
both directions. This module emits equation evidence, not direction or EC.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _composition, _molecule
from .agd_expand_stereo import checked, refines
from .agd_fatty_collisions import _bucket
from .agd_formula_join import balance, signature
from .agd_formula_residual import _edit, _form
from .agd_union_prepare import digest


def _formula(mol):
    return re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))


def _ionize(smiles, formula, charge):
    """Generate an intermediate for graph comparison, never a new R7 compound."""
    source, _ = _molecule(smiles)
    if (source is None or _composition(_formula(source)) != _composition(formula)
            or Chem.GetFormalCharge(source) != charge or any(
                a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons()
                for a in source.GetAtoms())):
        return None
    ion = Chem.RWMol(source)
    sites = []
    for stereo in Chem.FindPotentialStereo(source):
        if stereo.specified == Chem.StereoSpecified.Specified:
            continue
        if stereo.type != Chem.StereoType.Atom_Tetrahedral:
            return None
        center = source.GetAtomWithIdx(stereo.centeredOn)
        symbol = center.GetSymbol()
        if (symbol not in {"P", "S"} or center.GetDegree() != 4 or center.GetFormalCharge()
                or center.GetTotalValence() != {"P": 5, "S": 6}[symbol]):
            return None
        ends = defaultdict(list)
        for bond in center.GetBonds():
            atom = bond.GetOtherAtom(center)
            if atom.GetAtomicNum() == 8 and atom.GetDegree() == 1:
                ends[bond.GetBondTypeAsDouble(), atom.GetFormalCharge(),
                     atom.GetTotalNumHs()].append(atom.GetIdx())
        oxo = ends[2, 0, 0]
        if not oxo:
            return None
        if ends[1, -1, 0]:
            # Already interchangeable in the original representation.
            continue
        if len(ends[1, 0, 1]) != 1:
            return None
        hydroxyl, = ends[1, 0, 1]
        edited = ion.GetAtomWithIdx(hydroxyl)
        edited.SetNoImplicit(True)
        edited.SetNumExplicitHs(0)
        edited.SetFormalCharge(-1)
        sites.append(dict(center=center.GetIdx(), element=symbol, hydroxyl=hydroxyl, oxo=oxo))
    if not sites:
        return None
    Chem.SanitizeMol(ion)
    graph = Chem.MolToSmiles(ion)
    f, z = _formula(ion), Chem.GetFormalCharge(ion)
    if checked(graph, f, z) != graph or z != charge - len(sites):
        return None
    indices = range(source.GetNumAtoms())
    forward = _edit(source, ion, indices)
    reverse = _edit(ion, source, indices)
    if (not forward or not reverse or len(forward) != len(sites)
            or reverse != [[j, i, e, -n] for i, j, e, n in forward]):
        return None
    return dict(original=smiles, intermediate=graph, formula=f, charge=z,
                original_atom_sites=sites, forward=forward, reverse=reverse)


def _compare(ion, target, f, z):
    """The final target may have additional acid/base changes, but no stereo edits."""
    if not target or checked(target, f, z) != target:
        return None
    a = Chem.MolToInchiKey(Chem.MolFromSmiles(ion["original"]))
    b = Chem.MolToInchiKey(Chem.MolFromSmiles(target))
    if not a or not b or a.rsplit("-", 1)[0] != b.rsplit("-", 1)[0]:
        return None
    state, replay = _form(ion["intermediate"], target, ion["formula"], ion["charge"])
    if state not in {"identical", "verified_form"}:
        return None
    if replay:
        delta = z - ion["charge"]
        if (sum(e[-1] for e in replay["forward"]) != delta
                or sum(e[-1] for e in replay["reverse"]) != -delta):
            return None
    return dict(ionization=ion, target=target, secondary_edits=replay, inchikeys=[a, b])


def _witnesses(db, selected):
    """Accept exact molecule records from the frozen, already checked R7 catalogue."""
    found = defaultdict(list)
    for source, accession, graph, raw in db.execute("""
            SELECT source,accession,graph,packet FROM annotation_molecule
            WHERE issue='' ORDER BY source,accession"""):
        if graph not in selected:
            continue
        packet = json.loads(raw)
        if packet.get("obsolete"):
            continue
        f, z = packet["formula"], int(packet["charge"])
        if checked(packet["smiles"], f, z) == graph:
            found[graph].append(dict(source=source, accession=accession))
    for mid, f, z, g, raw in db.execute("""
            SELECT id,formula,charge,smiles,evidence FROM fatty_compound ORDER BY id"""):
        if g in selected and checked(g, f, z) == g:
            for item in json.loads(raw):
                if item.get("accession") and item.get("source"):
                    found[g].append(dict(source=item["source"], accession=item["accession"]))
    for mid, g, f, z, raw in db.execute("""
            SELECT c.id,c.smiles,c.formula,c.charge,m.annotations
            FROM annotation_compound c JOIN metabolite m ON m.id=c.id ORDER BY c.id"""):
        if g not in selected:
            continue
        obj = json.loads(raw)
        rep = obj["representative_legacy_id"]
        refs = obj["source_members"][rep]["cross_references"]
        key = refs.get("inchikey")
        if isinstance(key, list):
            key = key[0] if len(key) == 1 else ""
        original = refs.get("smiles")
        if isinstance(original, list):
            original = original[0] if len(original) == 1 else ""
        if (key and original and checked(original, f, z) == g
                and key.removeprefix("InChIKey=") == Chem.MolToInchiKey(Chem.MolFromSmiles(g))):
            found[g].append(dict(source="AGD", accession=mid, representative=rep, inchikey=key))
    return found


def _ions(compounds, unresolved, strict, db):
    acids = {}
    keys = set()
    for mid in sorted(unresolved):
        f, z, g = compounds[mid]
        ion = _ionize(g, f, z)
        if ion:
            acids[mid] = ion
            keys.add(_bucket(f, z))
    # An original may have a verified structure but no admitted equation in AGD yet.
    for graph, raw in db.execute("""SELECT graph,packet FROM annotation_molecule
            WHERE issue='' ORDER BY source,accession"""):
        if graph in strict:
            continue
        packet = json.loads(raw)
        f, z = packet["formula"], int(packet["charge"])
        if (packet.get("obsolete") or _bucket(f, z) not in keys
                or checked(packet["smiles"], f, z) != graph):
            continue
        mid = "V8m_" + digest(graph)[:24]
        if mid in compounds:
            raise ValueError("Conflicting ionic compound ID")
        compounds[mid], strict[graph] = (f, z, graph), mid
    pools = defaultdict(list)
    for g, mid in strict.items():
        f, z, _ = compounds[mid]
        pools[_bucket(f, z)].append(mid)
    matches = defaultdict(list)
    for mid, ion in acids.items():
        f, z, g = compounds[mid]
        for other in pools[_bucket(f, z)]:
            f2, z2, target = compounds[other]
            proof = _compare(ion, target, f2, z2)
            if proof:
                matches[mid].append((other, proof))
    sources = _witnesses(db, {p["target"] for rows in matches.values() for m, p in rows})
    result = defaultdict(list)
    for mid, rows in matches.items():
        for other, proof in sorted(rows, key=lambda t: t[0]):
            witnesses = sources[proof["target"]]
            if witnesses:
                result[mid].append(dict(mid=other, witnesses=witnesses, **proof))
    return dict(result)


def _members(db, strict, compounds, extra):
    """Resolve additional slots only with R7 or R8 explicit structure witnesses."""
    rows = defaultdict(lambda: defaultdict(list))
    for mid, g, evidence in db.execute("""
            SELECT mid,smiles,evidence FROM expansion_molecule
            WHERE status='verified_member' ORDER BY mid,smiles"""):
        for item in json.loads(evidence):
            if item["proof"].get("relation") in {
                    "publisher", "r6_accession", "chebi_subclass", "reciprocal_seed_mnx"}:
                rows[mid][g].append(item)
    for mid, items in (extra or {}).items():
        for item in items:
            if (item.get("source") and item.get("accession") and item.get("proof")
                    and item["proof"].get("method") != "stereo_refinement"):
                rows[mid][item["smiles"]].append(item)
    members = defaultdict(list)
    ambiguous = set()
    for mid, options in rows.items():
        f, z, original = compounds[mid]
        valid = {g: evidence for g, evidence in options.items() if checked(g, f, z) == g
                 and (not original or refines(original, g))}
        if len(valid) > 1:
            ambiguous.add(mid)
        for g, evidence in sorted(valid.items()):
            if g in strict:
                members[mid].append(dict(mid=strict[g], verified_member=g, witnesses=evidence))
    return dict(members), ambiguous


def _combinations(missing, compounds, ions, members, ambiguous):
    """Use one form per source structure across all its compartment roles."""
    groups = defaultdict(list)
    for m in sorted(missing):
        groups[compounds[m][2] or ("missing", m)].append(m)
    variable = 0
    domains = []
    for mids in groups.values():
        mapping = {m: {v["mid"]: v for v in (ions.get(m) or members[m])} for m in mids}
        shared = set.intersection(*(set(form) for form in mapping.values()))
        if not shared:
            return
        if any(m in ambiguous and m not in ions for m in mids):
            variable += 1
        domains.append([{m: mapping[m][key] for m in mids} for key in sorted(shared)])
    for chosen in product(*domains):
        yield {m: v for group in chosen for m, v in group.items()}, variable > 1


def _project(terms, choices, compounds, proton):
    """Compensate exactly in each source role, including opposite membrane sides."""
    if balance([(*compounds[m][:2], q) for m, _, q in terms]):
        return None
    groups, local, initial = {}, Counter(), Counter()
    projected, proof = [], []
    for m, role, q in terms:
        f, z, g = compounds[m]
        if m == proton:
            initial[role] += q
            continue
        replacement = choices.get(m)
        new = replacement["mid"] if replacement else m
        fn, zn, gn = compounds[new]
        if not gn or checked(gn, fn, zn) != gn:
            return None
        if g and groups.setdefault(g, gn) != gn:
            return None
        if replacement:
            if _bucket(f, z) != _bucket(fn, zn):
                return None
            delta = zn - z
            local[role] -= q * delta
            proof.append(dict(source_id=m, role=role, coefficient=str(q), proton_delta=delta,
                              **replacement))
        projected.append((new, role, q))
    roles = {role for m, role, q in terms}
    for role in sorted(roles):
        value = initial[role] + local[role]
        if value:
            projected.append((proton, role, value))
    if roles != {role for m, role, q in projected}:
        return None
    if not signature([(compounds[m][2], role, q) for m, role, q in projected]):
        return None
    if balance([(*compounds[m][:2], q) for m, _, q in projected]):
        raise ValueError("Proton replay did not conserve the equation")
    return dict(terms=[[m, role, str(q)] for m, role, q in sorted(projected)],
                proof=dict(substitutions=proof,
                           original_protons={str(r): str(initial[r]) for r in sorted(roles)},
                           local_protons={str(r): str(local[r]) for r in sorted(roles)}))


def proposals(root, db, extra=None):
    """Read R7 without modifying its compounds, equations or flux annotations."""
    compounds = {m: (f, z, g) for m, f, z, g in db.execute(
        "SELECT id,formula,charge,smiles FROM annotation_compound ORDER BY id")}
    excluded = {m for m, in db.execute("SELECT DISTINCT mid FROM expansion_molecule")}
    unresolved = {m for m, in db.execute(
        "SELECT DISTINCT mid FROM expansion_molecule WHERE reason='unspecified_stereo'")}
    strict = {}
    for mid, (_, _, graph) in compounds.items():
        if graph and mid not in excluded:
            strict.setdefault(graph, mid)
    proton = strict.get("[H+]")
    if not proton or compounds[proton] != ("H", 1, "[H+]"):
        raise ValueError("No R7 proton available for compartment-local accounting")
    result = {}
    with rdBase.BlockLogs():
        ions = _ions(compounds, unresolved, strict, db)
        members, ambiguous = _members(db, strict, compounds, extra)
        for rid, raw in db.execute(
                "SELECT id,terms FROM annotation_equation WHERE NOT strict_structure ORDER BY id"):
            terms = [(mid, role, Fraction(q)) for mid, role, q in json.loads(raw)]
            missing = {m for m, _, _ in terms if m in excluded}
            if not missing.intersection(ions) or missing - ions.keys() - members.keys():
                continue
            for choices, multiple in _combinations(missing, compounds, ions, members, ambiguous):
                proposal = _project(terms, choices, compounds, proton)
                if proposal:
                    proposal["proof"]["multi_ambiguous"] = multiple
                    proposal["graphs"] = {
                        m: [m, *compounds[m]] for m, k, q in proposal["terms"] if m.startswith("V8m_")}
                    result.setdefault(rid, []).append(proposal)
    return result
