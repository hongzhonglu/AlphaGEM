"""Prove specializations from already-open, independently annotated AGD equations.

Never manufacture an equation or propagate an EC from the generic record. The
source and the target are deliberately separate, including their H+ terms.
"""

from collections import ChainMap, Counter, defaultdict
from contextlib import closing
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path
import re
import sqlite3

from rdkit import Chem, rdBase

from .agd_ez_index import _composition, _molecule
from .agd_formula_graph import _concrete, _cuts, _query, pattern
from .agd_formula_join import _check_assignment, _parts, balance, signature
from .agd_formula_recovery import _export
from .agd_formula_residual import _form
from .agd_formula_trace import _rows, _signed_slots, _check, _SEED_MANIFEST
from .agd_rescue_authority import _aliases, _parent
from .agd_source_resolution import _AUDIT_FILE, _audit_index
from .agd_ec_substitution import _ontology, _CHEBI


@lru_cache(8192)
def _shape(graph):
    """Use a permissive query only to locate potential cuts, never as proof."""
    mol = Chem.MolFromSmiles(graph)
    query = Chem.RWMol(mol)
    for atom in mol.GetAtoms():
        n = atom.GetAtomicNum()
        token = f"[#{n};D{atom.GetDegree()}]" if n else "*"
        query.ReplaceAtom(atom.GetIdx(), Chem.AtomFromSmarts(token))
    return query


@lru_cache(32768)
def _mol(smiles):
    return Chem.MolFromSmiles(smiles)


@lru_cache(8192)
def _narrow(graph, core):
    """A child may specify *missing* stereo. Restore H+/charge before comparison."""
    if graph == core:
        return {}
    source, target = _mol(graph), _mol(core)
    if (source.GetNumAtoms(), source.GetNumBonds()) != (target.GetNumAtoms(), target.GetNumBonds()):
        return None
    for mapping in target.GetSubstructMatches(_shape(graph), uniquify=False, maxMatches=0):
        edits = []
        restored = Chem.RWMol(target)
        for i, j in enumerate(mapping):
            a, b = source.GetAtomWithIdx(i), restored.GetAtomWithIdx(j)
            delta = b.GetTotalNumHs() - a.GetTotalNumHs()
            if (a.GetAtomicNum() != b.GetAtomicNum() or a.GetIsAromatic() != b.GetIsAromatic()
                    or b.GetFormalCharge() - a.GetFormalCharge() != delta
                    or (delta and (abs(delta) != 1 or a.GetAtomicNum() not in (7, 8, 15, 16)))):
                break
            if delta:
                b.SetFormalCharge(a.GetFormalCharge())
                b.SetNoImplicit(True)
                b.SetNumExplicitHs(a.GetTotalNumHs())
                edits.append([i, j, a.GetSymbol(), delta])
        else:
            try:
                Chem.SanitizeMol(restored)
            except ValueError:
                continue
            if (Chem.MolToSmiles(restored, isomericSmiles=False)
                    != Chem.MolToSmiles(source, isomericSmiles=False)):
                continue
            # Unknown stereocentres in the query impose no restriction. Any
            # specified tetrahedral site or double bond must still match.
            if restored.HasSubstructMatch(source, useChirality=True):
                return dict(proton_edits=edits, restored_core=Chem.MolToSmiles(restored))
    return None


@lru_cache(16384)
def _instances(graph, target):
    """Extract exact fragments and retain the cut core for independent replay."""
    mol = _mol(target)
    anchors = [(a.GetIdx(), a.GetNeighbors()[0].GetIdx()) for a in _mol(graph).GetAtoms()
               if a.GetAtomicNum() == 0]
    if mol.GetNumAtoms() < _mol(graph).GetNumAtoms():
        return []
    cores = set()
    for hit in mol.GetSubstructMatches(_shape(graph), maxMatches=0):
        bonds = [mol.GetBondBetweenAtoms(hit[i], hit[j]) for i, j in anchors]
        if any(b.IsInRing() for b in bonds):
            continue
        split = Chem.FragmentOnBonds(mol, [b.GetIdx() for b in bonds],
                                     dummyLabels=[(0, 0)] * len(bonds))
        for part in Chem.GetMolFrags(split):
            if hit[anchors[0][1]] in part:
                cores.add(Chem.MolFragmentToSmiles(split, part))
    proofs = []
    for core in sorted(cores):
        edit = _narrow(graph, core)
        if edit is None:
            continue
        for sites in _cuts(mol, core, *_query(core)):
            proofs.append(dict(core=core, sites=sites, **edit))
    return proofs


def _methylene(piece):
    """If the R boundary crosses exactly one unbranched CH2, move the cut there."""
    mol = _mol(piece)
    star, = (a for a in mol.GetAtoms() if a.GetAtomicNum() == 0)
    atom, = star.GetNeighbors()
    if (atom.GetAtomicNum() != 6 or atom.GetDegree() != 2 or atom.GetTotalNumHs() != 2
            or atom.IsInRing() or atom.GetFormalCharge() or atom.GetIsotope()):
        return None
    result = Chem.RWMol(mol)
    result.ReplaceAtom(atom.GetIdx(), Chem.Atom(0))
    result.RemoveAtom(star.GetIdx())
    Chem.SanitizeMol(result)
    return Chem.MolToSmiles(result)


def _class_guard(name, target, sites):
    """Retain explicit chain-length limits not encoded by the wildcard."""
    name = name.casefold()
    if re.search(r"\b(etf|tubulin|histone|ferredoxin|actin|residues?)\b", name):
        return "scope_unverified_macromolecular_context"
    if re.fullmatch(r"cpd[-_0-9]+", name):
        return "scope_unidentified_class"
    if "glycopeptide" in name and not _mol(target).HasSubstructMatch(
            Chem.MolFromSmarts("[N]-[C;X4]-[C](=O)-[N]-[C;X4]-[C](=O)")):
        return "scope_missing_peptide_backbone"
    if name == "hydroxy-acyl-coa" and not any(
            _mol(piece).HasSubstructMatch(Chem.MolFromSmarts("[C]-[OH]")) for piece, *_ in sites):
        return "scope_missing_hydroxy_acyl"
    if "fatty acyl" in name:
        # Require a hydrocarbon tail, not another amino acid or a steroid.
        for piece, *_ in sites:
            atoms = list(_mol(piece).GetAtoms())
            if len(atoms) < 4 or any(a.IsInRing() or a.GetAtomicNum() not in (0, 6) for a in atoms):
                return "scope_no_fatty_acyl_chain"
    if "oleoyl" in name or "octadecenoyl" in name and "9z" in name:
        # An explicit 18:1(9Z) cannot be satisfied by a generic glycerol core.
        oleoyl = Chem.MolFromSmarts(r"[O,N]C(=O)CCCCCCC/C=C\CCCCCCC[CH3]")
        n = len(_mol(target).GetSubstructMatches(oleoyl, useChirality=True, maxMatches=0))
        if n < (2 if name.startswith("di-") else 1):
            return "scope_missing_named_oleoyl"
    chain = re.fullmatch(r"c(\d+)-coa", name)
    if chain or name == "short-chain acyl-coa":
        # A CoA scaffold has 21 carbons; count only the acyl substituent.
        n = sum(a.GetAtomicNum() == 6 for a in _mol(target).GetAtoms()) - 21
        if chain and n != int(chain[1]):
            return "scope_explicit_acyl_length"
        if not chain and not 2 <= n <= 6:
            return "scope_not_short_chain_acyl"
    if name == "higher fatty acid":
        atoms = list(_mol(target).GetAtoms())
        if sum(a.GetAtomicNum() == 6 for a in atoms) < 13 or any(a.IsInRing() for a in atoms):
            return "scope_no_higher_fatty_acid_witness"
    if name in {"nad-p-or-nop", "nadh-p-or-nop"} and sites[0][0] != "*P(=O)([O-])[O-]":
        return "scope_not_optional_phosphate"
    if name in {"alditol", "alditols", "aldose", "aldoses"}:
        atoms = list(_mol(target).GetAtoms())
        if any(a.IsInRing() or a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge() for a in atoms):
            return "scope_not_open_chain_sugar"
        for a in atoms:
            if a.GetAtomicNum() == 8:
                if a.GetDegree() != 1:
                    return "scope_conjugated_sugar"
            elif sum(b.GetAtomicNum() == 8 for b in a.GetNeighbors()) != 1:
                return "scope_not_polyhydroxylated"
        if sum(a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 0 for a in atoms) != int("aldose" in name):
            return "scope_wrong_carbonyl_count"
    if name in {"dipeptides", "dpep"}:
        # Exclude longer peptide chains hidden in either R group.
        amide = Chem.MolFromSmarts("[N]-[C;X4]-[C](=O)-[N]-[C;X4]-[C](=O)")
        if len(_mol(target).GetSubstructMatches(amide, maxMatches=0)) != 1:
            return "scope_not_dipeptide"
    if name in {"phospholipids", "lecithin"}:
        # The phospholipid pattern includes an extra R at its head group.
        for piece, element, *_ in sites:
            if element == 6 and not _mol(piece).HasSubstructMatch(Chem.MolFromSmarts("[#0]-[#6]")):
                return "scope_not_glycerolipid_acyl"
    return ""


def _shuttle(gaps):
    """Only the same named, structured cargo on both sides of a membrane."""
    if len(gaps) != 2:
        return False
    a, b = gaps
    if (a["compound_id"] != b["compound_id"] or a["role"] == b["role"]
            or Fraction(a["coefficient"]) != -Fraction(b["coefficient"])):
        return False
    return bool(re.search(
        r"dipeptides?|^dpep$|phosphatidyl|diacyl|phospholipid|lecithin|cardiolipin|"
        r"acylglycerol|alditol|plasmenylethanolamine|acyl-coa|c\d+-coa|beta-lactams",
        a["source_name"], re.I))


def _fragments(rows, assignment):
    """Match position-aware fragments after checking the original class predicates."""
    if len(rows) < 2:
        return "unpaired_R", {}
    if reason := _check_assignment(rows, assignment):
        return reason, {}
    for row, (target, sites) in zip(rows, assignment):
        if reason := _class_guard(row["source_name"], target, sites):
            return reason, {}
    sizes = [len(sites) for _, sites in assignment]
    if sizes == [1, 1]:
        if Fraction(rows[0]["coefficient"]) != -Fraction(rows[1]["coefficient"]):
            return "R_multiplicity", {}
        left, right = (sites[0] for _, sites in assignment)
        if left[0] == right[0]:
            return "", {}
        for i, (longer, shorter) in enumerate(((left, right), (right, left))):
            if shorter[1] == 6 and _methylene(longer[0]) == shorter[0]:
                return "", dict(methylene_in_R_slot=rows[i]["slot"], common_tail=shorter[0])
        return "different_R", {}
    mode = "paired" if len(sizes) == 2 and len(set(sizes)) == 1 else "split"
    delta = Counter()
    for row, (_, sites) in zip(rows, assignment):
        for piece in _parts(sites, mode):
            delta[piece] += Fraction(row["coefficient"])
    return ("different_R" if any(delta.values()) else ""), {}


def _source(db, record, terms, gaps, compounds):
    """Rebuild all slots from the signed upstream equation, not AGD aliases."""
    raw, = db.execute("SELECT details FROM modelseed_annotation_intake WHERE source_id=?",
                      (record["source_id"],)).fetchone()
    projection = _signed_slots(json.loads(raw), terms)
    if len(gaps) != len({g["slot"] for g in gaps}) or len(projection) != len(terms):
        return "merged_source_slots", []
    by_slot = {int(g["slot"]): g for g in gaps}
    rows = []
    for slot, mid, role, q in terms:
        entries = projection[mid, role]
        if len(entries) != 1:
            return "merged_source_slots", []
        cid, _, original = entries[0]
        if Fraction(original) != Fraction(q):
            raise ValueError("Non-unit projection of source terms")
        f, z, graph, name = compounds[cid]
        generic = slot in by_slot
        if generic:
            g = by_slot[slot]
            if (cid, mid, q, str(role)) != (g["compound_id"], g["metabolite_id"],
                                           g["coefficient"], g["role"]):
                raise ValueError("R slot no longer matches its source")
            status, graph = pattern(g["smiles"], g["formula"], g["charge"])
            if status != "ok":
                return status, []
            name = g["source_name"]
        else:
            if not _composition(f) or z in ("", None, "null", "10000000"):
                return "no_fixed_composition", []
            mol, status = _molecule(graph)
            if not mol:
                return "fixed_" + status, []
            graph = Chem.MolToSmiles(mol)
        rows.append(dict(slot=slot, metabolite_id=mid, role=role, coefficient=q, compound_id=cid,
                         graph=graph, source_name=name, generic=generic, formula=f, charge=z,
                         allow_stereo=record["outcome"] in {"unverified_fixed_structure",
                                                            "unverified_source_identity"}))
    return "", rows


@lru_cache(8192)
def _fixed_stereo(name, graph, target, formula, charge):
    """One unsigned stereocentre with no overriding stereochemical name."""
    if not name or re.search(r"(?i)alpha|beta|[αβ]|\([0-9]*[rs]\)|\b(?:cis|trans)\b", name):
        return None
    mol = _mol(graph)
    if mol.GetNumAtoms() != _mol(target).GetNumAtoms() or mol.GetNumBonds() != _mol(target).GetNumBonds():
        return None
    # A constitutional name with numeric locants and no stereo descriptor
    # permits a narrower record, never a reversal of specified stereochemistry.
    constitutional = re.match(r"\d+(?:,\d+)*-[A-Za-z]", name) and not re.search(
        r"(?i)\b[dlrsez]\b|[+−]|racem|meso|threo|erythro", name)
    indices = []
    for site in Chem.FindPotentialStereo(mol):
        if site.specified == Chem.StereoSpecified.Specified:
            continue
        if site.type != Chem.StereoType.Atom_Tetrahedral:
            return None
        atom = mol.GetAtomWithIdx(site.centeredOn)
        if atom.GetAtomicNum() == 16 and atom.GetFormalCharge() == 1:
            indices.append(atom.GetIdx())
        if atom.GetAtomicNum() == 6:
            oxygens = {a.IsInRing() for a in atom.GetNeighbors() if a.GetAtomicNum() == 8}
            if constitutional or (atom.IsInRing() and oxygens == {False, True}):
                indices.append(atom.GetIdx())
    if len(indices) != 1:
        return None
    for orientation in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        updated = Chem.RWMol(mol)
        updated.GetAtomWithIdx(indices[0]).SetChiralTag(orientation)
        expanded = Chem.MolToSmiles(updated)
        if expanded == graph or _concrete(expanded) != "ok":
            continue
        status, replay = _form(expanded, target, formula, charge)
        tested = replay["resonance"] if replay else expanded
        if (status == "identical" or replay) and _narrow(tested, target) is not None:
            return dict(identity="independently_specified_stereo", center=indices[0],
                        specialized_source=expanded, replay=replay or {})
    return None


def _choices(row, target):
    if row["generic"]:
        return _instances(row["graph"], target)
    status, proof = _form(row["graph"], target, row["formula"], row["charge"])
    if status == "identical":
        return [dict(identity=status)]
    if proof:
        return [dict(identity=status, replay=proof)]
    if row.get("allow_stereo") and (stereo := _fixed_stereo(
            row["source_name"], row["graph"], target, row["formula"], row["charge"])):
        return [stereo]
    return []


def _align(rows, terms, scale, role_map):
    if not rows:
        yield []
        return
    row = rows[0]
    for i, (slot, mid, role, q, graph) in enumerate(terms):
        if role_map[row["role"]] != role or Fraction(row["coefficient"]) * scale != q:
            continue
        for proof in _choices(row, graph):
            step = dict(source_slot=row["slot"], compound=row["compound_id"],
                        source_graph=row["graph"], child_slot=slot, child_metabolite=mid,
                        child_graph=graph, **proof)
            for tail in _align(rows[1:], terms[:i] + terms[i + 1:], scale, role_map):
                yield [step] + tail


def _match(source, target):
    rows = sorted((r for r in source if r["graph"] != "[H+]"), key=lambda r: r["generic"])
    terms = [t for t in target if t[-1] != "[H+]"]
    if len(terms) != len(rows) or not rows:
        return "different_arity", None
    generics = [r for r in rows if r["generic"]]
    if len(generics) < 2:
        return "unpaired_R", None
    sites = sorted({r["role"] for r in source})
    roles = sorted({t[2] for t in target})
    if len(sites) != len(roles):
        return "different_compartment_count", None
    # A metabolic equation can have an extra H+ in its independent record.
    # Across membranes require the *same* proton vector in each compartment.
    source_h = {r["role"]: Fraction(r["coefficient"]) for r in source if r["graph"] == "[H+]"}
    target_h = {t[2]: t[3] for t in target if t[-1] == "[H+]"}
    reason = "different_stoichiometry"
    for scale in sorted({q / Fraction(rows[0]["coefficient"]) for _, _, _, q, _ in terms}):
        if sorted(Fraction(r["coefficient"]) * scale for r in rows) != sorted(t[3] for t in terms):
            continue
        for perm in permutations(roles):
            role_map = dict(zip(sites, perm))
            h_change = {k: str(target_h.get(role_map[k], 0) / scale - source_h.get(k, 0))
                        for k in sites if target_h.get(role_map[k], 0) != scale * source_h.get(k, 0)}
            if len(sites) > 1 and h_change:
                reason = "different_transmembrane_protons"
                continue
            if reason == "different_stoichiometry":
                reason = "incompatible_participant"
            for steps in _align(rows, terms, scale, role_map):
                assignment = [(s["child_graph"], s["sites"]) for s in steps if "sites" in s]
                reason, shift = _fragments(generics, assignment)
                if reason:
                    continue
                if len(sites) > 1 and any(s.get("proton_edits") or s.get("replay") for s in steps):
                    reason = "transport_form_change"
                    continue
                return "", dict(signed_scale=str(scale), role_map=role_map, slots=steps,
                                proton_change=h_change, **shift)
    return reason, None


def _fixed_key(formula):
    """Index only, never evidence. Protonation does not change the heavy atoms."""
    return tuple(sorted((e, n) for e, n in _composition(formula).items() if e != "H"))


def _replay_balance(rows, proof):
    """Every residual must be explained by the actual matched atom/slot edits."""
    coefficients = {r["slot"]: Fraction(r["coefficient"]) for r in rows}
    terms = [(r["formula"], r["charge"], coefficients[r["slot"]]) for r in rows]
    for step in proof["slots"]:
        q = coefficients[step["source_slot"]]
        for edit in step.get("proton_edits", step.get("replay", {}).get("forward", [])):
            terms.append(("H", 1, q * edit[-1]))
    terms.extend(("H", 1, Fraction(q)) for q in proof["proton_change"].values())
    if "methylene_in_R_slot" in proof:
        terms.append(("CH2", 0, coefficients[proof["methylene_in_R_slot"]]))
    return balance(terms)


def _no_ec_metabolic(rows, index):
    """Require one paired R transformation and an independently checkable anchor."""
    pair = [r for r in rows if r["generic"]]
    if (len(pair) != 2 or pair[0]["compound_id"] == pair[1]["compound_id"]
            or Fraction(pair[0]["coefficient"]) != -Fraction(pair[1]["coefficient"])
            or pair[0]["graph"].count("*") != pair[1]["graph"].count("*")):
        return "no_unambiguous_R_pair", set()
    if any(not r["source_name"].strip() or re.fullmatch(r"(?i)(?:cpd[-_0-9]+|.*unspecified.*)",
                                                        r["source_name"]) for r in pair):
        return "no_explicit_R_class", set()
    core = [r for r in rows if r["graph"] != "[H+]"]
    anchors = [r for r in core if not r["generic"]]
    if not anchors:
        return "no_fixed_anchor", set()
    if balance([(r["formula"], r["charge"], Fraction(r["coefficient"])) for r in rows]):
        return "no_EC_source_not_balanced", set()
    targets = set.intersection(*(index[len(core), _fixed_key(r["formula"])] for r in anchors))
    return ("" if targets else "no_open_EC_equation_with_fixed_composition"), targets


def _inventory(db, base, parents):
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(base / "molecules.tsv")
              if r["status"] == "ok"}
    composition = {m: (f, z) for m, f, z in db.execute("SELECT id, formula, charge FROM metabolite")}
    possible = dict(db.execute("""
        SELECT id, partition FROM reaction WHERE (lower_bound<0 OR upper_bound>0)
        AND NOT coalesce(json_extract(annotations,'$.annotation_only'),0)
        AND NOT coalesce(json_extract(annotations,'$.generic_derived'),0)"""))
    codes = defaultdict(lambda: defaultdict(list))
    for rid, ec, namespace, sid in db.execute("""
            SELECT reaction_id,ec,evidence_source,source_id FROM reaction_ec_evidence
            WHERE evidence_source!='generic_inherited' ORDER BY 1,2,3,4"""):
        if re.fullmatch(r"[1-7](?:\.\d+){3}", ec) and (rid in possible or rid in parents):
            codes[rid][ec].append((namespace, sid))
    terms = defaultdict(list)
    for rid, *row in db.execute("""
            SELECT reaction_id,slot,metabolite_id,role,coefficient
            FROM reaction_term ORDER BY reaction_id,slot"""):
        if rid in parents or rid in codes or possible.get(rid) == "transport":
            terms[rid].append(row)
    index, concrete = defaultdict(set), {}
    for rid, group in sorted(possible.items()):
        if (rid not in codes and group != "transport") or not all(m in graphs for _, m, _, _ in terms[rid]):
            continue
        equation = [(i, m, r, Fraction(q), graphs[m]) for i, m, r, q in terms[rid]]
        if not signature([(g, r, q) for i, m, r, q, g in equation]):
            continue
        if balance([(*composition[m], q) for i, m, r, q, g in equation]):
            continue
        concrete[rid] = equation
        if group == "transport":
            index["shuttle", len(equation)].add(rid)
        elif codes[rid]:
            core = [m for _, m, _, _, g in equation if g != "[H+]"]
            for mid in core:
                index[len(core), _fixed_key(composition[mid][0])].add(rid)
        for ec in codes[rid]:
            index[group, ec].add(rid)
    return terms, codes, index, concrete


def _authority(root, parents, compounds):
    """A ModelSEED alias may impose a narrower class than the SEED R drawing."""
    raw = root / "var/reaction-integration/modelseed-2026/raw"
    meta = json.loads(_check(raw / "snapshot.json", _SEED_MANIFEST).read_text())
    refs = _aliases(raw, meta, "Reaction", "Rhea")
    classes = _aliases(raw, meta, "Compound", "ChEBI")
    ledger = root / _AUDIT_FILE
    info = ledger.stat()
    records = _audit_index(ledger, (info.st_ino, info.st_size, info.st_ctime_ns))
    keys = {k for r in parents.values() for k in refs.get(r["source_id"], ())}
    wanted = {t["accession"] for k in keys if k in records for t in records[k]["participants"]}
    _, smiles = _ontology(root / _CHEBI, wanted)
    return refs, records, classes, smiles, {k: (n, f, z, g) for k, (f, z, g, n) in compounds.items()}


def _upstream(record, rows, context, no_ec, proof=None):
    refs, records, classes, smiles, compounds = context
    ids = refs.get(record["source_id"], ())
    if not ids:
        return ("no_EC_requires_independent_class" if no_ec else ""), {}
    if any(k not in records for k in ids):
        return "unresolved_upstream_alias", {}
    masters = sorted({records[k]["master_id"] for k in ids})
    if len(masters) != 1:
        return "ambiguous_upstream_alias", dict(masters=masters)
    master = records[masters[0]]
    if master["rhea_status"] != "Approved":
        return "upstream_not_approved", dict(masters=masters)
    if record["partition"] == "transport":
        if not master["source_transport"]:
            return "upstream_not_transport", {}
        return "", dict(masters=masters, equation=master["equation"])
    slots = {(r["metabolite_id"], r["role"]): [(r["compound_id"], r["role"], r["coefficient"])]
             for r in rows}
    reason, evidence = _parent(record, master, slots, compounds, classes, smiles)
    witness = dict(masters=masters, equation=master["equation"], check=evidence)
    # A Rhea fixed term can have exactly the same unsigned centre as the
    # originating ModelSEED term. Independently specialize *both* drawings to
    # the actual child, then replay the original upstream equation atomically.
    if reason == "unresolved_target_structure" and not no_ec and any(r["allow_stereo"] for r in rows):
        if proof is None:
            return "", dict(witness, require_fixed_check=True)
        key, cid = evidence["chebi"], evidence["compound"]
        term = next(t for t in master["participants"] if t["accession"] == key)
        for step in proof["slots"]:
            if step["compound"] != cid or "specialized_source" not in step:
                continue
            extra = _fixed_stereo(term["name"], Chem.MolToSmiles(_mol(smiles[key])),
                                  step["child_graph"], term["formula"], term["charge"])
            if not extra:
                break
            source = (*compounds[cid][:3], step["specialized_source"])
            reason, evidence = _parent(record, master, slots, ChainMap({cid: source}, compounds),
                                       classes, ChainMap({key: extra["specialized_source"]}, smiles))
            witness.update(check=evidence, upstream_stereo=extra)
            break
    if reason != "ok":
        return "upstream_" + reason, witness
    return "", witness


def _scope_context(title, upstream, proof):
    """Apply the more specific source labels as vetoes, not as permission."""
    text = (title + " " + upstream.get("equation", "")).casefold().replace("-", " ")
    by_id = upstream.get("check", {}).get("generic_context", {})
    for slot in proof["slots"]:
        if "sites" not in slot:
            continue
        name = by_id.get(slot["compound"], {}).get("family_name", "")
        if name:
            reason = _class_guard(name, slot["child_graph"], slot["sites"])
            if reason:
                return reason
        if "fatty acid" in text or "fatty acyl" in text:
            if "fatty acid" in name or "fatty acyl" in name:
                for fragment, *_ in slot["sites"]:
                    atoms = list(_mol(fragment).GetAtoms())
                    if len(atoms) < 4 or any(a.IsInRing() or a.GetAtomicNum() not in (0, 6) for a in atoms):
                        return "upstream_not_fatty_acyl"
        if "SCCNC(=O)CCNC" not in slot["child_graph"]:
            continue
        if not ("long chain" in text or "short chain" in text or "lchad" in text):
            continue
        if len(slot["sites"]) != 1:
            return "indeterminate_acyl_length"
        tail = _mol(slot["sites"][0][0])
        if any(a.IsInRing() or a.GetAtomicNum() not in (0, 6) or a.GetDegree() > 2 for a in tail.GetAtoms()):
            return "indeterminate_acyl_length"
        n = sum(a.GetAtomicNum() == 6 for a in _mol(slot["child_graph"]).GetAtoms()) - 21
        if "very long chain" in text:
            fits = n >= 22
        elif "short chain" in text:
            fits = 2 <= n <= 6
        else:
            fits = 13 <= n <= 21
        if not fits:
            return "upstream_acyl_length_conflict"
    return ""


def audit_forms(root: Path, base: Path, out: Path) -> dict:
    """Audit every unlinked, missing-formula parent against the frozen DB."""
    out.mkdir(parents=True, exist_ok=True)
    cohort = {r["reaction_id"] for r in _rows(base / "trace/missing_reactions.tsv")}
    parents = {r["reaction_id"]: r for r in _rows(base / "decisions.tsv")
               if r["reaction_id"] in cohort and r["child_count"] == "0"}
    gaps = defaultdict(list)
    for row in _rows(base / "resolved_slots.tsv"):
        if row["reaction_id"] in parents:
            gaps[row["reaction_id"]].append(row)
    if gaps.keys() != parents.keys():
        raise ValueError("Missing source slots for the unlinked cohort")
    links, decisions = [], []
    with closing(sqlite3.connect((base / "alphagem_master.sqlite").resolve().as_uri()
                                 + "?mode=ro", uri=True)) as db, rdBase.BlockLogs():
        compounds = {cid: (f, z, g, name) for cid, f, z, g, name in db.execute("""
            SELECT source_id,json_extract(decision,'$.source_formula'),
                   json_extract(decision,'$.source_charge'),json_extract(decision,'$.source_smiles'),
                   json_extract(decision,'$.original_name')
            FROM modelseed_compound_intake""")}
        terms, codes, index, concrete = _inventory(db, base, parents)
        context = _authority(root, parents, compounds)
        for rid, record in sorted(parents.items()):
            detail = dict(source=record["source_id"], prior=record["outcome"])
            shuttle = record["partition"] == "transport" and _shuttle(gaps[rid]) and not codes[rid]
            no_ec = record["partition"] == "metabolic" and not codes[rid]
            if record["causes"] != "R" or record["outcome"] in (
                    "invalid_generic_structure", "hidden_identity_conflict"):
                reason = record["outcome"]
                detail["prior_detail"] = json.loads(record["detail"])
            elif not codes[rid] and not shuttle and not no_ec:
                reason = "no_independent_complete_EC"
            else:
                reason, rows = _source(db, record, terms[rid], gaps[rid], compounds)
                if not reason:
                    reason, upstream = _upstream(record, rows, context, no_ec)
                    if upstream:
                        detail["source_context"] = upstream
                if no_ec:
                    if not reason:
                        for row in rows:
                            row["allow_stereo"] = False
                        reason, targets = _no_ec_metabolic(rows, index)
                        detail["open_EC_equations_with_fixed_composition"] = len(targets)
                elif shuttle:
                    targets = index["shuttle", len(terms[rid])]
                    detail["same_arity_transport"] = len(targets)
                else:
                    targets = set().union(*(index[record["partition"], ec] for ec in codes[rid]))
                    detail["open_equations_with_shared_EC"] = len(targets)
                if not reason:
                    errors = Counter()
                    accepted = []
                    for child in sorted(targets):
                        error, proof = _match(rows, concrete[child])
                        if error:
                            errors[error] += 1
                            continue
                        if no_ec and "methylene_in_R_slot" in proof:
                            errors["no_EC_requires_exact_R_boundary"] += 1
                            continue
                        if _replay_balance(rows, proof):
                            errors["unexplained_source_balance"] += 1
                            continue
                        verified_context = upstream
                        if upstream.get("require_fixed_check"):
                            why, verified_context = _upstream(record, rows, context, no_ec, proof)
                            if why:
                                errors[why] += 1
                                continue
                        if conflict := _scope_context(record["name"], verified_context, proof):
                            errors[conflict] += 1
                            continue
                        if verified_context:
                            proof["source_context"] = verified_context
                        shared = sorted(codes[rid].keys() & codes[child].keys())
                        support = sorted(codes[child]) if no_ec else shared
                        evidence = {ec: [item for item in codes[child][ec] if item[1] != record["source_id"]]
                                    for ec in support}
                        if any(not values for values in evidence.values()):
                            errors["circular_annotation"] += 1
                            continue
                        proof.update(relation="independent_open_alternative", parent_modified=False,
                                     modelseed_id=record["source_id"], shared_ec=shared,
                                     independent_evidence=evidence, source_replay_residual={})
                        basis = "independent_EC_and_R_cut"
                        if any(s.get("identity") == "independently_specified_stereo" for s in proof["slots"]):
                            if not shared:
                                errors["fixed_stereo_requires_shared_EC"] += 1
                                continue
                            proof.update(inherit_ec=False)
                            basis = "independent_EC_fixed_stereo_and_R_cut"
                        if no_ec:
                            proof.update(source_ec_absent=True, child_ec=support, inherit_ec=False)
                            basis = "native_metabolic_exact_R_and_cosubstrates"
                        if shuttle:
                            rep, = db.execute("SELECT json_extract(annotations,'$.representative_legacy_id') "
                                              "FROM reaction WHERE id=?", (child,)).fetchone()
                            if not rep:
                                errors["missing_native_transport_source"] += 1
                                continue
                            proof.update(transport_source=rep, cargo_class=gaps[rid][0]["source_name"],
                                         inherit_direction=False, inherit_compartment=False)
                            basis = "native_transport_same_cargo"
                        links.append(dict(parent_id=rid, child_id=child, basis=basis,
                                          proof=json.dumps(proof, sort_keys=True)))
                        accepted.append(child)
                    reason = ("verified_open_alternative" if accepted else
                              "no_compatible_equation" if targets else "no_same_arity_transport"
                              if shuttle else "no_open_equation_with_shared_EC")
                    detail.update(rejected=errors, accepted=accepted)
            decisions.append(dict(parent_id=rid, reason=reason, detail=json.dumps(detail, sort_keys=True)))
    _export(out / "decisions.tsv", ["parent_id", "reason", "detail"], decisions)
    _export(out / "links.tsv", ["parent_id", "child_id", "basis", "proof"], links)
    return dict(parents=len(decisions), linked_parents=len({r["parent_id"] for r in links}),
                links=len(links), children=len({r["child_id"] for r in links}),
                outcomes=dict(Counter(r["reason"] for r in decisions)))
