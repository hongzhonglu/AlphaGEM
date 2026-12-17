"""Audit source versus adopted residuals without patching the original equation.

A per-role compensating proton is permitted only for an already balanced
source. Replay every changed molecular form by editing H and formal charge at
the same atom in both directions, allowing a resonance drawing of the input.
A net elemental difference alone never licenses adding H+, water or an electron.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_reaction_database import AGDReactionDatabase
from .agd_source_resolution import resolve_rhea
from .agd_ez_index import _composition, _molecule
from .agd_formula_graph import _concrete, unresolved_stereo
from .agd_formula_join import balance, signature
from .agd_formula_trace import (
    _AGD_MANIFEST, _REACTIONS, _SEED_MANIFEST, _check, _representatives, _rows,
    _signed_slots, _snapshot, _write,
)


def _edit(source, target, mapping):
    """Change only H and Q, never bonds; require the exact target isomer."""
    mol = Chem.RWMol(source)
    edits = []
    for i, j in enumerate(mapping):
        atom = mol.GetAtomWithIdx(i)
        other = target.GetAtomWithIdx(j)
        dh = other.GetTotalNumHs() - atom.GetTotalNumHs()
        if (other.GetFormalCharge() - atom.GetFormalCharge() != dh
                or atom.GetIsAromatic() != other.GetIsAromatic()):
            return None
        if not dh:
            continue
        if atom.GetAtomicNum() not in (7, 8, 15, 16):
            return None
        edits.append([i, j, atom.GetSymbol(), dh])
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(other.GetTotalNumHs())
        atom.SetFormalCharge(other.GetFormalCharge())
    try:
        Chem.SanitizeMol(mol)
    except ValueError:
        return None
    if Chem.MolToSmiles(mol) == Chem.MolToSmiles(target):
        return edits
    return None


def _replay(start, end):
    if (start.GetNumAtoms() != end.GetNumAtoms()
            or start.GetNumBonds() != end.GetNumBonds() or unresolved_stereo(start)):
        return None
    query = Chem.RWMol(start)
    for atom in start.GetAtoms():
        query.ReplaceAtom(atom.GetIdx(), Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]"))
    for mapping in end.GetSubstructMatches(query, uniquify=False, maxMatches=0):
        forward = _edit(start, end, mapping)
        if forward is None:
            continue
        inverse = [mapping.index(i) for i in range(len(mapping))]
        reverse = _edit(end, start, inverse)
        if reverse is not None:
            return dict(mapping=mapping, forward=forward, reverse=reverse)
    return None


@lru_cache(None)
def _form(start, end, formula, charge):
    """Both directions must recover complete, isotope- and stereo-specific graphs."""
    with rdBase.BlockLogs():
        source, status = _molecule(start)
        if not source:
            return "source_" + status, None
        if (Chem.GetFormalCharge(source) != Fraction(str(charge))
                or _composition(re.sub(r"[+-]\d*$", "", CalcMolFormula(source))) != _composition(formula)):
            return "source_graph_formula_charge_conflict", None
        if not end or _concrete(end) != "ok":
            return "unresolved_target_structure", None
        if Chem.MolToSmiles(source) == end:
            return "identical", None
        target = Chem.MolFromSmiles(end)
        key = Chem.MolToInchiKey(source)
        if (not key or key.rsplit("-", 1)[0] != Chem.MolToInchiKey(target).rsplit("-", 1)[0]
                or any(a.GetAtomMapNum() or a.GetIsotope() or a.GetNumRadicalElectrons()
                       for a in source.GetAtoms())):
            return "incompatible_source_graph", None
        # Amidate anions can be drawn with an artificial imine double bond.
        # No arbitrary tautomerization: RDKit resonance preserves attached H.
        for resonance in Chem.ResonanceMolSupplier(source):
            drawing = Chem.MolToSmiles(resonance)
            normalized = Chem.MolFromSmiles(drawing)
            if normalized is None:
                continue
            replay = _replay(normalized, target)
            if replay:
                return "verified_form", dict(source=start, resonance=drawing, target=end, **replay)
    return "no_reversible_atomic_edit", None

def _carrier_target(slots, graphs, residual):
    """Use the discrepancy to search, never as evidence for a missing carrier."""
    if _kind(residual) not in ("water_with_possible_protons", "protons"):
        return None, "not_only_water_and_proton"
    if {s["role"] for s in slots} != {0}:
        return None, "site_evidence_required"
    net = {}
    for row in slots:
        graph = graphs[row["id"]]
        if not graph or graph in net:
            return None, "ambiguous_participant"
        net[graph] = Fraction(row["coefficient"])
    for k, g in (("O", "O"), ("charge", "[H+]")):
        net[g] = net.get(g, 0) - Fraction(residual.get(k, 0))
    vector = {g: n for g, n in net.items() if n}
    return vector, ""


def _seed_witness(equation, original, compounds):
    """Independent ModelSEED record must balance before converting to AGD forms."""
    terms = []
    for item in re.split(r";(?=[^;:]+:cpd\d+:\d+:)", equation):
        q, cid, role, _ = item.split(":", 3)
        terms.append((cid, role, Fraction(q)))
    if len({r for c, r, q in terms}) != 1:
        return None
    before = {row["source_id"]: Fraction(row["coefficient"]) for row in original}
    if len(before) != len(original) or len(terms) != len({c for c, r, q in terms}):
        return None
    core = {c: n for c, n in before.items() if compounds[c][2] not in {"O", "[H+]"}}
    after = {c: q for c, r, q in terms if compounds[c][2] not in {"O", "[H+]"}}
    if not core or core.keys() != after.keys():
        return None
    scale = {after[c] / core[c] for c in core}
    if len(scale) != 1 or 0 in scale:
        return None
    # All non-carrier IDs have the same frozen source structures, already
    # checked against the projection. New water or H+ must match literally.
    for c, role, q in terms:
        f, z, smile = compounds[c]
        if c not in core and _form(smile, smile, f, z)[0] != "identical":
            return None
    if not balance([(*compounds[c][:2], q) for c, role, q in terms]):
        return str(scale.pop())
    return None


def _reuse(database, root, records, terms, graphs, composition, compounds, equations):
    """Retrieve a distinct complete native equation, with no alias or EC transfer."""
    db = database.db
    ready, wanted = {}, set()
    for row in records:
        if row["group"] != "ordinary":
            continue
        slots = json.loads(row["slots"])
        vec, reason = _carrier_target(slots, graphs, json.loads(row["adopted_residual"]))
        if reason:
            row["reuse"] = reason
            continue
        key = signature([(g, 0, q) for g, q in vec.items()])
        if key is None:
            row["reuse"] = "degenerate_search"
            continue
        wanted.add(key)
        ready[row["reaction_id"]] = slots, vec, key
    matches, references = defaultdict(list), defaultdict(list)
    for rid, ns, sid in db.execute(
            "SELECT reaction_id,source,source_id FROM source_reaction "
            "WHERE source IN ('rhea','modelseed') ORDER BY source,source_id"):
        references[rid].append((ns, sid))
    for rid, in db.execute("""SELECT id FROM reaction WHERE partition='metabolic' AND
                              NOT coalesce(json_extract(annotations,'$.annotation_only'),0)"""):
        column = [(m, r, Fraction(q)) for _, m, r, q in terms[rid]]
        if not all(graphs.get(m) and r == 0 for m, r, q in column):
            continue
        vector = [(graphs[m], r, q) for m, r, q in column]
        key = signature(vector)
        if key in wanted and not balance([(*composition[m], q) for m, r, q in column]):
            matches[key].append((rid, {g: q for g, r, q in vector}))
    links = []
    for row in records:
        rid = row["reaction_id"]
        if rid not in ready:
            row.setdefault("reuse", "not_applicable")
            continue
        slots, vec, key = ready[rid]
        if len(matches[key]) != 1:
            row["reuse"] = "competing_native_equations" if matches[key] else "no_complete_native_equation"
            continue
        target, column = matches[key][0]
        scale, = {column[g] / q for g, q in vec.items()}
        edits = {}
        for s in slots:
            status, proof = _form(s["smiles"], graphs[s["id"]], s["raw_formula"], s["raw_charge"])
            if status not in ("identical", "verified_form"):
                row["reuse"] = "source_identity_conflict:" + status
                break
            if proof:
                edits[s["source_id"]] = proof
        else:
            witnesses = {}
            for ns, sid in references[target]:
                if ns == "modelseed" and sid != row["source_id"]:
                    eq, raw = equations[sid]
                    ratio = _seed_witness(raw, slots, compounds)
                    if ratio:
                        witnesses[ns + ":" + sid] = dict(equation=eq, signed_core_scale=ratio)
                elif ns == "rhea":
                    link = resolve_rhea(database, sid, resource_root=root)
                    if link.get("reaction_id") == target and link.get("equation_check") == "verified":
                        witnesses[ns + ":" + link["master_id"]] = dict(
                            sha256=link["source_sha256"], scale=link["scale_agd_vs_source"],
                            source_terms=link["source_terms"])
            if not witnesses:
                row["reuse"] = "no_independent_balanced_equation"
                continue
            row["reuse"] = "verified_distinct_complete_equation"
            delta = json.loads(row["adopted_residual"])
            evidence = dict(forms=edits, originals=witnesses, water=str(-Fraction(delta.get("O", 0))),
                            proton=str(-Fraction(delta.get("charge", 0))))
            links.append(dict(reaction_id=rid, source_id=row["source_id"], target_id=target,
                              witness=";".join(sorted(witnesses)), signed_scale=str(scale),
                              evidence=json.dumps(evidence)))
    return links


def _kind(delta):
    if delta is None:
        return "unavailable_source_composition"
    if not delta:
        return "balanced"
    if "R" in delta or "X" in delta:
        return "variable_group_count"
    if set(delta) - {"H", "O", "charge"}:
        return "other_elements"
    if set(delta) == {"charge"}:
        return "charge_only"
    if Fraction(delta.get("H", "0")) == 2 * Fraction(delta.get("O", "0")) + Fraction(delta.get("charge", "0")):
        return "water_with_possible_protons" if "O" in delta else "protons"
    return "other_hydrogen_oxygen_charge"


def _correct(slots, delta, graphs, proton, role_count):
    """Account for molecular form changes independently within each compartment."""
    changes = defaultdict(Fraction)
    errors, edits = {}, []
    corrected = []
    for row in slots:
        cid, mid, role = row["source_id"], row["id"], row["role"]
        q = Fraction(row["coefficient"])
        corrected.append((row["formula"], row["charge"], q))
        if mid not in graphs or row.get("restore_generic"):
            # R graphs were confirmed against the frozen source before computing
            # the generic residual. They are left untouched by the projection.
            continue
        status, proof = _form(row["smiles"], graphs[mid], row["raw_formula"], row["raw_charge"])
        if status == "identical":
            continue
        if not proof:
            errors[cid] = status
            continue
        dh = sum(entry[-1] for entry in proof["forward"])
        if (Fraction(str(row["charge"])) - Fraction(row["raw_charge"]) != dh
                or dh != -sum(entry[-1] for entry in proof["reverse"])):
            raise ValueError(f"Hydrogen delta disagrees with both structures: {cid}")
        changes[role] -= dh * q
        edits.append(dict(compound=cid, target=mid, role=role, coefficient=str(q), delta=dh, proof=proof))
    if errors:
        return "unverified_fixed_graph", None, errors

    changes = {r: value for r, value in sorted(changes.items()) if value}
    if sum(changes.values()) != -Fraction(delta.get("H", "0")) or balance(
            corrected + [("H", "1", q) for q in changes.values()]):
        raise ValueError("Unexpected residual after atom-level form replay")
    net = defaultdict(Fraction)
    for row in slots:
        net[row["id"], row["role"]] += Fraction(row["coefficient"])
    for role, q in changes.items():
        net[proton, role] += q
    if ({r for (m, r), q in net.items() if q} != set(range(role_count))
            or not signature([(m, r, q) for (m, r), q in net.items() if q])):
        return "lost_compartment_or_empty", None, {}
    return "verified_local_proton_form", {str(k): str(v) for k, v in changes.items()}, edits


def _hidden(slots, graphs, proton, role_count):
    """Undo an adopted loss of a variable placeholder in the projection only."""
    projected, hidden = [], []
    for slot in slots:
        if slot["id"] in graphs and _composition(slot["raw_formula"]).get("R"):
            hidden.append(slot)
            projected.append(dict(slot, formula=slot["raw_formula"], charge=slot["raw_charge"],
                                  restore_generic=True))
        else:
            projected.append(slot)
    if not hidden:
        return None, None, None
    residual = balance([(s["formula"], s["charge"], Fraction(s["coefficient"])) for s in projected])
    if _kind(residual) not in ("balanced", "protons"):
        return hidden, None, dict(unresolved_delta=residual)
    _, corrections, detail = _correct(projected, residual, graphs, proton, role_count)
    return hidden, corrections, detail


def _audit(database, root, base, frozen, reactions, directory):
    db = database.db
    residuals = {rid: json.loads(raw) for rid, raw in db.execute(
        "SELECT reaction_id,detail FROM formula_decision WHERE outcome='generic_imbalance'")}
    concrete = {rid: json.loads(raw) for rid, raw in db.execute("""
        SELECT reaction_id,json_extract(details,'$.residual') FROM modelseed_annotation_intake
        WHERE outcome='new_independent_annotation_only'
          AND json_array_length(details,'$.missing_composition')=0""")}
    composition = {mid: (f, q) for mid, f, q in db.execute("SELECT id,formula,charge FROM metabolite")}
    graphs = {row["metabolite_id"]: row["smiles"] for row in _rows(base / "molecules.tsv")}
    if graphs.keys() != {mid for mid, (f, _) in composition.items() if f}:
        raise ValueError("Unexpected concrete molecule coverage")
    proton, = (mid for mid, in db.execute(
        "SELECT metabolite_id FROM modelseed_compound_intake "
        "WHERE json_extract(decision,'$.source_smiles')='[H+]'"))
    if graphs[proton] != "[H+]" or composition[proton] != ("H", 1):
        raise ValueError("Unverified proton")
    terms = defaultdict(list)
    for rid, *term in db.execute("SELECT reaction_id,slot,metabolite_id,role,coefficient "
                                 "FROM reaction_term ORDER BY reaction_id,slot"):
        terms[rid].append(term)
    records, corrections, hidden_rows = [], [], []
    expected = residuals | concrete
    for rid, sid, rec in _representatives(db, directory, reactions, expected.keys()):
        raw = _signed_slots(rec, terms[rid])
        slots = []
        for (mid, role), parts in raw.items():
            for cid, site, q in parts:
                f, charge, smi = frozen[cid]
                adopted, aq = composition[mid]
                if not adopted:
                    adopted, aq = f, charge
                slots.append(dict(source_id=cid, id=mid, source_role=site, role=role,
                                  coefficient=q, raw_formula=f, raw_charge=charge, smiles=smi,
                                  formula=adopted, charge=aq))
        source = None
        if all(_composition(s["raw_formula"]) and s["raw_charge"] not in ("", "null", "10000000")
               for s in slots):
            source = balance([(s["raw_formula"], s["raw_charge"], Fraction(s["coefficient"])) for s in slots])
        current = balance([(s["formula"], s["charge"], Fraction(s["coefficient"])) for s in slots])
        if current != expected[rid] or not current:
            raise ValueError(f"Adopted equation balance mismatch {rid}")
        group = "generic" if rid in residuals else "ordinary"
        mode = _kind(current)
        errors = {}
        if source is None:
            verdict = "incomplete_source"
        elif source:
            verdict = "already_unbalanced_source" if source == current else "source_and_mapping_residuals"
        elif mode != "protons":
            verdict = "nonproton_form_change"
        else:
            verdict, adjustments, proof = _correct(slots, current, graphs, proton, len(rec["roles"]))
            if adjustments:
                corrections.append(dict(reaction_id=rid, source_id=sid, group=group, proton_id=proton,
                                        adjustments=json.dumps(adjustments), evidence=json.dumps(proof)))
            else:
                errors = proof
        hidden_status = ""
        if source == {}:
            hidden, adjustments, proof = _hidden(slots, graphs, proton, len(rec["roles"]))
            if hidden:
                if adjustments is None:
                    hidden_status = "unverified_after_restore"
                    errors["hidden"] = proof
                else:
                    hidden_status = "verify_generic_slots"
                    hidden_rows.append(dict(reaction_id=rid, source_id=sid, group=group, proton_id=proton,
                                            adjustments=json.dumps(adjustments), evidence=json.dumps(proof),
                                            hidden_slots=json.dumps(hidden)))
        records.append(dict(reaction_id=rid, source_id=sid, group=group, partition=rec["partition"],
                            source_equation=rec["source_equation"], source_kind=_kind(source),
                            source_residual=json.dumps(source), adopted_kind=mode, adopted_residual=json.dumps(current),
                            verdict=verdict, hidden_status=hidden_status, errors=json.dumps(errors), slots=json.dumps(slots),
                            same_accession=";".join(rec.get("same_source_accession_different_equation", []))))
    links = _reuse(database, root, records, terms, graphs, composition, frozen, reactions)
    return records, corrections, hidden_rows, links


def audit_residual(root: Path, base: Path, out: Path) -> dict:
    """Verify source projections for all R2 residuals. Never overwrite an input."""
    folder = Path(root) / "var/reaction-integration"
    directory = folder / "full/alphagem-agd-id-v2.7"
    raw = folder / "modelseed-2026/raw"
    agd = json.loads(_check(directory / "summary.json", _AGD_MANIFEST).read_bytes())
    seed = json.loads(_check(raw / "snapshot.json", _SEED_MANIFEST).read_bytes())
    _check(directory / _REACTIONS, agd["output_sha256"][_REACTIONS])
    manifest = json.loads((base / "summary.json").read_bytes())
    for key in ("alphagem_master.sqlite", "molecules.tsv"):
        _check(base / key, manifest["output_sha256"][key])
    compounds = _snapshot(raw, seed, "compound", ("formula", "charge", "smiles"))
    reactions = _snapshot(raw, seed, "reaction", ("equation", "stoichiometry"))
    path = (base / "alphagem_master.sqlite").resolve()
    with AGDReactionDatabase(path) as database:
        records, edits, hidden, links = _audit(database, root, base, compounds, reactions, directory)
    out.mkdir(parents=True, exist_ok=True)
    _write(out, "corrections.tsv", edits)
    _write(out, "hidden_corrections.tsv", hidden)
    _write(out, "existing_reuse.tsv", links)
    _write(out, "residual.tsv", records)
    summary = {}
    for group in ("generic", "ordinary"):
        filtered = [r for r in records if r["group"] == group]
        summary[group] = dict(total=len(filtered), **{
            field: dict(Counter(r[field] for r in filtered))
            for field in ("source_kind", "adopted_kind", "verdict", "partition", "hidden_status", "reuse")})
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary
