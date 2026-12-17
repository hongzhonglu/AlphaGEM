"""Recover a specific original where a ModelSEED alias points directly to Rhea.

An alias is a lead, not an identity. Keep a link to an existing, open equation
only after verifying every signed slot. Never rewrite the generic compound or
transfer ECs, GPRs or bounds through this link.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path
import re

from rdkit import Chem

from .agd_ec_substitution import _CHEBI, _ontology
from .agd_formula_graph import _cuts, _query, pattern
from .agd_formula_join import balance
from .agd_formula_recovery import _export
from .agd_formula_residual import _form
from .agd_formula_trace import _check, _rows, _SEED_MANIFEST, _signed_slots, _snapshot
from .agd_reaction_database import AGDReactionDatabase
from .agd_rescue_authority import _aliases, _catalogue, _path, _resolve
from .agd_source_resolution import _source


_R4 = "6084104b160361d638584fd27ab2f5c8ba89df778136e8a4e6c214ae5c170888"


def _substitution(compound, aliases, participant, target, parents, smiles):
    """A positional refinement may add a locant, never replace one.

    Explicit hydroxyl H allows an OH to occupy an O-R site. Cutting the
    concrete graph must still reproduce the *whole* original chiral scaffold.
    """
    name, formula, charge, graph = compound
    label = participant["name"]
    if not name or (name != label and (re.match(r"\d+-", name)
                                      or re.sub(r"^[12]-", "", label) != name)):
        return "name_or_position_conflict", {}
    status, core = pattern(graph, formula, charge)
    if status != "ok":
        return "unverified_generic_graph", dict(reason=status)
    child = participant["accession"]
    paths = [path for key in sorted(aliases)
             if (path := _path(child, "CHEBI:" + key, parents))
             and pattern(smiles.get(path[-1]), formula, charge) == ("ok", core)]
    if len(paths) != 1:
        return "no_unique_verified_class", dict(paths=paths)
    molecule = Chem.MolFromSmiles(target)
    hydroxyls = [a.GetIdx() for a in molecule.GetAtoms()
                 if a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1]
    if hydroxyls:
        molecule = Chem.AddHs(molecule, onlyOnAtoms=hydroxyls)
    cuts = set(_cuts(molecule, core, *_query(core)))
    if len(cuts) != 1:
        return "no_unique_scaffold_cut", dict(matches=len(cuts))
    return "ok", dict(source_name=name, name=label, source_graph=core, target_graph=target,
                      chebi_path=paths[0], fragments=cuts.pop())


def _align(source, target, missing):
    """Allow a single declared replacement and an overall signed ratio only."""
    fixed = set(source) & set(target)
    changed = set(target) - fixed
    if (len(fixed) < 2 or set(source) - fixed != {missing} or len(changed) != 1
            or any(not q for q in source.values()) or any(not q for q in target.values())
            or {q > 0 for q in source.values()} != {True, False}):
        return None
    replacement, = changed
    ratios = {Fraction(target[k]) / source[k] for k in fixed}
    ratios.add(Fraction(target[replacement]) / source[missing])
    if len(ratios) == 1:
        return replacement, ratios.pop()
    return None


def _match(database, parent, original, record, gaps, resolved, graphs, compounds, classes,
           parents, smiles):
    rid = resolved["child_id"]
    if (record["partition"] != "metabolic" or len(record["roles"]) != 1
            or len(gaps) != 1 or gaps[0]["kind"] != "R"):
        return "not_single_generic_slot", {}
    gap, = gaps
    missing = gap["metabolite_id"]
    if record["missing_composition"] != [missing]:
        return "missing_slot_conflict", {}
    terms = database.db.execute(
        "SELECT slot,metabolite_id,role,coefficient FROM reaction_term "
        "WHERE reaction_id=? ORDER BY slot", (parent,)).fetchall()
    slots = _signed_slots(record, terms)
    if len(slots) != len(terms) or any(role or len(t) != 1 for (_, role), t in slots.items()):
        return "ambiguous_source_slot", {}
    ids = {mid: t[0][0] for (mid, _), t in slots.items()}
    if ids.get(missing) != gap["compound_id"]:
        return "generic_id_conflict", {}
    source = {mid: Fraction(q) for _, mid, _, q in terms}
    child_terms = database.get_reaction(rid)["terms"]
    target = {t["metabolite_id"]: t["coefficient"] for t in child_terms}
    aligned = _align(source, target, missing)
    if not aligned or len(target) != len(child_terms):
        return "fixed_slots_or_scale_conflict", {}
    replacement, scale = aligned
    fixed = {}
    for mid in sorted(source.keys() - {missing}):
        cid = ids[mid]
        _, formula, charge, raw = compounds[cid]
        status, _ = _form(raw, graphs[mid], formula, charge)
        if status != "identical":
            return "fixed_graph_conflict", dict(compound=cid, check=status)
        fixed[mid] = dict(compound=cid, source_coefficient=str(source[mid]), graph=graphs[mid])
    key, = ["CHEBI:" + t["chebi"] for t in resolved["terms"] if t["metabolite_id"] == replacement]
    part, = [p for p in original["participants"] if p["accession"] == key]
    cid = ids[missing]
    status, proof = _substitution(compounds[cid], classes[cid], part, graphs[replacement],
                                  parents, smiles)
    if status != "ok":
        return status, proof
    molecules = {mid: database.get_metabolite(mid) for mid in target}
    delta = balance((molecules[mid]["formula"], molecules[mid]["charge"], q)
                    for mid, q in target.items())
    if delta:
        return "target_imbalance", delta
    return "verified_direct_original", dict(
        **resolved, scale_agd_vs_seed=str(scale), fixed=fixed, balance=delta,
        substitution=dict(compound=cid, generic=missing, concrete=replacement,
                          source_coefficient=str(source[missing]), **proof),
        source_equation=record["source_equation"], rhea_equation=original["equation"],
        pmids=original["pmids"], inherit_ec=False, inherit_gpr=False, inherit_bounds=False)


def audit_direct(root: Path, r3: Path, r4: Path, out: Path) -> dict:
    """Revisit direct original aliases in the frozen, unresolved R4 cohort."""
    report = json.loads(_check(r4 / "summary.json", _R4).read_bytes())
    master = _check(r4 / "alphagem_master.sqlite", report["output_sha256"]["alphagem_master.sqlite"])
    previous = json.loads(_check(r3 / "summary.json", report["r3_manifest"]).read_bytes())
    for name in ("trace/missing_terms.tsv", "trace/missing_reactions.tsv", "molecules.tsv"):
        _check(r3 / name, previous["output_sha256"][name])
    raw = root / "var/reaction-integration/modelseed-2026/raw"
    meta = json.loads(_check(raw / "snapshot.json", _SEED_MANIFEST).read_bytes())
    refs = _aliases(raw, meta, "Reaction", "Rhea")
    classes = _aliases(raw, meta, "Compound", "ChEBI")
    compounds = _snapshot(raw, meta, "compound", ("name", "formula", "charge", "smiles"))
    reactions = _snapshot(raw, meta, "reaction", ("equation", "stoichiometry"))
    decisions, links = [], []
    with AGDReactionDatabase(master) as database:
        db = database.db
        leads = db.execute("""
            SELECT parent_id, detail FROM rescue_check JOIN rescue_decision USING(parent_id)
            WHERE method='authority' AND reason='concrete_alias_without_family_edge'
              AND outcome='unresolved' ORDER BY parent_id
        """).fetchall()
        targets = {p: json.loads(a) for p, a in leads}
        if len(targets) != len(leads) or not targets:
            raise ValueError("Incomplete or ambiguous direct-original cohort")
        gaps = defaultdict(list)
        for row in _rows(r3 / "trace/missing_terms.tsv"):
            if row["reaction_id"] in targets:
                gaps[row["reaction_id"]].append(row)
        sources = {r["reaction_id"]: r for r in _rows(r3 / "trace/missing_reactions.tsv")
                   if r["reaction_id"] in targets}
        graphs, identities = _catalogue(db, r3)
        failures = {r["metabolite_id"]: r["status"] for r in _rows(r3 / "molecules.tsv")
                    if r["status"] != "ok"}
        originals = {}
        wanted = {"CHEBI:" + key for g in gaps.values() for r in g for key in classes[r["compound_id"]]}
        for parent, lead in targets.items():
            sid = lead["source_id"]
            accession, = lead["masters"]
            original = _source(root, accession)
            if (not original or original["master_id"] != accession or not original["complete_structure"]
                    or original["rhea_status"] != "Approved" or sorted(refs[sid]) != lead["rhea_aliases"]
                    or refs[sid] != set(original["direction_aliases"])):
                raise ValueError("Direct Rhea alias mismatch: " + sid)
            originals[parent] = original
            wanted.update(p["accession"] for p in original["participants"])
        parents, smiles = _ontology(root / _CHEBI, wanted)
        for parent, lead in targets.items():
            sid = lead["source_id"]
            source = sources[parent]
            raw_record, = db.execute("SELECT details FROM modelseed_annotation_intake WHERE source_id=?",
                                     (sid,)).fetchall()
            record = json.loads(raw_record[0])
            if (record["target"] != parent or source["source_id"] != sid
                    or any(reactions[sid] != (r["source_equation"], r["source_stoichiometry"])
                           for r in (record, source))):
                raise ValueError("ModelSEED equation mismatch: " + sid)
            original = originals[parent]
            status, proof = _resolve(root, database, original, smiles, graphs, identities)
            if status == "agd_child_graph_mismatch":
                status = failures.get(proof["metabolite"], status)
            elif status == "ok":
                status, proof = _match(database, parent, original, record, gaps[parent], proof,
                                       graphs, compounds, classes, parents, smiles)
            evidence = json.dumps(dict(**lead, **proof), sort_keys=True)
            decisions.append(dict(parent_id=parent, outcome=status, detail=evidence))
            if status == "verified_direct_original":
                links.append(dict(parent_id=parent, child_id=proof["child_id"], proof=evidence))
    out.mkdir(exist_ok=True, parents=True)
    _export(out / "decisions.tsv", ["parent_id", "outcome", "detail"], decisions)
    _export(out / "links.tsv", ["parent_id", "child_id", "proof"], links)
    return dict(parents=len(decisions), links=len(links),
                outcomes=dict(Counter(row["outcome"] for row in decisions)))
