"""Add high-confidence non-homolog reactions from the audited AlphaGEM pool."""

import csv
import os
import re
import sys
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import cobra
import pandas as pd


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from GENERATE_POOL_NEW.mapping_pipeline.resource_loader import (  # noqa: E402
    DEFAULT_RESOURCE_DIR,
    load_manifest,
    load_reaction_pool,
    load_reference_mapping,
    resolve_generic_leaf_paths,
    resolve_pool_reactions,
)
from src.reaction_identity import (  # noqa: E402
    ReactionIdentityIndex,
    chemical_identity,
    composition_key,
    normalized_stoichiometry,
    structure_conflict,
)


BALANCE_TOLERANCE = 1e-8


def _normalise_rhea(value) -> Optional[str]:
    """Return a bare integer Rhea identifier, including values read as 123.0."""
    if value is None or pd.isna(value):
        return None
    text = str(value).strip()
    if not text:
        return None
    text = text.split(":", 1)[-1].strip()
    if re.fullmatch(r"\d+\.0+", text):
        text = text.split(".", 1)[0]
    return text if text.isdigit() else None


def _normalise_gpr(value) -> str:
    if value is None or pd.isna(value):
        return ""
    return str(value).strip()


def _chemical_identity(metabolite) -> str:
    return chemical_identity(metabolite)


def _formula_charge_match(left, right) -> bool:
    left_composition = composition_key(left)
    return (left_composition is not None
            and left_composition == composition_key(right)
            and not structure_conflict(left, right))


def _reaction_signature(stoichiometry: Dict, reverse_equivalent: bool = True) -> Tuple:
    normalized = normalized_stoichiometry(stoichiometry)
    if normalized is None:
        return ()
    signature, orientation, _ = normalized
    return signature if reverse_equivalent else (signature, orientation)


def _merge_gpr(reaction, new_rule: str) -> None:
    from cobra.core.gene import GPR

    old_rule = reaction.gene_reaction_rule.strip()
    if not old_rule:
        reaction.gene_reaction_rule = new_rule
    elif old_rule != new_rule:
        old_expression = reaction.gpr.as_symbolic()
        merged = old_expression | GPR.from_string(new_rule).as_symbolic()
        if merged != old_expression:
            reaction.gpr = GPR.from_symbolic(merged)


def _record_nonhomolog_evidence(reaction, pool_reaction_id, gpr):
    """Retain homolog/source provenance and do not multiply repeat evidence."""
    origins = reaction.annotation.get("from", [])
    origins = [origins] if isinstance(origins, str) else list(origins)
    reaction.annotation["from"] = list(dict.fromkeys(origins + ["NonHomo"]))
    evidence = reaction.notes.get("alphagem_nonhomolog_evidence", [])
    evidence = [evidence] if isinstance(evidence, str) else list(evidence)
    entry = f"{pool_reaction_id}:{gpr}"
    reaction.notes["alphagem_nonhomolog_evidence"] = list(dict.fromkeys(evidence + [entry]))


def _model_mapping_source(model, refmodel: str, mappings: Dict) -> Optional[str]:
    aliases = {
        "human-gem": "human-GEM",
        "human-gem.xml": "human-GEM",
        "yeast-gem": "yeast-GEM",
        "yeast-gem.xml": "yeast-GEM",
        "iml1515": "iML1515",
        "iml1515.json": "iML1515",
        "iml1515.xml": "iML1515",
        "ecoli-gem": "ecoli-GEM",
        "ecoli-gem.xml": "ecoli-GEM",
        "ecoli": "ecoli-GEM",
        "sco-gem": "Sco-GEM",
        "sco-gem.xml": "Sco-GEM",
        "isyncj816": "iSynCJ816",
        "isyncj816.xml": "iSynCJ816",
        "universal-gem": "universal-GEM",
        "universal-gem.xml": "universal-GEM",
    }
    basename = Path(str(refmodel)).name.lower()
    if basename in aliases and aliases[basename] in mappings:
        return aliases[basename]

    model_reactions = {reaction.id for reaction in model.reactions}
    scores = {}
    for source, subsets in mappings.items():
        source_ids = set()
        for source_mapping in subsets.values():
            source_ids.update(source_mapping)
        scores[source] = len(model_reactions & source_ids)
    if not scores:
        return None
    best_source, best_score = max(scores.items(), key=lambda item: item[1])
    return best_source if best_score else None


def _accepted_identity_index(model, source: Optional[str], mappings: Dict) -> Dict[str, set]:
    """Index existing model metabolites by accepted or native MNXM identity."""
    index: Dict[str, set] = defaultdict(set)
    if source:
        for source_mapping in mappings.get(source, {}).values():
            for source_id, target_id in source_mapping.items():
                if source_id in model.metabolites:
                    identity = target_id.rsplit("_", 1)[0].lower()
                    index[identity].add(source_id)
    curated_ids = set().union(*index.values()) if index else set()
    for metabolite in model.metabolites:
        identity = _chemical_identity(metabolite)
        # Curated aliases can map deprecated MNXM identifiers to current ones.
        # They remain subject to complete chemistry and reaction-level checks.
        if identity and metabolite.id not in curated_ids:
            index[identity].add(metabolite.id)
    # A record assigned conflicting chemical identities cannot be an anchor.
    reverse = defaultdict(set)
    for identity, identifiers in index.items():
        for identifier in identifiers:
            reverse[identifier].add(identity)
    for identifiers in index.values():
        identifiers.difference_update(identifier for identifier in list(identifiers)
                                      if len(reverse[identifier]) != 1)
    return index


def _accepted_reaction_index(model, source: Optional[str], mappings: Dict) -> Dict[str, List[str]]:
    """Index trusted pool reactions to reference reactions still present in model."""
    index: Dict[str, set] = defaultdict(set)
    if source:
        for source_mapping in mappings.get(source, {}).values():
            for source_id, target_id in source_mapping.items():
                if source_id in model.reactions:
                    index[target_id].add(source_id)
    return {target_id: sorted(source_ids) for target_id, source_ids in index.items()}


def _candidate_existing_metabolites(pool_metabolite, model, identity_index: Dict[str, set]):
    identity = _chemical_identity(pool_metabolite)
    candidates = []
    for metabolite_id in sorted(identity_index.get(identity, set())):
        metabolite = model.metabolites.get_by_id(metabolite_id)
        if _formula_charge_match(pool_metabolite, metabolite):
            candidates.append(metabolite)
    return candidates


def _supported_generic_leaf_paths(paths, pool, model, identity_index):
    """Return leaf paths whose specializing metabolites already exist in model."""
    supported = []
    support_audit = []
    for path in paths:
        required_ids = list(path.get("required_specific_pool_metabolite_ids", []))
        matched_ids = []
        for metabolite_id in required_ids:
            if metabolite_id not in pool.metabolites:
                continue
            pool_metabolite = pool.metabolites.get_by_id(metabolite_id)
            if _candidate_existing_metabolites(pool_metabolite, model, identity_index):
                matched_ids.append(metabolite_id)
        support_audit.append(
            {
                **path,
                "matched_specific_pool_metabolite_ids": matched_ids,
            }
        )
        if required_ids and len(matched_ids) == len(required_ids):
            supported.append(path)
    return supported, support_audit


def _select_anchor(pool_metabolite, candidates):
    same_compartment = [
        metabolite
        for metabolite in candidates
        if metabolite.compartment == pool_metabolite.compartment
    ]
    if len(same_compartment) == 1:
        return same_compartment[0], "identity_formula_charge_compartment"
    if len(same_compartment) > 1:
        return None, "ambiguous_same_compartment"
    if candidates:
        return None, "different_compartment_not_substituted"
    return None, "no_existing_identity_match"


def _target_compartments(pool_reaction, selected_anchors: Dict) -> Dict[str, str]:
    votes: Dict[str, Counter] = defaultdict(Counter)
    for pool_metabolite, target_metabolite in selected_anchors.items():
        votes[pool_metabolite.compartment][target_metabolite.compartment] += 1

    result = {}
    for compartment in {metabolite.compartment for metabolite in pool_reaction.metabolites}:
        if not votes[compartment]:
            result[compartment] = compartment
            continue
        ranking = votes[compartment].most_common()
        if len(ranking) > 1 and ranking[0][1] == ranking[1][1]:
            result[compartment] = compartment
        else:
            result[compartment] = ranking[0][0]
    return result


def _copied_metabolite(pool_metabolite, target_compartment: str, model):
    identity = _chemical_identity(pool_metabolite) or pool_metabolite.id.rsplit("_", 1)[0].lower()
    target_id = f"{identity}_{target_compartment}"
    if target_id in model.metabolites:
        existing = model.metabolites.get_by_id(target_id)
        if _chemical_identity(existing) == identity and _formula_charge_match(pool_metabolite, existing):
            return existing, False, ""
        return None, False, f"metabolite_id_conflict:{target_id}"

    copied = cobra.Metabolite(
        target_id,
        formula=pool_metabolite.formula,
        name=pool_metabolite.name,
        charge=pool_metabolite.charge,
        compartment=target_compartment,
    )
    copied.annotation = dict(pool_metabolite.annotation or {})
    copied.notes = dict(pool_metabolite.notes or {})
    return copied, True, ""


def _prepare_reaction(pool_reaction, model, identity_index: Dict[str, set]):
    anchors = {}
    anchor_reasons = {}
    for pool_metabolite in pool_reaction.metabolites:
        if composition_key(pool_metabolite) is None:
            return None, "incomplete_or_symbolic_formula_or_charge", anchor_reasons, [], []
        if not pool_metabolite.compartment:
            return None, "missing_compartment", anchor_reasons, [], []
        candidates = _candidate_existing_metabolites(pool_metabolite, model, identity_index)
        selected, reason = _select_anchor(pool_metabolite, candidates)
        anchor_reasons[pool_metabolite.id] = reason
        if reason.startswith("ambiguous"):
            return None, reason, anchor_reasons, [], []
        if selected is not None:
            anchors[pool_metabolite] = selected

    if not anchors:
        return None, "no_connection_to_existing_model", anchor_reasons, [], []

    compartment_map = _target_compartments(pool_reaction, anchors)
    if len(set(compartment_map.values())) != len(compartment_map):
        return None, "compartment_topology_collapse", anchor_reasons, [], []
    substitutions = []
    copied_ids = []
    stoichiometry = {}
    for pool_metabolite, coefficient in pool_reaction.metabolites.items():
        target = anchors.get(pool_metabolite)
        created = False
        if target is None:
            target, created, error = _copied_metabolite(
                pool_metabolite,
                compartment_map[pool_metabolite.compartment],
                model,
            )
            if error:
                return None, error, anchor_reasons, substitutions, copied_ids
        stoichiometry[target] = stoichiometry.get(target, 0.0) + float(coefficient)
        if target.id != pool_metabolite.id:
            substitutions.append(f"{pool_metabolite.id}->{target.id}")
        if created:
            copied_ids.append(target.id)

    reaction_compartment = compartment_map.get("c", "c")
    target_id = pool_reaction.id.rsplit("_", 1)[0] + f"_{reaction_compartment}"
    candidate = cobra.Reaction(target_id)
    candidate.name = pool_reaction.name
    candidate.lower_bound = pool_reaction.lower_bound
    candidate.upper_bound = pool_reaction.upper_bound
    candidate.annotation = dict(pool_reaction.annotation or {})
    candidate.annotation["from"] = "NonHomo"
    candidate.notes = dict(pool_reaction.notes or {})
    candidate.add_metabolites(stoichiometry)

    if len(candidate.metabolites) != len(pool_reaction.metabolites):
        return None, "participant_collapse_after_substitution", anchor_reasons, substitutions, copied_ids
    if not candidate.reactants or not candidate.products:
        return None, "empty_or_boundary_reaction", anchor_reasons, substitutions, copied_ids

    residual = candidate.check_mass_balance()
    residual = {
        key: value
        for key, value in residual.items()
        if abs(float(value)) > BALANCE_TOLERANCE
    }
    if residual:
        return None, f"unbalanced_after_substitution:{residual}", anchor_reasons, substitutions, copied_ids
    return candidate, "", anchor_reasons, substitutions, copied_ids


def _write_audit(path: Path, rows: List[Dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "input_row",
        "rhea",
        "resolved_rhea",
        "gpr",
        "generic_path",
        "required_specific_metabolites",
        "supported_specific_metabolites",
        "existing_reference_reaction_ids",
        "resolved_pool_ids",
        "pool_reaction_id",
        "status",
        "reason",
        "target_reaction_id",
        "substitutions",
        "copied_metabolites",
        "anchor_evidence",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def model_reaction(name, refmodel, resource_dir=None, annotation_db=None, work_dir=None):
    """Insert concrete evidence; SQLite mode lazily loads eligible reactions."""
    with ExitStack() as stack:
        database = None
        if annotation_db:
            from src.annotation_database import AnnotationDatabase

            database = stack.enter_context(AnnotationDatabase(annotation_db))
        return _model_reaction(name, refmodel, resource_dir, database, work_dir)


def _model_reaction(name, refmodel, resource_dir=None, database=None, work_dir=None):
    """Add uniquely resolved Rhea reactions and save an auditable draft model.

    Only the rule-based, audited pool is consumed. Ambiguous Rhea mappings and
    reactions that cannot connect by accepted chemical identity are excluded.
    """
    from src.solver_config import ensure_solver

    ensure_solver()
    resource_dir = Path(resource_dir) if resource_dir else DEFAULT_RESOURCE_DIR
    manifest = load_manifest(resource_dir)
    if manifest.get("audit_status") != "pass":
        raise RuntimeError(
            f"Reaction-pool release audit did not pass: {manifest.get('audit_status')!r}"
        )

    work_dir = Path(work_dir) if work_dir is not None else REPOSITORY_ROOT / "working" / str(name)
    input_model = work_dir / f"model2{name}.yml"
    input_evidence = work_dir / f"{name}gpr_score.xlsx"
    output_model = work_dir / f"{name}-GEM_withgaps.yml"
    audit_path = work_dir / "reaction_pool_addition_audit.tsv"

    model = cobra.io.load_yaml_model(str(input_model))
    pool = load_reaction_pool("combined", resource_dir) if database is None else None
    evidence = pd.read_excel(input_evidence)
    if "reaction" not in evidence or not {"rhea", "pool_reaction_id"} & set(evidence):
        raise ValueError(f"{input_evidence} needs reaction (GPR) and rhea or pool_reaction_id")

    metabolite_mappings = load_reference_mapping("metabolite", resource_dir)
    reaction_mappings = load_reference_mapping("reaction", resource_dir)
    source = _model_mapping_source(model, str(refmodel), reaction_mappings)
    identity_index = _accepted_identity_index(model, source, metabolite_mappings)
    accepted_reaction_index = _accepted_reaction_index(
        model, source, reaction_mappings
    )

    existing_identities = ReactionIdentityIndex(model, identity_index)
    audit_rows = []
    for input_row, row in evidence.iterrows():
        rhea = _normalise_rhea(row.get("rhea"))
        explicit_pool_id = _normalise_gpr(row.get("pool_reaction_id"))
        gpr = _normalise_gpr(row["reaction"])
        audit = {
            "input_row": int(input_row) + 2,
            "rhea": rhea or _normalise_gpr(row.get("rhea")),
            "resolved_rhea": "",
            "gpr": gpr,
            "generic_path": "",
            "required_specific_metabolites": "",
            "supported_specific_metabolites": "",
            "existing_reference_reaction_ids": "",
            "resolved_pool_ids": "",
            "pool_reaction_id": "",
            "status": "skipped",
            "reason": "",
            "target_reaction_id": "",
            "substitutions": "",
            "copied_metabolites": "",
            "anchor_evidence": "",
        }
        if not rhea and not explicit_pool_id:
            audit["reason"] = "invalid_rhea_id"
            audit_rows.append(audit)
            continue
        if not gpr:
            audit["reason"] = "empty_gpr"
            audit_rows.append(audit)
            continue

        leaf_paths = resolve_generic_leaf_paths(rhea, resource_dir) if database is None and rhea else []
        if database is not None:
            audit["resolved_rhea"] = rhea or ""
            resolved_ids = [explicit_pool_id] if explicit_pool_id else database.resolve_rhea(rhea)
            if explicit_pool_id and rhea and explicit_pool_id not in database.resolve_rhea(rhea):
                audit["reason"] = "explicit_pool_id_rhea_mismatch"
                audit_rows.append(audit)
                continue
        elif explicit_pool_id:
            audit["reason"] = "explicit_pool_id_requires_annotation_database"
            audit_rows.append(audit)
            continue
        elif leaf_paths:
            supported_paths, path_support = _supported_generic_leaf_paths(
                leaf_paths,
                pool,
                model,
                identity_index,
            )
            audit["required_specific_metabolites"] = "|".join(
                ";".join(item.get("required_specific_pool_metabolite_ids", []))
                for item in path_support
            )
            audit["supported_specific_metabolites"] = "|".join(
                ";".join(item.get("matched_specific_pool_metabolite_ids", []))
                for item in path_support
            )
            if not supported_paths:
                audit["reason"] = "generic_no_metabolite_support"
                audit_rows.append(audit)
                continue
            if len(supported_paths) > 1:
                audit["reason"] = "generic_ambiguous_multiple_supported_children"
                audit_rows.append(audit)
                continue
            selected_path = supported_paths[0]
            audit["resolved_rhea"] = selected_path["leaf_rhea"]
            audit["generic_path"] = ">".join(selected_path["rhea_path"])
            resolved_ids = [selected_path["leaf_pool_reaction_id"]]
        else:
            audit["resolved_rhea"] = rhea
            audit["generic_path"] = rhea
            resolved_ids = sorted(
                set(resolve_pool_reactions(rhea, "rhea", resource_dir))
            )
        audit["resolved_pool_ids"] = ";".join(resolved_ids)
        if not resolved_ids:
            audit["reason"] = "rhea_not_in_trusted_pool"
            audit_rows.append(audit)
            continue
        if len(resolved_ids) != 1:
            audit["reason"] = "ambiguous_rhea_mapping"
            audit_rows.append(audit)
            continue

        pool_reaction_id = resolved_ids[0]
        audit["pool_reaction_id"] = pool_reaction_id
        existing_reference_ids = accepted_reaction_index.get(pool_reaction_id, [])
        audit["existing_reference_reaction_ids"] = ";".join(
            existing_reference_ids
        )
        try:
            pool_reaction = (database.get_reaction(pool_reaction_id) if database is not None
                             else pool.reactions.get_by_id(pool_reaction_id))
        except (KeyError, ValueError) as error:
            audit["reason"] = f"ineligible_or_missing_pool_reaction:{error}"
            audit_rows.append(audit)
            continue
        candidate, error, evidence_by_metabolite, substitutions, copied_ids = _prepare_reaction(
            pool_reaction,
            model,
            identity_index,
        )
        audit["anchor_evidence"] = ";".join(
            f"{metabolite_id}:{reason}"
            for metabolite_id, reason in sorted(evidence_by_metabolite.items())
        )
        audit["substitutions"] = ";".join(substitutions)
        audit["copied_metabolites"] = ";".join(copied_ids)
        if candidate is None:
            audit["reason"] = error
            audit_rows.append(audit)
            continue

        candidate.gene_reaction_rule = gpr
        match = existing_identities.match(candidate)
        if match.status == "matched":
            equivalent = match.reaction
            _merge_gpr(equivalent, gpr)
            _record_nonhomolog_evidence(equivalent, pool_reaction_id, gpr)
            audit["status"] = "gpr_merged"
            audit["reason"] = match.reason
            audit["target_reaction_id"] = equivalent.id
            audit_rows.append(audit)
            continue

        if match.status != "none":
            audit["reason"] = match.reason
            audit["target_reaction_id"] = ";".join(match.existing_ids)
            audit_rows.append(audit)
            continue
        if existing_reference_ids:
            audit["reason"] = "accepted_reference_mapping_not_chemically_verified"
            audit_rows.append(audit)
            continue

        if candidate.id in model.reactions:
            audit["reason"] = "reaction_id_conflict"
            audit["target_reaction_id"] = candidate.id
            audit_rows.append(audit)
            continue

        model.add_reactions([candidate])
        _record_nonhomolog_evidence(candidate, pool_reaction_id, gpr)
        existing_identities.add(candidate)
        for metabolite in candidate.metabolites:
            identity = _chemical_identity(metabolite)
            if identity:
                identity_index[identity].add(metabolite.id)
        audit["status"] = "added"
        audit["reason"] = "reaction_added"
        audit["target_reaction_id"] = candidate.id
        audit_rows.append(audit)

    model.id = f"{name}-GEM"
    for reaction in model.reactions:
        reaction.annotation = {
            key: value
            for key, value in reaction.annotation.items()
            if value not in ([], "", None)
        }
    cobra.io.save_yaml_model(model, str(output_model))
    _write_audit(audit_path, audit_rows)

    summary = Counter({"added": 0, "gpr_merged": 0, "skipped": 0})
    summary.update(row["status"] for row in audit_rows)
    summary.update(f"skipped:{row['reason']}" for row in audit_rows if row["status"] == "skipped")
    print(
        f"Reaction pool: source={source or 'none'}, rows={len(audit_rows)}, "
        f"added={summary['added']}, merged={summary['gpr_merged']}, "
        f"skipped={summary['skipped']}"
    )
    return dict(summary)
