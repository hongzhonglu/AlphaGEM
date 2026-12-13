"""The original Rhea-pool insertion path, independent of experimental resources.

This preserves the insertion policy from commit 5048e62: an existing Rhea
reaction ID is skipped (its GPR is not merged), cytosolic metabolites can be
matched by name plus elements/charge/compartment, and elemental balance is
required. It does NOT implement cross-ID chemical reaction deduplication or
the experimental database's eligibility/charge-balance rules.
"""

from collections import Counter
import json
import math
from pathlib import Path
import re

import cobra
import pandas as pd

from src.solver_config import ensure_solver


ROOT = Path(__file__).resolve().parents[1]
EXCLUDED_REACTIONS = {"rhea_24628_c", "rhea_24632_c"}


def _rhea_id(value):
    """Avoid Excel's integer-as-float conversion changing a Rhea identifier."""
    if pd.isna(value):
        return None
    value = str(value).strip()
    match = re.fullmatch(r"([0-9]+)(?:\.0+)?", value)
    return f"rhea_{match.group(1)}_c" if match else None


def _element_residual(reaction, model):
    residual = {}
    for metabolite, coefficient in reaction.metabolites.items():
        # COBRA DictList.get_by_id expects an ID, not a Metabolite object.
        if metabolite.id in model.metabolites:
            metabolite = model.metabolites.get_by_id(metabolite.id)
        for element, amount in metabolite.elements.items():
            residual[element] = residual.get(element, 0) + coefficient * amount
    return {element: amount for element, amount in residual.items() if amount != 0}


def check_reactions(reaction, model):
    """Historical elemental-only check; this is not chemical certification."""
    return int(not _element_residual(reaction, model))


def _objective_snapshot(model):
    try:
        solution = model.optimize()
        value = solution.objective_value
        return {
            "status": solution.status,
            "value": float(value) if value is not None and math.isfinite(value) else None,
        }
    except Exception as error:
        # Diagnostic optimization must not change the insertion policy.
        return {"status": "error", "value": None, "error": str(error)}


def _metabolite_name_index(model):
    by_name = {
        metabolite.name.lower(): metabolite
        for metabolite in model.metabolites if metabolite.compartment == "c"
    }
    for metabolite in model.metabolites:
        if metabolite.compartment == "c":
            name = metabolite.name.lower().replace("(", "").replace(")", "")
            by_name[name] = metabolite
    return by_name


def _replace_metabolites(reaction, model, by_name):
    replacements = []
    for metabolite in list(reaction.metabolites):
        if metabolite.id in model.metabolites:
            continue
        name = metabolite.name.lower()
        if name not in by_name:
            name = name.replace("(", "").replace(")", "")
        match = by_name.get(name)
        if match is None:
            continue
        if (match.elements == metabolite.elements and match.charge == metabolite.charge
                and match.compartment == metabolite.compartment):
            coefficient = reaction.metabolites[metabolite]
            reaction.add_metabolites({match: coefficient, metabolite: -coefficient})
            replacements.append({"pool_id": metabolite.id, "model_id": match.id})
    return replacements


def model_reaction(name, refmodel, *, work_dir=None, annotation_dir=None,
                   output_dir=None, resource_root=None):
    """Insert legacy candidates and return/write a reproducible audit summary.

    ``work_dir`` is the species directory containing model2<name>.yml.
    ``annotation_dir`` contains <name>gpr_score.xlsx and defaults to work_dir.
    ``resource_root`` is a repository-shaped directory
    containing models/reaction_pool_final.json and models/<refmodel>.
    The reference model can alternatively be supplied as an absolute path.
    Only outputs are written to ``output_dir`` (defaults to ``work_dir``).
    """
    ensure_solver()
    root = Path(resource_root).resolve() if resource_root is not None else ROOT
    work = Path(work_dir).resolve() if work_dir is not None else root / "working" / name
    annotations = Path(annotation_dir).resolve() if annotation_dir is not None else work
    output = Path(output_dir).resolve() if output_dir is not None else work
    reference_path = Path(refmodel)
    if not reference_path.is_absolute():
        reference_path = root / "models" / reference_path
    model_path = work / f"model2{name}.yml"
    annotation_path = annotations / f"{name}gpr_score.xlsx"
    pool_path = root / "models" / "reaction_pool_final.json"
    for path in (reference_path, model_path, annotation_path, pool_path):
        if not path.is_file():
            raise FileNotFoundError(f"Legacy insertion requires: {path}")

    reference = cobra.io.read_sbml_model(str(reference_path))
    model = cobra.io.load_yaml_model(str(model_path))
    candidates = pd.read_excel(annotation_path)
    required = {"rhea", "reaction"}
    if not candidates.empty and not required.issubset(candidates.columns):
        raise ValueError(f"Legacy annotation table must contain columns: {sorted(required)}")
    pool = cobra.io.load_json_model(str(pool_path))
    by_name = _metabolite_name_index(model)
    audit = {
        "schema_version": 1,
        "backend": "legacy",
        "policy_baseline": "5048e62",
        "deduplication": "same_rhea_reaction_id_only_no_gpr_merge",
        "balance_policy": "elemental_only_exact_sum",
        "input_paths": {
            "draft": str(model_path), "annotations": str(annotation_path),
            "pool": str(pool_path), "reference": str(reference_path),
        },
        "candidate_rows": len(candidates),
        "reactions_before": len(model.reactions),
        "metabolites_before": len(model.metabolites),
        "objective_before": _objective_snapshot(model),
        "records": [],
    }
    counts = Counter()
    for index, row in candidates.iterrows():
        reaction_id = _rhea_id(row["rhea"])
        record = {"row": int(index), "reaction_id": reaction_id}
        if reaction_id is None:
            record["status"] = "invalid_rhea"
        elif reaction_id in model.reactions:
            record["status"] = "already_present"
        elif reaction_id not in pool.reactions:
            record["status"] = "missing_pool_reaction"
        elif reaction_id in EXCLUDED_REACTIONS:
            record["status"] = "legacy_exclusion"
        elif pd.isna(row["reaction"]) or not str(row["reaction"]).strip():
            record["status"] = "missing_gpr"
        else:
            pool_reaction = pool.reactions.get_by_id(reaction_id)
            use_reference = reaction_id in reference.reactions
            if (not pool_reaction.reactants or not pool_reaction.products) and not use_reference:
                record["status"] = "one_sided_pool_reaction"
            else:
                source = reference.reactions.get_by_id(reaction_id) if use_reference else pool_reaction
                # Never mutate a reference/pool-owned reaction while assigning
                # target GPRs or replacing metabolites.
                reaction = source.copy()
                record["source"] = "reference" if use_reference else "legacy_pool"
                try:
                    reaction.gene_reaction_rule = str(row["reaction"]).strip()
                    reaction.annotation["from"] = "NonHomo"
                    record["metabolite_replacements"] = (
                        [] if use_reference else _replace_metabolites(reaction, model, by_name)
                    )
                    residual = _element_residual(reaction, model)
                    if residual:
                        record["status"] = "element_imbalance"
                        record["element_residual"] = residual
                    else:
                        model.add_reactions([reaction])
                        record["status"] = "added"
                except Exception as error:
                    record["status"] = "insertion_error"
                    record["error"] = f"{type(error).__name__}: {error}"
        counts[record["status"]] += 1
        audit["records"].append(record)

    model.id = f"{name}-GEM"
    for reaction in model.reactions:
        for key in [key for key, value in reaction.annotation.items() if value in [[], ""]]:
            del reaction.annotation[key]
    audit.update({
        "counts": dict(sorted(counts.items())),
        "reactions_after": len(model.reactions),
        "metabolites_after": len(model.metabolites),
        "objective_after": _objective_snapshot(model),
    })
    output.mkdir(parents=True, exist_ok=True)
    output_path = output / f"{name}-GEM_withgaps.yml"
    audit_path = output / f"{name}legacy_insertion_audit.json"
    cobra.io.save_yaml_model(model, str(output_path))
    audit["output_path"] = str(output_path)
    audit_path.write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return audit
