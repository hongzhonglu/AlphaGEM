import json
import os
from functools import lru_cache
from pathlib import Path
from typing import Dict, List

import cobra


DEFAULT_RESOURCE_DIR = Path(
    os.environ.get(
        "ALPHAGEM_RESOURCE_DIR",
        str(Path(__file__).resolve().parents[1] / "ALPHAGEM-RESOURCES"),
    )
)


def _resource_dir(resource_dir: str | os.PathLike[str] | None = None) -> Path:
    return Path(resource_dir) if resource_dir is not None else DEFAULT_RESOURCE_DIR


def load_manifest(
    resource_dir: str | os.PathLike[str] | None = None,
) -> Dict:
    path = _resource_dir(resource_dir) / "manifest.json"
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def load_reaction_pool(
    subset: str = "combined",
    resource_dir: str | os.PathLike[str] | None = None,
):
    filenames = {
        "combined": "standard_reaction_pool.json",
        "core": "standard_reaction_pool_core.json",
        "transport": "standard_reaction_pool_transport.json",
    }
    if subset not in filenames:
        raise ValueError(f"Unknown reaction-pool subset: {subset}")
    return cobra.io.load_json_model(
        str(_resource_dir(resource_dir) / "models" / filenames[subset])
    )


@lru_cache(maxsize=16)
def _load_json_mapping(path: str) -> Dict:
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def resolve_pool_reactions(
    identifier: str,
    namespace: str = "rhea",
    resource_dir: str | os.PathLike[str] | None = None,
) -> List[str]:
    """Resolve an EC/Rhea/database reaction ID to trusted MNXR pool IDs."""
    namespace = str(namespace).strip().lower()
    query = str(identifier).strip()
    if namespace in {"ec", "enzyme", "ec-code"}:
        mapping_path = _resource_dir(resource_dir) / "mappings" / "ec_to_reactions.json"
        mapping = _load_json_mapping(str(mapping_path.resolve()))
        query = query.split(":", 1)[-1].strip()
        return list(mapping.get(query, []))

    mapping_path = _resource_dir(resource_dir) / "mappings" / "reaction_xrefs.json"
    mapping = _load_json_mapping(str(mapping_path.resolve()))
    namespace_map = mapping.get(namespace, {})
    candidates = [query, query.upper(), query.lower()]
    if namespace == "rhea":
        bare = query.split(":", 1)[-1]
        candidates.extend([bare, f"RHEA:{bare}"])
    for candidate in candidates:
        if candidate in namespace_map:
            return list(namespace_map[candidate])
    return []


def load_reference_mapping(
    entity_type: str,
    resource_dir: str | os.PathLike[str] | None = None,
) -> Dict:
    if entity_type not in {"metabolite", "reaction"}:
        raise ValueError("entity_type must be 'metabolite' or 'reaction'")
    path = (
        _resource_dir(resource_dir)
        / "mappings"
        / f"accepted_{entity_type}_mappings.json"
    )
    return _load_json_mapping(str(path.resolve()))


def load_generic_specific_hierarchy(
    resource_dir: str | os.PathLike[str] | None = None,
) -> Dict:
    """Load only relationships that passed the generic/specific runtime audit."""
    path = _resource_dir(resource_dir) / "annotation" / "generic_specific_hierarchy.json"
    return _load_json_mapping(str(path.resolve()))


def load_generic_metabolite_sets(
    resource_dir: str | os.PathLike[str] | None = None,
) -> Dict:
    """Load the per-generic-reaction metabolite evidence used to select leaves."""
    path = (
        _resource_dir(resource_dir)
        / "annotation"
        / "generic_specific_metabolite_sets.json"
    )
    return _load_json_mapping(str(path.resolve()))


def resolve_generic_leaf_paths(
    rhea_identifier: str,
    resource_dir: str | os.PathLike[str] | None = None,
) -> List[Dict]:
    """Return audited recursive leaf paths for a generic Rhea master ID."""
    query = str(rhea_identifier).strip().split(":", 1)[-1]
    hierarchy = load_generic_specific_hierarchy(resource_dir)
    return list(hierarchy.get("approved_leaf_paths", {}).get(query, []))


def resolve_ec_annotation_paths(
    ec_identifier: str,
    resource_dir: str | os.PathLike[str] | None = None,
) -> Dict:
    """Return audited direct and generic resolution choices for an EC term."""
    query = str(ec_identifier).strip().split(":", 1)[-1]
    path = _resource_dir(resource_dir) / "annotation" / "ec_annotation_resolution.json"
    mapping = _load_json_mapping(str(path.resolve()))
    return dict(mapping.get("ec_nodes", {}).get(query, {}))
