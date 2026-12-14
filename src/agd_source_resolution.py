"""Resolve Rhea provenance without treating an EC or a family as a reaction.

The optional release-143 audit identifies directional aliases and supplies
signed master equations. An alias never implies physiological flux bounds.
A resolved accession without equation_check='verified' is lookup evidence
only, not permission to migrate a reaction or a gene rule.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula


_AUDIT_FILE = "var/reaction-integration/full/rhea-audit/rhea_full_audit.jsonl"
_AUDIT_SHA = "94415bd27d66945ab7e5d6b609acfd5159e201c834772fb5e69140c68abcff77"


@lru_cache(maxsize=1)
def _audit_index(path, revision):
    # The pinned ledger contains the official master/LR/RL/BI aliases and
    # ChEBI participant evidence. Cache one release, not caller-supplied IDs.
    content = path.read_bytes()
    if hashlib.sha256(content).hexdigest() != _AUDIT_SHA:
        raise ValueError("Rhea 143 audit SHA-256 mismatch")
    lookup = {}
    for line in content.splitlines():
        row = json.loads(line)
        for alias in row["direction_aliases"]:
            lookup[alias] = row
    return lookup


def _source(resource_root, accession):
    if resource_root is None:
        return None
    path = Path(resource_root) / _AUDIT_FILE
    if not path.is_file():
        return None
    info = path.stat()
    return _audit_index(path, (info.st_ino, info.st_size, info.st_ctime_ns)).get(accession)


def _elements(formula):
    if not re.fullmatch(r"(?:[A-Z][a-z]?[0-9]*)+", formula or ""):
        return None
    result = Counter()
    for element, number in re.findall(r"([A-Z][a-z]?)([0-9]*)", formula):
        result[element] += int(number or 1)
    return tuple(sorted(result.items()))


@lru_cache(maxsize=32768)
def _chemical_key(smiles, formula, charge):
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or any(not atom.GetAtomicNum() for atom in mol.GetAtoms()):
            return None
        actual = re.sub(r"[+-][0-9]*$", "", CalcMolFormula(mol))
        elements = _elements(formula)
        if not elements or elements != _elements(actual) or Chem.GetFormalCharge(mol) != charge:
            return None
        key = Chem.MolToInchiKey(mol)
        return (key, elements, charge) if key else None


def _compare(database, reaction, source):
    # A source compartment/transport role requires a separate topology proof.
    if (reaction["partition"] != "metabolic" or reaction["role_count"] != 1
            or source["source_transport"] or source["known_source_locations"]):
        return {"equation_check": "topology_required"}
    if (not source["complete_structure"] or source["chemistry_issues"]
            or source["source_parse_issues"] or source["balance_state"] != "balanced"
            or not source["source_balance"] or source["recommended_disposition"] == "state_specific_review"):
        return {"equation_check": "incomplete_source_chemistry"}
    expected = {}
    for part in source["participants"]:
        formula = _elements(part["formula"])
        key = (part["inchikey"], formula, int(part["charge"]))
        if (not formula or key in expected or not key[0]
                or not re.fullmatch(r"CHEBI:[0-9]+", part["accession"])):
            return {"equation_check": "ambiguous_source_participants"}
        expected[key] = part
    terms, ratios = [], set()
    for term in reaction["terms"]:
        mid = term["metabolite_id"]
        record = database.get_metabolite(mid)
        metadata = record["annotations"]
        native = metadata["source_members"][metadata["representative_legacy_id"]]
        values = native["cross_references"].get("smiles")
        if isinstance(values, list):
            values = values[0] if len(values) == 1 else None
        key = _chemical_key(values, record["formula"], record["charge"]) if values else None
        if not key:
            return {"equation_check": "unverified_catalogue_graph", "metabolite_id": mid}
        part = expected.pop(key, None)
        if part is None:
            return {"equation_check": "participant_mismatch", "metabolite_id": mid,
                    "catalogue_inchikey": key[0]}
        coefficient = Fraction(part["signed_coefficient"])
        if not coefficient or not term["coefficient"] or term["role"] != 0:
            return {"equation_check": "invalid_stoichiometry"}
        ratios.add(term["coefficient"] / coefficient)
        terms.append(dict(chebi=part["accession"].split(":")[1], coefficient=str(coefficient),
                          metabolite_id=mid))
    if expected or len(ratios) != 1:
        return {"equation_check": "stoichiometry_mismatch"}
    return dict(equation_check="verified", scale_agd_vs_source=str(ratios.pop()), source_terms=terms)


def _no_link(database, master, result):
    summary = database.db.execute(
        "SELECT status FROM annotation_record WHERE source='rhea' AND source_id=?", (master,)
    ).fetchone()
    if not summary:
        return dict(result, reason="unknown_source")
    links = database.db.execute("""
        SELECT DISTINCT m.family_id, r.id,
               coalesce(json_extract(r.annotations,'$.annotation_only'),0)
        FROM annotation_member m LEFT JOIN family_target f USING(family_id)
        LEFT JOIN reaction r ON r.id=f.reaction_id
        WHERE m.source='rhea' AND m.source_id=? ORDER BY 1,2
    """, (master,)).fetchall()
    targets = {rid: only for _, rid, only in links if rid}
    if targets:
        reason = "annotation_only" if all(targets.values()) else "family_not_equation"
    elif links:
        reason = "family_without_reaction"
    else:
        reason = summary[0]
    return dict(result, reason=reason, family_ids=sorted({row[0] for row in links}),
                family_target_ids=sorted(targets))


def resolve_rhea(database, accession, *, resource_root=None):
    """Resolve an accession, optionally verifying its master equation against AGD.

    A file missing in a lookup-only installation does not remove direct
    catalogue links. A present but altered evidence file is never trusted.
    Source terms and scale, when present, use the Rhea master orientation:
    S_AGD = scale_agd_vs_source * S_Rhea. No target sites or bounds are set.
    """
    result = dict(status="rejected", source="rhea", equation_check="not_checked")
    if not isinstance(accession, str) or not re.fullmatch(r"[1-9][0-9]*", accession):
        return dict(result, reason="invalid_accession")
    result["accession"] = accession
    source = _source(resource_root, accession)
    master = source["master_id"] if source else accession
    if source:
        result.update(master_id=master, source_sha256=_AUDIT_SHA)
        if source["rhea_status"] != "Approved":
            return dict(result, reason="unapproved_source")
        if not source["complete_structure"]:
            result.update(equation_check="incomplete_source_chemistry",
                          unsupported_participants=[p["accession"] for p in source["participants"]
                                                    if not p.get("inchikey")])
    links = database.source_reactions("rhea", accession)
    if accession != master:
        links.extend(database.source_reactions("rhea", master))
    if links:
        result["links"] = links
        ids = {r["reaction_id"] for r in links}
        reason = "unique_source_link"
    elif source and source["recommended_disposition"] == "existing_equivalent":
        # B0 identifiers are hints, not proof. The AGD representative must
        # still reproduce every signed chemical term below.
        legacy = source["b0_structural_matches"]
        result["legacy_matches"] = legacy
        ids = {current for old in legacy if (current := database.resolve_legacy("reaction", old))}
        reason = "verified_legacy_equation"
    else:
        return _no_link(database, master, result)
    if len(ids) != 1:
        return dict(result, reason="ambiguous_source_link" if ids else "missing_legacy_equation",
                    linked_reactions=sorted(ids))
    rid = ids.pop()
    reaction = database.get_reaction(rid)
    if reaction["annotations"].get("annotation_only"):
        return dict(result, reason="annotation_only")
    if reaction["lower_bound"] == reaction["upper_bound"] == 0:
        return dict(result, reason="closed_reaction")
    if source:
        result.update(_compare(database, reaction, source))
        if result["equation_check"] != "verified":
            return dict(result, reason="source_equation_mismatch")
    return dict(result, status="resolved", reaction_id=rid, reason=reason)
