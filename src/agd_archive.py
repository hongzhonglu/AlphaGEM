"""Retain verified old model assignments when changing the reaction catalogue.

This is a migration, not a new inference. Only placements already in an
identified target model can supply GPRs, locations and flux intervals.
"""

from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path
import re

from cobra import Metabolite
from cobra.core.gene import GPR

from .agd_source_resolution import resolve_rhea
from .agd_native_identity import native_graph, structure_claims_agree
from .agd_reaction_database import _metabolite_prototype, _single_graph, _accessions
from .reaction_identity import structure_conflict
from .plmsearch_pipeline import file_sha256
from .reaction_identity import composition_key


def _unique(rows):
    indexed = {r["id"]: r for r in rows}
    if len(indexed) != len(rows):
        raise ValueError("Duplicate archived model identifier")
    return indexed


def load_archive(directory, digest, draft):
    import pandas as pd

    work = Path(directory).resolve(strict=True)
    name = work.name
    if (not draft or draft.get("name") != name or draft.get("targets_requiring_reannotation") != []
            or draft.get("manifest_sha256") != file_sha256(work / "plmsearch_parameters.json")
            or draft.get("target_sha256") != file_sha256(work / f"{name}.fasta")
            or draft.get("matrix_sha256") != file_sha256(work / f"matrix_homolog{name}.xlsx")):
        raise ValueError("Archive does not belong to this verified search")
    paths = dict(model=work / f"{name}-GEM.json", table=work / f"{name}gpr_score.xlsx",
                 ledger=work / f"{name}legacy_insertion_audit.json")
    hashes = {key: file_sha256(p) for key, p in paths.items()}
    if not digest or hashes["model"] != digest:
        raise ValueError("Expected the archived target model SHA-256")
    model = json.loads(paths["model"].read_text())
    ledger = json.loads(paths["ledger"].read_text())
    table = pd.read_excel(paths["table"], dtype=str, keep_default_na=False)
    if (model["id"] not in {name, f"{name}-GEM"} or ledger.get("backend") != "legacy"
            or ledger.get("policy_baseline") != "5048e62"
            or len(table) != len(ledger["records"]) or len(table) != ledger["candidate_rows"]
            or dict(Counter(r["status"] for r in ledger["records"])) != ledger["counts"]
            or not {"rhea", "reaction"} <= set(table)):
        raise ValueError("Inconsistent legacy model, GPR table or insertion ledger")
    if hashes != {key: file_sha256(p) for key, p in paths.items()}:
        raise ValueError("Archive changed while reading")
    rows = []
    for i, record in enumerate(ledger["records"]):
        code = str(table.iloc[i]["rhea"]).removesuffix(".0")
        if (not re.fullmatch(r"[1-9][0-9]*", code) or record["row"] != i
                or record["reaction_id"] != f"rhea_{code}_c"):
            raise ValueError(f"Legacy assignment mismatch at row {i}")
        rows.append(dict(index=i, rhea=code, original_id=record["reaction_id"],
                         legacy=record["status"], legacy_source=record.get("source"),
                         proposed_rule=table.iloc[i]["reaction"].strip()))
    if len({r["rhea"] for r in rows}) != len(rows):
        raise ValueError("Repeated legacy assignments")
    inserted = {r["original_id"] for r in rows if r["legacy"] == "added"}
    actual = {r["id"] for r in model["reactions"]
              if r.get("annotation", {}).get("from") == "NonHomo"}
    reaction_ids = {r["id"] for r in model["reactions"]}
    if inserted != actual or any(r["original_id"] not in reaction_ids for r in rows
                                 if r["legacy"] == "already_present"):
        raise ValueError("Archived direct assignments differ from the insertion ledger")
    return dict(hashes=hashes, rows=rows, reactions=_unique(model["reactions"]),
                metabolites=_unique(model["metabolites"]))


def _chebi(node):
    raw = node.get("annotation", {}).get("chebi") or []
    return {str(k).upper().removeprefix("CHEBI:") for k in ([raw] if isinstance(raw, str) else raw)}


def _model_alias(original, terms, native, database, namespace):
    """A second key may bridge historical names only within the same model site."""
    ann = original.get("annotation") or {}
    candidates = set()
    for node in native:
        if (node.compartment != original["compartment"]
                or node.formula != original["formula"] or node.charge != original["charge"]
                or not (_chebi(original) & _accessions(node.annotation, "chebi"))
                or not (_accessions(ann, "metanetx.chemical") &
                        _accessions(node.annotation, "metanetx.chemical"))):
            continue
        graph = native_graph(namespace, node)
        if not graph:
            continue
        # Generic proton pools and isotope-specific chemical records may
        # carry the same legacy ChEBI field. Require the complete model
        # identity (including both additional aliases), never a global merge.
        if graph == "[H+]" and any(ann.get(k) != expected or node.annotation.get(k) != expected
                                   for k, expected in (("bigg.metabolite", "h"),
                                                       ("kegg.compound", "C00080"),
                                                       ("metanetx.chemical", "MNXM1"))):
            continue
        for key, term in terms.items():
            met = database.get_metabolite(term["metabolite_id"])
            if graph == _single_graph(_metabolite_prototype(met, node.compartment)):
                candidates.add(key)
    return candidates


def _interval(database, assignment, metabolites, source, template, namespace):
    """Require bijective full-equation agreement before copying any flux limit."""
    terms = {t["chebi"]: t for t in source["source_terms"]}
    if len(terms) != len(source["source_terms"]):
        raise ValueError("ambiguous_source_nodes")
    ratios, aliases = set(), {}
    for mid, coefficient in assignment["metabolites"].items():
        original = metabolites[mid]
        if original["compartment"] != "c":
            raise ValueError("archived_compartment_mismatch")
        code = re.fullmatch(r"chebi([0-9]+)_c", mid)
        if not code or _chebi(original) != {code.group(1)}:
            raise ValueError(f"ambiguous_archived_identifier:{mid}")
        matches = _chebi(original) & terms.keys()
        if not matches:
            matches = _model_alias(original, terms, template.metabolites, database, namespace)
            if len(matches) == 1:
                aliases[mid] = next(iter(matches))
        if len(matches) != 1:
            raise ValueError(f"unverified_archived_participant:{mid}")
        term = terms.pop(matches.pop())
        data = database.get_metabolite(term["metabolite_id"])
        old = Metabolite(mid, formula=original.get("formula"), charge=original.get("charge"))
        new = Metabolite(data["id"], formula=data["formula"], charge=data["charge"])
        old.annotation = original.get("annotation", {})
        prototype = _metabolite_prototype(data, "c")
        graph = _single_graph(prototype)
        if not graph or structure_conflict(old, prototype) or not structure_claims_agree(old, graph):
            raise ValueError(f"archived_structure_conflict:{mid}")
        if composition_key(old) is None or composition_key(old) != composition_key(new):
            raise ValueError(f"archived_composition_mismatch:{mid}")
        if not coefficient or not math.isfinite(coefficient):
            raise ValueError("invalid_archive_coefficient")
        ratios.add(Fraction(str(coefficient)) / Fraction(term["coefficient"]))
    if terms or len(ratios) != 1:
        raise ValueError("archived_stoichiometry_mismatch")
    scale = Fraction(source["scale_agd_vs_source"]) / ratios.pop()
    bounds = (assignment["lower_bound"], assignment["upper_bound"])
    if not all(math.isfinite(n) for n in bounds) or not bounds[0] <= 0 <= bounds[1] or bounds[0] == bounds[1]:
        raise ValueError("protected_archived_bounds")
    return sorted(float(Fraction(str(n)) / scale) for n in bounds), str(scale), aliases


def _template_interval(database, assignment, metabolites, source, template, namespace):
    """Bridge identical native columns without creating global metabolite aliases."""
    from .agd_archive_delta import _aliases, _REACTION_KEYS, _witness

    rid = source["reaction_id"]
    linked = database._linked_reactions(namespace, rid, template)
    if len(linked) != 1 or not database.db.execute("""
        SELECT 1 FROM reference_reaction WHERE model=? AND reaction_id=? AND source_id=?
        AND level='signed_current_graph_and_site'
    """, (namespace, rid, linked[0].id)).fetchone():
        return None
    index = {_aliases(linked[0].annotation, _REACTION_KEYS): linked}
    native, nodes = _witness(assignment, metabolites, index, direct=True)
    if set(native.compartments) != {"c"}:
        raise ValueError("archived_compartment_mismatch")
    record = database.get_reaction(rid)
    metadata = {t["metabolite_id"]: database.get_metabolite(t["metabolite_id"])
                for t in record["terms"]}
    prototypes = {(mid, "c"): _metabolite_prototype(m, "c") for mid, m in metadata.items()}
    scoped = database._scoped_participants(native, prototypes, metadata, {})
    if not scoped or set(scoped.values()) != set(metadata):
        raise ValueError("unverified_template_slots")
    coeffs = {t["metabolite_id"]: t["coefficient"] for t in record["terms"]}
    ratios = {coeffs[scoped[m.id]] / Fraction(str(c)) for m, c in native.metabolites.items()}
    if len(ratios) != 1 or 0 in ratios:
        raise ValueError("archived_stoichiometry_mismatch")
    scale = ratios.pop()
    limits = sorted(float(Fraction(str(b)) / scale) for b in native.bounds)
    return limits, str(scale), dict(native_equation=native.id, participants=nodes)


def migrate_archive(model, database, archive, *, reference, template, target_genes, root):
    """Replay each independent legacy assertion against one unchanged native draft.

    The writer's 'complete' flag is for new annotations. A historical rule
    never acquires that status. Copy only the original model's assertion.
    """
    from .agd_insertion import _parse_gpr

    audit, accepted = [], {}
    context = dict(reference_model=reference.namespace, reference_template=template)
    for item in archive["rows"]:
        source = resolve_rhea(database, item["rhea"], resource_root=root)
        row = dict(item, source=source, status="rejected")
        audit.append(row)
        if source["status"] != "resolved":
            row["reason"] = source["reason"]
            continue
        if source["equation_check"] != "verified":
            raise ValueError("Missing verified Rhea equation ledger")
        rid = source["reaction_id"]
        row["reaction_id"] = rid
        if item["legacy"] not in ("added", "already_present"):
            row["reason"] = "not_in_archived_model"
            continue
        check = database.prepare_for_model(rid, model, {0: "c"}, **context)
        row["preflight"] = dict(status=check.status, reason=check.reason,
                                existing_ids=check.existing_ids)
        if check.status == "conflict":
            row["reason"] = check.reason
            continue
        original = archive["reactions"][item["original_id"]]
        row["old_rule"] = original["gene_reaction_rule"]
        if original.get("objective_coefficient", 0):
            row["reason"] = "protected_archived_objective"
            continue
        if item["legacy"] == "added" and row["old_rule"] != item["proposed_rule"]:
            raise ValueError(f"Archived rule mismatch: {item['original_id']}")
        if item["legacy"] == "already_present" and check.status != "reuse":
            row["reason"] = "no_preserved_native_instance"
            continue
        try:
            bridge = None
            if item["legacy_source"] == "reference":
                bridge = _template_interval(database, original, archive["metabolites"], source,
                                            template, reference.namespace)
            limits, scale, aliases = bridge or _interval(
                database, original, archive["metabolites"], source, template, reference.namespace)
        except ValueError as exc:
            row["reason"] = str(exc)
            continue
        row.update(bounds=limits, scale_agd_vs_archived=scale, scoped_aliases=aliases)
        result = database.prepare_for_model(rid, model, {0: "c"}, bounds=limits, **context)
        if result.status == "conflict":
            row["reason"] = result.reason
            continue
        if item["legacy"] == "already_present" and result.status != "reuse":
            raise ValueError("Lost native instance during interval verification")
        rule = (_parse_gpr(row["old_rule"], target_genes)
                if row["old_rule"] or item["legacy"] == "added" else GPR())
        if result.status == "reuse":
            row.update(model_id=result.reaction.id, retained_bounds=list(result.reaction.bounds),
                       retained_rule=result.reaction.gene_reaction_rule)
            if not rule == result.reaction.gpr:
                row["reason"] = "existing_gpr_protected"
            elif result.requested_in_existing_units != result.reaction.bounds:
                row["reason"] = "existing_interval_differs"
            else:
                row.update(status="reuse", reason="preserved_native_instance")
            continue
        accepted.setdefault(rid, []).append((row, rule))

    changed = model.copy()
    for rid, assignments in accepted.items():
        if len(assignments) != 1:
            for row, _ in assignments:
                row["reason"] = "multiple_archived_assignments"
            continue
        row, rule = assignments[0]
        # Recheck against earlier insertions. A new alias collision must
        # abort the export, not produce different GPRs in different orders.
        result = database.prepare_for_model(rid, changed, {0: "c"}, bounds=row["bounds"], **context)
        if result.status != "add":
            raise ValueError(f"Interacting archived assignments: {rid} {result.reason}")
        reaction = result.reaction
        reaction.gpr = rule
        reaction.annotation["alphagem.archived_reaction"] = row["original_id"]
        reaction.annotation["alphagem.assignment_source"] = "legacy_model_migration"
        changed.add_reactions([reaction])
        if (reaction.check_mass_balance() or not {g.id for g in reaction.genes} <= target_genes
                or list(reaction.bounds) != row["bounds"] or reaction.gene_reaction_rule != rule.to_string()):
            raise ValueError(f"Archived model transfer mismatch: {rid}")
        row.update(status="migrated", model_id=reaction.id, reason="preserved_archived_assignment")
    if not audit or not all(row.get("reason") for row in audit):
        raise ValueError("No complete archive decisions")
    return changed, audit
