"""Replay a verified 1.0 post-insertion delta, never infer missing reactions.

The archived final model and the AGD native template are authenticated by
the caller. A reaction must be new relative to the matching pre-gapfill
snapshot and have a unique full-column witness in that template.
"""

from collections import defaultdict
from fractions import Fraction
import json
import math
from pathlib import Path
import warnings

from cobra.core.gene import GPR
from cobra.io import load_yaml_model

from .plmsearch_pipeline import file_sha256
from .reaction_identity import ReactionIdentityIndex


_REACTION_KEYS = ("metanetx.reaction", "kegg.reaction", "bigg.reaction", "rhea", "seed.reaction")
_COMPOUND_KEYS = ("metanetx.chemical", "chebi", "bigg.metabolite", "kegg.compound", "seed.compound")
_STRUCTURE_KEYS = ("inchi", "inchikey", "smiles", "isomericsmiles", "canonicalsmiles")


def _aliases(annotation, keys):
    values = []
    for key in keys:
        entry = annotation.get(key)
        if not entry:
            continue
        items = entry if isinstance(entry, (list, tuple, set)) else [entry]
        if any(not isinstance(item, (str, int)) or not str(item).strip() for item in items):
            raise ValueError(f"Malformed reference annotation: {key}")
        values.append((key, tuple(sorted(str(item) for item in items))))
    return tuple(values)


def _site(compartment, formula, charge, annotation):
    # Equality here is scoped to two versions of the same archived model,
    # not a new graph identity. Retain symbolic carrier formulae verbatim.
    aliases = _aliases(annotation, _COMPOUND_KEYS)
    if (not compartment or not formula or not aliases or charge is None
            or not math.isfinite(charge)):
        raise ValueError("Incomplete archived delta participant")
    structure = {key: value for key, value in annotation.items()
                 if key.lower().replace("_", "").replace("-", "") in _STRUCTURE_KEYS}
    return compartment, formula, charge, aliases, _aliases(structure, sorted(structure))


def _native_site(node):
    return _site(node.compartment, node.formula, node.charge, node.annotation)


def _archived_site(node):
    return _site(node["compartment"], node.get("formula"), node.get("charge"), node.get("annotation", {}))


def _column(terms):
    column = {}
    for key, coefficient, identifier in terms:
        if key in column or not coefficient or not math.isfinite(coefficient):
            raise ValueError("Ambiguous or invalid archived delta term")
        column[key] = (Fraction(str(coefficient)), identifier)
    if not column:
        raise ValueError("Empty archived delta reaction")
    return column


def _delta(work, archive):
    name = work.name
    path = work / f"{name}-GEM_withgaps.yml"
    ledger_path = work / f"{name}legacy_insertion_audit.json"
    digest = file_sha256(path)
    ledger = json.loads(ledger_path.read_text())
    before = load_yaml_model(str(path))
    if (file_sha256(path) != digest or file_sha256(ledger_path) != archive["hashes"]["ledger"]
            or before.id not in (name, f"{name}-GEM")
            or len(before.reactions) != ledger["reactions_after"]
            or len(before.metabolites) != ledger["metabolites_after"]):
        raise ValueError("Unverified 1.0 pre-gapfill archive")
    # A missing or changed pre-existing reaction is not an additive delta.
    final = archive["reactions"]
    for reaction in before.reactions:
        old = final.get(reaction.id)
        if (not old or old["metabolites"] != {m.id: c for m, c in reaction.metabolites.items()}
                or (old["lower_bound"], old["upper_bound"]) != reaction.bounds
                or old["gene_reaction_rule"] != reaction.gene_reaction_rule):
            raise ValueError(f"Non-additive archive change: {reaction.id}")
    for node in before.metabolites:
        old = archive["metabolites"].get(node.id)
        if (not old or (node.compartment, node.formula, node.charge) != (
                old["compartment"], old.get("formula"), old.get("charge"))):
            raise ValueError(f"Archived metabolite changed: {node.id}")
    ids = sorted(set(final) - {r.id for r in before.reactions})
    for rid in ids:
        for mid in final[rid]["metabolites"]:
            if (mid in before.metabolites
                    and _native_site(before.metabolites.get_by_id(mid))
                    != _archived_site(archive["metabolites"][mid])):
                raise ValueError(f"Changed participant within archived delta: {mid}")
    return [final[rid] for rid in ids], digest


def _witness(old, metabolites, index, *, direct=False):
    rid = old["id"]
    keys = _aliases(old.get("annotation", {}), _REACTION_KEYS)
    limits = (old["lower_bound"], old["upper_bound"])
    if (not keys or old.get("objective_coefficient", 0)
            or (old.get("annotation", {}).get("from") == "NonHomo") != direct
            or not all(math.isfinite(v) for v in limits)):
        raise ValueError(f"Unsupported archive delta: {rid}")
    expected = _column((_archived_site(metabolites[mid]), c, mid)
                       for mid, c in old["metabolites"].items())
    matches = []
    for reaction in index.get(keys, []):
        if reaction.bounds != limits or reaction.objective_coefficient:
            continue
        observed = _column((_native_site(m), c, m.id) for m, c in reaction.metabolites.items())
        if expected.keys() == observed.keys() and all(expected[k][0] == observed[k][0] for k in expected):
            matches.append((reaction, {expected[k][1]: observed[k][1] for k in expected}))
    if len(matches) != 1:
        raise ValueError(f"No unique native equation and interval for archived delta: {rid}")
    return matches[0]


def restore_delta(model, template, work, target_genes, archive):
    """Return an independent copy plus one audit row per restored reaction.

    Reject the whole replay on any unverifiable change. Never project a
    mixed donor/target rule onto the target-only subset.
    """
    if not target_genes or isinstance(target_genes, str):
        raise ValueError("Verified target genes required for archive replay")
    targets = set(target_genes)
    delta, digest = _delta(Path(work).resolve(strict=True), archive)
    index = defaultdict(list)
    for reaction in template.reactions:
        keys = _aliases(reaction.annotation, _REACTION_KEYS)
        if keys:
            index[keys].append(reaction)
    # The pinned archived JSON and pre-gapfill file establish membership.
    # All mutations are confined to a copy; expose it only on full success.
    changed = model.copy()
    identities = ReactionIdentityIndex(changed)
    rows = []
    for old in delta:
        source, links = _witness(old, archive["metabolites"], index)
        if source.id in changed.reactions or identities.match(source).status != "none":
            raise ValueError(f"Existing or duplicate gapfill reaction: {source.id}")
        for node in source.metabolites:
            if (node.id not in changed.metabolites
                    or _native_site(node) != _native_site(changed.metabolites.get_by_id(node.id))):
                raise ValueError(f"Missing or changed native gapfill node: {node.id}")
        text = old["gene_reaction_rule"]
        # Parse the entire historical assertion before deciding whether
        # anything can be represented in the target gene namespace.
        reaction = source.copy()
        reaction.gene_reaction_rule = ""
        if text:
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                try:
                    rule = GPR.from_string(text)
                except (ValueError, TypeError, SyntaxError, Warning) as exc:
                    raise ValueError(f"Invalid archived GPR: {old['id']}") from exc
            if not rule.genes:
                raise ValueError(f"Empty parsed archived GPR: {old['id']}")
            foreign = sorted(rule.genes - targets)
            if not foreign:
                reaction.gpr = rule
        else:
            foreign = []
        retained = reaction.gene_reaction_rule
        reaction.annotation["alphagem.archived_reaction"] = old["id"]
        reaction.annotation["alphagem.assignment_source"] = "legacy_gapfill_delta"
        changed.add_reactions([reaction])
        if (not {g.id for g in reaction.genes} <= targets or reaction.bounds != source.bounds
                or reaction.gene_reaction_rule != retained
                or {m.id: c for m, c in reaction.metabolites.items()} !=
                {m.id: c for m, c in source.metabolites.items()}):
            raise ValueError(f"Gapfill replay changed native reaction: {source.id}")
        identities.add(reaction)
        rows.append(dict(
            status="restored", original_id=old["id"], model_id=source.id,
            pre_gapfill_sha256=digest, participant_ids=links, bounds=list(reaction.bounds),
            old_rule=text, non_target_genes=foreign, retained_rule=retained,
            rule_action="target_rule" if retained else "no_target_assertion",
            native_balance_residual=source.check_mass_balance(),
        ))
    return changed, rows
