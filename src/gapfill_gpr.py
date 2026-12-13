"""Constrain gene attribution at export, without removing gapfill reactions."""
from ast import And, BoolOp, Name, Or
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import tempfile

from Bio import SeqIO
import cobra
from cobra.core.gene import GPR


SOURCE = "AlphaGEM gapfill evidence"


def fasta_ids(path):
    targets = set()
    for record in SeqIO.parse(path, "fasta"):
        accession = record.id.split("|")[1] if "|" in record.id else record.id
        if not accession or not record.seq:
            raise ValueError(f"Invalid target record: {record.id}")
        targets.add(accession)
    if not targets:
        raise ValueError(f"Empty target FASTA: {path}")
    return targets


@dataclass(frozen=True)
class Template:
    rule: str
    # Include compartments: a reaction in another compartment is not a match.
    terms: dict

    @classmethod
    def from_reaction(cls, reaction):
        return cls(reaction.gene_reaction_rule, {
            met.id: (met.compartment, value) for met, value in reaction.metabolites.items()
        })


def _restrict(node, targets):
    """Return the original Boolean tree with non-target leaves set to false."""
    if isinstance(node, Name):
        return node if node.id in targets else None
    if not isinstance(node, BoolOp) or not isinstance(node.op, (And, Or)):
        raise ValueError(f"Unsupported GPR node: {node!r}")
    children = [_restrict(child, targets) for child in node.values]
    if isinstance(node.op, And) and None in children:
        return None
    kept = [child for child in children if child is not None]
    if not kept:
        return None
    if len(kept) == 1:
        return kept[0]
    return BoolOp(op=node.op, values=kept)


def _rule(text):
    rule = GPR.from_string(text)
    if text.strip() and not rule.body:
        raise ValueError(f"Malformed gene rule: {text}")
    return rule


def repeated_and_targets(text):
    """Flag IDs that can occur in two required branches, not across alternatives."""
    repeated = set()

    def visit(node):
        if isinstance(node, Name):
            return {node.id}
        identifiers = set()
        for child in node.values:
            branch = visit(child)
            if isinstance(node.op, And):
                repeated.update(identifiers & branch)
            identifiers.update(branch)
        return identifiers

    if text:
        visit(_rule(text).body)
    return sorted(repeated)


def network_snapshot(model):
    return (model.objective.direction, {
        rxn.id: (rxn.bounds, rxn.objective_coefficient, Template.from_reaction(rxn).terms)
        for rxn in model.reactions
    })


def export_verified(model, work, audit, require_growth):
    """Stage both formats. A failed validation must not publish a partial model."""
    name = work.name
    network = network_snapshot(model)
    genes = {g.id for g in model.genes}
    with tempfile.TemporaryDirectory(dir=work) as folder:
        pending = Path(folder)
        xml = pending / f"{name}-GEM.xml"
        data = pending / f"{name}-GEM.json"
        report = pending / f"{name}-gapfill-gpr.json"
        cobra.io.write_sbml_model(model, str(xml))
        cobra.io.save_json_model(model, str(data))
        for path, load in [(xml, cobra.io.read_sbml_model), (data, cobra.io.load_json_model)]:
            checked = load(str(path))
            require_growth(checked, f"Reloaded {path.name}")
            if network_snapshot(checked) != network or {g.id for g in checked.genes} != genes:
                raise ValueError(f"{path.name}: network or gene inventory changed on reload")
            for rid, decision in audit["decisions"].items():
                reaction = checked.reactions.get_by_id(rid)
                if (reaction.gene_reaction_rule != decision["after"]
                        or reaction.notes.get(SOURCE) != decision["status"]):
                    raise ValueError(f"{rid}: gapfill evidence changed on reload of {path.name}")
            del checked
        audit["outputs"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (data, xml)}
        report.write_text(json.dumps(audit, indent=2) + "\n")
        for path in (xml, data, report):
            path.replace(work / path.name)


def reconcile_gapfill(model, draft_ids, templates, targets):
    """Verify all changes before applying any. Only new template reactions qualify.

    The model may already contain target substitutions from the gapgene aligner.
    Membership in the target FASTA never creates a new assignment. Fail closed
    on reference/target ID collisions where identity alone cannot prove origin.
    """
    if not targets or not draft_ids:
        raise ValueError("Missing FASTA or pre-gapfill reaction inventory")
    foreign = {gene.id for gene in model.genes} - targets
    seen = set()
    touched = set()
    decisions = {}
    for reaction in model.reactions:
        rid = reaction.id
        genes = reaction.gpr.genes
        unknown = genes - targets
        if rid in draft_ids:
            if unknown:
                raise ValueError(f"{rid}: non-target gene in pre-existing reaction: {sorted(unknown)}")
            continue
        template = templates.get(rid)
        if not template or template.terms != Template.from_reaction(reaction).terms:
            raise ValueError(f"{rid}: missing or incompatible gapfill template")
        source_genes = _rule(template.rule).genes
        if unknown - source_genes:
            raise ValueError(f"{rid}: non-target gene absent from its own template")
        if genes & targets & source_genes:
            raise ValueError(f"{rid}: ambiguous target/template gene ID collision")
        before = reaction.gene_reaction_rule
        after = before
        if unknown:
            seen.update(unknown)
            touched.update(genes)
            restricted = GPR()
            restricted.body = _restrict(reaction.gpr.body, targets)
            after = restricted.to_string()
            if _rule(after).genes != restricted.genes:
                raise ValueError(f"{rid}: restricted rule failed round trip")
        decisions[rid] = {
            "template_gpr": template.rule, "before": before, "after": after,
            "non_target": sorted(unknown),
            "repeated_and_targets": repeated_and_targets(after),
            "status": "target_gpr_gapfill" if after else "model_only_gapfill",
        }
    if foreign != seen:
        raise ValueError(f"Unproven non-target gene records: {sorted(foreign ^ seen)}")

    for rid, decision in decisions.items():
        reaction = model.reactions.get_by_id(rid)
        if decision["non_target"]:
            reaction.gene_reaction_rule = decision["after"]
        reaction.notes[SOURCE] = decision["status"]
    # Do not invoke COBRA's global remove_genes: it rewrites unrelated rules.
    removed = []
    for identifier in sorted(touched):
        gene = model.genes.get_by_id(identifier)
        if not gene.reactions:
            for group in model.get_associated_groups(gene):
                group.remove_members(gene)
            model.genes.remove(gene)
            gene._model = None
            removed.append(identifier)
    return {
        "decisions": decisions,
        "removed_non_target": sorted(foreign),
        "removed_new_orphans": sorted(set(removed) - foreign),
    }
