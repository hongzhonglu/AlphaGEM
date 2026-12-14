"""Atomic insertion of resolved AGD decisions into a COBRA model.

This is the model writer, not a function predictor. The caller has to supply
the target-specific compartment assignment and complete catalytic evidence.
"""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import tempfile
import warnings

from Bio import SeqIO
from cobra.core.gene import GPR
from cobra.io import load_json_model, model_to_dict, read_sbml_model, save_json_model

from .agd_reaction_database import AGDReactionDatabase
from .agd_references import load_reference
from .solver_config import add_solver_arguments, select_solver


FIELDS = {"reaction_id", "role_to_site", "evidence_id", "complete", "gpr", "bounds"}


def _binding(value, compartments):
    if not isinstance(value, dict) or not value:
        raise ValueError("missing_model_sites")
    sites = {}
    for role, site in value.items():
        if (type(role) not in (str, int) or not re.fullmatch(r"0|[1-9][0-9]*", str(role))
                or int(role) in sites or not isinstance(site, str) or site not in compartments):
            raise ValueError("invalid_model_site_or_role")
        sites[int(role)] = site
    return sites


def _parse_gpr(text, target_genes):
    if not target_genes:
        raise ValueError("target_gene_index_required")
    if not isinstance(text, str) or not text.strip():
        raise ValueError("missing_complete_gpr")
    if re.search(r"\(\s*\)|[^a-zA-Z0-9_.:\-()/|\s]", text):
        raise ValueError("invalid_gpr")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        try:
            rule = GPR.from_string(text)
        except (ValueError, SyntaxError, TypeError, Warning) as exc:
            raise ValueError("invalid_gpr") from exc
    if not rule.genes or not rule.genes <= target_genes:
        raise ValueError("non_target_or_missing_gene")
    return rule


def _apply_one(model, database, item, reference_model, target_genes, reference_template):
    if not isinstance(item, dict) or item.keys() - FIELDS:
        raise ValueError("invalid_decision_fields")
    for key in ("reaction_id", "evidence_id"):
        if not isinstance(item.get(key), str) or not item[key].strip():
            raise ValueError(f"missing_{key}")
    rid = item["reaction_id"]
    if not re.fullmatch(r"AGDr_\d+", rid):
        raise ValueError("canonical_AGD_reaction_id_required")
    sites = _binding(item.get("role_to_site"), model.compartments)
    try:
        result = database.prepare_for_model(
            rid, model, sites, reference_model=reference_model, reference_template=reference_template,
            bounds=item.get("bounds"),
        )
    except KeyError as exc:
        raise ValueError(f"unknown_AGD_record:{exc.args[0]}") from exc
    if result.status == "conflict":
        return dict(status="conflict", reason=result.reason, existing_ids=list(result.existing_ids))
    reaction = result.reaction
    if result.status == "reuse":
        # A matched chemical equation never licenses a new OR branch.
        if "gpr" in item:
            rule = _parse_gpr(item["gpr"], target_genes)
            if rule.to_string() != reaction.gene_reaction_rule:
                raise ValueError("existing_gpr_protected")
        return dict(status="reuse", model_id=reaction.id, reason=result.reason,
                    retained_bounds=list(reaction.bounds), retained_gpr=reaction.gene_reaction_rule)
    if result.status != "add":
        raise RuntimeError(f"Unknown AGD match status: {result.status}")
    if item.get("complete") is not True:
        raise ValueError("incomplete_catalytic_evidence")
    if item.get("bounds") is None:
        raise ValueError("missing_model_bounds")
    rule = _parse_gpr(item.get("gpr"), target_genes)
    reaction.gpr = rule
    model.add_reactions([reaction])
    return dict(status="add", model_id=reaction.id, reason="complete_resolved_assignment")


def apply_batch(model, database, decisions, *, reference_model=None, target_genes=None,
                reference_template=None):
    """Return (model copy, audit). A single conflict rolls back the batch."""
    if not isinstance(decisions, list) or not decisions:
        raise ValueError("A nonempty list of resolved AGD decisions is required")
    if reference_template is not None and reference_model is None:
        raise ValueError("A template requires a reference namespace")
    if reference_model is not None and not database.db.execute(
        "SELECT 1 FROM reference_reaction WHERE model=? LIMIT 1", (reference_model,)
    ).fetchone():
        raise ValueError(f"Unknown AGD reference namespace: {reference_model}")
    if isinstance(target_genes, str):
        raise ValueError("target_genes must contain gene identifiers, not one string")
    targets = set(target_genes) if target_genes is not None else set()
    changed = model.copy()
    audit = []
    for pos, item in enumerate(decisions):
        try:
            row = _apply_one(changed, database, item, reference_model, targets, reference_template)
        except ValueError as exc:
            row = dict(status="conflict", reason=str(exc))
        audit.append(dict(row, index=pos, decision=item))
    if any(r["status"] == "conflict" for r in audit):
        for row in audit:
            if row["status"] == "add":
                row.update(status="rolled_back", reason="batch_conflict")
        return model.copy(), audit
    return changed, audit


def _digest(path):
    checksum = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def _checked_object(pairs):
    item = dict(pairs)
    if len(item) != len(pairs):
        raise ValueError("Duplicate JSON key in AGD decision")
    return item


def _snapshot(model):
    return model.objective.direction, json.dumps(model_to_dict(model, sort=True), sort_keys=True)


def _target_ids(fasta):
    genes = set()
    for record in SeqIO.parse(fasta, "fasta"):
        tokens = record.id.split("|")
        gene = tokens[1] if len(tokens) > 1 else tokens[0]
        if not gene or gene in genes or not record.seq:
            raise ValueError("Empty sequence or ambiguous target FASTA identifier")
        genes.add(gene)
    if not genes:
        raise ValueError("Empty target FASTA")
    return genes


def _bind_reference(args):
    """Select the native SBML at the same time as the AGD snapshot."""
    name = args.reference_model
    if args.from_search:
        if args.target_fasta:
            raise ValueError("--from-search uses the normalized FASTA from the search")
        manifest = json.loads((args.from_search / "plmsearch_parameters.json").read_text(),
                              object_pairs_hook=_checked_object)
        name = manifest.get("reference")
        if not name or manifest.get("status") != "completed":
            raise ValueError("Missing reference or unfinished homolog search")
        args.target_fasta = args.from_search / f"{args.from_search.name}.fasta"
    if not name:
        raise ValueError("A model input requires its --reference-model")
    ref = load_reference(args.resource_root, args.db.resolve(), name)
    if args.reference_model and args.reference_model not in (ref.name, ref.namespace):
        raise ValueError("Reference override conflicts with homolog search")
    if args.template and _digest(args.template) != ref.sha256:
        raise ValueError("Template does not match the selected AGD version")
    return ref


def _verify_existing(path, ref, hashes):
    """An earlier AGD export must carry the same model and resource digests."""
    if hashes["model"] == ref.sha256:
        if "target_fasta" in hashes:
            raise ValueError("Cannot attach target genes to the native template; use --from-search")
        return
    audit = path.parent / "audit.json"
    if audit.is_file():
        previous = json.loads(audit.read_text(), object_pairs_hook=_checked_object)
        inputs = previous.get("input_sha256", {})
        if (previous.get("status") == "committed" and previous.get("model_sha256") == hashes["model"]
                and previous.get("reference_model") == ref.namespace
                and inputs.get("template") == ref.sha256 and inputs.get("db") == ref.db_sha256):
            if "target_fasta" in inputs:
                if hashes.get("target_fasta", inputs["target_fasta"]) != inputs["target_fasta"]:
                    raise ValueError("The previous model belongs to a different target FASTA")
                hashes["target_fasta"] = inputs["target_fasta"]
            elif "target_fasta" in hashes:
                raise ValueError("No target provenance on prior model; use --from-search")
            return
    raise ValueError("Unverified model/template combination; use --from-search to regenerate the draft")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--model", type=Path, help="Native SBML or verified export with its audit.json")
    source.add_argument("--from-search", type=Path,
                        help="Completed PLM directory: reuse search and rebuild only the reference-dependent draft")
    parser.add_argument("--resource-root", type=Path, default=Path(__file__).resolve().parents[1],
                        help="Root with the reference SBML and reference protein assets")
    parser.add_argument("--decisions", type=Path, required=True, help="JSON array of resolved assignments")
    parser.add_argument("--reference-model", help="Required for --model; inferred from --from-search")
    parser.add_argument("--template", type=Path, help="Optional assertion of native template identity")
    parser.add_argument("--target-fasta", type=Path, help="Normalized target FASTA; required for GPRs")
    parser.add_argument("--output-dir", type=Path, required=True, help="A new directory")
    parser.add_argument("--dry-run", action="store_true", help="Audit the entire batch without exporting")
    add_solver_arguments(parser)
    args = parser.parse_args(argv)
    if args.output_dir.exists():
        parser.error("Output directory already exists")
    if args.from_search and args.output_dir.resolve().is_relative_to(args.from_search.resolve()):
        parser.error("Keep AGD results outside the preserved PLM search")
    try:
        ref = _bind_reference(args)
        hashes = dict(db=ref.db_sha256, template=ref.sha256, decisions=_digest(args.decisions))
        if args.target_fasta:
            hashes["target_fasta"] = _digest(args.target_fasta)
        if args.model:
            hashes["model"] = _digest(args.model)
            _verify_existing(args.model, ref, hashes)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    target_genes = None
    if args.target_fasta:
        target_genes = _target_ids(args.target_fasta)
    decisions = json.loads(args.decisions.read_text(encoding="utf-8"), object_pairs_hook=_checked_object)
    select_solver(args.solver)

    def read_model(path):
        reader = load_json_model if path.suffix.lower() == ".json" else read_sbml_model
        return reader(str(path))

    draft = None
    if args.from_search:
        from .agd_draft import build_draft
        with tempfile.TemporaryDirectory(prefix="alphagem-agd-") as stage:
            model, draft = build_draft(ref, args.from_search, args.resource_root, Path(stage))
        if draft["target_sha256"] != hashes["target_fasta"]:
            parser.error("Target FASTA changed during draft construction")
        lost = draft["targets_requiring_reannotation"]
        if lost:
            parser.error(f"Cannot reuse direct annotations: {len(lost)} targets lost their last "
                         f"reference locus. This incremental path cannot handle that change: {lost}")
    else:
        model = read_model(args.model)
    template = model if hashes.get("model") == ref.sha256 else read_sbml_model(str(ref.path))
    with AGDReactionDatabase(ref.db_path) as db:
        changed, rows = apply_batch(model, db, decisions, reference_model=ref.namespace,
                                    reference_template=template, target_genes=target_genes)
    failed = any(row["status"] == "conflict" for row in rows)
    status = "rejected" if failed else ("checked" if args.dry_run else "committed")
    report = dict(status=status, input_sha256=hashes, reference_model=ref.namespace,
                  reference_name=ref.name, template_path=str(ref.path), rows=rows, draft=draft)
    args.output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output_dir.parent) as temp:
        staged = Path(temp) / "result"
        staged.mkdir()
        if status == "committed":
            path = staged / "model.json"
            save_json_model(changed, str(path))
            if _snapshot(load_json_model(str(path))) != _snapshot(changed):
                raise RuntimeError("COBRA JSON re-read mismatch; model not published")
            report["model_sha256"] = _digest(path)
        (staged / "audit.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        staged.rename(args.output_dir)
    print(f"AGD {status}: {len(rows)} decision(s), see {args.output_dir / 'audit.json'}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
