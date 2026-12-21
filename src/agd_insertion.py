"""Atomic insertion of resolved AGD decisions into a COBRA model.

This is the model writer, not a function predictor. The caller has to supply
the target-specific compartment assignment and complete catalytic evidence.
"""

import argparse
from collections import Counter
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile
import warnings

from Bio import SeqIO
from cobra.core.gene import GPR
from cobra.io import load_json_model, model_to_dict, read_sbml_model, save_json_model, write_sbml_model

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


def _check_specificity(rule, item, supported):
    """Require positive direct evidence without rewriting the independent GPR."""
    genes = item.get("ez_genes", sorted(rule.genes))
    if (not isinstance(genes, list) or not genes or not all(isinstance(g, str) for g in genes)
            or len(set(genes)) != len(genes) or not set(genes) <= rule.genes):
        raise ValueError("invalid_ez_genes")
    # A complete GPR can include noncatalytic subunits. If the supplied
    # catalytic genes are removed, no untested alternative may remain active.
    if rule.eval(set(genes)):
        raise ValueError("uncovered_gpr_alternative")
    if any((gene, item["reaction_id"]) not in supported for gene in genes):
        raise ValueError("missing_ezspecificity_support")
    return sorted(genes)


def _apply_one(model, database, item, reference_model, target_genes, reference_template, supported):
    allowed = FIELDS if supported is None else FIELDS | {"ez_genes"}
    if not isinstance(item, dict) or item.keys() - allowed:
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
    details = {}
    if supported is not None:
        details["ez_genes"] = _check_specificity(rule, item, supported)
    reaction.gpr = rule
    model.add_reactions([reaction])
    return dict(status="add", model_id=reaction.id, reason="complete_resolved_assignment", **details)


def apply_batch(model, database, decisions, *, reference_model=None, target_genes=None,
                reference_template=None, ez_support=None):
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
            row = _apply_one(changed, database, item, reference_model, targets, reference_template, ez_support)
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
    # COBRA reloads integral JSON bounds as floats. Compare their exact numeric
    # values, not the spelling of 0 vs 0.0, without rounding any coefficient.
    data = model_to_dict(model, sort=True)
    for reaction in data["reactions"]:
        for key in ("lower_bound", "upper_bound"):
            value = reaction[key]
            if isinstance(value, float) and value.is_integer():
                reaction[key] = int(value)
    return model.objective.direction, json.dumps(data, sort_keys=True)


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
                and all(inputs.get(k) == v for k, v in ref.input_hashes().items())):
            if "target_fasta" in inputs:
                if hashes.get("target_fasta", inputs["target_fasta"]) != inputs["target_fasta"]:
                    raise ValueError("The previous model belongs to a different target FASTA")
                hashes["target_fasta"] = inputs["target_fasta"]
            elif "target_fasta" in hashes:
                raise ValueError("No target provenance on prior model; use --from-search")
            return previous.get("draft")
    raise ValueError("Unverified model/template combination; use --from-search to regenerate the draft")


def _verify_migration_draft(model, draft, target_genes):
    from cobra.util.solver import linear_reaction_coefficients

    if (not target_genes or not model.genes
            or not {g.id for g in model.genes} <= target_genes
            or any(len(getattr(model, attr)) != draft.get(attr)
                   for attr in ("reactions", "metabolites", "genes"))
            or model.objective.direction != draft.get("objective_direction")
            or {r.id: n for r, n in linear_reaction_coefficients(model).items()} != draft.get("objective")
            or model.id not in {draft["name"], draft["name"] + "-GEM"}):
        raise ValueError("Expected unmodified native draft for this target")


def _growth_check(model):
    value = model.slim_optimize()
    if model.solver.status != "optimal" or not math.isfinite(value) or value <= 1e-6:
        raise ValueError("Archived changes do not restore a positive feasible model objective")
    return float(value)


def _check_export(original, loaded, expected_growth):
    from cobra.util.solver import linear_reaction_coefficients

    def signature(model):
        return (
            model.id, model.objective.direction, {g.id for g in model.genes},
            {r.id: n for r, n in linear_reaction_coefficients(model).items()},
            {m.id: (m.compartment, m.formula, m.charge) for m in model.metabolites},
            {r.id: (r.bounds, r.gene_reaction_rule, {m.id: n for m, n in r.metabolites.items()})
             for r in model.reactions},
        )

    if signature(original) != signature(loaded):
        raise ValueError("Export changed the model, its objective or its GPRs")
    if not math.isclose(_growth_check(loaded), expected_growth, abs_tol=1e-7, rel_tol=1e-6):
        raise ValueError("Export changed the optimal objective")


def main(argv=None, *, as_backend=False):
    argv = sys.argv[1:] if argv is None else argv
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                     epilog="With --decisions, add --ez-stage --index EC.sqlite to "
                                            "check new assignments against EZSpecificity. "
                                            "See python -m src.agd_insertion --ez-stage --help.")
    if as_backend:
        parser.add_argument("--annotation-backend", choices=["agd"], required=True)
    parser.add_argument("--db", "--annotation-db", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--model", type=Path, help="Native SBML or verified export with its audit.json")
    source.add_argument("--from-search", type=Path,
                        help="Completed PLM directory: reuse search and rebuild only the reference-dependent draft")
    parser.add_argument("--resource-root", type=Path, default=Path(__file__).resolve().parents[1],
                        help="Root with the reference SBML and reference protein assets")
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--decisions", type=Path, help="JSON array of resolved assignments")
    inputs.add_argument("--migrate-legacy", type=Path,
                        help="Archive of this target's previous model, GPRs and insertion ledger")
    parser.add_argument("--legacy-sha256", help="Expected digest of the archived final model JSON")
    parser.add_argument("--restore-delta", action="store_true",
                        help="Reapply the verified archived gapfill delta and require a feasible export")
    parser.add_argument("--reference-model", help="Required for --model; inferred from --from-search")
    parser.add_argument("--template", type=Path, help="Optional assertion of native template identity")
    parser.add_argument("--target-fasta", type=Path, help="Normalized target FASTA; required for GPRs")
    parser.add_argument("--output-dir", type=Path, required=True, help="A new directory")
    parser.add_argument("--dry-run", action="store_true", help="Audit the entire batch without exporting")
    parser.add_argument("--ez-stage", action="store_true",
                        help="Require EZSpecificity support for newly inserted direct assignments")
    if "--ez-stage" in argv:
        from .agd_ez_stage import add_scoring_arguments
        parser.add_argument("--index", type=Path, required=True, help="Verified AGD EC extension")
        parser.add_argument("--work-dir", type=Path,
                            help="Saved tool outputs and FASTA (default: --from-search directory)")
        add_scoring_arguments(parser)
    add_solver_arguments(parser)
    args = parser.parse_args(argv)
    if args.ez_stage:
        if not args.decisions or not (args.work_dir or args.from_search):
            parser.error("--ez-stage requires --decisions and either --work-dir or --from-search")
        args.work_dir = (args.work_dir or args.from_search).resolve()
        if args.output_dir.resolve().is_relative_to(args.work_dir):
            parser.error("Keep AGD results outside the archived tool outputs")
        if args.model and not args.target_fasta:
            args.target_fasta = args.work_dir / f"{args.work_dir.name}.fasta"
    if bool(args.migrate_legacy) != bool(args.legacy_sha256) or (args.restore_delta and not args.migrate_legacy):
        parser.error("Use --legacy-sha256 and optionally --restore-delta only with --migrate-legacy")
    if args.migrate_legacy:
        args.migrate_legacy = args.migrate_legacy.resolve(strict=True)
        if args.output_dir.resolve().is_relative_to(args.migrate_legacy):
            parser.error("Keep AGD results outside the preserved model archive")
        if args.model and not args.target_fasta:
            args.target_fasta = args.migrate_legacy / f"{args.migrate_legacy.name}.fasta"
    if os.path.lexists(args.output_dir):
        parser.error("Output directory already exists")
    if args.from_search and args.output_dir.resolve().is_relative_to(args.from_search.resolve()):
        parser.error("Keep AGD results outside the preserved PLM search")
    draft = None
    decisions = None
    try:
        ref = _bind_reference(args)
        hashes = ref.input_hashes()
        if args.ez_stage and ref.ec_sha256:
            raise ValueError("R36 supports EC preparation and resolved writes, not legacy --ez-stage scoring")
        if args.decisions:
            raw = args.decisions.read_bytes()
            hashes["decisions"] = sha256(raw).hexdigest()
            decisions = json.loads(raw, object_pairs_hook=_checked_object)
            if not isinstance(decisions, list) or not decisions:
                raise ValueError("A nonempty list of resolved AGD decisions is required")
            if args.ez_stage and any(not isinstance(row, dict) or row.keys() - (FIELDS | {"ez_genes"})
                                     for row in decisions):
                raise ValueError("--decisions requires resolved assignments, not EZSpecificity output rows")
        if args.target_fasta:
            hashes["target_fasta"] = _digest(args.target_fasta)
        if args.model:
            hashes["model"] = _digest(args.model)
            draft = _verify_existing(args.model, ref, hashes)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    target_genes = None
    if args.target_fasta:
        target_genes = _target_ids(args.target_fasta)
    args.output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output_dir.parent) as temp:
        staged = Path(temp) / "result"
        staged.mkdir()
        ez_report, ez_support = None, None
        if args.ez_stage:
            from .agd_ez_stage import score_workdir
            ez_dir = staged / "ezspecificity"
            try:
                ez_report = score_workdir(args, args.work_dir, ref.db_path, ez_dir,
                                          target_digest=hashes["target_fasta"])
            except (OSError, ValueError) as exc:
                parser.error(str(exc))
            if ez_report["status"] == "blocked":
                staged.rename(args.output_dir)
                print(f"EZSpecificity blocked: {ez_report['error']}", file=sys.stderr)
                return 2
            evidence = (ez_dir / "evidence.json").read_bytes()
            hashes["ez_evidence"] = sha256(evidence).hexdigest()
            ez_support = {(r["gene_id"], r["reaction_id"]) for r in json.loads(evidence)
                          if r["status"] == "support"}
        try:
            return _write_batch(args, ref, hashes, draft, decisions, target_genes, staged, ez_report, ez_support)
        except (OSError, ValueError) as exc:
            parser.error(str(exc))


def _write_batch(args, ref, hashes, draft, decisions, target_genes, staged, ez_report, ez_support):
    select_solver(args.solver)

    def read_model(path):
        reader = load_json_model if path.suffix.lower() == ".json" else read_sbml_model
        return reader(str(path))

    if args.from_search:
        from .agd_draft import build_draft
        with tempfile.TemporaryDirectory(prefix="alphagem-agd-") as stage:
            model, draft = build_draft(ref, args.from_search, args.resource_root, Path(stage))
        if draft["target_sha256"] != hashes["target_fasta"]:
            raise ValueError("Target FASTA changed during draft construction")
        lost = draft["targets_requiring_reannotation"]
        if lost:
            raise ValueError(f"Cannot reuse direct annotations: {len(lost)} targets lost their last "
                             f"reference locus. This incremental path cannot handle that change: {lost}")
    else:
        model = read_model(args.model)
    template = model if hashes.get("model") == ref.sha256 else read_sbml_model(str(ref.path))
    if ez_report is not None or ref.ec_sha256:
        # Scoring or native template preparation can be long. Recheck the bundle
        # after reading the target and before allowing any writes.
        if (load_reference(args.resource_root, ref.db_path, ref.name) != ref
                or (args.target_fasta and _digest(args.target_fasta) != hashes["target_fasta"])
                or (args.model and _digest(args.model) != hashes["model"])):
            raise ValueError("AGD model or target inputs changed before writing")
    if args.migrate_legacy:
        from .agd_archive import load_archive, migrate_archive
        if (not draft or draft["reference_sha256"] != ref.sha256 or draft["db_sha256"] != ref.db_sha256
                or draft["target_sha256"] != hashes["target_fasta"]):
            raise ValueError("Migration requires a verified target draft from this AGD release")
        _verify_migration_draft(model, draft, target_genes)
        archive = load_archive(args.migrate_legacy, args.legacy_sha256, draft)
        hashes.update({"legacy_" + k: v for k, v in archive["hashes"].items()})
        with AGDReactionDatabase(ref.db_path) as db:
            changed, rows = migrate_archive(model, db, archive, reference=ref, template=template,
                                            target_genes=target_genes, root=args.resource_root)
    else:
        with AGDReactionDatabase(ref.db_path) as db:
            changed, rows = apply_batch(model, db, decisions, reference_model=ref.namespace,
                                        reference_template=template, target_genes=target_genes,
                                        ez_support=ez_support)
    failed = any(row["status"] == "conflict" for row in rows)
    if args.migrate_legacy and not any(r["status"] in {"migrated", "reuse"} for r in rows):
        failed = True
    status = "rejected" if failed else ("checked" if args.dry_run else "committed")
    report = dict(status=status, input_sha256=hashes, agd_release=ref.release, reference_model=ref.namespace,
                  reference_name=ref.name, template_path=str(ref.path), rows=rows, draft=draft,
                  counts=dict(Counter(r["status"] for r in rows)))
    if ez_report is not None:
        report["ezspecificity"] = ez_report
    if args.restore_delta and not failed:
        from .agd_archive_delta import restore_delta
        changed, report["delta"] = restore_delta(changed, template, args.migrate_legacy, target_genes, archive)
        if not {g.id for g in changed.genes} <= target_genes:
            raise ValueError("Non-target genes in restored model")
        # The historical '-GEM' suffix is not a valid SBML SId.
        report["original_model_id"] = changed.id
        changed.id = re.sub(r"[^A-Za-z0-9_]", "_", changed.id)
        if not re.match(r"[A-Za-z_]", changed.id):
            changed.id = "_" + changed.id
        report["model_id"] = changed.id
        report["objective"] = _growth_check(changed)
    if status == "committed":
        path = staged / "model.json"
        save_json_model(changed, str(path))
        if _snapshot(load_json_model(str(path))) != _snapshot(changed):
            raise RuntimeError("COBRA JSON re-read mismatch; model not published")
        report["model_sha256"] = _digest(path)
        if args.restore_delta:
            sbml = staged / "model.xml"
            write_sbml_model(changed, str(sbml))
            _check_export(changed, read_sbml_model(str(sbml)), report["objective"])
            _check_export(changed, load_json_model(str(path)), report["objective"])
            report["sbml_sha256"] = _digest(sbml)
    (staged / "audit.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    staged.rename(args.output_dir)
    print(f"AGD {status}: {len(rows)} decision(s), see {args.output_dir / 'audit.json'}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
