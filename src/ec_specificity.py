"""Sequence/substrate specificity gates EC evidence BEFORE ensemble voting.

EC defines the candidate set, not a unique reaction. A substrate model supplies
conditional evidence, not proof of the full transformation or organism context.
Incomplete candidate comparisons abstain. Model scores never create another vote.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DB = ROOT / "GENERATE_POOL_NEW/COMPLETE-POOL/ANNOTATION-DB/v2026.09.24/annotation.sqlite"
SOURCE_WEIGHTS = {"clean": 0.2, "eggnog": 0.3, "deepec": 0.2, "plmsearch": 0.1}
SOURCE_COLUMNS = {"clean": "anno_A", "eggnog": "anno_B", "deepec": "anno_C", "plmsearch": "anno_D"}
EC_PATTERN = re.compile(r"(?:EC:)?([1-7]\.\d+\.\d+\.\d+)(?![\d.-])")


def content_digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()).hexdigest()


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def gene_id(value):
    value = str(value).strip()
    parts = value.split("|")
    return parts[1] if len(parts) > 2 else value


def read_sequences(path):
    sequences, current, pieces = {}, None, []
    def save():
        if current is None:
            return
        sequence = "".join(pieces).upper().rstrip("*")
        if sequence and not re.fullmatch(r"[A-Z*]+", sequence):
            raise ValueError(f"Malformed amino acid sequence for {current}")
        if current in sequences and sequences[current] != sequence:
            raise ValueError(f"Conflicting FASTA sequences for {current}")
        sequences[current] = sequence
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                save()
                current, pieces = gene_id(line[1:].split()[0]), []
            elif line.strip():
                if current is None:
                    raise ValueError("Sequence before FASTA header")
                pieces.append(line.strip())
    save()
    return sequences


def collect_evidence(work_dir, name, clean_use=True, deepec_use=True, plm_use=True):
    """Read existing upstream outputs; EC-only eggNOG rows are retained."""
    import pandas as pd

    work_dir = Path(work_dir)
    ec_rows, direct_rows = [], []
    egg_path = work_dir / f"eggec2{name}.xlsx"
    if egg_path.exists():
        egg = pd.read_excel(egg_path, dtype=str).fillna("")
        for _, row in egg.iterrows():
            fields = {str(k): str(v) for k, v in row.items() if not str(k).startswith("Unnamed:")}
            gene_columns = [key for key in fields if key not in {"EC", "Rec"}]
            if not gene_columns or "EC" not in fields:
                raise ValueError(f"Unexpected eggNOG columns in {egg_path}")
            gene = gene_id(fields[gene_columns[0]])
            ecs = EC_PATTERN.findall(fields["EC"])
            ec_rows.extend({"gene_id": gene, "ec": ec, "source": "eggnog"} for ec in ecs)
            # A KEGG reaction is only a source assertion; resolve it later with
            # exact source mappings, never treat it as another eggNOG vote.
            for kegg in re.findall(r"\bR\d{5}\b", fields.get("Rec", "")):
                direct_rows.append({"gene_id": gene, "namespace": "kegg.reaction", "identifier": kegg, "source": "eggnog"})
    if clean_use:
        clean_path = work_dir / f"{name}_homoleft_maxsep.csv"
        with clean_path.open() as handle:
            for line in handle:
                if not line.strip():
                    continue
                gene = gene_id(re.split(r"[,\t ]", line.strip(), maxsplit=1)[0])
                for ec, score in re.findall(r"EC:([1-7]\.\d+\.\d+\.\d+)/([0-9.eE+-]+)", line):
                    value = float(score)
                    if math.isfinite(value) and value > 0.7:
                        ec_rows.append({"gene_id": gene, "ec": ec, "source": "clean"})
    if deepec_use:
        deep = pd.read_csv(work_dir / f"{name}_deepec_result/DeepECv2_result.txt", sep="\t", dtype=str).fillna("")
        if "sequence_ID" not in deep or len(deep.columns) < 2:
            raise ValueError("DeepEC output requires sequence_ID and EC field")
        for _, row in deep.iterrows():
            for ec in EC_PATTERN.findall(str(row.iloc[1])):
                ec_rows.append({"gene_id": gene_id(row["sequence_ID"]), "ec": ec, "source": "deepec"})
    if plm_use:
        plm = pd.read_excel(work_dir / f"{name}_rheaid_plmsearch.xlsx", dtype=str).fillna("")
        for _, row in plm.iterrows():
            # Multiple Rhea accessions in one source result are separate assertions.
            for identifier in re.findall(r"\d+", str(row["Rhea_id"]).removesuffix(".0")):
                direct_rows.append({"gene_id": gene_id(row["Query"]), "namespace": "rhea", "identifier": identifier, "source": "plmsearch"})
    return ec_rows, direct_rows


def prepare_requests(db, ec_rows, sequences, database_sha256):
    """Create content-addressed model inputs and the complete EC candidate ledger."""
    sources = defaultdict(set)
    for row in ec_rows:
        if row["source"] not in SOURCE_WEIGHTS:
            raise ValueError(f"Unknown evidence source: {row['source']}")
        if not re.fullmatch(r"[1-7]\.\d+\.\d+\.\d+", row["ec"]):
            raise ValueError(f"Incomplete EC cannot define candidates: {row['ec']}")
        sources[(row["gene_id"], row["ec"])].add(row["source"])
    pairs, groups = {}, []
    for (gene, ec), evidence_sources in sorted(sources.items()):
        group = {"gene_id": gene, "ec": ec, "sources": sorted(evidence_sources), "candidates": []}
        # The complete *runtime EC index* is the denominator, not merely its
        # currently exportable subset. Unknown specificity competitors block a
        # unique assignment; generic templates are not competing concrete leaves.
        if hasattr(db, "connection"):
            scope_rows = db.connection.execute(
                "SELECT r.eligible,r.specificity,count(*) AS n FROM ec_index e "
                "JOIN reactions r USING(pool_reaction_id) WHERE e.ec=? "
                "GROUP BY r.eligible,r.specificity", (ec,),
            ).fetchall()
            group["candidate_scope"] = {
                "scope": "runtime_ec_index",
                "total_indexed": sum(row[2] for row in scope_rows),
                "eligible": sum(row[2] for row in scope_rows if row[0]),
                "excluded_by_specificity": {row[1]: row[2] for row in scope_rows if not row[0]},
            }
        sequence = sequences.get(gene)
        sequence_supported = bool(sequence and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", sequence))
        for candidate in db.candidates_for_ec(ec):
            item = {"pool_reaction_id": candidate["pool_reaction_id"], "rhea_master_ids": candidate.get("rhea_master_ids", []), "pair_ids": [], "pending_reasons": []}
            if not sequence:
                item["pending_reasons"].append("sequence_missing")
            elif not sequence_supported:
                item["pending_reasons"].append("unsupported_amino_acid_sequence")
            if candidate.get("reaction_class") != "biochemical":
                item["pending_reasons"].append("non_biochemical_specificity_not_supported")
            if candidate.get("source_bounds", {}).get("upper", candidate.get("upper_bound", 1000)) <= 0:
                item["pending_reasons"].append("reverse_only_assay_direction_not_supported")
            substrates = candidate.get("substrates", [])
            if not substrates:
                item["pending_reasons"].append("no_substrates")
            for substrate in substrates:
                smiles = substrate.get("smiles")
                if not smiles:
                    item["pending_reasons"].append(f"substrate_structure_missing:{substrate['metabolite_id']}")
                    continue
                if not sequence_supported:
                    continue
                pair = {"sequence": sequence, "smiles": smiles}
                pair_id = content_digest(pair)
                pairs[pair_id] = {"pair_id": pair_id, **pair}
                item["pair_ids"].append(pair_id)
            item["pair_ids"] = sorted(set(item["pair_ids"]))
            group["candidates"].append(item)
        group["candidates"].sort(key=lambda value: value["pool_reaction_id"])
        groups.append(group)
    request = {"schema_version": 1, "database_sha256": database_sha256, "policy": "all_source_substrates_min_score_v1", "groups": groups, "pairs": [pairs[key] for key in sorted(pairs)]}
    request["request_sha256"] = content_digest(request)
    return request


def validate_scores(request, result):
    if request.get("request_sha256") != content_digest({key: value for key, value in request.items() if key != "request_sha256"}):
        raise ValueError("Specificity request content hash is invalid")
    if result.get("schema_version") != 1 or result.get("request_sha256") != request["request_sha256"]:
        raise ValueError("Specificity scores do not match these sequence/EC/database requests")
    model = result.get("model", {})
    if not all(isinstance(model.get(key), str) and model[key].strip() for key in ("name", "version", "weights_sha256")):
        raise ValueError("Model name, version and weights_sha256 provenance are required")
    if not re.fullmatch(r"[0-9a-f]{64}", model["weights_sha256"]):
        raise ValueError("weights_sha256 must be a SHA-256 digest")
    expected, scores = {pair["pair_id"] for pair in request["pairs"]}, {}
    for row in result.get("scores", []):
        pair_id, value = row["pair_id"], row["score"]
        if pair_id not in expected or pair_id in scores:
            raise ValueError(f"Unknown or duplicated specificity pair: {pair_id}")
        if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or not 0 <= value <= 1:
            raise ValueError("Specificity score must be a finite probability in [0, 1]")
        scores[pair_id] = float(value)
    return scores


def resolve_before_ensemble(request, result, threshold=0.8, margin=0.1):
    """Abstain on missing competitors and substrate-tied transformations."""
    if not (0 <= threshold <= 1 and 0 < margin <= 1):
        raise ValueError("Require 0 <= threshold <= 1 and 0 < margin <= 1")
    scores = validate_scores(request, result)
    accepted, audit = [], []
    for group in request["groups"]:
        row = {"gene_id": group["gene_id"], "ec": group["ec"], "sources": group["sources"], "status": "pending", "candidate_scores": [], "selected_pool_reaction_id": "", "candidate_scope": group.get("candidate_scope", {})}
        candidates = group["candidates"]
        complete = bool(candidates)
        for candidate in candidates:
            pair_ids = candidate["pair_ids"]
            missing = [pair for pair in pair_ids if pair not in scores]
            usable = not candidate["pending_reasons"] and bool(pair_ids) and not missing
            score = min(scores[pair] for pair in pair_ids) if usable else None
            row["candidate_scores"].append({"pool_reaction_id": candidate["pool_reaction_id"], "score": score, "pending_reasons": candidate["pending_reasons"], "missing_pair_scores": missing})
            complete = complete and usable
        if not candidates:
            row["reason"] = "no_eligible_specific_ec_candidate"
        elif group.get("candidate_scope", {}).get("excluded_by_specificity", {}).get("unresolved", 0):
            row["reason"] = "unresolved_ec_competitors"
        elif any(count for specificity, count in group.get("candidate_scope", {}).get(
                "excluded_by_specificity", {}).items() if specificity != "generic"):
            row["reason"] = "excluded_ec_competitors"
        elif not complete:
            row["reason"] = "incomplete_candidate_comparison"
        else:
            ranked = sorted(row["candidate_scores"], key=lambda value: (-value["score"], value["pool_reaction_id"]))
            best = ranked[0]
            if best["score"] < threshold:
                row["reason"] = "below_specificity_threshold"
            elif len(ranked) > 1 and best["score"] - ranked[1]["score"] < margin - 1e-12:
                row["reason"] = "ambiguous_specificity_ranking"
            else:
                row.update(status="selected", reason="specificity_gate_passed", selected_pool_reaction_id=best["pool_reaction_id"])
                for source in group["sources"]:
                    accepted.append({"gene_id": group["gene_id"], "ec": group["ec"], "source": source, "pool_reaction_id": best["pool_reaction_id"], "specificity_score": best["score"], "evidence_kind": "ec_specificity"})
        audit.append(row)
    return accepted, audit


def ensemble(evidence, threshold=0.4):
    """Each upstream tool votes once per gene/reaction; specificity is a gate."""
    if not 0 <= threshold <= sum(SOURCE_WEIGHTS.values()):
        raise ValueError("Ensemble threshold outside supported score range")
    groups = defaultdict(list)
    for row in evidence:
        if row["source"] not in SOURCE_WEIGHTS:
            raise ValueError(f"Unknown source: {row['source']}")
        groups[(row["gene_id"], row["pool_reaction_id"])].append(row)
    result = []
    for (gene, pool_id), rows in sorted(groups.items()):
        sources = sorted({row["source"] for row in rows})
        score = round(sum(SOURCE_WEIGHTS[source] for source in sources), 10)
        out = {"reaction": gene, "pool_reaction_id": pool_id, "rhea": "", "final_score": score, "ensemble_passed": score >= threshold, "ec": ";".join(sorted({row.get("ec", "") for row in rows} - {""})), "specificity_score": max((row["specificity_score"] for row in rows if "specificity_score" in row), default=None)}
        out.update({column: source if source in sources else None for source, column in SOURCE_COLUMNS.items()})
        result.append(out)
    return result


def write_json(path, value):
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write("\n")


def run_annotation(name, annotation_db=DEFAULT_DB, scores_path=None, *, clean_use=True, deepec_use=True, plm_use=True, specificity_threshold=0.8, specificity_margin=0.1, ensemble_threshold=0.4, work_dir=None, output_dir=None, prepare_only=False):
    import pandas as pd
    from src.annotation_database import AnnotationDatabase

    work_dir = Path(work_dir) if work_dir else ROOT / "working" / name
    if not work_dir.is_dir():
        raise FileNotFoundError(work_dir)
    output_dir = Path(output_dir) if output_dir else work_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    ec_rows, direct = collect_evidence(work_dir, name, clean_use, deepec_use, plm_use)
    sequences = read_sequences(work_dir / f"{name}.fasta")
    with AnnotationDatabase(annotation_db) as db:
        request = prepare_requests(db, ec_rows, sequences, file_digest(annotation_db))
        request_path = output_dir / "specificity_requests.json"
        write_json(request_path, request)
        # Generic pair export; the model-specific adapter must validate schema
        # and row identity before accepting potentially reordered outputs.
        with (output_dir / "specificity_pairs.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["pair_id", "sequence", "smiles"])
            writer.writeheader()
            writer.writerows(request["pairs"])
        if prepare_only:
            return {"status": "prepared", "request_sha256": request["request_sha256"], "groups": len(request["groups"]), "pairs": len(request["pairs"])}
        if scores_path is None:
            raise RuntimeError(f"Specificity inputs saved to {request_path}; run a real sequence/substrate scorer and provide --specificity-scores. No EC votes have been assigned to reactions.")
        with Path(scores_path).open() as handle:
            results = json.load(handle)
        accepted, audit = resolve_before_ensemble(request, results, specificity_threshold, specificity_margin)
        direct_audit = []
        # Direct PLM Rhea evidence joins only after EC-specificity gating. Exact
        # one-to-one resolution is required; ambiguous xrefs never fan out.
        for row in direct:
            if row["gene_id"] not in sequences or not sequences[row["gene_id"]]:
                direct_audit.append({**row, "status": "pending", "reason": "gene_absent_from_target_fasta"})
                continue
            if row["namespace"] != "rhea":
                direct_audit.append({**row, "status": "pending", "reason": "kegg_requires_reaction_identity_validation"})
                continue
            ids = db.resolve_rhea(row["identifier"])
            if len(ids) == 1:
                accepted.append({**row, "pool_reaction_id": ids[0], "evidence_kind": "direct_rhea"})
                direct_audit.append({**row, "status": "resolved", "pool_reaction_id": ids[0]})
            else:
                direct_audit.append({**row, "status": "pending", "reason": "no_unique_eligible_rhea_mapping"})
        merged = ensemble(accepted, ensemble_threshold)
        columns = ["reaction", "pool_reaction_id", "rhea", "anno_A", "anno_B", "anno_C", "anno_D", "final_score", "ensemble_passed", "ec", "specificity_score"]
        frame = pd.DataFrame(merged, columns=columns)
        frame.to_excel(output_dir / f"{name}multiple_score.xlsx", index=False)
        selected = [row for row in merged if row["ensemble_passed"]]
        genes = defaultdict(set)
        for row in selected:
            if (not re.fullmatch(r"[A-Za-z0-9_.:|/-]+", row["reaction"])
                    or row["reaction"].lower() in {"and", "or"}):
                raise ValueError(f"Unsafe gene identifier for GPR: {row['reaction']}")
            genes[row["pool_reaction_id"]].add(row["reaction"])
        gpr_rows = [{"pool_reaction_id": pool_id, "reaction": " or ".join(sorted(values)), "rhea": "", "resolution_status": "specificity_before_ensemble"} for pool_id, values in sorted(genes.items())]
        pd.DataFrame(gpr_rows, columns=["pool_reaction_id", "reaction", "rhea", "resolution_status"]).to_excel(output_dir / f"{name}gpr_score.xlsx", index=False)
        report = {"status": "completed", "request_sha256": request["request_sha256"], "database_sha256": request["database_sha256"], "model": results["model"], "policy": request["policy"], "specificity_threshold": specificity_threshold, "specificity_margin": specificity_margin, "ensemble_threshold": ensemble_threshold, "weights": SOURCE_WEIGHTS, "ec_resolution": audit, "direct_evidence": direct_audit, "ensemble_rows": len(merged), "gpr_reactions": len(gpr_rows)}
        write_json(output_dir / "specificity_annotation_audit.json", report)
        return report


def add_pipeline_arguments(parser):
    # Compatibility import: the main workflow's default lives in the dispatcher.
    from src.annotation_pipeline import add_pipeline_arguments as add_arguments

    add_arguments(parser)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["prepare", "score"])
    parser.add_argument("--name", required=True)
    parser.add_argument("--work-dir", type=Path)
    parser.add_argument("--output-dir", type=Path, help="isolated audit outputs, defaults to input working directory")
    parser.add_argument("--no-clean", action="store_true")
    parser.add_argument("--no-deepec", action="store_true")
    parser.add_argument("--no-plm", action="store_true")
    add_pipeline_arguments(parser)
    # This module is itself an explicit experimental prepare/score command.
    parser.set_defaults(annotation_backend="database")
    args = parser.parse_args()
    if args.annotation_backend != "database":
        parser.error("src.ec_specificity is experimental; use src.annotation_pipeline for legacy")
    report = run_annotation(args.name, args.annotation_db, args.specificity_scores, clean_use=not args.no_clean, deepec_use=not args.no_deepec, plm_use=not args.no_plm, specificity_threshold=args.specificity_threshold, specificity_margin=args.specificity_margin, ensemble_threshold=args.ensemble_threshold, work_dir=args.work_dir, output_dir=args.output_dir, prepare_only=args.mode == "prepare")
    print(json.dumps({key: report[key] for key in ("status", "groups", "pairs", "ensemble_rows", "gpr_reactions") if key in report}))


if __name__ == "__main__":
    main()
