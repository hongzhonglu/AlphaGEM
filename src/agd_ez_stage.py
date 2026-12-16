"""Incremental AGD direct evidence: resolve each tool claim, score each pair once.

Reaction support is not an assertion of a complete GPR, localization or flux.
Only consume archived upstream calls; never alter the homology-supported draft.
"""

import argparse
from collections import Counter, defaultdict
import json
import math
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .agd_ec_index import verify
from .agd_ez_catalogue import Catalogue
from .agd_ez_index import _check_frozen
from .agd_reaction_database import AGDReactionDatabase
from .agd_specificity import open_index
from .ec_specificity import SOURCE_WEIGHTS, collect_evidence, content_digest, read_sequences
from .ezspecificity_runtime import _CHECKPOINTS, _CONFIGS
from .plmsearch_pipeline import file_sha256

ROOT = Path(__file__).resolve().parents[1]
MASTER = "var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite"
DEFAULT_SPECIFICITY_THRESHOLD = 0.44


def _sources(work):
    name = work.name
    files = [work / f"{name}.fasta", work / f"eggec2{name}.xlsx",
             work / f"{name}_homoleft_maxsep.csv", work / f"{name}_rheaid_plmsearch.xlsx",
             work / f"{name}_deepec_result/DeepECv2_result.txt"]

    def hashes():
        return {str(p.relative_to(work)): file_sha256(p) for p in files}

    inputs = hashes()
    sequences = read_sequences(files[0])
    if not sequences:
        raise ValueError("Empty target FASTA")
    ec_rows, direct = collect_evidence(work, name)
    if hashes() != inputs:
        raise ValueError("Archived tool outputs changed during collection")
    claims = defaultdict(set)
    for row in ec_rows + direct:
        gene = row["gene_id"]
        if not sequences.get(gene):
            raise ValueError(f"Tool output refers to a missing target sequence: {gene}")
        ns = row.get("namespace", "ec")
        identifier = row["ec"] if ns == "ec" else row["identifier"]
        claims[gene, ns, identifier].add(row["source"])
    return inputs, sequences, claims


def prepare(work, catalogue, release):
    """Resolve an EC, a Rhea parent, or an exact reaction in its own scope."""
    inputs, sequences, claims = _sources(Path(work))
    groups, pairs = [], {}
    for (gene, namespace, identifier), sources in sorted(claims.items()):
        sequence = sequences[gene]
        result = catalogue.resolve(namespace, identifier)
        group = dict(gene_id=gene, namespace=namespace, identifier=identifier,
                     sources=sorted(sources), reason=result["reason"], reactions=[])
        groups.append(group)
        for item in result["candidates"]:
            candidate = dict(item, pair_ids=[])
            group["reactions"].append(candidate)
            if item["reason"] != "ok":
                continue
            if not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{1,1450}", sequence):
                candidate["reason"] = "unsupported_sequence"
                continue
            if not item["substrates"]:
                raise ValueError("Catalogue returned an empty substrate set as scoreable")
            keys = set()
            for term in item["substrates"]:
                pair = dict(sequence=sequence, smiles=term["smiles"])
                key = content_digest(pair)
                pairs[key] = dict(pair_id=key, **pair)
                keys.add(key)
            candidate["pair_ids"] = sorted(keys)
    request = dict(schema="agd-ez-v1", inputs=inputs, release=release, groups=groups,
                   pairs=[pairs[k] for k in sorted(pairs)])
    request["request_sha256"] = content_digest(request)
    return request


def _probability(value):
    return (type(value) in (int, float) and math.isfinite(value) and 0 <= value <= 1)


def _validate_scores(request, batch, fold):
    if batch.get("request_sha256") != request["request_sha256"]:
        raise ValueError("EZSpecificity score request mismatch")
    if batch.get("fold") != fold or batch.get("checkpoint_sha256") != _CHECKPOINTS[fold]:
        raise ValueError("Unexpected EZSpecificity checkpoint or fold")
    if (batch.get("config_sha256") != _CONFIGS[fold]
            or not re.fullmatch(r"[0-9a-f]{64}", str(batch.get("features_sha256", "")))):
        raise ValueError("Missing or inconsistent model configuration or feature fingerprint")
    expected = {r["pair_id"] for r in request["pairs"]}
    scores = {}
    for row in batch["scores"]:
        key, logit, probability = row["pair_id"], row["logit"], row["probability"]
        if key not in expected or key in scores:
            raise ValueError("Unrecognized or repeated pair in EZSpecificity scores")
        if type(logit) not in (int, float) or not math.isfinite(logit) or not _probability(probability):
            raise ValueError("Invalid EZSpecificity logit or score")
        sigmoid = 1 / (1 + math.exp(-max(-700, logit)))
        if not math.isclose(sigmoid, probability, abs_tol=1e-6):
            raise ValueError("Inconsistent logit and sigmoid")
        scores[key] = probability
    if scores.keys() != expected:
        raise ValueError("Missing EZSpecificity scores; stop before voting")
    return scores


def decide(groups, scores, threshold, ensemble_threshold):
    """No best-hit anchor: multiple substrates can independently clear the gate."""
    if not _probability(threshold) or not _probability(ensemble_threshold) or ensemble_threshold > 0.8:
        raise ValueError("Expected specificity in [0,1] and ensemble threshold in [0,0.8]")
    decisions, votes = [], defaultdict(set)
    for group in groups:
        context = {k: group[k] for k in ("gene_id", "sources", "namespace", "identifier")}
        options = group["reactions"]
        if not options:
            decisions.append(dict(context, reaction_id=None, status="reject", reason=group["reason"]))
            continue
        # In a given tool claim the same tested ligands cannot choose different products.
        signatures = Counter(tuple(c["pair_ids"]) for c in options if c["pair_ids"])
        for candidate in options:
            rid = candidate["reaction_id"]
            ids = candidate["pair_ids"]
            row = dict(context, reaction_id=rid, status="reject", reason=candidate["reason"],
                       pair_ids=ids, specificity_score=None)
            decisions.append(row)
            if candidate["reason"] != "ok":
                continue
            value = min(scores[p] for p in ids)
            row["specificity_score"] = value
            if signatures[tuple(ids)] > 1 or candidate.get("overlapping_reactions"):
                row["reason"] = "same_substrates_different_equations"
            elif value < threshold:
                row["reason"] = "below_specificity_threshold"
            else:
                row.update(status="support", reason="specificity_passed")
                votes[group["gene_id"], rid].update(group["sources"])

    ensemble = []
    for (gene, rid), sources in sorted(votes.items()):
        total = round(sum(SOURCE_WEIGHTS[s] for s in sources), 10)
        ensemble.append(dict(gene_id=gene, reaction_id=rid, sources=sorted(sources),
                             score=total, status="support" if total >= ensemble_threshold else "reject"))
    return decisions, ensemble


def _write(path, data):
    with path.open("x", encoding="utf-8") as out:
        json.dump(data, out, allow_nan=False, ensure_ascii=False, separators=(",", ":"))
        out.write("\n")


def _counts(request):
    groups = request["groups"]
    candidates = [c for g in groups for c in g["reactions"]]
    return dict(claims=len(groups),
                by_tool=dict(Counter(s for g in groups for s in g["sources"])),
                by_namespace=dict(Counter(g["namespace"] for g in groups)),
                without_equation=dict(Counter(g["reason"] for g in groups if not g["reactions"])),
                candidate_reasons=dict(Counter(c["reason"] for c in candidates)),
                pair_occurrences=sum(len(c["pair_ids"]) * len(g["sources"])
                                     for g in groups for c in g["reactions"]),
                unique_pairs=len(request["pairs"]))


def _batch(request, ez_root, features, fold, batch_size, reuse):
    from .ezspecificity_batch import score_pairs

    if reuse is not None:
        report = json.loads((reuse / "report.json").read_text(encoding="utf-8"))
        path = reuse / "scores.json"
        if report["status"] != "scored" or report["scores_sha256"] != file_sha256(path):
            raise ValueError("Incomplete or altered EZSpecificity run")
        batch = json.loads(path.read_text(encoding="utf-8"))
        if any(report.get(k) != batch.get(k) for k in (
                "request_sha256", "config_sha256", "checkpoint_sha256", "features_sha256", "fold")):
            raise ValueError("Inconsistent EZSpecificity cache metadata")
        return batch
    scores = score_pairs(ez_root, features, request["pairs"], fold=fold, batch_size=batch_size)
    return dict(scores, request_sha256=request["request_sha256"])


def run_stage(request, output, *, ez_root, features, fold=0, batch_size=4,
              threshold=DEFAULT_SPECIFICITY_THRESHOLD, ensemble_threshold=0.4, reuse=None):
    """Publish one atomic result; no partially scored outputs on any failure."""
    output = Path(output)
    if os.path.lexists(output):
        raise FileExistsError(f"Use an unused output path: {output}")
    if request["request_sha256"] != content_digest({k: v for k, v in request.items() if k != "request_sha256"}):
        raise ValueError("Altered EZSpecificity request")
    if fold not in range(4) or batch_size < 1:
        raise ValueError("Invalid fold or batch size")
    if not _probability(threshold) or not _probability(ensemble_threshold) or ensemble_threshold > 0.8:
        raise ValueError("Expected specificity in [0,1] and ensemble threshold in [0,0.8]")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "result"
        stage.mkdir()
        _write(stage / "request.json", request)
        report = dict(status="blocked", request_sha256=request["request_sha256"],
                      counts=_counts(request), fold=fold, threshold=threshold,
                      ensemble_threshold=ensemble_threshold, scored_pairs=0)
        scores = {}
        if request["pairs"]:
            try:
                batch = _batch(request, ez_root, features, fold, batch_size, reuse)
                scores = _validate_scores(request, batch, fold)
            except (KeyError, OSError, ImportError, ValueError, RuntimeError) as exc:
                report.update(error=f"{type(exc).__name__}: {exc}")
            else:
                _write(stage / "scores.json", batch)
                report.update({k: batch[k] for k in ("config_sha256", "checkpoint_sha256", "features_sha256")})
                report.update(status="scored", scored_pairs=len(scores), reused=reuse is not None,
                              scores_sha256=file_sha256(stage / "scores.json"))
        else:
            report.update(status="nothing_to_score")
        if report["status"] != "blocked":
            rows, evidence = decide(request["groups"], scores, threshold, ensemble_threshold)
            _write(stage / "decisions.json", rows)
            _write(stage / "evidence.json", evidence)
            report.update(outcomes=dict(Counter(r["reason"] for r in rows)),
                          supported_gene_reactions=sum(r["status"] == "support" for r in evidence))
        _write(stage / "report.json", report)
        stage.rename(output)
    return report


def add_scoring_arguments(parser):
    """One set of options for standalone scoring and the AGD writer."""
    parser.add_argument("--ez-root", type=Path, help="Default: <resource-root>/tools/EZSpecificity")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--ez-features", type=Path, help="Default: <work-dir>/ezspecificity/features")
    mode.add_argument("--reuse-from", type=Path, help="Reapply thresholds to an identical scored run")
    parser.add_argument("--ez-fold", type=int, choices=range(4), default=0)
    parser.add_argument("--ez-batch-size", type=int, default=4)
    parser.add_argument("--specificity-threshold", type=float, default=DEFAULT_SPECIFICITY_THRESHOLD,
                        help="Minimum EZSpecificity score for each substrate, inclusive (default: %(default)s)")
    parser.add_argument("--ensemble-threshold", type=float, default=0.4)


def score_workdir(args, work, master, output, *, target_digest=None):
    """Bind scoring to the current database, four tool files and normalized FASTA."""
    root, work = args.resource_root.resolve(), work.resolve()
    if os.path.lexists(output):
        raise FileExistsError(f"Output directory already exists: {output}")
    _check_frozen(master)
    release = dict(index_sha256=file_sha256(args.index), agd_sha256=file_sha256(master))
    with open_index(args.index) as index, AGDReactionDatabase(master) as db:
        verify(index)
        request = prepare(work, Catalogue(index, db, root), release)
    if target_digest is not None and request["inputs"][f"{work.name}.fasta"] != target_digest:
        raise ValueError("EZSpecificity inputs belong to a different target FASTA")
    return run_stage(request, output,
                     ez_root=args.ez_root or root / "tools/EZSpecificity",
                     features=args.ez_features or work / "ezspecificity/features",
                     fold=args.ez_fold, batch_size=args.ez_batch_size,
                     threshold=args.specificity_threshold, ensemble_threshold=args.ensemble_threshold,
                     reuse=args.reuse_from)


def main(argv=None, *, as_backend=False):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                     epilog="For scoring during verified AGD insertion, use "
                                            "python -m src.agd_insertion --ez-stage --help.")
    if as_backend:
        parser.add_argument("--annotation-backend", choices=["agd"], required=True)
        parser.add_argument("--ez-stage", action="store_true", required=True)
    parser.add_argument("--resource-root", type=Path, default=ROOT)
    parser.add_argument("--work-dir", type=Path, required=True, help="Archived tool outputs and FASTA")
    parser.add_argument("--index", type=Path, required=True, help="Verified #20 EC extension")
    parser.add_argument("--annotation-db", type=Path, help="AGD v2.7 master")
    parser.add_argument("--output-dir", type=Path, required=True)
    add_scoring_arguments(parser)
    args = parser.parse_args(argv)
    master = args.annotation_db or args.resource_root / MASTER
    try:
        report = score_workdir(args, args.work_dir, master, args.output_dir)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 2 if report["status"] == "blocked" else 0


if __name__ == "__main__":
    raise SystemExit(main())
