"""Score R36 protein–ligand evidence with the four NC650 cold-seven heads.

The two signs identify stoichiometric sides, never the direction of an assay.
This module deliberately has no reaction-insertion or flux interface.
"""

import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from hashlib import sha256
import json
import os
from pathlib import Path
import sqlite3
import subprocess
from tempfile import TemporaryDirectory

from . import ec_handoff
from .agd_routes import _FIELDS, _SIDES
from .ec_specificity import content_digest, file_digest
from .ezs650_inputs import read_inputs
from .ezs650_pairs import PAIR_FIELDS as _PAIR_FIELDS, score_blocks as _score, write_table as _table
from .ezs_nc_data import canonical_smiles, normalize_sequence


_SCORE_ROUTES = {"retrieved", "one_side"}
_SIDE_FIELDS = ("gene_id", "reaction_id", "ecs", "side", "status", "ligand_pairs",
                "min_pair_mean", "shared_with")


def collect(routes, sequences, materials):
    """Preserve origins while deduplicating by chemical input, not by EC or gene."""
    targets = defaultdict(set)
    for row in routes:
        if row["route"] in _SCORE_ROUTES:
            targets[row["gene_id"], row["reaction_id"]].add(row["ec"])

    canonical = lru_cache(maxsize=None)(canonical_smiles)
    pairs, sides, proteins = {}, {}, {}
    collisions = defaultdict(set)
    for (gene, rid), ecs in sorted(targets.items()):
        if gene not in proteins:
            raw = sequences[gene].strip().removesuffix("*")
            proteins[gene] = None if len(raw) > 1022 else normalize_sequence(sequences[gene])
        seq = proteins[gene]
        for sign in _SIDES:
            material = materials[rid][sign]
            status = material["status"]
            by_metabolite = {}
            if status == "materials_ready":
                if seq is None:
                    status = "sequence_too_long"
                else:
                    for mid, graph in material["detail"]["graphs"].items():
                        smiles = canonical(graph)
                        key = (seq, smiles)
                        if key not in pairs:
                            seq_hash = sha256(seq.encode("ascii")).hexdigest()
                            pairs[key] = content_digest([seq_hash, smiles])
                        by_metabolite[mid] = pairs[key]
                    status = "scored"
            ids = tuple(sorted(set(by_metabolite.values())))
            sides[gene, rid, sign] = (status, by_metabolite, ids)
            if ids:
                for ec in ecs:
                    collisions[gene, ec, ids].add(rid)
    too_long = {g: len(sequences[g].strip().removesuffix("*"))
                for g, seq in proteins.items() if seq is None}
    return pairs, sides, targets, collisions, too_long


def score_prepared(directory, output, ensemble, cache, resources):
    """Write only to private staging. All score references must resolve."""
    routes, sequences, materials, audit = read_inputs(directory)
    pairs, sides, targets, collisions, too_long = collect(routes, sequences, materials)
    scores = list(_score(pairs, ensemble, cache, resources))
    means = {row[0]: row[-2] for row in scores}
    if len(means) != len(pairs) or set(means) != set(pairs.values()):
        raise ValueError("Missing or repeated NC650 pairs")
    _table(output / "nc650_pairs.tsv", _PAIR_FIELDS, scores)

    status_counts = Counter()
    scored, shared = set(), set()
    side_rows = []
    for (gene, rid, sign), (status, lookup, ids) in sides.items():
        ecs = targets[gene, rid]
        status_counts[status] += 1
        others = set()
        if ids:
            scored.add((gene, rid))
            for ec in ecs:
                others.update(collisions[gene, ec, ids] - {rid})
            if others:
                shared.add((gene, rid))
        side_rows.append((gene, rid, ";".join(sorted(ecs)), sign, status,
                          json.dumps(lookup, sort_keys=True), min((means[k] for k in ids), default=""),
                          ";".join(sorted(others))))
    _table(output / "nc650_sides.tsv", _SIDE_FIELDS, side_rows)

    outcomes = Counter()

    def annotated():
        for row in routes:
            route, key = row["route"], (row["gene_id"], row["reaction_id"])
            if route == "same_ec_child":
                result = "see_strict_member"
            elif route not in _SCORE_ROUTES:
                result = "excluded_" + route
            elif key in scored:
                result = "pair_evidence_only"
            elif any(sides[(*key, sign)][0] == "sequence_too_long" for sign in _SIDES):
                result = "sequence_too_long"
            else:
                result = "no_ready_side"
            outcomes[result] += 1
            yield [row[k] for k in _FIELDS] + [result]

    _table(output / "nc650_routes.tsv", (*_FIELDS, "nc650_result"), annotated())
    report = dict(
        schema="alphagem-nc650-r36-v1", status="scored" if pairs else "nothing_to_score",
        inference_run=bool(pairs), model=ensemble.metadata, inputs=audit,
        direction_inferred=False, model_write=False, unique_pairs=len(pairs),
        sequences_scored=len({s for s, _ in pairs}), ligands_scored=len({m for _, m in pairs}),
        genes_scored=len({gene for gene, _ in scored}), gene_reactions_examined=len(targets),
        gene_reactions_scored=len(scored), gene_reactions_with_shared_inputs=len(shared),
        sequence_too_long=too_long, side_counts=dict(status_counts), route_counts=dict(outcomes),
        sha256={name: file_digest(output / name) for name in
                ("nc650_pairs.tsv", "nc650_sides.tsv", "nc650_routes.tsv")})
    ec_handoff._write(output / "nc650_report.json", report)
    return report


def run(args):
    from .ezs650_ensemble import load_ensemble

    root = args.resource_root.resolve()
    assets = root / "data_available/ezspecificity"
    out = args.output_dir.absolute()
    if os.path.lexists(out):
        raise FileExistsError(f"Use a new output directory: {out}")
    verify = getattr(args, "verify_activities", False)
    rank = getattr(args, "rank_activities", False)
    if rank and not verify:
        raise ValueError("--rank-activities requires --verify-activities")
    if verify:
        if args.ez_model != "nc650-research" or args.research_targets or args.exclude_self:
            raise ValueError("--verify-activities needs nc650-research with a full production EC handoff")
        if args.prepared_dir and not (args.prepared_dir / "target").is_dir():
            raise ValueError("Archived preparation lacks target/. Score without --verify-activities, "
                             "then run python -m src.reaction_decisions with the original --work-dir")
    if args.prepared_dir and (args.index or args.ec_reference or args.exclude_self):
        raise ValueError("Cannot change search or index options for a prepared handoff")
    if args.research_targets and (args.ez_model != "nc650-research" or args.ec_reference or args.exclude_self):
        raise ValueError("Explicit targets require nc650-research without EC search options")
    cache = args.nc650_cache or assets / "nc650"
    if cache.resolve().is_relative_to(out.resolve()):
        raise ValueError("Keep the feature cache outside the result directory")
    ensemble = load_ensemble(args.nc650_model_dir or assets / "nc650-cold", args.device)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        directory = args.prepared_dir
        args.index = args.index or root / "data_available/agd/AGD-v2.7-R36/ec.sqlite"
        if directory is None and not args.research_targets:
            directory = stage / "prepared"
            ec_handoff.prepare(args, directory)
        resources = args.nc650_resources or assets / "zenodo-17981381"
        if args.ez_model == "nc650-research":
            from .ezs650_research import score_research
            report = score_research(directory, stage, ensemble, cache, resources,
                                    args.index, args.research_targets)
        else:
            report = score_prepared(directory, stage, ensemble, cache, resources)
        if verify:
            from .reaction_decisions import run as verify_activities
            decisions = verify_activities(root, directory, stage, stage / "annotations", args.work_dir,
                                          rank_activities=rank)
            report = dict(report, annotations=decisions)
        stage.rename(out)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--annotation-backend", choices=["agd"], required=True)
    parser.add_argument("--ez-stage", action="store_true", required=True)
    parser.add_argument("--ez-model", choices=["nc650", "nc650-research"], required=True)
    ec_handoff.add_input_arguments(parser, allow_prepared=True, allow_targets=True)
    parser.add_argument("--verify-activities", action="store_true",
                        help="Verify cited full-sequence activities after nc650-research (no model edits)")
    parser.add_argument("--rank-activities", action="store_true",
                        help="Include within-EC reference ranks in --verify-activities output")
    parser.add_argument("--nc650-model-dir", type=Path, help="Root with fold0..3/enhanced/model.pt")
    parser.add_argument("--nc650-cache", type=Path, help="Shared ESM-2/GROVER feature cache")
    parser.add_argument("--nc650-resources", type=Path, help="Zenodo 17981381 resource directory")
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu",
                        help="NC650 device only (default: cpu); upstream EC tools choose independently")
    args = parser.parse_args(argv)
    try:
        report = run(args)
    except (csv.Error, KeyError, OSError, ValueError, RuntimeError, sqlite3.DatabaseError,
            subprocess.CalledProcessError) as exc:
        parser.error(str(exc))
    print(json.dumps(report, indent=2))
    return 0
