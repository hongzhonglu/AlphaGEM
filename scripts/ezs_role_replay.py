"""Offline NC650 ablation. Restore valid, previously hidden molecules, not reaction calls."""
import argparse
import csv
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from src.agd_ez_catalogue import _ligand_issue
from src.agd_expand_sides import _currency
from src.ec_specificity import content_digest, file_digest
from src.ezs650_ensemble import load_ensemble
from src.ezs650_inputs import read_inputs
from src.ezs650_stage import collect, _score, _PAIR_FIELDS, _table
from src.ezs_nc_data import canonical_smiles, normalize_sequence


def verified_forms(master):
    with sqlite3.connect(master.resolve().as_uri() + "?mode=ro", uri=True) as db:
        keys = _currency(db)
    forms = {}
    for (graph, _, _), chebi in keys.items():
        reason = _ligand_issue(graph)
        if reason and chebi not in {"CHEBI:15377", "CHEBI:15378"}:
            raise ValueError(f"Unexpected rejected form {chebi}: {reason}")
        forms[chebi] = None if reason else canonical_smiles(graph)
    return forms


def prior_scores(path, audit, model):
    report = json.loads((path / "nc650_report.json").read_bytes())
    if report["inputs"] != audit or report["model"] != model:
        raise ValueError(f"Archived model or input mismatch in {path}")
    for name in ("nc650_pairs.tsv", "nc650_sides.tsv", "nc650_routes.tsv"):
        if file_digest(path / name) != report["sha256"][name]:
            raise ValueError(f"Invalid archived scores: {path / name}")
    with (path / "nc650_pairs.tsv").open() as src:
        scores = {x["pair_id"]: x for x in csv.DictReader(src, delimiter="\t")}
    if len(scores) != report["unique_pairs"]:
        raise ValueError("Incomplete archived pairs")
    return scores, report


def replay(directory, prior, forms, model, output, pending, cached):
    routes, seqs, materials, audit = read_inputs(directory)
    scores, report = prior_scores(prior, audit, model)
    pairs, sides, targets, _, _ = collect(routes, seqs, materials)
    if set(scores) != set(pairs.values()):
        raise ValueError(f"Candidate set mismatch: {directory}")
    cached.update(scores)
    genes = {}
    counts = Counter()
    flags = {}
    for x in routes:
        key = x["gene_id"], x["reaction_id"]
        if x["route"] in ("retrieved", "one_side"):
            flags.setdefault(key, set()).add((x["route"], bool(x["flux_id"])))
    for (gene, rid), ecs in sorted(targets.items()):
        if gene not in genes:
            raw = seqs[gene].strip().removesuffix("*")
            seq = normalize_sequence(raw) if len(raw) <= 1022 else None
            genes[gene] = seq, sha256(raw.upper().encode("ascii")).hexdigest()
        seq, digest = genes[gene]
        entries = []
        for sign in ("negative", "positive"):
            status, ids, _ = sides[gene, rid, sign]
            detail = materials[rid][sign]["detail"]
            added = {}
            # Material completeness and sequence length remain independent gates.
            if seq and status in ("scored", "no_non_currency"):
                for mid, code in detail["excluded"].items():
                    smi = forms[code]
                    if smi:
                        pid = content_digest([digest, smi])
                        added[mid] = pid
                        pending[seq, smi] = pid
            entries.append(dict(old=ids, extra=added, excluded=detail["excluded"],
                                missing=detail["missing"], terms=detail["terms"], status=status))
        previous = any(x["old"] for x in entries)
        more = any(x["extra"] for x in entries)
        counts["original"] += previous
        counts["restored"] += more and not previous
        counts["empty"] += not previous and not more
        data = dict(archive=directory.name, gene=gene, reaction=rid, sequence=digest,
                    ecs=sorted(ecs), sides=entries, eligible=("retrieved", True) in flags[gene, rid])
        output.write(json.dumps(data, separators=(",", ":")) + "\n")
    if counts["original"] != report["gene_reactions_scored"]:
        raise ValueError("Coverage mismatch")
    return dict(counts=counts, input=audit["sha256"], baseline=report["sha256"])


def main(args):
    if args.out.exists():
        raise FileExistsError(args.out)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    ensemble = load_ensemble(args.assets / "nc650-cold", args.device)
    forms = verified_forms(args.master)
    logs, pending, cached = {}, {}, set()
    with TemporaryDirectory(dir=args.out.parent) as work:
        dest = Path(work) / "run"
        dest.mkdir()
        with (dest / "edges.jsonl").open("w") as output:
            for directory in sorted(args.prepared.iterdir()):
                if not directory.is_dir():
                    continue
                logs[directory.name] = replay(directory, args.prior / directory.name, forms,
                                              ensemble.metadata, output, pending, cached)
                print(directory.name, logs[directory.name]["counts"], flush=True)
        if not logs:
            raise ValueError("No prepared archives")
        extra = {k: v for k, v in pending.items() if v not in cached}
        print("Missing pairs", len(extra), "reused", len(pending)-len(extra), flush=True)
        rows = _score(extra, ensemble, args.assets / "nc650", args.assets / "zenodo-17981381")
        _table(dest / "extra.tsv", _PAIR_FIELDS, rows)
        audit = dict(purpose="audit_only",
                     model=ensemble.metadata, forms=forms, archives=logs, extra=len(extra),
                     model_write=False, direction_inferred=False,
                     sha256={n: file_digest(dest / n) for n in ("edges.jsonl", "extra.tsv")})
        (dest / "manifest.json").write_text(json.dumps(audit, indent=2))
        dest.rename(args.out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prepared", "prior", "assets", "master", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    main(parser.parse_args())
