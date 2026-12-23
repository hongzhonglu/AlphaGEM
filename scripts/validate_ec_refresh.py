"""Same-worklist comparison of archived EC labels and the Swiss-Prot fallback."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from src.ec_refresh import DEFAULT_INDEX, _RECIPE, _adjudicate, _input_digest, _labels, _search, _validate
from src.ec_specificity import content_digest, file_digest, read_sequences


def _table(path, delim="\t"):
    with path.open(encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter=delim)


def _archives(root):
    archives = root / "outputs/ezs-nc650-integration-20261221/same-genes/inputs.csv"
    baseline = root / "outputs/ec-v2-20261216/full/archives"
    sequences, old = {}, defaultdict(set)
    totals = {}
    for row in _table(archives, ","):
        archive, name = row["archive"], row["work"]
        folder = baseline / name
        scores = folder / "function_scores.tsv"
        report = json.loads((folder / "report.json").read_bytes())
        seqs = read_sequences(root / "working" / name / f"{name}_homoleft.fasta")
        if (row["targets_sha256"] != content_digest(seqs)
                or report["outputs_sha256"][scores.name] != file_digest(scores)
                or report["target_ids_sha256"] != content_digest(sorted(seqs))):
            raise ValueError(f"Worklist or baseline mismatch: {archive}")
        sequences.update({(archive, gene): seqs[gene] for gene in sorted(seqs)})
        totals[archive] = len(seqs)
        for vote in _table(scores):
            key = archive, vote["gene_id"]
            if key not in sequences:
                raise ValueError(key)
            for source in ("clean", "deepec"):
                if float(vote[source]):
                    old[source].add((*key, vote["ec"]))
    if len(totals) != 18 or len(sequences) != 98351:
        raise ValueError("Invalid archive cohort")
    return sequences, old, totals


def _truth(root, sequences):
    """Retain all ECs on exact accession and sequence matches. Separate cited ECs."""
    hashes = {(gene, sha256(seq.encode()).hexdigest()): archive
              for (archive, gene), seq in sequences.items()}
    if len(hashes) != len(sequences):
        raise ValueError("Repeated accession-sequence pair across archives")
    current, cited = set(), set()
    for row in _table(root / DEFAULT_INDEX / "labels.tsv"):
        gene = row["accession"]
        arc = hashes.get((gene, row["sequence_sha256"]))
        if arc and row["ec"]:
            current.add((arc, gene, row["ec"]))
    for folder in ("ezs-nc650-integration-20261221/ezs-feature-review/curation", "rhea-recall-20261223"):
        for path in (root / "outputs" / folder / "uniprot").glob("*.json"):
            data = json.loads(path.read_bytes())
            if data["release"] != "2026_04":
                raise ValueError(path)
            for protein in data["results"]:
                acc = protein["primaryAccession"]
                arc = hashes.get((acc, protein["sequence_sha256"]))
                if not arc:
                    continue
                for item in protein.get("comments", []):
                    if item["commentType"] == "CATALYTIC ACTIVITY":
                        rxn = item["reaction"]
                        key = arc, acc, rxn.get("ecNumber")
                        if key in current and any(e["evidenceCode"] == "ECO:0000269"
                                and e.get("source") == "PubMed" and e.get("id", "").isdigit()
                                for e in rxn.get("evidences", [])):
                            cited.add(key)
    return current, cited


def _metrics(pred, truth, cited):
    cohort = {k[:2] for k in truth}
    called = {k for k in pred if k[:2] in cohort}
    n = len(called & truth)
    return dict(all_predictions=len(pred), genes=len(cohort), labels=len(truth), calls=len(called),
                matches=n, precision=n / len(called) if called else None,
                recall=n / len(truth) if truth else None,
                f1=2*n/(len(truth)+len(called)) if truth else None,
                cited_retrieved=len(pred & cited), cited_total=len(cited))

def evaluate(root, output):
    index = root / DEFAULT_INDEX
    meta = _validate(index)
    sequences, old, totals = _archives(root)
    truth, cited = _truth(root, sequences)
    blocked_ids = {g for _, g in sequences}
    inputs = {_input_digest(seq) for seq in sequences.values()}
    with TemporaryDirectory(dir=output) as temp:
        hits = _search(index, list(sequences.values()), Path(temp))
    labels = _labels(index, {k for row in hits.values() for k in row})
    votes = defaultdict(set)
    votes.update(old)
    details = output / "fallback.tsv"
    with details.open("x") as fp:
        table = csv.writer(fp, delimiter="\t", lineterminator="\n")
        table.writerow(("archive", "gene", "ec", "mode", "status", "witnesses"))
        labelled = {k[:2] for k in truth}
        for i, (key, seq) in enumerate(sequences.items()):
            if i not in hits:
                continue
            for mode, ids, prefixes in (("normal", {key[1]}, {_input_digest(seq)}),
                                        ("panel_holdout", blocked_ids, inputs)):
                _, codes, support = _adjudicate(hits[i], labels, ids, prefixes)
                for ec in codes:
                    k = (*key, ec)
                    votes[mode].add(k)
                    status = "unlabelled" if key not in labelled else "match" if k in truth else "not_recorded"
                    table.writerow((*k, mode, status, json.dumps(support, sort_keys=True)))
    results = []
    for source in ("clean", "deepec"):
        available = {k[:2] for k in old[source]}
        for mode in ("normal", "panel_holdout"):
            delta = {k for k in votes[mode] if k[:2] not in available}
            votes[f"{source}_{mode}"] = old[source] | delta
            votes[f"{source}_{mode}_delta"] = delta
    cohorts = dict(all=totals, development=list(totals)[:9], evaluation=list(totals)[9:])
    for tag, group in [*cohorts.items(), *((t, [t]) for t in totals)]:
        current = {k for k in truth if k[0] in group}
        for name, calls in sorted(votes.items()):
            selected = {k for k in calls if k[0] in group}
            result = _metrics(selected, current, current & cited)
            results.append(dict(cohort=tag, method=name, targets=sum(totals[t] for t in group), **result))
            if tag in cohorts and name not in ("panel_holdout", "normal"):
                print(tag, name, result)
    with (output / "metrics.csv").open("x") as f:
        writer = csv.DictWriter(f, list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    manifest = dict(index=meta, recipe=_RECIPE, archives=totals, truth_sha256=content_digest(sorted(truth)),
                    citations_sha256=content_digest(sorted(cited)), evidence_sha256=file_digest(details))
    (output / "report.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as stage:
        candidate = Path(stage) / "result"
        candidate.mkdir()
        evaluate(args.resource_root, candidate)
        candidate.rename(args.out)
