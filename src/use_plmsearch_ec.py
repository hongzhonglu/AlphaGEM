"""PLMSearch against Swiss-Prot EC-labelled proteins; no reaction lookup."""
from collections import defaultdict
import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from .ec_specificity import content_digest, gene_id, read_sequences
from .plmsearch_pipeline import file_sha256, fraction


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REFERENCE = "data_available/ec_reference/uniprot_2026_04"
WEIGHTS = "plmsearchtools/model/plmsearch.sav"
HITS = "plmsearch_ec_hits.tsv"
CALLS = "plmsearch_ec.tsv"
MANIFEST = "plmsearch_ec_manifest.json"
RECIPE_FIELDS = ("version", "representation_layer", "truncation_seq_length")


def _vectors(work, targets, reference):
    """Verify the original FASTA and all cached vectors before subsetting."""
    from .plmsearch import _read_embeddings

    fasta = work / f"{work.name}.fasta"
    cache = work / f"{work.name}_embedding.pkl"
    info = json.loads(cache.with_suffix(".manifest.json").read_text())
    inputs = info["inputs"]
    if (info.get("schema_version") != 1 or info.get("status") != "completed"
            or file_sha256(fasta) != inputs["fasta_sha256"]
            or file_sha256(cache) != info["embedding_sha256"]):
        raise ValueError("Stale or incomplete PLMSearch target cache")
    if (not inputs["model"]["checkpoint_sha256"]
            or inputs["model"]["checkpoint_sha256"] != reference["model"]["checkpoint_sha256"]
            or any(inputs["recipe"][key] != reference["recipe"][key] for key in RECIPE_FIELDS)):
        raise ValueError("Target and reference embeddings have incompatible fingerprints")
    sequences = read_sequences(fasta)
    cached = _read_embeddings(cache)
    vectors = {gene_id(key.split()[0]): value for key, value in cached.items()}
    if (len(vectors) != len(cached) or vectors.keys() != sequences.keys()
            or len(vectors) != info["sequence_count"]
            or any(not seq or sequences.get(gene) != seq for gene, seq in targets.items())):
        raise ValueError("Embedding and target FASTA identifiers or sequences differ")
    return {gene: vectors[gene] for gene in sorted(targets)}, info["embedding_sha256"]


def _matrix(vectors, device):
    import torch

    matrix = torch.stack(list(vectors.values()))
    if (matrix.shape != (len(vectors), 1280) or matrix.dtype != torch.float32
            or not torch.isfinite(matrix).all() or (matrix.norm(dim=1) == 0).any()):
        raise ValueError("Invalid ESM1b embedding")
    return matrix.to(device)


def _matches(vectors, reference, device, predictor, threshold):
    """Share the legacy rounding/product policy. Bound memory in both dimensions."""
    import torch
    from .plmsearch import _threshold_hits

    with torch.no_grad():
        names = list(vectors)
        queries = _matrix(vectors, device)
        seen = set()
        for shard, embeddings in reference.iter_shards():
            if not embeddings or seen.intersection(embeddings):
                raise ValueError(f"Empty or overlapping EC reference shard: {shard}")
            seen.update(embeddings)
            labels = list(embeddings)
            target = _matrix(embeddings, device)
            for i in range(0, len(names), 512):
                rows = _threshold_hits(queries[i:i + 512], target, labels, threshold, predictor)
                for name, hits in zip(names[i:i + 512], rows, strict=True):
                    for digest, value in hits:
                        yield name, digest, value
        if not seen:
            raise ValueError("No EC reference embeddings")


def _emit(directory, reference, targets, matches, exclude_self):
    release = reference.manifest["release"]
    hashes = {gene: sha256(seq.encode("ascii")).hexdigest() for gene, seq in targets.items()}
    prefix = {gene: sha256(seq[:1022].encode("ascii")).hexdigest() for gene, seq in targets.items()}
    evidence = defaultdict(dict)
    hit_rows = removed = 0
    with (directory / HITS).open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "reference_id", "ec", "score", "release", "identical",
                         "same_accession", "same_model_input"])
        for gene, digest, score in matches:
            records = reference.records(digest)
            if not records:
                raise ValueError("Missing EC labels for a reference sequence")
            identical = hashes[gene] == digest
            for row in records:
                accession = row["accession"]
                same_input = prefix[gene] == row["input_sha256"]
                if row["sequence_sha256"] != digest or not row["ecs"]:
                    raise ValueError("Invalid sequence-to-EC association")
                if exclude_self and (gene == accession or identical or same_input):
                    removed += 1
                    continue
                for ec in row["ecs"]:
                    writer.writerow([gene, accession, ec, score, release, int(identical),
                                     int(gene == accession), int(same_input)])
                    evidence[gene, ec][accession] = score
                    hit_rows += 1
    with (directory / CALLS).open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "ec", "score", "reference_count", "release"])
        for (gene, ec), refs in sorted(evidence.items()):
            writer.writerow([gene, ec, max(refs.values()), len(refs), release])
    return dict(targets=len(targets), hit_rows=hit_rows, gene_ec=len(evidence),
                matched_genes=len({gene for gene, ec in evidence}), excluded_self_hits=removed)


def search_ec(work, reference, output, *, targets, resource_root=ROOT, threshold=0.9,
              exclude_self=False):
    """Write a new result directory or fail without publishing partial calls."""
    if not 0 <= threshold <= 1:
        raise ValueError("PLMSearch EC threshold must be in [0,1]")
    output, work, resource_root = Path(output), Path(work), Path(resource_root)
    if os.path.lexists(output):
        raise FileExistsError(output)
    weights = resource_root / WEIGHTS
    manifest = reference.manifest
    if manifest["status"] != "completed":
        raise ValueError("Incomplete EC reference")
    run = dict(schema="plmsearch-ec-v1", release=manifest["release"],
               reference_sha256=manifest["reference_sha256"], threshold=threshold,
               exclude_self=exclude_self, targets_sha256=content_digest(targets))
    matches = ()
    if targets:
        # The bundled PLMSearch model imports its sibling util as a top-level module.
        sys.path.extend([str(resource_root), str(resource_root / "plmsearchtools/plmsearch/plmsearch_util")])
        try:
            from .plmsearch import _predictor
        finally:
            del sys.path[-2:]
        vectors, digest = _vectors(work, targets, manifest)
        run.update(embedding_sha256=digest, weights_sha256=file_sha256(weights))
        device, predictor = _predictor(str(weights))
        matches = _matches(vectors, reference, device, predictor, threshold)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "search"
        stage.mkdir()
        counts = _emit(stage, reference, targets, matches, exclude_self)
        run.update(status="completed", counts=counts,
                   files={key: file_sha256(stage / key) for key in (HITS, CALLS)})
        (stage / MANIFEST).write_text(json.dumps(run, indent=2) + "\n")
        stage.rename(output)
    return run


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--resource-root", type=Path, default=ROOT)
    parser.add_argument("--ec-reference", type=Path)
    parser.add_argument("--plm-ec-threshold", type=fraction, default=0.9)
    parser.add_argument("--exclude-self", action="store_true")
    args = parser.parse_args(argv)
    from .ec_reference import ECReference
    work = args.work_dir.resolve()
    subset = work / f"{work.name}_homoleft.fasta"
    targets = read_sequences(subset)
    ref = ECReference(args.ec_reference or args.resource_root / DEFAULT_REFERENCE)
    result = search_ec(work, ref, args.output_dir, targets=targets, resource_root=args.resource_root,
                       threshold=args.plm_ec_threshold, exclude_self=args.exclude_self)
    print(json.dumps(result["counts"]))


if __name__ == "__main__":
    main()
