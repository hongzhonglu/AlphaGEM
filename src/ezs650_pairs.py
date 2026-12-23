"""NC650 research: score protein–molecule pairs without an EC, reaction or database."""

import argparse
import csv
from functools import lru_cache
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .ec_specificity import content_digest, file_digest
from .ezs650_protein import STRIDE, WINDOW
from .ezs_nc_data import canonical_smiles, normalize_sequence
from .ezs_nc_predict import _inputs


PAIR_FIELDS = ("pair_id", "sequence_sha256", "smiles", "fold0", "fold1", "fold2", "fold3",
               "mean_score", "folds_above_cutoff")


@lru_cache(maxsize=4096)
def research_sequence(raw):
    sequence = raw.strip().removesuffix("*")
    if not sequence or "*" in sequence or not sequence.isascii() or any(c.isspace() for c in sequence):
        raise ValueError("Invalid research protein")
    return "".join(normalize_sequence(sequence[i:i + WINDOW])
                   for i in range(0, len(sequence), WINDOW))


def score_blocks(pairs, ensemble, cache, resources, chunk_size=4096, *, windowed=False):
    """Evaluate normalized, unique inputs; yield four raw scores per pair."""
    keys = list(pairs)
    options = {"windowed": True} if windowed else {}
    for start in range(0, len(keys), chunk_size):
        block = keys[start:start + chunk_size]
        frame = pd.DataFrame(block, columns=["sequence", "smiles"])
        matrix = ensemble.score(frame, cache, resources, **options)
        if (matrix.shape != (len(block), 4) or not np.isfinite(matrix).all()
                or (matrix < 0).any() or (matrix > 1).any()):
            raise ValueError("Incomplete or invalid NC650 score block")
        for key, scores in zip(block, matrix):
            seq, smiles = key
            yield (pairs[key], sha256(seq.encode("ascii")).hexdigest(), smiles,
                   *map(float, scores), float(np.mean(scores, dtype=np.float64)),
                   int(np.count_nonzero(scores >= ensemble.thresholds)))


def write_table(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


class MolecularBatch:
    """Accumulate independent pairs and return stable keys for any upstream caller."""

    def __init__(self):
        self.pairs = {}
        self.canonical = lru_cache(maxsize=32768)(canonical_smiles)

    def add(self, sequence, smiles):
        seq, smi = research_sequence(sequence), self.canonical(smiles)
        key = seq, smi
        if key not in self.pairs:
            self.pairs[key] = content_digest([sha256(seq.encode("ascii")).hexdigest(), smi])
        return self.pairs[key]

    def score(self, ensemble, cache, resources):
        rows = list(score_blocks(self.pairs, ensemble, cache, resources, windowed=True))
        if len(rows) != len(self.pairs) or {r[0] for r in rows} != set(self.pairs.values()):
            raise ValueError("Missing or repeated research scores")
        return rows


def score_csv(pairs, fasta, output, ensemble, cache, resources):
    """Resolve aliases back to every submitted row; publish all results atomically."""
    if os.path.lexists(output):
        raise FileExistsError(output)
    if cache.resolve().is_relative_to(output.resolve()):
        raise ValueError("Keep the feature cache outside the result directory")
    inputs = {"pairs": file_digest(pairs)}
    if fasta:
        inputs["fasta"] = file_digest(fasta)
    rows, features = _inputs(pairs, fasta, normalize=research_sequence)
    if set(rows.columns).intersection((set(PAIR_FIELDS) - {"smiles"}) | {"windowed"}):
        raise ValueError("Input contains reserved score columns")
    batch = MolecularBatch()
    rows["pair_id"] = [batch.add(s, m) for s, m in features.itertuples(index=False, name=None)]
    rows["windowed"] = features.sequence.str.len() > WINDOW
    scores = batch.score(ensemble, cache, resources)
    lookup = pd.DataFrame(scores, columns=PAIR_FIELDS).set_index("pair_id")
    rows = rows.join(lookup.drop(columns="smiles"), on="pair_id", validate="many_to_one")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "scores"
        stage.mkdir()
        rows.to_csv(stage / "scores.csv", index=False)
        write_table(stage / "nc650_pairs.tsv", PAIR_FIELDS, scores)
        report = dict(schema="nc650-molecular-research-v1", inputs=inputs, model=ensemble.metadata,
                      rows=len(rows), unique_pairs=len(scores), window=WINDOW, max_stride=STRIDE,
                      sha256={p.name: file_digest(p) for p in stage.iterdir()})
        (stage / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False))
        stage.rename(output)
    return report


def main(argv=None):
    from .ezs650_ensemble import load_ensemble

    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--pairs", type=Path, required=True, help="CSV: sequence,smiles or gene,smiles with --fasta")
    parser.add_argument("--fasta", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--resource-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    args = parser.parse_args(argv)
    assets = args.resource_root / "data_available/ezspecificity"
    try:
        ensemble = load_ensemble(assets / "nc650-cold", args.device)
        report = score_csv(args.pairs, args.fasta, args.output_dir, ensemble,
                           assets / "nc650", assets / "zenodo-17981381")
    except (OSError, ValueError, RuntimeError, csv.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
