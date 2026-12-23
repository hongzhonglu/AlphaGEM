"""Score sequence/SMILES pairs separately from AlphaGEM model construction."""

import argparse
import csv
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from Bio import SeqIO

from .ezs_nc_data import canonical_smiles, normalize_sequence


def _fasta(path):
    proteins = {}
    with path.open(encoding="utf-8-sig") as fp:
        if not fp.readline().startswith(">"):
            raise ValueError("Expected FASTA header at the start of the file")
        fp.seek(0)
        for record in SeqIO.parse(fp, "fasta"):
            if not record.id or record.id in proteins or not record.seq:
                raise ValueError(f"Missing or duplicate FASTA ID or empty protein: {record.id!r}")
            proteins[record.id] = str(record.seq)
    return proteins


def _inputs(pairs, fasta, *, normalize=normalize_sequence):
    proteins = _fasta(fasta) if fasta is not None else None
    required = {"gene" if proteins is not None else "sequence", "smiles"}
    with pairs.open(encoding="utf-8-sig", newline="") as fp:
        reader = csv.reader(fp, strict=True)
        headers = next(reader, [])
        if (len(set(headers)) != len(headers) or any(not h.strip() for h in headers)
                or not required.issubset(headers) or {"nc_score", "nc_pass"}.intersection(headers)):
            raise ValueError(f"Expected unique input headers including {sorted(required)}, without nc_score/nc_pass")
        rows, features = [], []
        for row in reader:
            if len(row) != len(headers):
                raise ValueError(f"Wrong number of CSV fields at line {reader.line_num}")
            fields = dict(zip(headers, row))
            try:
                if proteins is None:
                    sequence = normalize(fields["sequence"])
                else:
                    gene = fields["gene"]
                    if gene not in proteins:
                        raise ValueError(f"No exact FASTA ID {gene!r}")
                    sequence = normalize(proteins[gene])
                    if "sequence" in fields and normalize(fields["sequence"]) != sequence:
                        raise ValueError(f"Sequence disagrees with FASTA ID {gene!r}")
                features.append((sequence, canonical_smiles(fields["smiles"])))
            except ValueError as exc:
                raise ValueError(f"CSV line {reader.line_num}: {exc}") from exc
            rows.append(row)
    if not rows:
        raise ValueError("No input pairs")
    return pd.DataFrame(rows, columns=headers), pd.DataFrame(features, columns=["sequence", "smiles"])


def predict_csv(pairs, checkpoint, output, *, fasta=None, device="cpu", cache=None, predictor=None):
    """Keep original text columns and ordering. Publish only a complete result."""
    if os.path.lexists(output):
        raise FileExistsError(output)
    rows, features = _inputs(pairs, fasta)
    if predictor is None:
        from .ezs_nc_model import predict_pairs
        predictor = predict_pairs
    scores, threshold = predictor(features, checkpoint, device, cache)
    scores = np.asarray(scores, dtype=np.float64)
    if (scores.shape != (len(rows),) or not np.isfinite(scores).all()
            or (scores < 0).any() or (scores > 1).any() or not 0 <= threshold <= 1):
        raise ValueError("Expected one finite score per input and a threshold in [0, 1]")
    rows["nc_score"] = scores
    rows["nc_pass"] = scores >= threshold
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp) / "scores.csv"
        rows.to_csv(staged, index=False)
        os.link(staged, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--pairs", type=Path, required=True, help="CSV: sequence,smiles or gene,smiles with --fasta")
    parser.add_argument("--fasta", type=Path, help="Match gene exactly to the first token after >")
    parser.add_argument("--output", type=Path, required=True, help="New CSV file, never overwritten")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    try:
        predict_csv(**vars(parser.parse_args()))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
