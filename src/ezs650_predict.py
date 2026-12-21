"""Score sequence and substrate pairs with an AlphaGEM NC650 checkpoint."""

import argparse
import csv
from pathlib import Path

from .ezs_nc_predict import predict_csv


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--checkpoint", type=Path, required=True, help="Trained NC650 checkpoint")
    parser.add_argument("--pairs", type=Path, required=True, help="CSV: sequence,smiles or gene,smiles with --fasta")
    parser.add_argument("--fasta", type=Path, help="Match gene to the exact first FASTA header token")
    parser.add_argument("--output", type=Path, required=True, help="New CSV with nc_score and nc_pass")
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--cache", type=Path, required=True, help="NC650 feature cache root")
    parser.add_argument("--resources", type=Path, required=True, help="Zenodo 17981381 resource directory")
    args = parser.parse_args(argv)

    def score(frame, checkpoint, device, cache):
        from .ezs650_runtime import predict_pairs
        return predict_pairs(frame, checkpoint, device, cache, args.resources)

    try:
        predict_csv(args.pairs, args.checkpoint, args.output, fasta=args.fasta,
                    device=args.device, cache=args.cache, predictor=score)
    except (OSError, ValueError, RuntimeError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
