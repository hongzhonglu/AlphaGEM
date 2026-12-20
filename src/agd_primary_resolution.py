"""R23: supplement unresolved phosphate slots with primary molecule evidence."""
import argparse
from pathlib import Path

from . import agd_primary_evidence
from .agd_acid_resolution import publish
from .agd_union_interface import _PRIMARY


_BASE = "outputs/agd-acid-evidence-20261221/AGD-v2.7-R22"
_PIN = "74c7a46d1114ff5dd06e2ffb19ee037a2d78ef55870a28d342fa66e9c742b162"


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_PRIMARY,
                   previous="r22", version="r23", supplement=agd_primary_evidence)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
