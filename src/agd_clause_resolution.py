"""R24: recover complete catalytic clauses for verified ionic drawings."""
import argparse
from pathlib import Path

from . import agd_clause_overlay
from .agd_acid_resolution import publish
from .agd_union_interface import _CLAUSES


_BASE = "outputs/agd-primary-graphs-20261221/AGD-v2.7-R23"
_PIN = "4c450749c49dbf923493ad7a60dd1898012e00c731a4f944e38a958e2e5677ad"


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_CLAUSES,
                   previous="r23", version="r24", clauses=agd_clause_overlay)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
