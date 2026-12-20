"""R34: verify whole chemistry and every intervening class."""
import argparse
from pathlib import Path

from . import agd_class_scope
from .agd_paired_resolution import publish
from .agd_supplement_resolution import artifacts, register, validate
from .agd_union_interface import _CLASS_PATHS


_BASE = "outputs/agd-neutral-classes-20261221/AGD-v2.7-R33"
_PIN = "c48f1a2082c8e440c8a543574ae20b3b49deeb0f9020e06aa431d527cb390d2e"


def _review(root, db, report):
    decisions, stats = agd_class_scope.collect(root, db)
    register(db, report, "r34", decisions, stats)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_CLASS_PATHS, previous="r33",
                   version="r34", review=_review, verify=validate, artifacts=artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
