"""R33: retain direction conflicts and add independent direction-free chemical types."""
import argparse
from pathlib import Path

from . import agd_neutral_classes
from .agd_paired_resolution import publish
from .agd_supplement_resolution import artifacts, register, validate
from .agd_union_interface import _NEUTRAL_CLASSES


_BASE = "outputs/agd-primary-classes-20261221/AGD-v2.7-R32"
_PIN = "0767cde4c97b6bcb3cd74734513aabdddae1c48a2cb48d7e2cda995171a06488"


def _review(root, db, report):
    decisions, stats = agd_neutral_classes.collect(root, db)
    register(db, report, "r33", decisions, stats)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_NEUTRAL_CLASSES, previous="r32",
                   version="r33", review=_review, verify=validate, artifacts=artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
