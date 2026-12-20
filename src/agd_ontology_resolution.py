"""R35: audit explicit GO co-references and complete flavin classes."""
import argparse
from pathlib import Path

from . import agd_ontology_members
from .agd_paired_resolution import publish
from .agd_supplement_resolution import artifacts, register, validate
from .agd_union_interface import _ONTOLOGY_MEMBERS


_BASE = "outputs/agd-class-paths-20261221/AGD-v2.7-R34"
_PIN = "d429d4dcce353bb6066046b71e8315acd666a0adcc98e0483052a97cbee3a7bb"


def _review(root, db, report):
    decisions, stats = agd_ontology_members.collect(root, db)
    register(db, report, "r35", decisions, stats)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_ONTOLOGY_MEMBERS, previous="r34",
                   version="r35", review=_review, verify=validate, artifacts=artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
