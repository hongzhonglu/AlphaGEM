"""Direct search keeps accession evidence, but never multiplies votes."""
import csv
from hashlib import sha256

import pytest

from src.use_plmsearch_ec import _emit, HITS, CALLS, search_ec


class Reference:
    manifest = dict(release="test", status="completed", reference_sha256="a" * 64)

    def records(self, digest):
        return [dict(accession=acc, sequence_sha256=digest, input_sha256=digest, ecs=labels)
                for acc, labels in (("A", ("1.1.1.1", "1.1.1.2")), ("B", ("1.1.1.1",)))]


def read(path):
    with path.open() as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def test_self_and_identical_are_separate_from_multilabel_support(tmp_path):
    digest = sha256(b"AAA").hexdigest()
    targets = {"X": "AAA", "A": "CCC"}
    hits = [("X", digest, 1.), ("A", digest, .95)]
    _emit(tmp_path, Reference(), targets, hits, False)
    assert len(read(tmp_path / HITS)) == 6
    assert [r["reference_count"] for r in read(tmp_path / CALLS)] == ["2", "1", "2", "1"]
    filtered = tmp_path / "filtered"
    filtered.mkdir()
    _emit(filtered, Reference(), targets, hits, True)
    assert [(r["gene_id"], r["reference_id"]) for r in read(filtered / HITS)] == [("A", "B")]


def test_empty_work_has_headers_and_unfinished_reference_is_rejected(tmp_path):
    ref = Reference()
    path = tmp_path / "new"
    info = search_ec(tmp_path, ref, path, targets={})
    assert not info["counts"]["matched_genes"]
    assert read(path / HITS) == read(path / CALLS) == []
    ref.manifest = dict(ref.manifest, status="building")
    with pytest.raises(ValueError, match="Incomplete"):
        search_ec(tmp_path, ref, tmp_path / "broken", targets={})
    assert not (tmp_path / "broken").exists()
