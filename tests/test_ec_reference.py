"""Integrity, all-label retention and restart contracts of the EC reference."""

import gzip
from hashlib import sha256
import json
import pickle
import sqlite3
from contextlib import closing

import numpy as np
import pytest

from src import ec_reference as ref


@pytest.fixture
def tiny(tmp_path, monkeypatch):
    from src import plmsearch_embedding as emb

    source = ("Entry\tEC number\tSequence\n"
              "A00000\t1.2.3.4; 2.3.4.5; 1.2.3.4\tAST\n"
              "B00000\t3.4.5.6\tAST\n"
              "C00000\t3.4.-.-\tGG\n"
              "D00000\t2.3.4.n1; 2.3.4.5\tMNSG\n")
    taxa = ("Entry\tOrganism (ID)\tOrganism\n"
            "D00000\t1\tSample D\nC00000\t2\tSample C\n"
            "A00000\t3\tSample A\nB00000\t4\tSample B\n")
    for filename, contents, key in [("source", source, "SOURCE_SHA"), ("taxa", taxa, "TAXONOMY_SHA")]:
        (tmp_path / (filename + ".tsv.gz")).write_bytes(gzip.compress(contents.encode()))
        monkeypatch.setattr(ref, key, sha256(contents.encode()).hexdigest())
    monkeypatch.setattr(ref, "SOURCE_ROWS", 4)
    monkeypatch.setattr(emb, "_input_fingerprint", lambda path, model: dict(
        recipe=dict(ref.SCOPE), model=dict(identifier=model, checkpoint_sha256=ref.CHECKPOINT_SHA),
        fasta_sha256=ref.file_sha256(path)))
    calls = []

    class Engine:
        def __init__(self, recipe):
            pass

        def embed(self, ids, seqs, out):
            for k in ids:
                calls.append(seqs[k])
                out[k] = np.full(ref.WIDTH, len(seqs[k]), dtype=np.float32)
    monkeypatch.setattr(ref, "_Model", Engine)
    return tmp_path, calls


def test_each_sequence_once_all_accessions_and_labels_preserved(tiny):
    path, calls = tiny
    ref.build(path, size=1)
    ref.build(path, size=1)
    db = ref.ECReference(path)
    assert calls == ["AST", "MNSG"]
    assert db.manifest["counts"] == dict(entries=4, labelled=3, excluded=1, sequences=2,
                                         multi_ec=1, pairs=4, ecs=3)
    first, second = db.iter_shards()
    key = sha256(b"AST").hexdigest()
    assert list(first[1]) == [key]
    assert second[1][sha256(b"MNSG").hexdigest()].tolist() == [4] * ref.WIDTH
    assert [(r["accession"], r["ecs"], r["organism_id"]) for r in db.records(key)] == [
        ("A00000", ("1.2.3.4", "2.3.4.5"), "3"), ("B00000", ("3.4.5.6",), "4")]


def test_interrupted_build_is_not_searchable_and_resumes_only_missing_shard(tiny, monkeypatch):
    path, calls = tiny
    real = ref._Model.embed

    def stop(self, ids, seqs, out):
        if calls:
            raise RuntimeError("interrupted")
        real(self, ids, seqs, out)

    monkeypatch.setattr(ref._Model, "embed", stop)
    with pytest.raises(RuntimeError, match="interrupted"):
        ref.build(path, size=1)
    with pytest.raises(ValueError, match="Incomplete"):
        ref.ECReference(path)
    monkeypatch.setattr(ref._Model, "embed", real)
    ref.build(path, size=1)
    assert calls == ["AST", "MNSG"]
    db = ref.ECReference(path)
    (path / "00000.npz").write_bytes(b"truncated")
    with pytest.raises(ValueError, match="Invalid EC reference shard"):
        next(db.iter_shards())
    with pytest.raises(ValueError, match="Invalid EC reference shard"):
        ref.build(path, size=1)


def test_mismatched_taxonomy_is_not_joined_by_row_number(tiny, monkeypatch):
    path, calls = tiny
    target = path / "taxa.tsv.gz"
    unrelated = gzip.decompress(target.read_bytes()).replace(b"C00000", b"Z00000")
    target.write_bytes(gzip.compress(unrelated))
    monkeypatch.setattr(ref, "TAXONOMY_SHA", sha256(unrelated).hexdigest())
    with pytest.raises(ValueError, match="Missing taxonomy"):
        ref.build(path)
    assert not calls


def test_changed_metadata_is_not_a_valid_reference(tiny):
    path, _ = tiny
    ref.build(path)
    manifest = path / "manifest.json"
    data = json.loads(manifest.read_text())
    data["shards"][0]["count"] += 1
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="fingerprint"):
        ref.ECReference(path)


def test_previous_release_reuses_only_unchanged_sequences_and_keeps_new_labels(tiny, monkeypatch):
    previous, calls = tiny
    ref.build(previous, size=1)
    old_sha = ref.ECReference(previous).manifest["reference_sha256"]
    calls.clear()
    current = previous / "next"
    current.mkdir()
    source = gzip.decompress((previous / "source.tsv.gz").read_bytes())
    source = source.replace(b"1.2.3.4", b"2.4.6.8").replace(b"MNSG", b"MNSK")
    (current / "source.tsv.gz").write_bytes(gzip.compress(source))
    (current / "taxa.tsv.gz").write_bytes((previous / "taxa.tsv.gz").read_bytes())
    monkeypatch.setattr(ref, "RELEASE", "next")
    monkeypatch.setattr(ref, "SOURCE_SHA", sha256(source).hexdigest())
    with pytest.raises(ValueError, match="fingerprint"):
        ref.ECReference(previous)
    ref.build(current, previous=previous, size=2)
    assert calls == ["MNSK"]
    db = ref.ECReference(current)
    shard, = db.manifest["shards"]
    assert shard["previous_reference"] == dict(release="2026_04", reference_sha256=old_sha, count=1)
    assert db.records(sha256(b"AST").hexdigest())[0]["ecs"] == ("2.3.4.5", "2.4.6.8")
    assert set(next(db.iter_shards())[1]) == {sha256(seq).hexdigest() for seq in (b"AST", b"MNSK")}


@pytest.mark.parametrize("damage", ["checkpoint", "recipe", "shard", "status", "source"])
def test_incompatible_donor_stops_before_embedding(tiny, damage):
    previous, calls = tiny
    ref.build(previous)
    calls.clear()
    current = previous / "next"
    current.mkdir()
    for filename in ("source.tsv.gz", "taxa.tsv.gz"):
        (current / filename).write_bytes((previous / filename).read_bytes())
    manifest = previous / "manifest.json"
    data = json.loads(manifest.read_text())
    if damage == "checkpoint":
        data["model"]["checkpoint_sha256"] = "other"
    elif damage == "recipe":
        data["recipe"]["representation_layer"] -= 1
    elif damage == "status":
        data["status"] = "building"
    elif damage == "source":
        data["source_sha256"] = "other"
    else:
        (previous / "00000.npz").write_bytes(b"corrupt")
    data["reference_sha256"] = ref._identity(data)
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        ref.build(current, previous=previous)
    assert not calls
    with pytest.raises(ValueError, match="Incomplete"):
        ref.ECReference(current)


def test_catalogue_can_be_checked_before_inference_and_cannot_masquerade_as_ready(tiny):
    path, calls = tiny
    ref.catalogue(path)
    assert not calls and not (path / "manifest.json").exists()
    assert (path / "proteins.fasta").read_text().count(">") == 2
    assert len((path / "protein_ec.tsv").read_text().splitlines()) == 5
    with closing(sqlite3.connect(path / "ec_reference.sqlite")) as db:
        assert db.execute(
            "SELECT accession, organism_id FROM protein_ec JOIN protein USING(accession) "
            "WHERE ec='2.3.4.5' ORDER BY accession"
        ).fetchall() == [("A00000", "3"), ("D00000", "1")]
    ref.build(path)
    assert (path / "00000.npz").samefile(path / "embeddings/00000.npz")
    (path / "proteins.fasta").write_text(">A00000\nX\n")
    with pytest.raises(ValueError, match="catalogue changed"):
        ref.catalogue(path)


def test_verified_cache_follows_full_sequence_even_when_accessions_disagree(tmp_path):
    import torch

    path = tmp_path / "sample"
    path.mkdir()
    fasta = path / "sample.fasta"
    fasta.write_text(">A00000\nMNSG\n")
    vec = path / "sample_embedding.pkl"
    vec.write_bytes(pickle.dumps({"A00000": torch.ones(ref.WIDTH)}))
    inputs = dict(fasta_sha256=ref.file_sha256(fasta), recipe=ref.SCOPE,
                  model=dict(checkpoint_sha256=ref.CHECKPOINT_SHA))
    meta = dict(schema_version=1, status="completed", inputs=inputs, sequence_count=1,
                fasta_path=str(fasta), embedding_sha256=ref.file_sha256(vec))
    (path / "sample_embedding.manifest.json").write_text(json.dumps(meta))
    k1, k2 = [sha256(seq).hexdigest() for seq in (b"AST", b"MNSG")]
    assert set(ref._cached(tmp_path, {k1, k2})[0]) == {k2}
    fasta.write_text(">A00000\nAST\n")
    assert not ref._cached(tmp_path, {k1, k2})[0]
