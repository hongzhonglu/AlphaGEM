"""AGD bundles must fail closed when an old source is in the search path."""

import hashlib
import json

import pytest

from src import agd_references
from src.agd_insertion import _verify_existing


@pytest.fixture
def bundle(tmp_path, monkeypatch):
    db = tmp_path / "alphagem_master.sqlite"
    db.write_bytes(b"frozen test database")
    monkeypatch.setattr(agd_references, "_AGD_27", hashlib.sha256(db.read_bytes()).hexdigest())
    source = tmp_path / "GENERATE_POOL_NEW/REF-POOL-MODELS/yeast-GEM.xml"
    source.parent.mkdir(parents=True)
    source.write_bytes(b"registered yeast")
    legacy = tmp_path / "models/yeast-GEM.xml"
    legacy.parent.mkdir()
    legacy.write_bytes(b"older yeast")
    expected = hashlib.sha256(source.read_bytes()).hexdigest()
    monkeypatch.setitem(agd_references._REFERENCES, "yeast",
                        ("yeast-GEM", str(source.relative_to(tmp_path)), expected))
    return db, source, legacy


def test_relative_database_and_both_names_resolve_same_snapshot(tmp_path, bundle):
    db, source, _ = bundle
    by_name = agd_references.load_reference(tmp_path, db.name, "yeast")
    by_namespace = agd_references.load_reference(tmp_path, db, "yeast-GEM")
    assert by_name == by_namespace
    assert by_name.path == source
    assert by_name.db_path == db
    assert by_name.name == "yeast"
    assert by_name.namespace == "yeast-GEM"


def test_missing_or_old_template_does_not_use_legacy_fallback(tmp_path, bundle):
    db, source, legacy = bundle
    source.unlink()
    with pytest.raises(FileNotFoundError):
        agd_references.load_reference(tmp_path, db, "yeast")
    source.symlink_to(legacy)
    with pytest.raises(ValueError, match="reference SHA-256 mismatch"):
        agd_references.load_reference(tmp_path, db, "yeast")


def test_database_must_be_frozen_and_registered(tmp_path, bundle):
    db, _, _ = bundle
    journal = tmp_path / (db.name + "-wal")
    journal.write_bytes(b"changes not covered by the snapshot")
    with pytest.raises(ValueError, match="journal"):
        agd_references.load_reference(tmp_path, db, "yeast")
    journal.unlink()
    db.write_bytes(b"different release")
    with pytest.raises(ValueError, match="Unregistered AGD database"):
        agd_references.load_reference(tmp_path, db, "yeast")


def test_unknown_reference_is_not_a_path(tmp_path, bundle):
    db, _, _ = bundle
    with pytest.raises(ValueError, match="Unknown AGD reference"):
        agd_references.load_reference(tmp_path, db, "models/yeast-GEM.xml")


def test_export_keeps_target_identity_across_reuse(tmp_path, bundle):
    db, source, _ = bundle
    ref = agd_references.load_reference(tmp_path, db, "yeast")
    with pytest.raises(ValueError, match="native template"):
        _verify_existing(source, ref, dict(model=ref.sha256, target_fasta="other"))
    output = tmp_path / "model.json"
    hashes = dict(template=ref.sha256, db=ref.db_sha256)
    audit = dict(status="committed", model_sha256="export", reference_model=ref.namespace,
                 input_sha256=hashes)
    path = tmp_path / "audit.json"
    path.write_text(json.dumps(audit))
    with pytest.raises(ValueError, match="No target provenance"):
        _verify_existing(output, ref, dict(model="export", target_fasta="other"))
    hashes["target_fasta"] = "original"
    path.write_text(json.dumps(audit))
    retained = dict(model="export")
    _verify_existing(output, ref, retained)
    assert retained["target_fasta"] == "original"
    with pytest.raises(ValueError, match="different target FASTA"):
        _verify_existing(output, ref, dict(model="export", target_fasta="other"))
    with pytest.raises(ValueError, match="Unverified"):
        _verify_existing(output, ref, dict(model="unbound"))
    with pytest.raises(ValueError, match="reference name"):
        agd_references.load_reference(tmp_path, db, ["yeast"])
