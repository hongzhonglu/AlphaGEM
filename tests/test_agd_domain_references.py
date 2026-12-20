"""Offline reaction-level Swiss-Prot reference checks."""

from hashlib import sha256
import json

import pytest

from src import agd_domain_references as refs


def test_no_ec_spillover_from_neighbour_or_direction():
    text = ("CATALYTIC ACTIVITY: Reaction=X = Y; Xref=Rhea:RHEA:9; EC=1.2.3.4; "
            "CATALYTIC ACTIVITY: [Isoform 2]: Reaction=A = B; Xref=Rhea:RHEA:1; "
            "PhysiologicalDirection=left-to-right; Xref=Rhea:RHEA:2; "
            "CATALYTIC ACTIVITY: Reaction=A = B; Xref=Rhea:RHEA:1;")
    result = refs._match("1", "A = B", text, {"1.2.3.4": "current"})
    assert [(n, decision) for n, decision, _ in result] == [(2, "no_ec"), (3, "no_ec")]
    assert all(not info["raw_ec"] and info["current_ec"] is None for _, _, info in result)
    with pytest.raises(ValueError, match="Missing same-reaction"):
        refs._match("2", "A = B", text, {})


def test_every_occurrence_must_agree_even_if_one_already_matches():
    text = ("CATALYTIC ACTIVITY: Reaction=A = B; Xref=Rhea:RHEA:1; "
            "CATALYTIC ACTIVITY: Reaction=A = B + H(+); Xref=Rhea:RHEA:1;")
    with pytest.raises(ValueError, match="equation mismatch"):
        refs._match("1", "A = B", text, {})
    text = "CATALYTIC ACTIVITY: Reaction=A = B; Xref=Rhea:RHEA:1, Rhea:RHEA:9; EC=1.2.3.4;"
    with pytest.raises(ValueError, match="Multiple Rhea"):
        refs._match("1", "A = B", text, {})


def test_temporary_partial_and_deleted_labels_are_distinct():
    entries = {"1.2.3.4": "Name.", "1.2.3.5": "Transferred entry: 1.2.3.4.",
               "1.2.3.6": "Deleted entry."}
    assert refs._labels(["1.2.3.n4"], entries) == ("provisional", None)
    assert refs._labels(["1.2.3.-"], entries) == ("partial_or_invalid", None)
    assert refs._labels(["1.2.3.6"], entries) == ("deleted", None)
    assert refs._labels(["1.2.3.5"], entries) == ("transferred", "1.2.3.4")
    assert refs._labels(["1.2.3.4"], entries) == ("current", "1.2.3.4")
    assert refs._labels(["1.2.3.4", "1.2.3.5"], entries) == ("ambiguous_ec", None)


def test_cannot_replace_batch_and_receipt_together(tmp_path, monkeypatch):
    folder = tmp_path / "batch"
    folder.mkdir()
    body = b"Entry\tCatalytic activity\nP\tCATALYTIC ACTIVITY: Reaction=A = B; Xref=Rhea:RHEA:1;\n"

    def replace(data, release="2026_04"):
        digest = sha256(data).hexdigest()
        receipt = json.dumps(dict(release=release, count=1, sha256=digest)).encode()
        (folder / "a.json").write_bytes(receipt)
        (folder / "a.tsv").write_bytes(data)
        return digest, sha256(receipt).hexdigest()

    monkeypatch.setattr(refs, "_BATCHES", {"batch": replace(body)})
    assert set(refs._records(tmp_path)) == {"P"}
    replace(body.replace(b"A = B", b"B = A"))
    with pytest.raises(ValueError, match="Changed Swiss-Prot snapshot"):
        refs._records(tmp_path)
    replace(body, release="2026_03")
    with pytest.raises(ValueError, match="receipt"):
        refs._records(tmp_path)
