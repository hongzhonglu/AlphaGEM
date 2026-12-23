"""A reference can rescue a missing DeepEC call, never manufacture two votes."""
import csv
import json
import subprocess

import pytest

from src import ec_refresh as refresh


def test_reject_circular_or_discordant_evidence():
    labels = {
        "same": ("query", {"p1": {"1.1.1.1"}}),
        "alias": ("other", {"target": {"2.1.1.1"}}),
        "a": ("a", {"p2": {"3.6.1.77"}}),
        "b": ("b", {"p3": {"3.6.1.77", "3.6.1.55"}}),
    }
    hits = {"same": dict(bits=200), "alias": dict(bits=190)}
    assert refresh._adjudicate(hits, labels, {"target"}, {"query"})[0] == "self_only"
    hits.update(a=dict(bits=100), b=dict(bits=95))
    assert refresh._adjudicate(hits, labels, {"target"}, {"query"})[0] == "conflicting_labels"
    hits["b"] = dict(bits=94)
    status, codes, evidence = refresh._adjudicate(hits, labels, {"target"}, {"query"})
    assert (status, codes, set(evidence)) == ("consensus", ["3.6.1.77"], {"a"})


def test_multifunction_requires_distinct_matching_sequences():
    codes = {"3.6.1.77", "3.6.1.55"}
    labels = {"a": ("a", {"acc": codes, "duplicate": codes}), "b": ("b", {"third": codes})}
    hits = {"a": dict(bits=100)}
    assert refresh._adjudicate(hits, labels, set(), set())[0] == "singleton_multifunction"
    hits["b"] = dict(bits=99)
    assert refresh._adjudicate(hits, labels, set(), set())[1] == sorted(codes)
    labels["b"][1]["alternative"] = {"3.6.1.77"}
    assert refresh._adjudicate(hits, labels, set(), set())[0] == "conflicting_labels"


def test_refresh_protects_existing_annotations_and_audits_skips(tmp_path, monkeypatch):
    monkeypatch.setattr(refresh, "_validate", lambda _: {})
    def search(index, queries, stage):
        assert queries == ["MG", "MA"]
        return {1: {"ref": {"bits": 80}}}
    monkeypatch.setattr(refresh, "_search", search)
    (tmp_path / "labels.tsv").write_text("header\nref\tprefix\tref_1\t1.1.1.1\n")
    calls = refresh.refresh_calls({"original": "MF", "missing": "MG", "new": "MA"},
                                  {"original": {"2.2.2.2"}}, tmp_path, tmp_path)
    assert calls == [("new", "1.1.1.1")]
    with (tmp_path / "ec_refresh.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [(r["gene"], r["result"]) for r in rows] == [("missing", "no_hit"), ("new", "consensus")]
    report = json.loads((tmp_path / "ec_refresh.json").read_bytes())
    assert report["existing_skipped"] == 1 and report["gene_ec"] == 1


def test_search_failure_is_not_zero_matches(tmp_path, monkeypatch):
    monkeypatch.setattr(refresh, "_validate", lambda _: {})
    def fail(*args, **kwargs):
        raise subprocess.CalledProcessError(1, "diamond")
    monkeypatch.setattr(subprocess, "run", fail)
    with pytest.raises(subprocess.CalledProcessError):
        refresh.refresh_calls({"target": "MAG"}, {}, tmp_path, tmp_path)
    assert not (tmp_path / "ec_refresh.tsv").exists()
