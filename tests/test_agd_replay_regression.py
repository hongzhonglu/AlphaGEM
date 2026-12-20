"""Archive deltas are exact scoped sets, not differences in row counts."""
import csv
import sqlite3

import pytest

from src.agd_replay_regression import _check_totals, _compare, _compare_archive, _strict


def test_equal_totals_can_hide_replacement_and_ec_reassignment():
    old = {"A": {"same", "lost"}, "B": {"same"}, "C": {"untouched"}}
    new = {"A": {"added"}, "B": {"same"}, "C": {"untouched"}}
    calls = [("g", "A"), ("g", "B"), ("h", "C")]
    stats, delta, relabelled = _compare_archive("one", calls, old, new)
    assert stats["before"] == stats["after"] == 3
    assert stats["retained"] == 2 and stats["revised_ec"] == 1
    assert delta == [("one", "g", "added", "added", "A"), ("one", "g", "lost", "lost", "A")]
    assert relabelled == [("one", "g", "same", "A;B", "B")]
    with pytest.raises(ValueError, match="strict retrieval totals"):
        _check_totals(stats, 2, 2)


def test_archive_and_case_scopes_stay_independent(tmp_path):
    def stats(version):
        return dict(totals={version + "_ez_gene_equations": 2},
                    pilot_totals={m: {version + "_ez_equations": n} for m, n in (("all", 1), ("exclude", 0))})

    calls = [({"archive": a}, [("g", "A")]) for a in ("x", "y")] + [({"archive": "z"}, [])]
    cases = [dict(case="c", archive="x", parent="p", gene_id="g", target_ec="A",
                  all_passed="True", exclude_passed="False")]
    result = _compare(tmp_path, calls, cases, {"A": {"a"}}, {"A": {"b"}}, stats("r10"), stats("r11"))
    assert result["added"] == result["lost"] == 2
    assert result["pilot_totals"]["all"]["changed_cases"] == 1
    assert result["pilot_totals"]["exclude"]["changed_cases"] == 0

    def rows(name):
        with (tmp_path / name).open(encoding="utf-8-sig") as stream:
            return list(csv.DictReader(stream))

    assert rows("r10_archives.csv")[-1]["before"] == "0"
    assert rows("r10_revised_ec.csv") == []
    assert [(r["mode"], r["decision"], r["equation"]) for r in rows("r10_pilot_changes.csv")] == [
        ("all", "added", "b"), ("all", "lost", "a")]


def test_strict_filter_matches_only_scoped_metabolic_calls(tmp_path):
    path = tmp_path / "tiny.sqlite"
    db = sqlite3.connect(path)
    db.execute("CREATE TABLE annotation_lookup(ec,equation_id,partition,ez_ready,scope_conflict,unverified_only)")
    db.executemany("INSERT INTO annotation_lookup VALUES(?,?,?,?,?,?)", [
        ("A", "ok", "metabolic", 1, 0, 0), ("A", "unscoped", "metabolic", 1, 1, 0),
        ("B", "unknown", "metabolic", 1, 0, 1), ("B", "weak", "metabolic", 0, 0, 0),
        ("C", "transport", "transport", 1, 0, 0)])
    db.commit()
    db.close()
    assert _strict(path) == {"A": {"ok"}}
