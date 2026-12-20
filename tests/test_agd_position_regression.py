"""Keep transport, eligibility changes and support revisions separate."""
import csv
from contextlib import closing
import sqlite3

import pytest

from src.agd_position_regression import _compare_all, _scopes


def _master(path, rows):
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("CREATE TABLE annotation_lookup(ec,equation_id,partition,ez_ready,scope_conflict,unverified_only)")
        db.executemany("INSERT INTO annotation_lookup VALUES(?,?,?,?,?,?)", rows)
    return path


def test_transport_scope_changes_do_not_appear_as_strict_gains(tmp_path):
    fixed = [("A", "m", "metabolic", 1, 0, 0), ("A", "w", "metabolic", 0, 0, 0),
             ("A", "u", "metabolic", 1, 0, 1), ("B", "t", "transport", 0, 0, 0)]
    before = _scopes(_master(tmp_path / "old", fixed + [
        ("A", "t", "transport", 0, 0, 0), ("A", "lost", "transport", 0, 0, 0)]), {"A": {"m"}})
    after = _scopes(_master(tmp_path / "new", fixed + [
        ("A", "t", "transport", 0, 1, 0), ("A", "gain", "transport", 0, 0, 0)]), {"A": {"m"}})
    archives = [({"archive": "a"}, [("g", "A"), ("g", "B")]), ({"archive": "b"}, [])]
    cases = [dict(case="1", archive="a", gene_id="g", parent="p", target_ec="A",
                  all_passed="True", exclude_passed="False")]

    def report(version):
        return dict(totals={version + "_gene_equations": 3, version + "_ez_gene_equations": 1},
                    pilot_totals={mode: {version + "_equations": 3 * passed, version + "_ez_equations": passed}
                                  for mode, passed in (("all", 1), ("exclude", 0))})

    result = _compare_all(tmp_path, archives, cases, before, after, report("r11"), report("r12"))
    strict, metabolic = result["delta"], result["metabolic_delta"]
    broad, effective = result["broad_delta"], result["effective_delta"]
    assert strict["retained"] == 1 and metabolic["retained"] == 3
    assert broad["before"] == broad["after"] == 5 and broad["revised_ec"] == 0
    assert effective["before"] == effective["after"] == 4
    assert effective["added"] == effective["lost"] == effective["revised_ec"] == 1
    assert effective["pilot_totals"]["all"]["lost"] == 2
    assert effective["pilot_totals"]["exclude"]["changed_cases"] == 0
    with (tmp_path / "r11_effective_revised_ec.csv").open(encoding="utf-8-sig") as stream:
        assert list(csv.reader(stream))[1:] == [["a", "g", "t", "A;B", "B"]]
    with (tmp_path / "r11_effective_pilot_changes.csv").open(encoding="utf-8-sig") as stream:
        assert {(r["mode"], r["equation"], r["decision"]) for r in csv.DictReader(stream)} == {
            ("all", "gain", "added"), ("all", "t", "lost"), ("all", "lost", "lost")}


def test_strict_and_broad_ledgers_fail_closed(tmp_path):
    row = ("A", "m", "metabolic", 1, 0, 0)
    with pytest.raises(ValueError, match="Strict EC"):
        _scopes(_master(tmp_path / "mismatch", [row]), {})
    with pytest.raises(ValueError, match="duplicate"):
        _scopes(_master(tmp_path / "duplicate", [row, row]), {"A": {"m"}})
