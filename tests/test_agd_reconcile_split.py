"""A family match requires one shared stereochemical cut and all fixed participants."""
from fractions import Fraction
import sqlite3

import pytest

from src.agd_reconcile_activity import apply_scope
from src.agd_reconcile_regression import _delta, _map
from src.agd_reconcile_split import _family


def test_shared_cut_distinguishes_polyol_sites_including_stereochemistry():
    terms = [(m, 0, Fraction(q)) for m, q in zip("abcxy", (-2, 1, 1, -1, 1))]
    fixed = dict(a=("CS",), b=("CSSC",), c=("O",))
    patterns = dict(x=("*OO", "a hydroperoxide"), y=("*O", "an alcohol"))
    graphs = dict(fixed, x=("C[C@H](OO)CO",), y=("C[C@H](O)CO",))

    def compare(components, column=terms):
        return _family(terms, column, fixed, components, patterns)

    status, proof = compare(graphs)
    assert status == "class_match" and proof["cuts"] == [1, 2]
    assert compare(graphs, [(m, k, -q) for m, k, q in terms])[0] == "class_match"
    assert compare(dict(graphs, y=("C[C@@H](O)CO",)))[0] == "no_unique_joint_cut"
    assert compare(dict(graphs, a=("CCS",)))[0] == "fixed_participant_not_matched"
    assert compare(graphs, [("a", 0, -1)] + terms[1:])[0] == "inconsistent_sign_or_scale"


def test_scope_removes_only_explicit_conflict_and_keeps_family_marked():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE labels(ec TEXT,equation_id TEXT,basis TEXT);
        INSERT INTO labels VALUES('1','r','own'),('2','r','own'),('3','r','r9_split_family');
        CREATE VIEW annotation_lookup AS SELECT ec,equation_id,'name' AS name,'metabolic' AS partition,
            'closed' AS kind,1 AS strict_structure,1 AS ez_ready,NULL AS flux_id,'[]' AS terms,
            basis AS evidence,(basis IN ('r8_structure')) AS inherited_only,0 AS unverified_only,
            0 AS scope_conflict FROM labels;
        CREATE TABLE reconcile_ec(ec TEXT,equation_id TEXT,decision TEXT);
        INSERT INTO reconcile_ec VALUES('1','r','contradicted'),('2','r','different_principal_equation');
        CREATE TABLE reconcile_activity(ec TEXT,equation_id TEXT);
    """)
    apply_scope(db)
    assert db.execute("SELECT ec,scope_conflict,inherited_only FROM annotation_lookup ORDER BY ec").fetchall() == [
        ("1", 1, 0), ("2", 0, 0), ("3", 0, 1)]
    assert db.execute("SELECT sum(scope_conflict) FROM annotation_history").fetchone() == (0,)
    db.execute("INSERT INTO reconcile_activity VALUES('1','r')")
    with pytest.raises(ValueError, match="explicit publisher exclusion"):
        apply_scope(db)
    db.close()


def test_archive_diff_counts_real_lost_pairs_even_if_totals_do_not_change():
    calls = [("a", "1"), ("a", "2"), ("b", "1")]
    old = _map(calls, {"1": {"R"}, "2": {"R"}})
    new = _map(calls, {"2": {"R", "S"}})
    assert _delta(old, new) == ([("a", "S")], [("b", "R")])
