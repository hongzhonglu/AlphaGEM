"""Invariants for the offline role analysis."""
from scripts.ezs_role_compare import METHODS, pool_group


def edge(old, extra, second=()):
    return dict(base=set(old), full=set(old).union(extra, second),
                sides=[set(old + extra), set(second)])


def test_rescue_is_not_replacement_and_sides_have_no_direction():
    a = edge(["x"], ["b"], ["c"])
    b = edge([], ["b"])
    scores = {"x": 0.1, "b": 0.9, "c": 0.6}
    pool_group([a, b], scores)
    assert a["rescue"] == 0.1 and b["rescue"] == 0.9
    assert a["side"] == 0.6
    previous = {name: a[name] for name in METHODS}
    a["sides"].reverse()
    pool_group([b, a], scores)
    assert previous == {name: a[name] for name in METHODS}


def test_missing_comparator_cannot_break_a_tie():
    a = edge(["x"], ["a"])
    b = edge(["x"], [])
    c = edge(["x"], ["b"])
    scores = {"x": 0.8, "a": 0.1, "b": 0.2}
    pool_group([a, b, c], scores)
    assert a["tie_only"] == b["tie_only"] == c["tie_only"]
    assert all(r["contrast"] == r["all_mean"] for r in (a, b, c))
    pool_group([a, c], scores)
    assert a["tie_only"] < c["tie_only"]
    assert a["contrast"] == 0.1 and c["contrast"] == 0.2
