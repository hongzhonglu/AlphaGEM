"""Compare factor counts with the original address-by-address R15 replay."""
import json
import sqlite3

import pytest

from src.agd_domain_factors import _factor, _scan, audit
from src.agd_replay_forms import sites, space
from src.agd_union_prepare import dump
from src.agd_witness_retry import _retry


PAIR = ("CC[C@H](C)O", "CC[C@@H](C)O")
BASE = ("butanol", "C4H10O", 0, "CCC(C)O")
KNOWN = (*BASE[:3], PAIR[0])
WITNESSED = (*BASE[:3], None)
LARGE = ("polyol", "C14H30O11", 0, "C" + "C(O)" * 11 + "CC")


def _form(spec):
    axes, issues = sites(spec[-1]) if spec[-1] else ([], [])
    assert not issues
    records = {} if spec[-1] else {g: ["CCD"] for g in PAIR}
    return dict(spec=spec, records=records, axes=axes, edits={}, reason="")


def _compare(specs, column, labels=None):
    labels = labels or {}
    forms = {m: _form(s) for m, s in specs.items() if s != KNOWN}
    desc = space(column, specs, forms, "proton")
    cache = dict(_scan(((m, n, tuple(common)), specs[m], forms[m], labels.get(m, ("", None))[1]))
                 for mids, n, common in desc["axes"] for m in mids)
    state, detail = _factor(desc, specs, labels, cache)
    total = int(desc["size"])
    expected = sum(_retry(desc, specs, forms, i, labels)[0] is not None for i in range(total))
    assert detail["passed"] == str(expected)
    assert detail["rejected"] == str(total - expected)
    assert detail["undetermined"] == "0"
    return state, detail


def test_shared_transport_choice_and_publisher_filter_are_applied_once():
    _, detail = _compare({"a": BASE, "b": BASE}, [("a", 0, -1), ("b", 1, 1)],
                         {"b": (BASE[0], {PAIR[0]})})
    assert detail["size"] == "2" and detail["passed"] == "1"
    assert detail["axes"][0]["passing_digits"] == [0]
    assert detail["axes"][0]["rejected_digits"] == {"outside_published_members": 1}


@pytest.mark.parametrize("a,b,site,passed,joined", [
    (BASE, BASE, 0, 0, False),          # one digit for both sides; forced collision
    (BASE, KNOWN, 0, 1, False),         # one of the digits equals the fixed graph
    (BASE, WITNESSED, 0, 2, True),      # collision depends on both independent digits
    (BASE, WITNESSED, 1, 4, False),     # same graph, different site
    (WITNESSED, WITNESSED, 1, 4, False),
])
def test_site_collisions_do_not_merge_distinct_addresses(a, b, site, passed, joined):
    _, detail = _compare({"a": a, "b": b}, [("a", 0, -1), ("b", site, 1)])
    assert detail["passed"] == str(passed) and detail["joined"] is joined


def test_original_graph_repeats_cannot_take_different_forms_across_digits():
    forms = {m: _form(BASE) for m in "ab"}
    specs = {"a": BASE, "b": BASE}
    desc = dict(column=[["a", 0, "-1"], ["b", 1, "1"]], size="4", coupling=False,
                axes=[(["a"], 2, []), (["b"], 2, [])])
    cache = dict(_scan(((m, 2, ()), BASE, forms[m], None)) for m in "ab")
    state, detail = _factor(desc, specs, {}, cache)
    assert state == "exact" and detail["joined"] and detail["passed"] == "2"
    assert [i for i in range(4) if _retry(desc, specs, forms, i, {})[0]] == [0, 3]


def test_named_positions_checked_against_all_drawings():
    spec = ("2(alpha-D-Mannosyl)-D-glycerate", "C9H15O9", -1,
            "O=C([O-])C(CO)OC1OC(CO)C(O)C(O)C1O")
    _, detail = _compare({"x": spec}, [("x", 0, -1), ("x", 1, 1)])
    assert detail["axes"][0]["rejected_digits"]["position_conflict"] > 0


@pytest.mark.parametrize("other,expected", [(KNOWN, "fixed_veto"), (BASE, "empty_axis")])
def test_local_veto_proves_zero_without_opening_a_large_axis(other, expected):
    specs = {"a": LARGE, "b": other}
    forms = {"a": _form(LARGE)}
    cache = {}
    allowed = {"CCO"}
    if other == BASE:
        forms["b"] = _form(BASE)
        cache = dict([_scan((("b", 2, ()), BASE, forms["b"], allowed))])
    terms = [(m, k, 2 * k - 1) for m in "ab" for k in range(2)]
    desc = space(terms, specs, forms, "h")
    state, detail = _factor(desc, specs, {"b": ("butanol", allowed)}, cache)
    assert state == expected and detail["passed"] == "0"
    assert detail["rejected"] == desc["size"] and detail["axes"][0]["passing_digits"] is None


def test_large_axis_stays_undetermined_without_extrapolating_or_dropping_other_rejections():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE witness_name(mid, name);
        CREATE TABLE witness_label(mid, decision, name, detail);
        CREATE TABLE annotation_compound(mid, name, formula, charge, graph);
        CREATE TABLE replay_form(mid, detail);
        CREATE TABLE replay_space(parent PRIMARY KEY, mode, size, detail);
        PRAGMA foreign_keys=ON;
    """)
    specs = {"a": LARGE, "b": BASE}
    forms = {m: _form(s) for m, s in specs.items()}
    terms = [(m, k, 2 * k - 1) for m in "ab" for k in range(2)]
    desc = space(terms, specs, forms, "h")
    db.executemany("INSERT INTO annotation_compound VALUES(?,?,?,?,?)", [(m, *s) for m, s in specs.items()])
    db.executemany("INSERT INTO replay_form VALUES(?,?)", [(m, dump(f)) for m, f in forms.items()])
    db.execute("INSERT INTO witness_label VALUES('b','corrected','butanol',?)",
               (dump(dict(allowed_graphs=[PAIR[0]])),))
    db.execute("INSERT INTO replay_space VALUES('p','indexed',?,?)", (desc["size"], dump(desc)))
    report = audit(db)
    assert report["addresses"] == dict(size="4096", passed="0", rejected="2048", undetermined="2048")
    assert report["screened"] == 2
    state, raw = db.execute("SELECT decision,detail FROM domain_factor").fetchone()
    detail = json.loads(raw)
    assert state == "axis_limit" and detail["passed"] is None
    assert [a["passing_digits"] for a in detail["axes"]] == [None, [0]]
    db.execute("UPDATE replay_space SET size='8192'")
    with pytest.raises(ValueError, match="Invalid indexed space"):
        audit(db)
