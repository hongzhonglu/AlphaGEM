"""Finite inverse controls independent of the release database."""
from fractions import Fraction
import sqlite3

import pytest
from rdkit import Chem

from src.agd_finite_inverse import _address, _classify, _key, _mappings, _receipt, _summary
from src.agd_formula_join import signature
from src.agd_replay_forms import sites, space
from src.agd_union_prepare import dump


def test_preserve_both_stereoisomers_orientation_and_all_bijections():
    left = [("a", 0, -3, "CCC(C)O"), ("b", 0, -3, "CCC(C)O"), ("water", 0, 2, "O")]
    right = [("y", 2, 1, "CC[C@@H](C)O"), ("w", 2, Fraction(-2, 3), "O"),
             ("x", 2, 1, "CC[C@H](C)O")]
    assert _key(left) == _key(right)
    choices = list(_mappings(left, right))
    assert [r["slots"] for r in choices] == [[0, 2, 1], [2, 0, 1]]
    assert all(r["scale"] == "-1/3" for r in choices)
    for altered in [("w", 1, Fraction(-2, 3), "O"), ("w", 2, -1, "O"),
                    ("w", 2, Fraction(-2, 3), "[18OH2]")]:
        wrong = [right[0], altered, right[2]]
        assert _key(wrong) != _key(left)
        assert not list(_mappings(left, wrong))


def test_summary_keeps_distinct_graphs_even_for_one_full_inchikey():
    neutral, zwitterion = "NCC(=O)O", "[NH3+]CC(=O)[O-]"
    rows = [("p", "source", str(i), 0, "unconfirmed", None, "drawing" + str(i),
             dict(source_terms=[["m", 0, "-1", g]])) for i, g in enumerate([neutral, zwitterion])]
    decision, info = _summary(rows)
    assert decision == "unconfirmed" and info["candidates"] == 2
    assert list(info["same_inchikey_different_graphs"].values()) == [[neutral, zwitterion]]


def _transport(name, formula, goal):
    graph = Chem.MolToSmiles(Chem.MolFromSmiles(goal))
    source = Chem.MolToSmiles(Chem.MolFromSmiles(goal), isomericSmiles=False)
    axes, blockers = sites(source)
    assert not blockers
    specs = {"x": (name, formula, 0, source)}
    forms = {"x": dict(spec=specs["x"], axes=axes, records={}, reason="", edits={})}
    desc = space([("x", 0, -1), ("x", 1, 1)], specs, forms, "h")
    mapped = [("x", k, 2 * k - 1, graph) for k in range(2)]
    key = signature([(g, k, Fraction(q)) for m, k, q, g in mapped])
    return desc, specs, forms, mapped, key


def test_beta_c1_may_replay_but_is_not_alpha_glucan_membership():
    alpha = ("OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@@H](O)O[C@@H]2CO)"
             "[C@H](O)[C@@H](O)[C@@H]1O")
    beta = alpha.replace("1O[C@H]", "1O[C@@H]")
    for graph, reason in [(alpha, "exact"), (beta, "position_conflict")]:
        desc, specs, forms, mapped, key = _transport("1,4-alpha-D-glucan", "C12H22O11", graph)
        info = {}
        assert _address(desc, specs, forms, {}, mapped, key, info) == reason
        assert info["assignment_id"] and info["ordinal"].isdigit()
        assert _classify(dict(reason=reason), []) != "verified"


def test_graph_and_carrier_checks_are_not_overridden_by_an_archived_source():
    name = "Undecaprenyl phosphate-4-amino-4-deoxy-L-arabinose"
    graph = ("CC(C)=C" + "CC/C(C)=C/" * 2 + "CC/C(C)=C\\" * 8
             + "COP(=O)([O-])O[C@@H]1OC[C@H]([NH3+])[C@H](O)[C@H]1O")
    desc, specs, forms, mapped, key = _transport(name, "C60H100NO7P", graph)
    assert _address(desc, specs, forms, {}, mapped, key, {}) == "exact"
    other = Chem.MolToSmiles(Chem.MolFromSmiles(graph.replace("\\", "/", 1)))
    mapped[1] = ("x", 1, 1, other)
    assert _address(desc, specs, forms, {}, mapped, key, {}) == "inconsistent_repeat"
    assert _classify(dict(reason="carrier_conflict"), [["MNX", "id"]]) == "conflict"
    assert _classify(dict(reason="exact", source_status="unverified_source"),
                     [["MNX", "id"]]) == "unconfirmed"


def test_registered_address_must_still_have_the_same_live_support():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE domain_address(parent,child,ordinal,decision,detail);
        CREATE TABLE domain_position(parent,child,decision,detail);
        CREATE TABLE replay_active_instance(parent,child);
        INSERT INTO replay_active_instance VALUES('p','c');
    """)
    n = str(2**90 + 5)
    record = dict(assignment_id="IA10_k", terms=[["x", 0, "-1", "O"], ["x", 1, "1", "O"]],
                  evidence={"x": []})
    proof = dict(originals=[["MNX", "A"]], positions={"x": dict(state="compatible")})
    db.execute("INSERT INTO domain_address VALUES('p','c',?,'exact',?)", (n, dump(record)))
    db.execute("INSERT INTO domain_position VALUES('p','c','registered',?)", (dump(proof),))
    info = dict(record, ordinal=n, joint={}, positions=proof["positions"])
    assert _receipt(db, "p", "c", "k", info, {("MNX", "A")}) == proof["originals"]
    assert not _receipt(db, "p", "c", "k", info, {("MNX", "other")})
    assert not _receipt(db, "p", "c", "k", dict(info, ordinal="5"), {("MNX", "A")})
    with pytest.raises(ValueError, match="membership proof"):
        _receipt(db, "p", "c", "k", dict(info, terms=[]), {("MNX", "A")})
