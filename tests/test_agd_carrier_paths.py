"""Controls for carrier accounting and placement of the branch point."""
from copy import deepcopy

import pytest

from src import agd_carrier_paths as cp


def term(q, graph, f, z, key="fixture"):
    return dict(q=q, graph=graph, formula=f, charge=z, inchikey=key)


def columns(fragment):
    # _match consumes previously validated columns. The integration replay
    # exercises _column and _registered with the full, immutable source graphs.
    generic = {"hydroxy": term(-1, cp._CORES[-1], "C2H2O3R", -1, ""),
               "oxo": term(1, cp._CORES[1], "C2O3R", -1, "")}
    parent = {**generic, cp._A: term(-1, "*", "R", 0, ""),
              cp._AH2: term(1, "*([H])[H]", "H2R", 0, "")}
    carrier = {cp._OX: term(-1, "oxidized", "C27H30N9O15P2", -3),
               cp._RED: term(1, "reduced", "C27H33N9O15P2", -2),
               cp._H: term(-1, "[H+]", "H", 1)}
    middle = deepcopy({**generic, **carrier})
    child = {**carrier, "a": term(-1, cp.shared._join(cp._CORES[-1], fragment), "", -1),
             "b": term(1, cp.shared._join(cp._CORES[1], fragment), "", -1)}
    return parent, middle, child


@pytest.mark.parametrize("tail,veto", [("*CCC", False), ("*CC(C)C", False),
                                       ("*Cc1ccccc1", False), ("*C(C)C", True)])
def test_veto_depends_only_on_c3(tail, veto):
    slots, ledger = cp._match(*columns(tail))
    assert [v["site"]["c3_branched"] for v in slots] == [veto, veto]
    assert ledger["delta_h"] == 3 and ledger["delta_charge"] == 1
    assert ledger["signed_proton"] == -1
    assert ledger["net_h"] == 2 and ledger["net_charge"] == 0
    assert ledger["reverse_net_h"] == -2 and ledger["reverse_net_charge"] == 0


def test_both_carrier_copies_require_the_real_proton_and_charge():
    for key, field, value in ((cp._H, "q", 1), (cp._H, "q", -2), (cp._RED, "charge", -3),
                              (cp._OX, "formula", "C27H31N9O15P2")):
        parent, middle, child = columns("*CCC")
        for column in (middle, child):
            column[key][field] = value
        assert cp._match(parent, middle, child) is None
    parent, middle, child = columns("*CCC")
    del middle[cp._H]
    assert cp._match(parent, middle, child) is None


def test_cannot_skip_the_intermediate_or_change_the_carbon_chain():
    parent, middle, child = columns("*CCC")
    middle["hydroxy"]["q"] = 1
    assert cp._match(parent, middle, child) is None
    parent, middle, child = columns("*CCC")
    child["b"] = columns("*C(C)C")[2]["b"]
    assert cp._match(parent, middle, child) is None
    child["b"] = columns("*CCC")[2]["b"]
    child["a"]["graph"] = cp.shared._join("*[C@H](O)C(=O)[O-]", "*CCC")
    assert cp._match(parent, middle, child) is None


def test_exclusion_is_visible_but_never_a_positive(monkeypatch):
    parent, middle, child = columns("*C(C)C")
    path = dict(chain=["source", "middle", "parent"], sign=1, rid="r",
                links=[dict(sign=1), dict(sign=1)])
    nodes = [dict(id=k, equation=k) for k in path["chain"]]
    terms = dict(source=child, middle=middle, parent=parent)
    monkeypatch.setattr(cp, "_path", lambda info: (path, *nodes))
    monkeypatch.setattr(cp, "_column", lambda db, node, sign: terms[node["id"]])
    monkeypatch.setattr(cp, "_registered", lambda *args: True)
    info = dict(parent_notes=" -!- ".join(cp._NOTES))
    proof = cp.explain(None, info)
    assert proof["excluded"] and proof["state"] == "excluded_c3_branch"
    assert cp.check(None, info) is None
    terms["source"] = columns("*CC(C)C")[2]
    assert cp.check(None, info)["state"] == "verified"
    info["parent_notes"] += " -!- Additional restriction."
    assert cp.check(None, info) is None
