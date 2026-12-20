"""Two complementary direct edges are required, and H+ is a real term."""
from copy import deepcopy

from src import agd_carrier_edges as ce


def _row(code, ids, ec=None):
    return dict(master_id=code, direction_aliases=[str(int(code)+i) for i in range(4)],
                participants=[dict(accession=mid) for mid in ids], ec=ec or [],
                rhea_status="Approved", complete_structure=True, source_transport=False,
                known_source_locations=[], source_balance=True, source_parse_issues=[], chemistry_issues=[])


def test_carrier_requires_two_independent_complete_edges(monkeypatch):
    flavin = (*ce._FLAVINS["FAD"], ce._H)
    child = _row("10", flavin)
    parent = _row("20", (ce._A, ce._AH2), ["scope"])
    second = _row("30", flavin)
    data = [(parent, child, 1)]
    monkeypatch.setattr(ce.evidence, "_edges", lambda root: iter(data))
    assert not list(ce._group(None))
    data.append((second, child, -1))
    assert len(list(ce._group(None))) == 1
    assert ce._links(child, second, -1) == [["10", "30"], ["11", "32"], ["12", "31"], ["13", "33"]]
    second["source_transport"] = True
    assert not list(ce._group(None))


def _slot(graph, formula, charge, q):
    return dict(q=q, formula=formula, charge=charge, graph=graph, inchikey=graph if "*" not in graph else "")


def test_signed_charge_balance_does_not_hide_an_extra_or_missing_proton():
    ox, red = ce._FLAVINS["FAD"]
    core = {"x": _slot("x", "C3H5O3", -1, -1), "y": _slot("y", "C3H3O3", -1, 1)}
    broad = {**core, ce._A: _slot("*", "R", 0, -1), ce._AH2: _slot("*([H])[H]", "H2R", 0, 1)}
    carrier = {ox: _slot("o", "C27H30N9O15P2", -3, -1),
               red: _slot("r", "C27H33N9O15P2", -2, 1), ce._H: _slot("[H+]", "H", 1, -1)}
    actual = {**core, **carrier}
    proof = ce._ledger(broad, actual, carrier, "FAD")
    assert (proof["net_h"], proof["reverse_net_h"], proof["net_charge"]) == (2, -2, 0)
    assert not ce._ledger(broad, {k: v for k, v in actual.items() if k != ce._H}, carrier, "FAD")
    for mid, change in [(red, dict(charge=-3)), (ox, dict(formula="C27H30N8O15P2")),
                        (ce._H, dict(q=1)), (red, dict(q=-1))]:
        mutated = deepcopy(actual)
        mutated[mid].update(change)
        assert not ce._ledger(broad, mutated, mutated, "FAD")
    changed = deepcopy(actual)
    changed["x"]["graph"] = "other"
    assert not ce._ledger(broad, changed, carrier, "FAD")


def test_named_edge_and_one_unresolved_center_both_required():
    generic = {"b": _slot("CC(O)C(=O)[O-]", "C3H5O3", -1, -1)}
    member = {"c": _slot("C[C@@H](O)C(=O)[O-]", "C3H5O3", -1, -1)}
    assert ce._stereo(generic, member, {"b": {"c"}})
    assert not ce._stereo(generic, member, {})
    specified = {"b": _slot("C[C@H](O)C(=O)[O-]", "C3H5O3", -1, -1)}
    assert not ce._stereo(specified, member, {"b": {"c"}})
