"""Negative controls for multi-stage chemical class evidence."""
import pytest

from src import agd_class_paths as paths


def _node(label):
    return dict(master_id=label, direction_aliases=[label, label + "l", label + "r", label + "b"])


def _info(**kwargs):
    base = dict(source_ec=[], eligibility="", intermediate_conflicts={}, nearer_conflicts={}, adverse={},
                prior_link=False, identity_issue="", note_review=[], represented_by=[])
    return {**base, **kwargs}


def _route(state="verified", sign=1):
    return dict(sign=sign, divergent=[], state=state)


def test_cycle_or_reused_direction_alias_stops_before_traversal():
    a, b, c = map(_node, "abc")
    with pytest.raises(ValueError, match="Cycle"):
        paths._graph([(b, a, 1), (c, b, 1), (a, c, 1)])
    c["direction_aliases"][2] = "al"
    with pytest.raises(ValueError, match="alias"):
        paths._graph([(b, a, 1), (c, b, 1)])


def test_two_reversals_compose_and_opposite_diamond_is_not_a_vote():
    a, b, c, d = map(_node, "abcd")
    _, up = paths._graph([(b, a, -1), (d, b, -1), (c, a, 1), (d, c, -1)])
    routes = [(chain, edges, sign) for chain, edges, sign in paths._walk(up, "a") if chain[-1] == "d"]
    assert len(routes) == 2 and {s for _, _, s in routes} == {1, -1}
    assert routes[0][1][0]["direction_links"] == [["a", "b"], ["al", "br"], ["ar", "bl"], ["ab", "bb"]]
    assert paths._verdict([_route(sign=s) for _, _, s in routes], _info()) == "direction_conflict"
    assert paths._verdict([_route(), _route("unverified_intermediate")], _info()) == "path_disagreement"


def test_endpoint_alone_cannot_substitute_for_failed_intermediate():
    a, b, c = map(_node, "abc")
    _, up = paths._graph([(b, a, 1), (c, b, -1)])
    chain, edges, sign = next(row for row in paths._walk(up, "a") if row[0][-1] == "c")
    nodes = dict.fromkeys(chain, {})
    row = dict(chain=chain, links=edges, sign=sign, issues={}, divergent=[])

    def compare(parent, child, sense):
        assert sense == (-1 if parent == "c" else 1)
        return dict(state="unverified_joint_change" if child == "b" else "verified")

    paths._check_path(row, nodes, compare)
    assert row["state"] == "unverified_intermediate" and row["endpoint"]["state"] == "verified"
    row["issues"] = {"b": ["requires_topology"]}
    paths._check_path(row, nodes, lambda *_: pytest.fail("collapsed a compartment"))
    assert row["state"] == "requires_topology"


def test_temporary_or_transferred_number_is_not_current():
    equation = "x + y = z"
    text = "ID   2.3.1.n6\nCA   x + y = z.\n//\n"
    row = dict(ec=["2.3.1.n6", "2.3.1.1"], equation=equation)
    registry = {"2.3.1.1": "Transferred entry: 2.3.1.2.", "2.3.1.2": "example"}
    present, records = paths._classify(row, registry, {"2.3.1.2": {equation}}, paths._temporary(text))
    assert not present and records["2.3.1.n6"]["status"] == "provisional"
    assert records["2.3.1.n6"]["exact_clause"] and records["2.3.1.1"]["status"] != "current"
    nodes = {"b": dict(classification=records, current_clauses=present)}
    conflicts = paths._intermediate(["a", "b", "c"], nodes, "2.3.1.2")
    assert conflicts and paths._verdict([_route()], _info(intermediate_conflicts=conflicts)) == "intermediate_conflict"


def test_positive_class_does_not_override_counterevidence_or_ionic_duplicate():
    assert paths._verdict([_route(), _route()], _info()) == "verified"
    assert paths._verdict([_route()], _info(adverse={"h": ["excluded_label"]})) == "prior_counterevidence"
    assert paths._verdict([_route()], _info(nearer_conflicts={"h": ["1.1.1.1"]})) == "nearer_conflict"
    assert paths._verdict([_route()], _info(note_review=None)) == "unresolved_negative_clause"
    assert paths._verdict([_route()], _info(represented_by=["other"])) == "represented_ion"


def test_explicit_proton_can_only_project_to_its_matching_conjugate():
    source = [
        dict(mid="acetate", graph="CC(=O)[O-]", formula="C2H3O2", charge=-1, q=-1),
        dict(mid="proton", graph="[H+]", formula="H", charge=1, q=-1),
        dict(mid="ester", graph="COC=O", formula="C2H4O2", charge=0, q=1),
    ]
    target = [dict(mid="acid", graph="CC(=O)O", formula="C2H4O2", charge=0, q=-1), source[2]]
    assert paths._single_proton(source, target)["forward"]["protons"]["change"] == "1"
    assert not paths._single_proton(source, [dict(target[0], graph="OCC=O"), source[2]])
    assert not paths._single_proton([source[0], dict(source[1], q=1), source[2]], target)
