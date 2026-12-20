"""Negative controls for R7 reaction-level lookup evidence."""

from collections import Counter

from src.agd_expand_ec import _activities, _authority, _decision, _match, _model_proof


def test_activity_block_does_not_borrow_protein_ec_or_direction():
    text = ("CATALYTIC ACTIVITY: Reaction=A; Xref=Rhea:RHEA:10; EC=1.2.3.4; "
            "PhysiologicalDirection=left-to-right; Xref=Rhea:RHEA:11; "
            "CATALYTIC ACTIVITY: Reaction=B; Xref=Rhea:RHEA:90; "
            "CATALYTIC ACTIVITY: Reaction=C; Xref=Rhea:RHEA:45, Rhea:RHEA:46; EC=1.2.3.4;")
    assert list(_activities(text)) == [("10", "1.2.3.4"), ("90", "")]


def test_full_equation_checks_both_sides_scope_donor_and_topology():
    graphs = dict(a="CCCO", b="CCC=O", c="O=O", d="OO")
    terms = [("a", 0, "-1"), ("b", 0, "1"), ("c", 0, "-1"), ("d", 0, "1")]

    def check(data, slots=terms):
        return _match(slots, data, {("O=O", -1), ("OO", 1)}, {-1: "*CO", 1: "*C=O"},
                      {-1: "a primary alcohol", 1: "an aldehyde"}, carbon_range=(3, 16))

    assert check(graphs)["fragment"] == "*CC"
    assert not check(dict(graphs, b="CCCC=O"))
    assert not check(dict(graphs, a="CCO", b="CC=O"))
    assert not check(dict(graphs, c="O"))
    assert not check(graphs, terms[:-1])
    assert not check(graphs, terms[:-1] + [("d", 1, "1")])
    assert not check(graphs, terms[:-1] + [("d", 0, "2")])


def test_conflicts_are_not_solved_by_majority_vote():
    def decision(*labels):
        claims = [(label, "r7_family", "x", {}) for label in labels]
        return _decision("R", "metabolic", claims, Counter(), lambda raw: (raw, "current"))

    assert decision("1.1.1.1", "1.1.1.1", "1.1.1.2") == ("conflicting_whole_equation_claims", [])
    assert decision("7.1.1.1") == ("scope_conflict", [])


def test_model_link_alone_cannot_establish_enzyme_class():
    terms = [("a", 0, "-1"), ("b", 0, "1")]
    graphs = {"a": "CCO", "b": "COC"}
    site = ("c", "C2H6O", "0")
    molecules = {("m", "a"): (*site, {"ref:a"}), ("m", "b"): (*site, {"ref:b"})}
    joins = {("m", "a"): {"a"}, ("m", "b"): {"b"}}
    spec = {m: ("C2H6O", 0) for m in graphs}

    def replay(identity):
        return _model_proof("m", [("a", -1), ("b", 1)], terms, molecules, joins,
                            spec, graphs, identity, "previous_accepted_reference_link")

    assert not replay({"ref:a": "CCO"})
    assert not replay({"ref:a": "CCO", "ref:b": "CCO"})
    assert replay({"ref:a": "CCO", "ref:b": "COC"})
    record = dict(status="Approved", issue="", transport=False, id="demo",
                  terms=[["X", 0, "-1"], ["Y", 0, "1"]])
    molecules = {"X": ("CCO", {}), "Y": ("COC", {})}
    assert _authority(terms, graphs, record, molecules)
    assert not _authority(terms, graphs, dict(record, transport=True), molecules)
    assert not _authority(terms, graphs, record, dict(molecules, Y=("CO", {})))
