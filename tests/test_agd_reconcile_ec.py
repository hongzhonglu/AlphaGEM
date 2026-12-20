"""R9 EC discrepancies are triaged by independent chemical evidence."""
from fractions import Fraction as F

from src.agd_reconcile_ec import (
    _cohort, _counterpair, _direct, _excluded, _profiles, _stereo_only, _verdict,
)


def test_scope_difference_is_not_negative_evidence_and_split_proofs_do_not_count_twice():
    own = ("own", "r", "1.1.1.1", "current")
    external = ("source_exact", "Rhea:1", "1.1.1.2", "current")
    assert _cohort({("r", "1.1.1.1"): [own, own], ("r", "1.1.1.2"): [external],
                    ("s", "1.1.1.1"): [own]}) == {("r", "1.1.1.1")}
    assert _verdict([], False, [], "no_current_ca") == "no_current_ca"
    assert _verdict([], True, [], "") == "contradicted"
    assert _verdict(["independent"], True, [], "") == "disputed_primary"
    assert _verdict([], True, ["insufficient_graph"], "") == "disputed_primary"
    assert _verdict([], None, [], "", True) == "different_principal_equation"
    assert _verdict(["independent"], None, [], "", True) == "disputed_primary"


def test_require_a_signed_redox_pair_and_respect_alternative_carriers():
    ox, red = "CHEBI:57540", "CHEBI:57945"
    single = [(ox, 0, F(-1))]
    assert not _profiles(single)
    assert not _profiles(single + [(red, 0, F(-1))])
    observed = _profiles(single + [(red, 0, F(1))])
    assert _counterpair({"NADP"}, observed, "")
    assert not _counterpair({"NADP"}, observed, "Also accepts NAD(+).")
    assert not _counterpair({"NADP"}, observed | {"NADP"}, "")
    assert not _counterpair(set(), observed, "")


def test_publisher_equation_and_current_link_must_coincide():
    record = dict(source="KEGG", id="r", ec=["1.2.3.4"], issue="", selected="rest",
                  listed_20261216=True, receipt="archive", ec_evidence=dict(rest=["1.2.3.4"]))
    links = {"r": {"1.2.3.4"}}
    assert _direct("KEGG", "r", record, "1.2.3.4", links, {})
    assert not _direct("KEGG", "r", record, "1.2.3.4", links, {"r": "changed_equation"})
    assert not _direct("KEGG", "r", dict(record, selected="history"), "1.2.3.4", links, {})
    assert not _direct("KEGG", "r", record, "1.2.3.4", {}, {})


def test_signed_stereochemical_opposition_requires_complete_non_mutarotating_column():
    source = {"x": ("C[C@H](O)C(=O)O", "C3H6O3", 0), "y": ("CC(=O)C(=O)O", "C3H4O3", 0)}
    terms = [("x", 0, F(-1)), ("y", 0, F(1))]
    target = dict(source, x=("C[C@@H](O)C(=O)O", "C3H6O3", 0))
    assert _stereo_only(terms, [(m, k, -2*q) for m, k, q in terms], source, target)
    assert not _stereo_only(terms, terms, source, source)
    assert not _stereo_only(terms, terms, source, dict(source, x=("CC(O)C(=O)O", "C3H6O3", 0)))
    alpha = dict(source, x=("O[C@H]1CCCO1", "C4H8O2", 0))
    beta = dict(source, x=("O[C@@H]1CCCO1", "C4H8O2", 0))
    assert not _stereo_only(terms, terms, alpha, beta)
    note = "The enzyme shows no activity with (S)-lactate."
    names = {"(S)-lactate": {"x"}}
    assert _excluded(note, names, source, terms, source)["compound"] == "x"
    assert not _excluded(note, names, source, terms, target)
