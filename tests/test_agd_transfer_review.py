"""Do not confuse a transfer, an incompatible structure and a documented exception."""
from src.agd_discrepancy_resolution import _verdict
from src.agd_transfer_review import _extent, _only


def test_cache_cannot_promote_a_transfer_to_independent_evidence():
    records = [("own", "x", "1.1.1.1", "transferred"),
               ("frozen", "x:enzyme_transfer", "1.1.1.2", "current")]
    assert _only(records)
    assert not _only(records + [("source_exact", "Rhea:y", "1.1.1.2", "current")])


def test_all_clauses_must_be_resolved_before_comparing_a_transfer():
    check = dict(comparison="ca_equation_mismatch", clause="a", unresolved=[])
    assert _extent([check], {"a", "b"}) == "incomplete_mismatch"
    assert _extent([dict(check, unresolved=["X"])], {"a"}) == "incomplete_mismatch"
    assert _extent([check], {"a"}) == "complete_mismatch"


def test_stereochemical_opposition_needs_independent_replay_and_no_positive_witness():
    proof = dict(transfer_only=True, previous_decision="different_principal_equation",
                 extent="complete_mismatch", checks=[dict(source="A", opposition="opposite_stereochemistry")])
    assert _verdict(None, proof)[1] == "retain"
    proof["independent_review"] = {"stereo_only": ["A"]}
    assert _verdict(None, proof)[1] == "conflict"
    proof["independent_review"]["exact_current_matches"] = ["B"]
    assert _verdict(None, proof)[1] == "retain"


def test_unverified_does_not_assert_an_activity_is_impossible():
    assert _verdict(("current_unconfirmed", {"annotation_present": True}), {})[1] == "unverified"
    assert _verdict(("in_vitro_substitution", {"annotation_present": True}), {})[1] == "retain"
    assert _verdict(("outside_source_range", {"annotation_present": False}), {})[1] == "no_link"
