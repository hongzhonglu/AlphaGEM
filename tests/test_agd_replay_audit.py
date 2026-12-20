"""R11 archive checks: identities, repeated copies, and local stereochemistry."""
import json

import pytest

from src.agd_ionic_assignments import _signature
from src.agd_replay_audit import _check, _link_records, _origin_records, _Totals
from src.agd_replay_descriptors import conflict


def test_one_repeated_solute_is_counted_as_one_affected_link():
    g = "N[C@H](CS)C(=O)O"
    molecules = {"a": ("L-cysteine", g), "b": ("cysteine", g)}
    parent = [["a", 0, "-2"], ["a", 1, "2"]]
    child = [["b", 0, "-1"], ["b", 1, "1"]]
    proof = dict(scale="-1/2", sites={"0": 1, "1": 0},
                 slots=[dict(mid=m, target="b", role=k, coefficient=q, evidence={"identical": True})
                        for m, k, q in parent])
    issues = _check(molecules, _link_records(parent, child, proof, molecules))
    assert [(r["role"], r["coefficient"]) for r in issues] == [(0, "-2"), (1, "2")]
    totals = _Totals()
    assert json.loads(totals.record("p", issues)) == issues
    assert totals.counts()["reasons"] == {"amino_acid_series_conflict": 1}
    assert totals.counts()["affected_molecules"] == 1
    assert totals.record("next", []) == ""
    with pytest.raises(ValueError, match="participant"):
        list(_link_records(parent, child, dict(proof, slots=proof["slots"][:1]), molecules))
    with pytest.raises(ValueError, match="participant"):
        list(_link_records(parent, child, dict(proof, scale="1/2"), molecules))


def test_record_uses_source_names_and_child_names_at_their_own_protonation():
    old, projected, final = "CC(O)C(=O)O", "C[C@H](O)C(=O)O", "C[C@H](O)C(=O)[O-]"
    molecules = {"a": ("(R)-acid", old), "b": ("(S)-acid", final), "h": ("proton", "[H+]")}
    parent = [["a", 0, "-1"]]
    child = [["b", 0, "-1"], ["h", 0, "-1"]]
    proof = dict(scale="1", sites={"0": 0}, slots=[
        dict(mid="a", target="b", role=0, coefficient="-1",
             evidence=dict(source=old, target=final, projected=projected))])
    issues = _check(molecules, _link_records(parent, child, proof, molecules))
    assert len(issues) == 1
    assert issues[0]["scope"] == "parent_projection"
    assert issues[0]["graph"] == projected
    assert issues[0]["reason"] == "absolute_descriptor_conflict"


def test_assignment_scope_does_not_silently_follow_a_duplicate_signature():
    slots = [["a", 0, "-1", "CCO"], ["a", 1, "1", "CCO"]]
    uid = _signature(slots)[0]
    parent = json.dumps([slot[:3] for slot in slots])
    assert len(list(_origin_records(json.dumps(slots), parent, uid))) == 2
    with pytest.raises(ValueError, match="parent"):
        _origin_records(json.dumps(slots), json.dumps([["a", 1, "1"], ["a", 0, "-1"]]), uid)
    with pytest.raises(ValueError, match="assignment"):
        _origin_records(json.dumps(slots).replace("CCO", "COC"), parent, uid)


def test_two_anchorable_glycerol_arms_or_two_acid_ends_cannot_be_numbered_by_iteration():
    graph = "CC(=O)OC[C@H](O)COP(=O)([O-])OC[C@H](O)COC(C)=O"
    assert not conflict("1-acyl-sn-glycero-3-phosphoglycerol", graph, graph)
    diene = r"O=C(O)/C=C/C=C\C(=O)O"
    assert not conflict("(2E,4Z)-hexadienedioic acid", "", diene)
    assert not conflict("(2Z,4E)-hexadienedioic acid", "", diene)
    assert conflict("(2E,4E)-hexadienedioic acid", "", diene)
