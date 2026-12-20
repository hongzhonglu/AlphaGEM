"""A direct edge is not evidence for a changed signed reaction or isomer."""
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src.agd_parent_evidence import _compare, _neutral, _redox, _OX, _RED


def _mol(g, q, mid):
    m = Chem.MolFromSmiles(g)
    return dict(mid=mid, parent_mid=mid, graph=Chem.MolToSmiles(m), charge=Chem.GetFormalCharge(m),
                formula=CalcMolFormula(m).split("-")[0].split("+")[0], q=q, evidence={})


def _pair():
    ox = _mol("COC1=C([O-])C(=O)C(C)=C([C@H](F)C)C1=O", "-1", "POLYMER:1")
    red = _mol("COc1c(O)c(O)c(C)c([C@H](F)C)c1O", "1", "POLYMER:2")
    h = _mol("[H+]", "-2", "proton")
    shape = dict(protons="-1", fixed={}, generic={"q": dict(graph=_OX, q="-1"),
                                                 "qH2": dict(graph=_RED, q="1")})
    return ox, red, h, shape


def test_ring_oxygen_must_be_reversible_and_account_for_source_protons():
    ox, red, h, shape = _pair()
    verdict, proof = _compare([ox, red, h], shape, 1)
    assert verdict == "verified"
    assert proof["forward_h"] == "-1" and proof["reverse_h"] == "-2"
    edit = proof["oxidized"]
    assert edit["forward"][0][2:] == ["O", 1] and edit["reverse"][0][2:] == ["O", -1]
    assert _compare([ox, red, dict(h, q="-1")], shape, 1)[0] == "proton_coupling_conflict"
    assert not _neutral(_mol("[O-]CC1=CC=CC=C1", "-1", "side_chain"))


def test_unchanged_formula_does_not_allow_a_stereo_or_substitution_change():
    ox, red, _, _ = _pair()
    assert _redox(ox, red)
    wrong = _mol("COc1c(O)c(O)c(C)c([C@@H](F)C)c1O", "1", "POLYMER:2")
    assert wrong["formula"] == red["formula"] and not _redox(ox, wrong)
    wrong = _mol("COc1c(O)c(O)c([C@H](F)C)c(C)c1O", "1", "POLYMER:2")
    assert wrong["formula"] == red["formula"] and not _redox(ox, wrong)


def test_no_length_change_or_partial_sign_reversal():
    ox, red, h, shape = _pair()
    shifted = dict(red, evidence={"index_offset": 1})
    assert _compare([ox, shifted, h], shape, 1)[0] == "different_counter_or_multiplicity"
    assert _compare([ox, dict(red, q="-1"), h], shape, 1)[0] != "verified"
    flipped = [dict(t, q=str(-int(t["q"]))) for t in [ox, red, h]]
    assert _compare(flipped, shape, -1)[0] == "verified"
    assert _compare([ox, red, h], dict(shape, fixed={"extra": "1"}), 1)[0] != "verified"


def test_subclass_does_not_override_prior_evidence_or_vote_twice():
    from src.agd_parent_resolution import _classify

    ctx = (set(), {"ec": {"earlier"}}, {"r": {"ancestor"}}, {})
    data = dict(source_ec=[], chemical_check="verified", parent="p", chemical_key="k",
                direction_links=range(4), current_clauses=["ec"], current_ec=["ec"],
                proof=dict(redox_replay="both_directions", forward_h="-1", parent_h="-1",
                           reverse_h="-2", child_h="-2"))
    trial = dict(n=5, chemical_key="k", related_by=["earlier", "unrelated"])
    reason, evidence = _classify("r", "ec", data, ctx, trial)
    assert reason == "represented_ion" and evidence["represented_by"] == ["earlier"]
    assert _classify("r", "ec", dict(data, source_ec=["other"]), ctx, trial)[0].startswith("explicit_child")
    ctx[3]["ancestor", "ec"] = {"conflict"}
    assert _classify("r", "ec", data, ctx, trial)[0] == "prior_counterevidence"
    ctx[0].add(("r", "ec"))
    assert _classify("r", "ec", data, ctx, trial)[0] == "prior_link"
