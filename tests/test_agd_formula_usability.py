"""The model gate, chemistry and EC lookup are independent decisions."""

from fractions import Fraction

import pytest

from src.agd_formula_usability import _Form, _chemistry, _gate, _lookup


def test_same_metabolite_cancels_only_in_the_same_compartment():
    forms = {"m": _Form("m", {"C": 1}, 1, None, "missing_smiles")}
    q = Fraction(1, 3)
    assert _chemistry([("m", 0, -q), ("m", 0, q)], forms, 1)[0] == "同位点净零"
    assert _chemistry([("m", 0, -q), ("m", 1, q)], forms, 2)[0] == "守恒"
    assert _chemistry([("m", 0, -q), ("m", 1, 2*q)], forms, 2)[:2] == (
        "元素与电荷不平", {"C": "1/3", "charge": "1/3"})


def test_missing_values_do_not_become_computed_differences():
    available = _Form("m", {"O": 1}, 0, "O", "ok")
    terms = [("m", 0, -1), ("n", 0, 1)]
    unknown = _Form("n", None, None, None, "missing_composition")
    assert _chemistry(terms, {"m": available, "n": unknown}, 1) == ("缺组成", {}, {"n"}, {"n"})
    partial = _Form("n", {"H": 1, "O": 1}, None, None, "missing_composition")
    assert _chemistry(terms, {"m": available, "n": partial}, 1) == ("电荷未知", {"H": "1"}, set(), {"n"})


def test_derived_annotation_is_never_an_open_index_hit():
    inherited = {"1.2.3.4"}
    gate = _gate("守恒", True, True, True, "metabolic")
    assert gate == "仅注释：衍生式"
    assert _lookup(gate, inherited, inherited, set(), True, False) == gate
    with pytest.raises(ValueError, match="frozen EC index"):
        _lookup(gate, inherited, inherited, {("1.2.3.4", "agd")}, True, False)


def test_native_ec_is_not_required_for_an_independent_index_hit():
    hit = {("1.2.3.4", "rhea_subclass")}
    assert _lookup("开放代谢", set(), set(), hit, True, False) == "可检索：扩展补充EC"
    assert _lookup("开放代谢", set(), set(), set(), True, False) == "无本式EC且索引未补充"
