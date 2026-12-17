"""Source identity and site checks that a composition-only audit would miss."""

import pytest

from src.agd_formula_trace import _kind, _signed_slots


def test_placeholders_are_not_real_elements_or_blank_literals():
    assert _kind("Rb2RuO4") == _kind("XeF2") == "other"
    assert _kind("C4H6N2O3R2") == "R"
    assert _kind("Fe8S8X") == "X"
    assert _kind("null") == _kind("") == "blank"


def test_same_site_merge_preserves_both_sources_and_distinguishes_transport():
    source = {
        "target": "parent",
        "source_stoichiometry": '-1/2:cpd1:0:"a;b";-0.5:cpd2:0:"B";1:cpd1:3:"a;b"',
        "roles": ["0", "3"],
        "compound_links": {"cpd1": "m", "cpd2": "m"},
        "normalized_terms": [["m", 0, "-1"], ["m", 1, "1"]],
    }
    terms = [(0, "m", 0, "-1"), (1, "m", 1, "1")]
    slots = _signed_slots(source, terms)
    assert slots["m", 0] == [("cpd1", "0", "-1/2"), ("cpd2", "0", "-0.5")]
    assert slots["m", 1] == [("cpd1", "3", "1")]
    # Changing the side leaves global composition unchanged; it must fail.
    source["source_stoichiometry"] = source["source_stoichiometry"].replace("cpd2:0", "cpd2:3")
    with pytest.raises(ValueError, match="equation mismatch"):
        _signed_slots(source, terms)
