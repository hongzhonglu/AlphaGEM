"""KEGG class / hierarchy controls on synthetic records, with no web access."""
import pytest

from src import agd_clause_class as classes


EC = "2.3.4.5"


def _paths(code):
    return [["br08201", "2.", "2.3", "2.3.4", EC, code]]


def test_other_is_not_a_member_of_a_previous_hierarchy():
    row = dict(REACTION="donor = product [RN:R00001]", ALL_REAC="R00001 > R00002; (other) R00003")
    result = classes._classify("R00003", EC, row, _paths("R00003"))
    assert result["relation"] == "other"
    assert not result["issue"] and not result["clause"] and result["parent"] is None
    row = dict(REACTION="a family = another family", ALL_REAC="(other) R00003")
    assert classes._classify("R00003", EC, row, _paths("R00003"))["relation"] == "other"


def test_annotated_substep_does_not_transfer_to_unlabelled_overall_reaction():
    row = dict(REACTION="A + B = D (overall reaction); (1a) A = C [RN:R00003]; (1b) B + C = D",
               ALL_REAC="R00003")
    result = classes._classify("R00003", EC, row, _paths("R00003"))
    assert result["relation"] == "direct" and result["role"] == "step"
    assert result["clause"] == "(1a) A = C [RN:R00003]"


def test_alternatives_and_glycan_aliases_are_scoped_to_their_own_clause():
    row = dict(REACTION="(1) A = B [RN:R00001 R00002]; (2) A = C [RN:R00003]",
               ALL_REAC="R00001 R00002(G) R00003")
    result = classes._classify("R00001", EC, row, _paths("R00001"))
    assert result["role"] == "alternative" and not result["issue"]
    assert result["clause"] == "(1) A = B [RN:R00001 R00002]"
    row["ALL_REAC"] = "R00001 R00002(G); (other) R00003"
    assert classes._classify("R00003", EC, row, _paths("R00003"))["issue"] == "reaction_listing_conflict"


def test_child_requires_the_exact_branch_in_both_directions():
    row = dict(REACTION="A = B [RN:R00001]", ALL_REAC="R00001 > R00002")
    raw = """BRITE       Enzymatic reactions [BR:br08201]
             2. Transferases
              2.3.4.5
               R00002  A1 = B1
            IUBMB reaction hierarchy [BR:br08202]
             2. Transferases
              2.3.4.5
               R00001  A = B
                R00002  A1 = B1
COMMENT     An unrelated reference R00001"""
    result = classes._classify("R00002", EC, row, classes._brite(raw))
    assert not result["issue"] and result["relation"] == "child" and result["parent"] == "R00001"
    for changed in (raw.replace("R00001  A", "R00009  A"),
                    raw.replace("                R00002", "               R00002"),
                    raw.replace("br08202", "br00000")):
        assert classes._classify("R00002", EC, row, classes._brite(changed))["issue"]


@pytest.mark.parametrize("listing", ["R00001 R00002 > R00003", "R00001; (other) R00001", "R00001 >"])
def test_ambiguous_or_incomplete_hierarchy_cannot_assert_a_parent(listing):
    with pytest.raises(ValueError, match="ALL_REAC"):
        classes._listing(listing)
