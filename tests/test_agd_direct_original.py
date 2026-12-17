"""A direct cross-reference alone never suffices to fill a generic slot."""
from fractions import Fraction

from src.agd_direct_original import _align, _substitution


def test_signed_ratio_applies_to_all_terms_including_the_missing_one():
    source = dict(a=-1, b=-2, generic=1)
    target = dict(a=2, b=4, specific=-2)
    assert _align(source, target, "generic") == ("specific", Fraction(-2))
    assert _align(source, dict(target, specific=2), "generic") is None
    assert _align(source, dict(target, b=3), "generic") is None
    assert _align(source, dict(a=2, c=4, specific=-2), "generic") is None
    assert _align(source, dict(target, another=-1), "generic") is None
    assert _align(dict(b=-1, generic=1), dict(b=1, specific=-1), "generic") is None


def test_named_class_and_stereospecific_cut_are_both_required():
    original = ("ester", "C2H3FO2R2", "0", "*OC[C@@H](F)O*")
    parents = {"CHEBI:2": {"CHEBI:1"}}
    concrete = "CC(=O)OC[C@@H](F)O"

    def check(name="1-ester", graph=concrete, hierarchy=parents, scaffold=original[3]):
        return _substitution(original, {"1"}, dict(name=name, accession="CHEBI:2"),
                             graph, hierarchy, {"CHEBI:1": scaffold})

    status, proof = check()
    assert status == "ok"
    assert {fragment[0] for fragment in proof["fragments"]} == {"*[H]", "*C(C)=O"}
    assert check(graph=concrete.replace("@@", "@"))[0] == "no_unique_scaffold_cut"
    assert check(scaffold=original[3].replace("@@", "@"))[0] == "no_unique_verified_class"
    assert check(hierarchy={})[0] == "no_unique_verified_class"
    assert check(name="1-other")[0] == "name_or_position_conflict"
    original = ("2-ester", *original[1:])
    assert check()[0] == "name_or_position_conflict"
