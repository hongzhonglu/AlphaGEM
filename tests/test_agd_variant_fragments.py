"""Cross-checks of disconnected source chemistry without inferring a flux."""

from fractions import Fraction
import json

from src.agd_formula_join import signature
from src.agd_union_catalogue import _encode_key
from src.agd_variant_fragments import _crosscheck, _inspect


def test_component_inventory_preserves_hydrates_and_multiplicity():
    strict = {"O": ["water"], "[Na+]": ["sodium"], "[Cl-]": ["chloride"]}
    code, proof = _inspect("disconnected", "[Na+].[Cl-].O.O", "ClH4NaO2", 0, strict)
    assert code == "all_components_verified"
    assert [p["matched_ids"] for p in proof["components"]] == [
        ["sodium"], ["chloride"], ["water"], ["water"]]
    assert _inspect("disconnected", "[Na+].[Cl-]", "ClNa", 0, {})[0] == "component_missing_from_r7"
    code, proof = _inspect("disconnected", "[Na+].[Cl-].O", "ClNa", 0, strict)
    assert code == "representative_composition_conflict"
    assert proof["graph_minus_registered"] == {"O": 1, "H": 2}


def test_label_removal_cannot_invent_stereo_or_repair_radicals():
    code, proof = _inspect("isotope_map_or_radical", "C[CH:7](F)Cl", "C2H4ClF", 0, {})
    assert code == "atom_map_only:unspecified_stereo"
    assert proof["problem_atoms"][0]["atom_map"] == 7
    assert _inspect("isotope_map_or_radical", "[N]=O", "NO", 0, {})[0] == "radical_or_metal_spin"
    code, proof = _inspect("formula_mismatch", "S", "S", 0, {})
    assert code == "representative_composition_conflict"
    assert proof["graph_minus_registered"] == {"H": 2}


def test_coincidence_requires_all_ions_and_a_single_compartment_bijection():
    graphs = {"na": "[Na+]", "cl": "[Cl-]"}
    parts = {"salt": _inspect("disconnected", "[Cl-].[Na+]", "ClNa", 0,
                             {g: [m] for m, g in graphs.items()})}
    formulas = {"salt": ("ClNa", 0), "cl": ("Cl", -1), "na": ("Na", 1)}
    source = [["salt", 0, "-1/2"], ["salt", 1, "1/2"]]
    native = [[m, role, q] for m in graphs for role, q in [(0, "1"), (1, "-1")]]
    sig = signature([(graphs[m], role, Fraction(q)) for m, role, q in native])
    key = _encode_key(sig)

    def check(lookup):
        return _crosscheck(source, "transport", parts, formulas, graphs, lookup)

    assert check({})[:2] == ("no_independent_strict_equation", None)
    partial = {key: ("ion", "transport", json.dumps(native[:2]))}
    assert check(partial)[:2] == ("target_equation_conflict", None)
    code, target, detail = check({key: ("both", "transport", json.dumps(native))})
    assert (code, target) == ("independent_exact_equation", "both")
    assert not detail["annotation_transfer"]
    assert {m["target_over_projection"] for m in detail["alignments"]} == {"-2", "2"}


def test_decomposition_into_exactly_its_components_is_not_a_reaction():
    graphs = {"ion": "[NH4+]", "water": "O"}
    parts = {"salt": _inspect("disconnected", "O.[NH4+]", "H6NO", 1, {g: [m] for m, g in graphs.items()})}
    formulas = {"salt": ("H6NO", 1), "ion": ("H4N", 1), "water": ("H2O", 0)}
    terms = [["salt", 0, "-1"], ["ion", 0, "1"], ["water", 0, "1"]]
    code, target, detail = _crosscheck(terms, "metabolic", parts, formulas, graphs, {})
    assert code == "collapsed_or_lost_compartment" and target is None
    assert detail["projection"] == []
    assert len(detail["merges"]) == 2
    assert all(r["net"] == "0" for r in detail["merges"])
