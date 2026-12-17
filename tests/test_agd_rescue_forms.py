"""Graph, role and scope guards for native AGD alternative equations."""

from fractions import Fraction

from src.agd_rescue_forms import (
    _class_guard, _fixed_stereo, _match, _narrow, _no_ec_metabolic, _replay_balance, _shuttle,
    _scope_context, _upstream,
)


def _row(slot, graph, q, name, role=0):
    return dict(slot=slot, metabolite_id=name, generic=True, graph=graph, role=role,
                coefficient=str(q), source_name=name, compound_id=name)


def test_protonation_can_narrow_unknown_but_never_override_stated_stereo():
    child = "*[C@H](F)C(=O)[O-]"
    proof = _narrow("*C(F)C(=O)O", child)
    assert proof["proton_edits"][0][-1] == -1
    assert _narrow("*[C@@H](F)C(=O)O", child) is None
    assert _narrow("*/C=C/C(=O)O", "*/C=C\\C(=O)[O-]") is None
    assert _narrow("*[NH3+]", "*[NH-]") is None


def test_methylene_boundary_replays_one_exact_tail_but_not_a_different_substrate():
    source = [_row(0, "*O", -1, "Alcohol"), _row(1, "*C=O", 1, "RCHO")]
    # The caller independently validates the entire native equation. Here we
    # isolate its variable slots and the original class/fragment checks.
    products = [(0, "ethanol", 0, Fraction(1), "CCO"), (1, "ethanal", 0, Fraction(-1), "CC=O")]
    error, witness = _match(source, products)
    assert not error and witness["signed_scale"] == "-1"
    assert witness["methylene_in_R_slot"] == 0 and witness["common_tail"] == "*C"
    wrong = [(0, "propanol", 0, Fraction(1), "CCCO"), products[1]]
    assert _match(source, wrong)[1] is None
    wrong = [(0, "phenol", 0, Fraction(1), "Oc1ccccc1"), products[1]]
    assert _match(source, wrong)[0] == "scope_not_alcohol"


def test_accepted_substructure_must_also_fit_class_and_chain_length():
    assert _class_guard("Alditol", "OCC(O)CO", ()) == ""
    assert _class_guard("Alditol", "CC(O)CO", ()) == "scope_not_polyhydroxylated"
    assert _class_guard("Alditol", "OCC(O)COP(=O)(O)O", ()) == "scope_not_open_chain_sugar"
    acyl_coa = ("CCCCCCCC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])OP(=O)([O-])"
                "OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]")
    assert _class_guard("C26-CoA", acyl_coa, ()) == "scope_explicit_acyl_length"
    assert _class_guard("Short-chain acyl-CoA", acyl_coa, ()) == "scope_not_short_chain_acyl"
    assert _class_guard("C8-CoA", acyl_coa, ()) == ""


def test_transport_rejects_changed_cargo_and_distinguishes_proton_symport():
    source = [_row(0, "*C(O)CO", -1, "Alditol", 0), _row(1, "*C(O)CO", 1, "Alditol", 1)]
    assert _shuttle(source)
    native = [(0, "glycerol", 0, Fraction(1), "OCC(O)CO"),
              (1, "glycerol", 1, Fraction(-1), "OCC(O)CO")]
    assert _match(source, native)[1] is not None
    changed = [native[0], (1, "erythritol", 1, Fraction(-1), "OC[C@@H](O)[C@H](O)CO")]
    assert _match(source, changed)[1] is None
    symport = native + [(2, "proton", 0, Fraction(1), "[H+]"), (3, "proton", 1, Fraction(-1), "[H+]")]
    assert _match(source, symport)[0] == "different_transmembrane_protons"
    assert not _shuttle([source[0], dict(source[1], role=0)])
    assert not _shuttle([source[0], dict(source[1], compound_id="different")])
    assert not _shuttle([dict(row, source_name="unspecified") for row in source])


def test_single_stereo_specialization_is_not_a_license_to_change_identity():
    graph = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"
    child = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
    proof = _fixed_stereo("D-glucose", graph, child, "C6H12O6", "0")
    assert proof["specialized_source"] == child
    assert not _fixed_stereo("alpha-D-glucose", graph, child, "C6H12O6", "0")
    assert not _fixed_stereo("D-glucose", graph, child, "C5H12O6", "0")
    wrong = child.replace("OC[C@H]", "OC[C@@H]")
    assert not _fixed_stereo("D-glucose", graph, wrong, "C6H12O6", "0")
    assert not _fixed_stereo("alanine", "CC(N)C(=O)O", "C[C@H](N)C(=O)O", "C3H7NO2", "0")


def test_no_ec_cannot_exchange_cosubstrates_or_relabel_a_protein():
    rows = [dict(_row(0, "*O", -1, "Alcohol"), formula="HOR", charge=0),
            dict(_row(1, "*O", 1, "Alcohol B"), formula="HOR", charge=0)]
    assert _no_ec_metabolic(rows, {})[0] == "no_fixed_anchor"
    water = dict(_row(2, "O", -1, "Water"), generic=False, formula="H2O", charge=0)
    assert _no_ec_metabolic(rows + [water], {})[0] == "no_EC_source_not_balanced"
    assert _class_guard("ETF-Oxidized", "CC", ()) == "scope_unverified_macromolecular_context"
    assert _class_guard("N-(fatty acyl)-amino acid", "CC", [("*C[NH3+]",)]) == "scope_no_fatty_acyl_chain"
    assert _class_guard("(9Z-octadecenoyl)-glycerol", "CCCC(=O)OCC(O)CO", ()) == "scope_missing_named_oleoyl"


def test_source_charge_replay_rejects_unexplained_proton_and_methylene_changes():
    source = [dict(slot=0, coefficient="-1", formula="C2H4O2", charge=0),
              dict(slot=1, coefficient="1", formula="C2H3O2", charge=-1)]
    proof = dict(slots=[], proton_change={0: "1"})
    assert _replay_balance(source, proof) == {}
    assert _replay_balance(source, dict(proof, proton_change={})) == {"H": "-1", "charge": "-1"}
    assert _replay_balance(source, dict(proof, methylene_in_R_slot=0)) == {"H": "-2", "C": "-1"}


def test_external_class_can_restrict_but_never_override_the_original_template():
    record = dict(source_id="seed")
    assert _upstream(record, [], ({}, {}, {}, {}, {}), True)[0] == "no_EC_requires_independent_class"
    ambiguous = ({"seed": {"a", "b"}}, {"a": {"master_id": "A"}, "b": {"master_id": "B"}}, {}, {}, {})
    assert _upstream(record, [], ambiguous, True)[0] == "ambiguous_upstream_alias"
    term = dict(compound="acid", child_graph="O=C([O-])c1ccccc1", sites=[("*c1ccccc1", 6, "", ())])
    context = dict(equation="a fatty acid", check=dict(generic_context={"acid": {"family_name": "a fatty acid"}}))
    assert _scope_context("", context, dict(slots=[term])) == "upstream_not_fatty_acyl"
    assert _class_guard("HYDROXY-ACYL-COA", "CC", [("*CCCCC",)]) == "scope_missing_hydroxy_acyl"
    assert _class_guard("glycopeptide", "OCC(O)CO", ()) == "scope_missing_peptide_backbone"
