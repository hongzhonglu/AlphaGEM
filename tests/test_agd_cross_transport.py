"""Adversarial controls for the relative-role and current-activity decisions."""
from fractions import Fraction

from src.agd_cross_transport import _oriented, _ROLES, _scope_decision, _transport_scope, _warning
from src.agd_formula_join import signature


def test_orientation_never_inferred_from_an_exchangeable_compartment_hash():
    graphs = {"cargo": ("C",), "water": ("O",), "proton": ("[H+]",)}
    source = [("cargo", "In", "-1"), ("cargo", "Out", "1"),
              ("water", "unassigned", "-1"), ("proton", "unassigned", "1")]
    forward = _oriented(source, graphs, _ROLES)
    opposite = _oriented(source, graphs, dict(_ROLES, In=1, Out=0))
    assert signature(forward) == signature(opposite)
    assert forward != opposite
    assert ("O", 2, Fraction(-1)) in forward
    assert _oriented(source, graphs, {"In": 0, "Out": 1}) is None
    assert forward != _oriented(source, graphs, dict(_ROLES, unassigned=0))


def test_unrelated_negatives_do_not_negate_cargo_but_any_added_veto_still_blocks():
    note = "Does not undergo phosphorylation during the transport process."
    assert _warning(note, []) == "phosphorylation_mechanism"
    assert _warning(note + " Cannot transport X.", []) == "unresolved_adverse_note"
    negative = ("This enzyme transports Cu(+) or Ag(+), and cannot transport the divalent ions, "
                "contrary to EC 7.2.2.9, which mainly transports the divalent copper ion.")
    assert _warning(negative, [("Cu(+)", 1)]) == "excludes_other_valence"
    for cargo in [[("Cu(+)", 2)], [("Cu(2+)", 2)], [("X(+)", 1)], []]:
        assert _warning(negative, cargo) == "unresolved_adverse_note"
    info = dict(clauses=["same"], source_scope=dict(veto=None), warnings=[dict(kind="unresolved_adverse_note")])
    assert _scope_decision(dict(equation="same"), "7.2.2.8", info) == "unresolved_adverse_note"


def test_ec_must_be_on_same_activity_without_competing_ec():
    source = dict(equation="exact")
    record = dict(equation="exact", labels=["7.1.1.1"])
    info = dict(warnings=[], clauses=["generic"], source_scope=dict(veto=None), two_site_witnesses=[], swiss=[record])
    assert _scope_decision(source, "7.1.1.1", info) == "same_activity_ec"
    for conflicting in [dict(record, labels=["7.1.1.2"]), dict(record, equation="wrong")]:
        assert _scope_decision(source, "7.1.1.1", dict(info, swiss=[record, conflicting])) == "conflicting_activity"
    info["swiss"] = [dict(record, labels=[])]
    assert _scope_decision(source, "7.1.1.1", info) == "missing_independent_activity"


def test_explicit_cargo_fallback_needs_both_complete_two_site_originals():
    pair = [dict(source=s, child="shared") for s in ["BiGG", "MetaCyc"]]
    info = dict(warnings=[], clauses=["generic"], source_scope=dict(veto=None), swiss=[], two_site_witnesses=pair,
                notes="The enzyme imports X preferentially.",
                participants=[dict(name="X", signed_coefficient="-1", location="Out"),
                              dict(name="X", signed_coefficient="1", location="In")])
    source = dict(equation="exact")
    assert _scope_decision(source, "7.6.2.11", info) == "joint_named_cargo"
    assert _scope_decision(source, "7.6.2.11", dict(info, notes="The enzyme exports X preferentially.")) == (
        "no_explicit_cargo_scope")
    for incomplete in [pair[:1], pair[1:], [pair[0], dict(pair[1], child="other")]]:
        result = _scope_decision(source, "7.6.2.11", dict(info, two_site_witnesses=incomplete))
        assert result == "missing_independent_activity"


def _hydrolysis(cargo="X"):
    def term(accession, amount, location=""):
        return dict(accession=accession, signed_coefficient=str(amount), location=location)

    return [term("CHEBI:30616", -1), term("CHEBI:15377", -1), term("CHEBI:456216", 1),
            term("CHEBI:43474", 1), term("CHEBI:15378", 1),
            term(cargo, -1, "In"), term(cargo, 1, "Out")]


def test_first_party_main_clause_does_not_override_atp_role_conflict():
    terms = _hydrolysis()
    reverse = [dict(p, signed_coefficient=str(-int(p["signed_coefficient"]))) for p in terms]
    for row in (terms, reverse):
        scope = _transport_scope(row, "", "The enzyme mediates the import of X into the cell.")
        assert scope["comparison"] == "conflict"
        info = dict(source_scope=scope, warnings=[], clauses=["same"])
        assert _scope_decision(dict(equation="same"), "7.3.2.6", info) == "atp_hydrolysis_role_conflict"
        assert _transport_scope(row, "X-exporting transporter", "")["comparison"] == "consistent"
        assert _transport_scope(row, "", "It forms an X efflux pump.")["comparison"] == "consistent"
        assert _transport_scope(row, "", "It mediates uptake.")["comparison"] == "conflict"


def test_identity_uncertainty_vetoes_a_named_cargo_even_with_matching_equation():
    terms = _hydrolysis()
    for note in ["The identity of the X species transported has not been conclusively established.",
                 "The transported chemical form is unknown.", "The substrate remains undetermined."]:
        scope = _transport_scope(terms, "X-exporting transporter", note)
        assert scope["comparison"] == "consistent"
        info = dict(source_scope=scope, warnings=[], clauses=["same"])
        assert _scope_decision(dict(equation="same"), "7.2.2.11", info) == "unconfirmed_cargo_identity"
    assert _transport_scope(terms, "", "The probable stoichiometry is one ion.")["veto"] is None


def test_exchange_and_nonhydrolytic_roles_are_not_single_atp_cargo():
    terms = _hydrolysis()
    other = [dict(p, accession="Y", signed_coefficient=str(-int(p["signed_coefficient"])))
             for p in terms if p["location"]]
    exchange = _transport_scope(terms + other, "", "It couples efflux of X to influx of Y.")
    assert exchange["comparison"] == "multiple_cargo" and not exchange["veto"]
    assert _transport_scope(terms[-2:], "", "It imports X.")["comparison"] == "no_atp_hydrolysis"
    assert _transport_scope(terms, "", "It is important for X.")["comparison"] == "no_explicit_term"
    assert _transport_scope(terms, "", "It imports or exports X.")["veto"] == "ambiguous_transport_terms"
