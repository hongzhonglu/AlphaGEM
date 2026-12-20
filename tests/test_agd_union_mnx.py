"""Only source evidence, no inferred ECs, topology, direction or composition."""
import pytest

from src.agd_union_mnx import _mnx_record, _refs, _rhea_compound, _rhea_record


def test_mnx_preserves_spelling_and_distinguishes_pmf():
    links = {"biggR:R_R_group", "bigg.reaction:R_group", "vmhR:R_raw", "sabiorkR:41"}
    assert _refs(links) == {"BiGG": ["R_group"], "VMH": ["R_raw"], "SABIO-RK": ["41"]}
    row = _mnx_record("id", "1 MNXM01@a = 1 MNXM1@a", "sabiorkR:41",
                      "1.2.3.4;1.2.3.-;3.A.1.1;1.2.3.4", "B", "", links)
    assert row["ec"] == ["1.2.3.4"]
    assert row["issue"] == "proton_motive_force"
    assert set(row["raw_refs"]) == links
    assert row["terms"] == [["MNXM01", "a", "-1"], ["MNXM1", "a", "1"]]


def _source():
    return dict(master_id="1", equation="A(out) = A(in)", ec=["1.1.1.1", "1.1.1.n1"],
                source_transport=True, transport_location_unassigned=0, known_source_locations=["In", "Out"],
                participants=[dict(accession="A", location="Out", side="left", signed_coefficient="-1",
                                   coefficient="1"),
                              dict(accession="A", location="In", side="right", signed_coefficient="1",
                                   coefficient="1")],
                direction_aliases=["1", "2", "3", "4"], rhea_status="Approved",
                source_parse_issues=[], recommended_disposition="transport_review", source_balance=True,
                balance_state="balanced", replacement_links=[], pmids=[])


def test_directional_refs_do_not_create_extra_chemical_or_ec_assignments():
    row = _source()
    child = _rhea_record(row, {"4": {"http://identifiers.org/kegg.reaction/R00022"},
                               "3": {"http://identifiers.org/biocyc/ECOCYC:X"}})
    assert child["id"] == "1" and child["ec"] == ["1.1.1.1"]
    assert child["refs"] == {"KEGG": ["R00022"]}
    assert child["terms"] == [["A", "Out", "-1"], ["A", "In", "1"]]
    row["transport_location_unassigned"] = 1
    row["participants"][0]["location"] = ""
    assert _rhea_record(row, {})["issue"] == "unresolved_transport_roles"


def test_symbolic_stoichiometry_never_leaves_a_partial_numeric_equation():
    row = _source()
    row["participants"][0].update(coefficient="N+1", signed_coefficient=None)
    item = _rhea_record(row, {})
    assert item["terms"] == [] and item["issue"] == "symbolic_coefficient"
    assert item["source_terms"] == [["A", "Out", "-(N+1)"], ["A", "In", "1"]]
    row["participants"][0].update(coefficient="2", signed_coefficient="2")
    with pytest.raises(ValueError, match="signed"):
        _rhea_record(row, {})


def test_chebi_conflicting_graph_or_charge_is_not_a_structural_mapping():
    p = dict(accession="CHEBI:1", name="ion", charge="1", formula="H", inchikey="one")
    entry = ("ChEBI", "CHEBI:1", "ion", "H", "+1", "[H+]", "one", "")
    assert _rhea_compound(p, {"CHEBI:1": entry})["charge"] == 1
    for changes in (dict(inchikey="other"), dict(charge="-1"), dict(formula="H2")):
        with pytest.raises(ValueError, match="participant conflict"):
            _rhea_compound({**p, **changes}, {"CHEBI:1": entry})
