"""An ID crosswalk is not permission to substitute an equation or a molecule."""

from src.agd_union_external import _catalogue, _compound, _computed, _entries, _older_issues, _parse


def test_stoichiometry_is_literal_and_transport_roles_do_not_cancel():
    terms, issue = _parse(
        "2 metacycM:NA+@cco:CCO-IN + 1 metacycM:X@cco:CCO-IN <-- "
        "2 metacycM:NA+@cco:CCO-OUT + 1 metacycM:X@cco:CCO-OUT", "xref")
    assert not issue
    assert terms == [["NA+", "cco:CCO-IN", "-2"], ["X", "cco:CCO-IN", "-1"],
                     ["NA+", "cco:CCO-OUT", "2"], ["X", "cco:CCO-OUT", "1"]]
    assert _parse("(3/2) A[0] => (1) B[0]", "history")[0][0][-1] == "-3/2"
    assert _parse("C00001 + C00002 <=> C00001 + C00003", "rest")[1]
    assert _parse("C00001 <=> ", "rest")[1]


def test_direct_variable_polymer_overrides_integer_copy_without_inventing_terms():
    (rid, direct), = _entries(
        "ENTRY       R00001                      Reaction\n"
        "NAME        hydrolase\nEQUATION    C00404 + n C00001 <=> (n+1) C02174\n"
        "ENZYME      3.6.1.10\nDBLINKS     RHEA: 22455\n///\n")
    history = {rid: dict(equation="C00404[0] + C00001[0] <=> (2) C02174[0]", enzymes="3.6.1.10")}
    source, = _catalogue("KEGG", history, {}, {rid: dict(direct, receipt="sample")}, {}, {rid})
    assert source["issue"] == "variable_or_unsupported_term" and not source["terms"]
    assert source["refs"] == {"Rhea": ["22455"]}
    assert source["source_equations"]["history"] == history[rid]["equation"]


def test_conflict_between_stereoisomers_cannot_be_resolved_by_formula():
    acid = dict(smiles="C/C=C/C(=O)O", formula="C4H6O2", charge="10000000",
                inchikey="LDHQCZJRKDOVOX-NSCUHMNNSA-N")
    opposite = dict(smiles="C/C=C\\C(=O)O", formula="C4H6O2", charge="0")
    conflict = _compound("KEGG", "a", {"a": acid}, {"a": opposite}, {})
    assert conflict["origin"] == "competing_structures" and not conflict["smiles"]
    intact = _compound("KEGG", "a", {"a": acid}, {}, {})
    assert intact["charge"] == 0 and intact["smiles"] == acid["smiles"]


def test_historical_unknown_charge_does_not_become_a_molecular_charge():
    h = dict(smiles="", charge="10000000", formula="H", inchikey="GPRLSGONYQIRFK-UHFFFAOYSA-N")
    missing = _compound("MetaCyc", "PROTON", {"PROTON": h}, {}, {})
    assert not missing["smiles"] and missing["charge"] is None
    s = dict(smiles="[H+]", charge="1", formula="H")
    valid = _compound("MetaCyc", "PROTON", {"PROTON": h}, {"PROTON": s}, {})
    assert valid["charge"] == 1 and valid["smiles"] == "[H+]"


def test_refine_only_an_unspecified_site_with_an_exact_second_witness():
    old = "CC=CC(=O)O"
    specified = "C/C=C/C(=O)O"
    f, z, key = _computed(specified)
    history = {"a": dict(smiles=old, formula=f, charge="10000000", inchikey=_computed(old)[2])}
    structures = {"a": dict(smiles=specified, formula=f, charge=str(z))}
    witness = {(key, f, str(z)): [("chebi:test", "MNXMtest", specified)]}
    result = _compound("MetaCyc", "a", history, structures, {}, witness)
    assert result["graph_inchikey"] == key and result["witness"] == "chebi:test"
    assert not _compound("MetaCyc", "a", history, structures, {})["smiles"]
    history["a"]["smiles"] = specified  # now disagrees with its own recorded key
    assert not _compound("MetaCyc", "a", history, structures, {}, witness)["smiles"]


def test_archived_slot_check_does_not_reinstate_removed_identifiers():
    molecules = {
        mid: dict(id=mid, source="ModelSEED", smiles=g, formula=_computed(g)[0], charge=_computed(g)[1])
        for mid, g in [("v1.1.1:A", "CC(=O)O"), ("v1.1.1:B", "CC(=O)[O-]"), ("v1.1.1:P", "[H+]")]
    }
    row = dict(terms=[["v1.1.1:A", "0", "-1"], ["v1.1.1:B", "0", "1"]],
               issue="historical_only_id")
    assert _older_issues(row, molecules)["status"] == "unbalanced"
    row["terms"].append(["v1.1.1:P", "0", "1"])
    assert _older_issues(row, molecules)["status"] == "balanced"
    assert row["issue"] == "historical_only_id"
