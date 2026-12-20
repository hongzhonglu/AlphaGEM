"""Synthetic, structure-backed controls for R11 equation classification."""
from src.agd_ionic_sites import prove
from src.agd_replay_ec import _check_slots, _eligibility, _key, _membership, _scope_check


BASE = "OC[C@H]1OC(O)[C@H](O)[C@@H]1O"
MEMBER = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H]1O"
OTHER = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O"


def _entry(smiles):
    return dict(smiles_string=smiles, generalized_empirical_formula="C5H10O5", charge="0",
                inchi_key_string=_key(smiles))


def _class(slots, edges, child=MEMBER):
    nodes = {"a": dict(smiles=BASE, formula="C5H10O5", charge=0)}
    return _membership("Rhea", slots, nodes, {"a": _entry(BASE), "b": _entry(child)}, edges)


def test_anomer_needs_both_its_own_structure_and_published_parent_edge():
    evidence = prove("D-ribose", (BASE, "C5H10O5", 0), (MEMBER, "C5H10O5", 0))
    slot = dict(mid="a", target="end", coefficient="-1", evidence=evidence)
    status, proof = _class([slot], {"a": {"b"}})
    assert status == "r11_member" and proof["child"] == "b"
    assert _class([slot], {})[0] == "no_unique_registered_member"
    assert _class([slot], {"b": {"a"}})[0] == "no_unique_registered_member"
    assert _class([slot], {"a": {"b"}}, OTHER)[0] == "no_unique_registered_member"
    # Swapping a second anomer in the same equation is not established by
    # two individual molecular membership proofs.
    assert _class([slot, dict(slot, coefficient="1")], {"a": {"b"}})[0] == "no_joint_class_evidence"


def test_other_missing_centres_do_not_become_free_anomers():
    a, b = "CC(O)C(=O)O", "C[C@@H](O)C(=O)O"
    proof = prove("", (a, "C3H6O3", 0), (b, "C3H6O3", 0))
    slot = dict(mid="a", coefficient="1", evidence=proof)
    assert _membership("Rhea", [slot], {"a": dict(smiles=a)}, {}, {})[0] == "unresolved_configuration"


def test_a_transferred_label_or_a_legacy_kegg_drawing_is_not_current():
    ec = "1.2.3.4"
    code, equation = "R00001", "C00002 + C00001 <=> C00008"
    row = dict(source="KEGG", id=code, issue="", selected="rest", listed_20261216=True,
               receipt="receipt", ec=[ec], ec_evidence={"rest": [ec]}, source_equations={"rest": equation},
               equation=equation, terms=[["C00002", "0", "-1"], ["C00001", "0", "-1"], ["C00008", "0", "1"]])
    definitions = {ec: "Current."}

    def eligibility(item):
        return _eligibility("KEGG", code, item, ec, definitions, {code: {ec}}, {})

    assert eligibility(row) == ""
    assert eligibility(dict(row, selected="history")) == "no_current_primary"
    assert eligibility(dict(row, equation="C00002 <=> C00008")) == "no_independent_rest_equation"
    definitions.update({ec: "Transferred entry: 1.2.3.5.", "1.2.3.5": "Current."})
    assert eligibility(row) == "transferred"


def test_current_alt_scope_cannot_swap_nad_and_nadp():
    ec = "1.2.3.4"
    evidence = {ec: [("12345", "reaction", [("CHEBI:58349", 0, -1), ("CHEBI:57783", 0, 1)])]}
    notes = {ec: "Also acts on substituted compounds."}

    def scope(a, b):
        return _scope_check("KEGG", dict(terms=[[a, "0", "-1"], [b, "0", "1"]]), ec, {}, notes, evidence)

    assert scope("C00003", "C00004") == "unverified_or_different_redox_pair"
    assert scope("C00006", "C00005") == ""
    notes[ec] = "Shows no activity with the alternate substrate."
    assert scope("C00006", "C00005") == "negative_publisher_note"


def test_published_key_and_label_disagreement_veto_a_graph_match():
    slot = dict(mid="a", target="b", evidence=dict(projected=MEMBER))
    nodes = {"a": dict(smiles=MEMBER, inchikey=_key(MEMBER))}
    graphs = {k: (MEMBER, "C5H10O5", 0) for k in ("a", "b")}
    names = {"a": "ribose", "b": "ribose"}
    assert not _check_slots("Rhea", [slot], nodes, graphs, names)
    names["b"] = "ribose, (13)C-labeled"
    assert _check_slots("Rhea", [slot], nodes, graphs, names) == "descriptor_conflict"
    names["b"] = "ribose"
    nodes["a"]["inchikey"] = _key(OTHER)
    assert _check_slots("Rhea", [slot], nodes, graphs, names) == "unconfirmed_publisher_key"
