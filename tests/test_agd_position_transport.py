"""Positive and adverse controls for source topology, membership and EC transfers."""
import json
import sqlite3

from src.agd_ionic_sites import prove
from src.agd_position_transport import (
    _HYDROLYSIS, _cargo, _codes, _legacy_decision, _member, _signature, _source_check, _topology,
)
from src.agd_replay_ec import _key


_PARENT = "OC[C@H]1OC(O)[C@H](O)[C@@H]1O"
_MEMBER = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H]1O"
_REFERENCE = "O=C[C@H](O)[C@H](O)[C@H](O)[C@H](O)CO"


def test_current_approved_classification_requires_exact_enzyme_clause():
    row = dict(source="Rhea", id="ref", transport=True, status="Approved", ec=["x"], classification=["x"],
               equation="typed cargo reaction", issue="unresolved_transport_roles")

    def check(item):
        return _source_check(item, "ref", "x", {"x": "Transport."}, {"x": {row["equation"]}}, {})

    assert not check(row)
    assert check(dict(row, classification=[])) == "not_primary"
    assert check(dict(row, status="Obsolete")) == "not_primary"
    assert check(dict(row, equation="alternative reaction")) == "not_current_main_clause"


def test_topology_preserves_atp_relative_to_cargo_when_reversing_a_whole_equation():
    source = [(m, "unassigned", q) for m, q in _HYDROLYSIS.items()]
    assert _cargo(source + [("x", "Out", -1), ("x", "In", 1)]) == "x"
    assert not _cargo(source + [("x", "Out", -1), ("y", "In", 1)])
    core = [(m, "a", -q) for m, q in _HYDROLYSIS.items()]
    row = dict(source="MNX", issue="")

    def judge(terms):
        return _topology(row, terms, "x", "ec", "ref", "target", "exact", {})

    assert judge(core + [("x", "b", 1), ("x", "a", -1)])
    assert not judge(core + [("x", "b", -1), ("x", "a", 1)])
    assert not judge(core + [("x", "a", 1), ("x", "a", -1)])
    assert not judge(core + [("x", "b", 1), ("x", "a", -2)])


def test_xml_neither_supplies_a_different_graph_nor_overrides_inconsistent_formula():
    db = sqlite3.connect(":memory:")
    try:
        db.execute("CREATE TABLE annotation_molecule(source,accession,packet,issue)")
        item = dict(source="BiGG", id="x", smiles=_PARENT, formula="C5H10O5", charge=0,
                    graph_inchikey=_key(_PARENT), inchikey=[_key(_PARENT)], xml_charge=0, xml_formula="C5H10O5")
        db.execute("INSERT INTO annotation_molecule VALUES('BiGG','x',?,'graph_formula_charge_or_stereo')",
                   (json.dumps(item),))
        identities = {_signature(_PARENT, "C5H10O5", 0): "parent"}
        assert _codes(db, "BiGG", "x", identities) == "parent"
        assert not _codes(db, "BiGG", "x", {_signature(_MEMBER, "C5H10O5", 0): "child"})
        db.execute("UPDATE annotation_molecule SET packet=?", (json.dumps(dict(item, xml_formula="C5H10O4")),))
        assert not _codes(db, "BiGG", "x", identities)
    finally:
        db.close()


def test_a_member_requires_one_identical_child_on_both_sides_and_a_published_edge():
    nodes = {"cargo": dict(smiles=_PARENT, formula="C5H10O5", charge=0)}
    entries = {m: dict(smiles_string=g, generalized_empirical_formula="C5H10O5", charge="0",
                       inchi_key_string=_key(g)) for m, g in (("cargo", _PARENT), ("child", _MEMBER))}
    proof = prove("D-ribose", (_PARENT, "C5H10O5", 0), (_MEMBER, "C5H10O5", 0))
    first = dict(mid="cargo", target="product", role=1, coefficient="-1", evidence=proof)
    second = dict(first, role=0, coefficient="1")
    edges = {"cargo": {"child"}}
    result, detail = _member([first, second], "cargo", nodes, entries, edges)
    assert result == "r12_transport_member" and detail["child"] == "child"
    assert _member([first, second], "cargo", nodes, entries, {})[0] == "no_unique_registered_member"
    converted = dict(second, target="another")
    assert _member([first, converted], "cargo", nodes, entries, edges)[0] == "inconsistent_cargo_or_cofactor"


def _legacy(cargo, formula="C6H12O6", *, change=False, amount=1):
    graphs = {"a": (cargo, formula, 0), "b": (_REFERENCE if change else cargo, formula, 0),
              "ref": (_REFERENCE, "C6H12O6", 0), "h": ("[H+]", "H", 1)}
    return _legacy_decision(0, [("a", 0, -1), ("b", 1, amount), ("h", 0, -1), ("h", 1, 1)],
                            {"ref"}, graphs, {})


def test_different_metabolite_ids_may_be_one_cargo_but_not_a_one_sided_or_scaled_substitution():
    assert _legacy(_PARENT, "C5H10O5") == "concrete_element_conflict"
    assert _legacy(_PARENT, "C6H12O6") == "unverified_participant"
    assert _legacy(_PARENT, "C5H10O5", amount=2) == "not_one_moved_species"
    assert _legacy("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", change=True) == "not_one_moved_species"
    assert _legacy_decision(1, [("h", 0, -1), ("h", 1, 1)], {"ref"}, {"h": ("[H+]", "H", 1)}, {}) == (
        "missing_nonproton_side")


def test_opening_one_free_hemiacetal_does_not_erase_other_stereo_or_carbonyl_position():
    assert _legacy("OC[C@H]1OC(O)[C@H](O)[C@H](O)[C@@H]1O") == "same_carbonyl_form"
    assert _legacy("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O") == "concrete_sugar_conflict"
    assert _legacy("O=C(CO)[C@H](O)[C@@H](O)[C@H](O)CO") == "concrete_sugar_conflict"
    assert _legacy("OC[C@H]1OC(O)C(O)[C@H](O)[C@@H]1O") == "not_proven_same"
