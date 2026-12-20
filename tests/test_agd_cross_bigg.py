"""BiGG graph reconciliation, historical splits and whole-column controls."""
from fractions import Fraction
import json
import sqlite3

import pytest

from src.agd_cross_bigg import _addresses, _check_source, _cross, _decision, _resolve
from src.agd_formula_join import signature
from src.agd_union_catalogue import _encode_key


_KEY = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"


def _links():
    return ({"old": {"A", "B"}},
            {"biggM:x": {"B"}, "bigg.metabolite:x": {"B"}},
            {"B": {"keggC:C00001", "chebi:1"}})


def _molecules(rows):
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_molecule(source,accession,packet)")
    db.executemany("INSERT INTO annotation_molecule VALUES(?,?,?)",
                   ((src, key, json.dumps(rec)) for src, key, rec in rows))
    return db


def test_deprecated_split_requires_unique_current_branch_and_one_primary_kegg():
    refs = _links()
    assert _addresses("x", {"old"}, refs)[:2] == ("B", "C00001")
    assert not _addresses("x", {"unrelated"}, refs)
    refs[1]["biggM:x"].add("A")
    assert not _addresses("x", {"old"}, refs)
    refs[1]["biggM:x"].remove("A")
    refs[2]["B"].add("keggC:C22222")
    assert not _addresses("x", {"old"}, refs)


def test_matching_formula_does_not_override_independent_graph_or_name_conflict():
    db = _molecules([("MNX", "B", dict(preferred="chebi:1", inchikey=_KEY)),
                     ("Rhea", "CHEBI:1", dict(inchikey=_KEY, name="ethanol")),
                     ("KEGG", "C00001", dict(historical_inchikey=_KEY))])
    spec = ("ethanol", "C2H6O", 0, {"metanetx.chemical": {"old"}})
    record = ("CCO", "C2H6O", 0)
    read = lambda ns, cid: record
    assert _cross(db, "x_p", spec, read, _links())[0] == record
    assert not _cross(db, "x_p", ("ether", *spec[1:]), read, _links())
    competing = lambda ns, cid: ("COC", "C2H6O", 0) if ns == "Rhea" else record
    assert not _cross(db, "x_p", spec, competing, _links())
    db.close()


@pytest.mark.parametrize("formula,charge,key,graph,ok", [
    ("", None, _KEY, "CCO", True),
    ("C2H6O", None, _KEY, "CCO", True),
    ("", 1, _KEY, "CCO", False),
    ("CH4", None, _KEY, "CCO", False),
    ("", None, "broken", "CCO", False),
    ("", None, _KEY, "COC", False),
    ("", None, None, "CCO", False),
])
def test_missing_xml_formula_needs_publisher_key_and_strict_recomputed_identity(formula, charge, key, graph, ok):
    keys = [key] if key else []
    packet = dict(source="BiGG", id="x_c", name="ethanol", xml_formula=formula, xml_charge=charge,
                  mnx=[], inchikey=keys, graph_inchikey=key, structure_source="publisher_key")
    db = _molecules([("BiGG", "x_c", packet)])
    result = _resolve(db, "x_c", ("ethanol", formula, charge, {"inchikey": set(keys)}),
                      lambda *args: (graph, "C2H6O", 0), _links())
    assert bool(result) == ok
    if ok:
        assert result["provenance"] == "verified_xml_key_missing_composition"
        assert (result["formula"], result["charge"]) == ("C2H6O", 0)
    db.close()


def test_crossing_a_membrane_is_not_same_site_or_boundary_led_by_name():
    terms = [["x_c", "c", "-1"], ["x_p", "p", "1"]]
    packet = dict(source="BiGG", id="MOVE", terms=terms, equation="x_c <-> x_p",
                  xml_confirmed=True, ec=[], issue="")
    xml = {"MOVE": (list(map(tuple, terms)), [])}
    key = _encode_key(signature([("CCO", 0, Fraction(-1)), ("CCO", 1, Fraction(1))]))

    def read(code):
        return dict(graph="CCO", formula="C2H6O", charge=0)

    assert _check_source(packet, xml, read, {key: "target"})[:2] == ("exact_column", "target")
    assert _check_source(packet, xml, read, {})[:2] == ("no_strict_target", None)
    assert _check_source(dict(packet, id="EX_x"), xml, read, {})[0] == "boundary_or_maintenance"
    wrong = {"MOVE": ([("x_c", "c", "-1"), ("x_p", "c", "1")], [])}
    with pytest.raises(ValueError, match="TSV and XML"):
        _check_source(packet, wrong, read, {key: "target"})


def test_independent_child_does_not_prove_class_or_change_membrane_protons():
    evidence = [dict(source="BiGG")]
    assert _decision("finite_legacy", {}, evidence) == "child_only_no_class_proof"
    assert _decision("domain_fragment", {"compensations": {"0": 1}}, evidence) == "membrane_proton_shift"
    assert _decision("finite_missing_trial", {}, []) == "no_independent_bigg_original"
    assert _decision("finite_missing_trial", {}, evidence) == "registered"
