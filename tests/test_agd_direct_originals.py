"""R20 source records must preserve oriented sites and a unique molecular identity."""
import json
import sqlite3

import pytest

from src.agd_direct_originals import _align, _assign, _graphs, _verify_changed


def _sites():
    return {"one": ("solute", "C2H6O", 0, "c", {"vmhmetabolite": {"x"}}),
            "two": ("solute", "C2H6O", 0, "e", {"vmhmetabolite": {"x"}})}


def test_an_entire_reversal_is_allowed_but_a_site_change_or_rescaling_is_not():
    terms = [("one", -1), ("two", 1)]
    specs = _sites()
    opposite = [("x_e", "e", "-1"), ("x_c", "c", "1")]
    assert _align(terms, specs, opposite) == (-1, {"one": "x_c", "two": "x_e"})
    assert not _align(terms, specs, [("x_e", "e", "-1"), ("x_c", "c", "2")])
    assert not _align(terms, specs, [("x_e", "e", "-1"), ("x_c", "e", "1")])
    specs["one"][-1]["vmhmetabolite"].add("y")
    assert not _align(terms, specs, opposite)


def test_equal_composition_does_not_choose_between_isomers():
    specs = _sites()
    specs["one"][-1]["chebi"] = {"CHEBI:1"}

    def read(ns, acc):
        return ("CCO" if ns == "BiGG" else "COC", "C2H6O", 0)

    resolved = _graphs(specs, read)
    assert set(resolved) == {"two"}


@pytest.mark.parametrize("error,decision", [
    ("", ""),
    ("no_owl", "different_or_incomplete_chebi"),
    ("historical", "historical_charge_or_key_conflict"),
    ("other_drawing", "different_or_incomplete_kegg"),
    ("ambiguous", "missing_independent_drawings"),
])
def test_stereochemical_witness_requires_two_external_originals(error, decision):
    site = ("ethanol", "C2H6O", 0, "c", {"chebi": {"CHEBI:1"}, "kegg.compound": {"C00001"}})
    key = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    record = dict(source="KEGG", id="C00001", formula="C2H6O", charge=0, smiles="CCO",
                  historical_inchikey=key, origin="structure_archive")
    owl = {"CHEBI:1": ("CCO", "C2H6O", 0, key)}
    if error == "no_owl":
        owl.clear()
    if error == "historical":
        record["historical_inchikey"] = key[:-1] + "M"
    if error == "other_drawing":
        record["smiles"] = "COC"
    if error == "ambiguous":
        site[-1]["chebi"].add("CHEBI:2")
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_molecule(source,accession,packet,issue)")
    db.execute("INSERT INTO annotation_molecule VALUES('KEGG','C00001',?,'')", (json.dumps(record),))
    assert _verify_changed(db, site, "CCO", owl)[0] == decision
    db.close()


def _result(ns, acc="x"):
    return ("verified_drawing", {}, dict(partition="metabolic", via=[ns, acc], originals=[acc]))


def test_a_projection_has_to_match_the_same_verified_original():
    projection = ("p", 2, "source", "key")
    direct = ("a", 3, "source", "key")
    rows = {projection: _result("VMH")}
    assert list(_assign(rows))[0][1] == "no_unique_direct_original"
    rows[direct] = _result("BiGG")
    result = list(_assign(rows))
    assert result[0][1] == "verified_drawing"
    assert result[1][1] == "registered" and result[1][3]["target"] == "a"
    rows[projection] = _result("VMH", "different")
    assert list(_assign(rows))[1][1] == "different_primary_record"
    rows["b", 4, "source", "key"] = _result("BiGG")
    assert {r[1] for r in _assign(rows)} == {"no_unique_direct_original"}


def test_independent_evidence_for_two_stereoisomers_cannot_replace_one_parent():
    rows = {("a", 0, "source", "alpha"): _result("BiGG"),
            ("a", 1, "source", "beta"): _result("BiGG")}
    assert {r[1] for r in _assign(rows)} == {"competing_originals"}
