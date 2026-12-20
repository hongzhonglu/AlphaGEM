"""Check source-only drawings, equivalent IDs and non-independent records."""
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction
import json
import sqlite3

import pytest

from src.agd_cross_drawings import _other_sources, _prior, _status, _verify
from src.agd_formula_join import signature
from src.agd_union_catalogue import _encode_key


def _example():
    source = dict(source="BiGG", id="MOVE", xml_confirmed=True, issue="",
                  terms=[["x_c", "c", "-1"], ["x_p", "p", "1"]], equation="x_c <-> x_p")
    key = signature([("CCO", 0, Fraction(-1)), ("CCO", 1, Fraction(1))])
    molecules = {m: dict(graph="CCO", formula="C2H6O", charge=0, inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N")
                 for m in ("x_c", "x_p")}
    return dict(packet=deepcopy(source), terms=source["terms"], equation=source["equation"],
                molecules=molecules, chemical_key=_encode_key(key)), source


@pytest.mark.parametrize("change", ["side", "site", "chemical_key", "compound", "isomer", "alias"])
def test_drawing_keeps_complete_original_signed_column(change):
    data, source = _example()
    assert _verify("MOVE", data, source)[0]
    if change == "side":
        data["terms"][1][2] = "-1"
    if change == "site":
        data["terms"][1][1] = "c"
    if change == "chemical_key":
        data["chemical_key"] = "old"
    if change == "compound":
        del data["molecules"]["x_p"]
    if change == "isomer":
        data["molecules"]["x_p"]["graph"] = "COC"
    if change == "alias":
        source["id"] = "OTHER"
    with pytest.raises(ValueError):
        _verify("MOVE", data, source)


def test_existing_stereo_cannot_be_replaced_by_an_opposite_form():
    terms = [("x", 0, Fraction(-1)), ("x", 1, Fraction(1))]
    spec = {"x": ("C[C@H](O)F", "C2H5FO", 0)}

    def comparison(raw):
        return _prior(terms, spec, [("m", 0, "-1", raw), ("m", 1, "1", raw)])[0]

    assert comparison("CC(O)F") == "unassigned_stereo"
    assert comparison("C[C@@H](O)F") == "stereo_conflict"
    assert comparison("C[C@H](O)F") == "same_graph"
    assert comparison("FCCO") == "different_skeleton"


def test_independent_search_recognizes_reversed_original_but_not_relay_or_alias():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_molecule(source,accession,graph,packet,issue)")
    db.execute("CREATE TABLE annotation_source(source,accession,packet)")
    molecule = dict(source="ModelSEED", id="mol", formula="C2H6O", charge=0, smiles="CCO")
    db.execute("INSERT INTO annotation_molecule VALUES('ModelSEED','mol','CCO',?,'')", (json.dumps(molecule),))
    for acc, flags in [("primary", {}), ("alias", dict(refs={"BiGG": ["MOVE"]})),
                       ("relay", dict(projection="copied"))]:
        packet = dict(source="ModelSEED", id=acc, issue="", status="OK", terms=[["mol", "c", "1"],
                      ["mol", "p", "-1"]], equation="(1) mol[p] <=> (1) mol[c]", **flags)
        db.execute("INSERT INTO annotation_source VALUES('ModelSEED',?,?)", (acc, json.dumps(packet)))
    example = _verify("MOVE", *_example())
    group = dict(example=example, aliases={"MOVE"}, originals=[], related_sources=[])
    assert _other_sources(db, {"k": group}, defaultdict(set)) == {"ModelSEED": 3}
    assert [r["accession"] for r in group["originals"]] == ["primary"]
    assert {r["decision"] for r in group["related_sources"]} == {"shared_bigg_lineage", "projection"}
    assert _status(group["originals"], [], []) == "corroborated_source_only"
    assert _status([], [], [dict(parent="parent", ordinal=5)]) == "address_without_independent_original"
    db.close()
