"""Control cases for R21 strict no-label columns."""
import json
import sqlite3

import pytest

from src.agd_broad_scope import _candidates, _index, _resolve, _scoped_slots, _transport


def test_repair_never_leaks_to_a_sibling_with_the_same_mid():
    terms = [["m", 0, "-1"]]
    nodes = {"m": ("CC(O)F", "C2H5FO", 0, "compound")}
    changes = {("a", "m"): "C[C@H](O)F"}
    assert _scoped_slots("a", terms, nodes, changes)[0]["graph"] == "C[C@H](O)F"
    assert _scoped_slots("b", terms, nodes, changes)[0]["graph"] == "CC(O)F"


def test_whole_column_reversal_is_not_a_partial_sign_or_count_change():
    a = [("C", -1), ("O", -1), ("CO", 1)]
    b = [(s, -q) for s, q in a]
    assert _index(a) == _index(b + [("[H+]", -1)])
    assert _index(a) != _index([("C", 1), *a[1:]])
    assert _index(a) != _index([("C", -2), *a[1:]])
    assert not _index(a + [("", 1)])


def test_transport_counts_by_precise_graph_and_preserves_chemical_change():
    move = [dict(graph="N", q="-1"), dict(graph="N", q="1")]
    assert _transport(move) == "single_solute_relocation"
    assert _transport(move + [dict(graph="O", q="-1"), dict(graph="O", q="1")]) == "multi_solute_relocation"
    assert _transport(move + [dict(graph="O", q="-1")]) == "coupled_transport_review"


def _column(smiles):
    data = dict(terms=[dict(graph=smiles, mid="x", role=0, q="-1"),
                       dict(graph="CC=O", mid="y", role=0, q="1")], ez_ready=True)
    roles = {side: dict(status="materials_ready", terms=[[m, 0, q]], strict_structure=True,
                        assay_direction=None)
             for side, m, q in [("negative", "x", "-1"), ("positive", "y", "1")]}
    return data, roles


def test_previous_and_within_batch_collisions_respect_ec_and_stereo():
    targets, sides, checks = {}, {}, {}
    for rid, ec, graph in [("a", "ec1", "C[C@H](O)F"), ("b", "ec1", "C[C@@H](O)F"),
                           ("c", "ec1", "C[C@@H](O)F"), ("d", "ec2", "C[C@H](O)F")]:
        targets[rid], sides[rid] = _column(graph)
        checks[rid, ec, "source"] = "registered", {}
    targets["old"] = targets["a"]
    key = _index([("C[C@H](O)F", -1), ("CC=O", 1)])
    _resolve(checks, targets, {("ec1", key): {"old"}}, sides)
    rows = {rid: item for (rid, _, _), (_, item) in checks.items()}
    assert rows["a"]["represented_by"] == ["old"] and not rows["a"]["ready"]
    assert rows["b"]["ready"] and rows["d"]["ready"]
    assert rows["c"]["represented_by"] == ["b"] and not rows["c"]["ready"]


def test_missing_side_aborts_instead_of_claiming_a_handoff():
    target, sides = _column("CCO")
    sides.pop("positive")
    with pytest.raises(ValueError, match="Missing signed side"):
        _resolve({("r", "ec", "source"): ("registered", {})}, {"r": target}, {}, {"r": sides})


def test_a_free_proton_is_not_a_missing_molecule_during_candidate_search():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_source(source,accession,packet)")
    db.execute("CREATE TABLE annotation_molecule(source,accession,packet)")
    for m, g in [("CHEBI:15378", "[H+]"), ("X", "CC(=O)[O-]"), ("Y", "CC(=O)O")]:
        db.execute("INSERT INTO annotation_molecule VALUES('Rhea',?,?)", (m, json.dumps(dict(smiles=g))))
    ec = "1.2.3.4"
    for m in ("CHEBI:15378", "unknown"):
        packet = dict(status="Approved", transport=False, issue="", equation="X + H(+) = Y", ec=[ec],
                      terms=[[m, "0", "-1"], ["X", "0", "-1"], ["Y", "0", "1"]])
        db.execute("INSERT INTO annotation_source VALUES('Rhea',?,?)", (m, json.dumps(packet)))
    index = _index([("CC(=O)[O-]", -1), ("CC(=O)O", 1)])
    hits, summary = _candidates(db, {ec: "demo"}, {ec: {"X + H(+) = Y"}}, {index: ["r"]}, {})
    assert hits == [("r", ec, "CHEBI:15378")]
    assert summary["unresolved_publisher_drawing"] == 1
