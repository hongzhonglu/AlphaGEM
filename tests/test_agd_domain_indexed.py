"""Address validity, stereochemical membership, and signed-column isolation."""
from copy import deepcopy
import json
import sqlite3

import pytest

from src.agd_domain_indexed import indexed_item, relabel, resolve, _reverse
from src.agd_ionic_assignments import _signature
from src.agd_replay_forms import _draw, sites, space


def _fixture():
    spec = ("butan-2-ol", "C4H10O", 0, "CCC(C)O")
    axes, _ = sites(spec[-1])
    graphs = [_draw(spec, tuple(map(tuple, axes)), i) for i in range(2)]
    specs = dict(a=spec, b=spec, target=(*spec[:3], graphs[0]))
    forms = {m: dict(spec=list(spec), axes=axes, records={}, reason="", edits={}) for m in "ab"}
    desc = space([("a", 0, -1), ("b", 1, 1)], specs, forms, "proton")
    return specs, forms, desc, graphs


def test_membership_applies_to_the_same_solute_on_both_sides():
    specs, forms, desc, graphs = _fixture()
    labels = {"a": ("corrected name", {graphs[0]})}
    before = deepcopy(desc)
    relabel(specs, forms, labels)
    assert desc == before and forms["a"]["spec"][0] == specs["a"][0] == "corrected name"
    for i in range(2):
        item = dict(ordinal=i)
        indexed_item(desc, specs, forms, labels, item)
        assert {x[-1] for x in item["terms"]} == {graphs[i]}
        if i:
            assert item["issues"] == {"a": "outside_published_members"}
            assert item["assignment_id"] is None
        else:
            assert item["assignment_id"] and not item["issues"]


def test_no_automatic_registration_by_signature_or_across_coupling():
    specs, forms, desc, graphs = _fixture()
    proof = {"slots": [dict(mid=m, target="target") for m in "ab"]}
    target = [["target", 0, "-1"], ["target", 1, "1"]]
    key = _signature([[*t, graphs[0]] for t in target])[1]
    i, status, info = _reverse(desc, specs, forms, {}, proof, target, key)
    assert (i, status) == ("0", "exact")
    assert _reverse(dict(desc, coupling=True), specs, forms, {}, proof, target, key)[0] is None
    db = sqlite3.connect(":memory:")
    db.executescript("""CREATE TABLE domain_terminal(parent,ordinal,decision,detail);
        CREATE TABLE domain_address(parent,ordinal,decision,detail,child);""")
    item = dict(ordinal=0)
    indexed_item(desc, specs, forms, {}, item)
    resolve(db, "unrelated", item, {key: "other"})
    assert "verified_child" not in item
    db.execute("INSERT INTO domain_address VALUES('p','0','exact',?,'c')", (json.dumps(info),))
    with pytest.raises(ValueError, match="Changed verified child"):
        resolve(db, "p", item, {key: "other"})
    resolve(db, "p", item, {key: "c"})
    assert item["verified_child"] == "c" and item["resolution"] == "registered"
