"""Offline witness, stereochemistry and no-propagation controls for R25."""
from fractions import Fraction
import json
import sqlite3

import pytest
from rdkit import Chem

from src import agd_paired_family as family


def _slot(mid, q, offset=0):
    return dict(accession=mid, signed_coefficient=str(q), formula=f"F(n+{offset})",
                charge=f"Q(n+{offset})", name=f"polymer {mid}")


def _indices(pair, bases):
    return {p["accession"]: dict(base=b, offset=int(b != p["accession"]),
                                  **{k: p[k] for k in ("formula", "charge", "name")})
            for p, b in zip(pair, bases, strict=True)}


def test_length_intersection_and_adjacent_extension_are_distinct():
    forms = {"a": dict(forms={n: {} for n in range(1, 9)}), "b": dict(forms={1: {}, 2: {}, 6: {}})}
    redox = [_slot("a", -3), _slot("b", 3)]
    assert family._lengths(redox, _indices(redox, "ab"), forms) == [1, 2, 6]
    elongation = [_slot("a", -1), _slot("a+1", 1, offset=1)]
    assert family._lengths(elongation, _indices(elongation, "aa"), forms) == list(range(1, 8))
    indices = _indices(elongation, "aa")
    elongation[-1]["formula"] = elongation[0]["formula"]
    with pytest.raises(ValueError, match="metadata"):
        family._lengths(elongation, indices, forms)


def test_redox_rejects_unequal_coefficients_or_different_length():
    pair = [_slot("a", -2), _slot("b", 1)]
    with pytest.raises(ValueError, match="Uncoupled"):
        family._lengths(pair, _indices(pair, "ab"), {})
    pair = [_slot("a", -1), _slot("b+1", 1, 1)]
    with pytest.raises(ValueError, match="lengths"):
        family._lengths(pair, _indices(pair, "ab"), {})


def _mol(graph, formula):
    return dict(graph=Chem.MolToSmiles(Chem.MolFromSmiles(graph)), formula=formula, charge=0)


def test_substituents_must_stay_on_their_original_carbons():
    pattern = next(iter(family._REDOX.values()))
    quinol = _mol("Cc1c(C)c(O)ccc1O", "C8H10O2")
    same = _mol("CC1=C(C)C(=O)C=CC1=O", "C8H8O2")
    isomer = _mol("CC1=CC(=O)C(C)=CC1=O", "C8H8O2")
    assert family._paired(quinol, same, pattern)
    assert not family._paired(quinol, isomer, pattern)


def test_compatible_composition_is_not_a_corresponding_alcohol_ketone_pair():
    pattern = family._REDOX["*C(*)O", "*C(*)=O"]
    alcohol = _mol("CCC(O)CC", "C5H12O")
    assert family._paired(alcohol, _mol("CCC(=O)CC", "C5H10O"), pattern)
    assert not family._paired(alcohol, _mol("CC(=O)C(C)C", "C5H10O"), pattern)


def test_reversal_can_restore_only_the_reacting_center():
    rule = family._REDOX["*C(*)O", "*C(*)=O"]
    ketone = _mol("CCC(=O)[C@@H](C)CC", "C7H14O")
    for marker in ("@", "@@"):
        alcohol = _mol(f"CC[C{marker}H](O)[C@@H](C)CC", "C7H16O")
        assert family._paired(alcohol, ketone, rule)
    assert not family._paired(_mol("CC[C@@H](O)[C@H](C)CC", "C7H16O"), ketone, rule)


def test_unpublished_ring_redox_stereo_is_coupled_and_separate(monkeypatch):
    a = _mol("CCC(C)COc1ccc2nc3ccccc3nc2c1", "C17H18N2O")
    b = _mol("CCC(C)COc1ccc2c(c1)Nc1ccccc1N2", "C17H20N2O")
    rows = [dict(a, mid="X", q="-1"), dict(b, mid="Y", q="1")]
    issues = [dict(mid=m, reason="unspecified_stereo_without_verified_member") for m in ("X", "Y")]
    monkeypatch.setattr(family.sources, "_terms", lambda *args: (rows, None))
    pairs = family._hypotheses(None, [{"accession": "X"}, {"accession": "Y"}], {}, {}, issues)
    assert len(pairs) == 2
    assert len({p["X"]["inchikey"] for p in pairs}) == 2
    for pair in pairs:
        assert all(item["evidence"]["published"] is False for item in pair.values())
        assert family._toggle_nh(pair["X"]["graph"]) == pair["Y"]["graph"]
        assert family._toggle_nh(pair["Y"]["graph"]) == pair["X"]["graph"]
    assert family._variants(dict(a, graph="CCC(C)C(O)CO", mid="Z")) == []


def test_one_center_name_is_not_a_license_to_edit_an_unrelated_carrier():
    assert family._toggle_nh("CCNCCN") is None
    assert family._toggle_nh("C1CCCCC1") is None


def test_exact_reuse_is_separate_from_a_protonation_link():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE broad_active_repair (id, mid, graph)")
    db.execute("CREATE TABLE replay_equation (id, terms, chemical_key, partition, strict_structure)")
    nodes = {"a": ("CCO", "C2H6O", 0, "ethanol"), "b": ("COC", "C2H6O", 0, "ether"),
             "c": ("CC[O-]", "C2H5O", -1, "ethanolate"), "h": ("[H+]", "H", 1, "proton")}
    same = [["a", 0, "-1"], ["b", 0, "1"]]
    related = [["c", 0, "-1"], ["h", 0, "-1"], ["b", 0, "1"]]
    for rid, terms in [("charged", related), ("exact", same)]:
        key = family._encode_key(family.signature([(nodes[m][0], s, Fraction(q)) for m, s, q in terms]))
        db.execute("INSERT INTO replay_equation VALUES (?,?,?,'metabolic',1)", (rid, json.dumps(terms), key))
    item = dict(chemical_key=key, terms=family.broad._scoped_slots("x", same, nodes, {}),
                represented_by=[], related_by=[], proofs={})
    family._representatives(db, nodes, [item])
    assert item["represented_by"] == ["exact"]
    assert item["related_by"] == ["charged"]
    assert json.loads(json.dumps(item))["proofs"]["charged"]["mode"] == "protonation_relation"
