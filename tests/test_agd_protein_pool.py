"""Regression controls for the isolated protein-state review."""
from fractions import Fraction
from hashlib import sha256

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src.agd_ez_index import _composition
from src.agd_protein_pool import _average, _balanced, _estimate, _seed_pair, _typed_pair


def _record(chain):
    return sha256(chain.encode("ascii")).hexdigest(), chain


def test_chain_composition_matches_an_independent_structure_calculation():
    chain = "ACDEFGHIKLMNPQRSTVWY"
    result = _average(map(_record, [chain, chain, "A", "X", "UG"]))
    assert (result["included"], result["duplicates"], result["excluded_nonstandard"]) == (2, 1, 2)
    # Directly construct the molecules from the sequence, including both termini.
    formula = _composition(CalcMolFormula(Chem.MolFromSequence(chain)))
    formula.update(_composition(CalcMolFormula(Chem.MolFromSequence("A"))))
    assert {e: Fraction(n) for e, n in result["neutral_chain_mean"].items()} == {
        e: Fraction(total, 2) for e, total in formula.items()
    }
    with pytest.raises(ValueError):
        _average([("wrong_digest", "AAA")])
    with pytest.raises(ValueError):
        _average([_record("BX")])


def test_only_matching_hosts_and_sites_are_paired():
    a = dict(host="oxidized [2Fe-2S]-[ferredoxin]")
    b = dict(host="reduced [2Fe-2S]-[ferredoxin]")
    assert _typed_pair(a, b)
    assert not _typed_pair(a, dict(host="reduced [4Fe-4S]-[ferredoxin]"))
    assert not _typed_pair(a, dict(host="reduced [2Fe-2S]-[adrenodoxin]"))
    a = dict(host="L-seryl-[protein]", position="32")
    b = dict(host="O-phospho-L-seryl-[protein]", position="32")
    assert _typed_pair(a, b)
    assert not _typed_pair(a, dict(b, position="33"))
    assert not _typed_pair(a, dict(b, host="O-phospho-L-threonyl-[protein]"))


def test_charge_and_symbolic_carrier_balance_are_independent():
    mean = dict(C="3", H="15/2", N="1", O="2", S="0")
    ox, red = {}, {"charge": "-1"}
    eq = [dict(pool="a", coefficient="-2", state_delta=red, **_estimate(mean, red)),
          dict(pool="a", coefficient="2", state_delta=ox, **_estimate(mean, ox)),
          dict(formula="H2O2", charge=0, coefficient="-1"),
          dict(formula="H", charge=1, coefficient="-2"),
          dict(formula="H2O", charge=0, coefficient="2")]
    assert eq[0]["absolute_charge"] is None
    assert _balanced(eq, mean)
    assert not _balanced([dict(eq[0], pool="unrelated")] + eq[1:], mean)
    assert not _balanced([dict(eq[0], role=1)] + eq[1:], mean)
    assert not _balanced([dict(eq[0], state_delta=ox, **_estimate(mean, ox))] + eq[1:], mean)
    assert not _balanced([dict(eq[0], exact_proxy=dict(mean, H="7"))] + eq[1:], mean)
    assert not _balanced(eq[:-1], mean)


def test_same_named_state_pair_must_have_matching_backbone_and_electron_count():
    pair = ("cpd00109", "cpd00110")
    source = {"cpd00109": ("oxidized", "C42H42FeN8O8R4S2", "-1", ""),
              "cpd00110": ("reduced", "C42H42FeN8O8R4S2", "-2", "")}
    assert _seed_pair(pair, source)["delta"] == {"charge": "-1"}
    source["cpd00110"] = ("reduced", "C42H42FeN8O8R2S2", "-2", "")
    assert not _seed_pair(pair, source)
    source["cpd00110"] = ("reduced", "C42H42FeN8O8R4S2", "-3", "")
    assert not _seed_pair(pair, source)
