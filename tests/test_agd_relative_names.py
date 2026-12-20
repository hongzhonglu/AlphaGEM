"""Offline chemical identity checks; no external database or model needed."""
import json

import pytest

from src import agd_relative_names as names


def _pair():
    return {
        "a": dict(chebi="a", graph="CC(=O)O", formula="C2H4O2", charge=0, name="acetic acid",
                  names={"acetic acid", "ethanoic acid"}, links={"b": "acid"}),
        "b": dict(chebi="b", graph="CC(=O)[O-]", formula="C2H3O2", charge=-1, name="acetate",
                  names={"acetate"}, links={"a": "base"}),
    }


def test_acid_and_base_both_require_confirmed_labels_and_reversible_edits():
    forms = _pair()
    node = dict(forms["a"], name="Acetate")
    old, new, proof = names._check(node, {("b", "rel", "relative_ion")}, forms)
    assert (old, new) == ("Acetate", "acetic acid")
    assert proof["edit"]["forward"][0][-1] == 1
    assert proof["edit"]["reverse"][0][-1] == -1
    assert json.loads(json.dumps(proof)) == proof
    other = dict(forms["b"], name="acetic acid")
    assert names._check(other, {("b", "old", "exact")}, forms)[1] == "acetate"


def test_unverified_names_and_synonyms_do_not_trigger_cosmetic_changes():
    forms = _pair()
    for name in ("Ethanoic Acid", "unknown", "Acetic acid"):
        assert names._check(dict(forms["a"], name=name), {("a", "old", "exact")}, forms) is None
    forms["b"]["links"].clear()
    assert names._check(dict(forms["a"], name="acetate"), {("a", "old", "exact")}, forms) is None


def test_named_relationship_cannot_replace_wrong_graph():
    forms = _pair()
    forms["b"].update(graph="CCC(=O)[O-]", formula="C3H5O2")
    with pytest.raises(ValueError, match="unique compatible"):
        names._check(dict(forms["b"], name="acetic acid"), {("a", "r", "relative_ion")}, forms)


def test_graph_equivalent_pmf_alias_never_becomes_a_real_proton():
    term = dict(mid="H", parent_mid="H", evidence=dict(chebi="H"), graph="[H+]", charge=1,
                formula="H", inchikey="GPRLSGONYQIRFK-UHFFFAOYSA-N", exact=["real", "placeholder"])
    trial = dict(terms=[term], represented_by=[], related_by=[])

    class Reader:
        def __init__(self, mid):
            self.mid = mid

        def execute(self, sql, args=()):
            if "relative_trial" in sql:
                return [("example", json.dumps(trial))]
            if "relative_term" in sql:
                return [(self.mid,)]
            assert args == (self.mid,)
            return self

        def fetchall(self):
            return [(self.mid, "H+" if self.mid == "real" else "PMF", "H", 1, "[H+]")]

    assert set(names._scope(Reader("real"))[0]) == {"real"}
    with pytest.raises(ValueError, match="Pseudo-compound"):
        names._scope(Reader("placeholder"))
