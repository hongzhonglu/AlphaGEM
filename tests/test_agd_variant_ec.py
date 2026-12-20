"""R8 source chemistry and EC decision controls; no organism workflow."""
from collections import Counter
from fractions import Fraction as F
import json

from rdkit import Chem

from src.agd_variant_ec import _acid, _ancestry, _change, _column, _decision, _prove


def test_phosphate_acid_replays_only_reversible_terminal_proton_edits():
    source = dict(smiles="CCOP(=O)(O)OC", formula="C3H9O4P", charge=0)
    graph = _acid(source)
    assert graph
    native = Chem.MolToSmiles(Chem.MolFromSmiles("CCOP(=O)([O-])OC"))
    proof = _change((graph, source["formula"], 0), (native, "C3H8O4P", -1), True)
    assert [edit[-1] for edit in proof["native_to_acid"]["forward"]] == [1]
    assert [edit[-1] for edit in proof["native_to_acid"]["reverse"]] == [-1]
    assert not _acid(dict(source, charge=-1))
    assert not _acid(dict(source, formula="C3H8O4P"))
    assert not _acid(dict(source, smiles="CC(O)COP(=O)(O)OC", formula="C4H11O5P"))


def test_matching_is_a_complete_signed_bijection_not_shared_formula_or_partial_side():
    bank = {"a": ("CCO", "C2H6O", 0), "b": ("COC", "C2H6O", 0),
            "p": ("[H+]", "H", 1)}
    source = _column([("a", 0, F(-1)), ("b", 0, F(1))], bank)

    def prove(items):
        return _prove(source, _column(items, bank), bank, bank, set())

    assert prove([("a", 0, F(2)), ("b", 0, F(-2))])["scale"] == "-2"
    assert not prove([("a", 0, F(1)), ("b", 0, F(-2))])
    assert not prove([("a", 0, F(1)), ("b", 0, F(-1)), ("p", 0, F(1))])
    assert not prove([("a", 0, F(1)), ("b", 1, F(-1))])
    assert not prove([("a", 0, F(1)), ("a", 0, F(-1))])


def test_ancestry_is_directional_and_replayable_even_with_a_cycle():
    edges = {"a": {"b"}, "b": {"c", "a"}}
    assert _ancestry("a", "c", edges) == ["a", "b", "c"]
    assert not _ancestry("c", "a", edges)
    assert not _ancestry("a", "x", edges)


def test_keep_independent_ec_claims_but_do_not_promote_legacy_transport():
    rows = {(ec, "r8_source", "KEGG:R00000", ec, "current"): {} for ec in ("1.2.1.3", "1.2.1.5")}
    old = ("7.5.2.8", "r8_source", "ModelSEED:demo", "3.6.3.17", "transferred")
    reason, keep, _ = _decision("metabolic", 1, [], rows, Counter(), None, [])
    assert reason == "added_lookup" and set(keep) == rows.keys()
    reason, keep, detail = _decision("transport", 1, [], {old: {}}, Counter(), None, [])
    assert not keep and reason == "transport_no_current_primary_scope"
    assert json.loads(detail)["rejected"][0]["ec"] == old[0]


def test_current_accession_does_not_validate_a_replaced_equation_or_changed_label():
    from src.agd_variant_ec import _reconcile
    old = dict(terms=[["C00001", "0", "-1"], ["C00002", "0", "1"]], ec=["1.2.3.4"])
    current = dict(equation="2 C00002 <=> 2 C00001", ec=["1.2.3.4"])
    assert _reconcile(old, current) == "confirmed"
    assert _reconcile(old, dict(current, ec=["1.2.3.5"])) == "changed_ec"
    assert _reconcile(old, dict(current, equation="C00003 <=> C00002")) == "changed_equation"
