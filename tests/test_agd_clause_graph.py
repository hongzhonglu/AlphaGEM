"""Cross-key conjugates must conserve site, chirality, and the whole column."""
from src.agd_clause_graph import align, heavy, index, transfer


def test_cross_prefix_replay_preserves_graph_and_proves_both_edits():
    proof = transfer("c1cc[n-]c1", "c1cc[nH]c1")
    assert proof["changed_prefix"]
    assert proof["forward"] == [[3, 3, "N", 1]]
    assert proof["reverse"] == [[3, 3, "N", -1]]
    assert not transfer("C[C@H](F)C(=O)[O-]", "C[C@@H](F)C(=O)O")
    assert not transfer("CC(O)C(=O)[O-]", "C[C@H](O)C(=O)O")
    assert not transfer("CC(=O)[O-]", "O=COC")
    assert not transfer("O=c1cccc[nH]1", "Oc1ccccn1")


def test_reverse_written_hydrolysis_requires_explicit_proton_balance():
    a = dict(mid="ester", formula="C3H6O2", charge=0, graph="COC(C)=O", q="-1")
    b = dict(mid="water", formula="H2O", charge=0, graph="O", q="-1")
    c = dict(mid="alcohol", formula="CH4O", charge=0, graph="CO", q="1")
    d = dict(mid="acid", formula="C2H4O2", charge=0, graph="CC(=O)O", q="1")
    proton = dict(mid="proton", graph="[H+]", formula="H", charge=1, q="-1")
    ion = dict(d, mid="ion", graph="CC(=O)[O-]", formula="C2H3O2", charge=-1, q="-1")
    reactants = [a, b, c, d]
    other = [dict(a, q="1"), dict(b, q="1"), dict(c, q="-1"), ion]
    assert index(reactants) == index(other)
    assert not align(reactants, other)
    proof = align(reactants, other + [proton])
    assert proof["scale"] == -1
    assert proof["protons"] == {"before": "0", "change": "1", "after": "-1"}
    assert not align(reactants, other + [dict(proton, q="1")])
    assert not align(reactants, other[1:] + [proton])
    assert heavy("H2") == ()
    assert index([dict(proton, graph="[H][H]", formula="H2", charge=0)]) != index([proton])


def test_later_positive_cannot_overwrite_a_disagreeing_source_column():
    from src.agd_clause_scope import _resolve

    class EmptyPrior:
        def execute(self, _sql):
            return []

    candidates = {("ion", "1.1.1.1", "123"): ("registered", {})}
    decisions = {("a", "R00111", "1.1.1.1"): ("ion", "different_complete_column", {}),
                 ("b", "R00222", "1.1.1.1"): ("ion", "confirmed_main_clause", {"activity": "123"})}
    _resolve(EmptyPrior(), {}, {}, {}, candidates, decisions)
    state, proof = next(iter(candidates.values()))
    assert state == "multiple_source_columns"
    assert len(proof["crosschecks"]) == 2
