"""Do not infer chemical coverage from the shared parent alone."""
import pytest

from src.agd_class_scope import _limit, _chain_length


@pytest.mark.parametrize("n,accepted", [(5, False), (7, False), (8, True), (18, True), (20, False)])
def test_both_acyl_tails_obey_the_inclusive_chain_interval(n, accepted):
    graphs = ["C" * n + "(=O)SCC", "C" * (n-3) + "/C=C/C(=O)SCC"]
    row = dict(parent_notes="Acts on CoA derivatives with chain length from C8 to C18.",
               proof=dict(pair=[dict(graph=g) for g in graphs]))
    state, evidence = _limit(row)
    assert (state == "verified") == accepted
    assert evidence["carbon_counts"] == [n, n]


def test_do_not_apply_linear_length_to_a_ring_or_branch():
    assert _chain_length("CC(C)CC(=O)SCC") is None
    assert _chain_length("C1CCCC1C(=O)SCC") is None


def test_aromatic_and_charged_amino_acids_do_not_inherit_aliphatic_scope():
    info = dict(parent_notes="Includes neutral aliphatic N-acyl-alpha-amino acids.")
    for graph, ok in (("C[C@H]([NH3+])C(=O)[O-]", True),
                      ("[NH3+][C@@H](CC(=O)[O-])C(=O)[O-]", False),
                      ("[NH3+][C@@H](Cc1ccccc1)C(=O)[O-]", False)):
        state, _ = _limit(dict(info, identity=[dict(graph=graph)]))
        assert (state == "verified") == ok
