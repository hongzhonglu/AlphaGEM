from fractions import Fraction

from src.agd_ionic_columns import coarse, match
from src.agd_ionic_sites import name_graph_conflict, prove


def test_name_can_veto_a_missing_bridge_but_cannot_choose_any_positional_isomer():
    single = "OP(=O)(O)OCCOP(=O)(O)O"
    assert name_graph_conflict("Diphosphoinositol tetrakisphosphate", single)
    assert not name_graph_conflict("1,2-diphosphate", single)
    assert not name_graph_conflict("pyrophosphate", "OP(=O)(O)OP(=O)(O)O")
    assert name_graph_conflict("(Z,e,e)-isomer", "C/C=C/C=C/C=C/C")
    assert not name_graph_conflict("(E,e,e)-isomer", "C/C=C/C=C/C=C/C")
    assert name_graph_conflict("di-trans-poly-cis-prenyl", "C/C=C/C=C/C=C/C")


def test_signed_acid_compensation_and_no_change_of_transport_coupling():
    compounds = dict(x=("CC(=O)O", "C2H4O2", 0), anion=("CC(=O)[O-]", "C2H3O2", -1),
                     h=("[H+]", "H", 1), y=("COC=O", "C2H4O2", 0))
    proof = lambda m, n: prove("", compounds[m], compounds[n])
    one = Fraction(1)
    left = [("x", 0, -one), ("y", 0, one)]
    right = [("anion", 1, 2*one), ("h", 1, 2*one), ("y", 1, -2*one)]
    assert coarse(left, compounds) == coarse(right, compounds)
    status, info = match(left, right, compounds, proof)
    assert status == "verified_column" and info["scale"] == "-2"
    assert match(left, [right[0], right[-1]], compounds, proof)[0] == "proton_mismatch"
    moved = [("x", 0, -one), ("x", 1, one)]
    ionic = [("anion", 0, -one), ("anion", 1, one), ("h", 0, -one), ("h", 1, one)]
    assert match(moved, ionic, compounds, proof)[0] == "transport_coupling"
    assert match(moved, ionic[:2], compounds, proof)[0] == "proton_mismatch"
