"""Terminal linkage counterexamples and EC scope controls."""
import sqlite3

from src.agd_paired_linkage import check
from src.agd_paired_register import _bind
from src.agd_paired_scope import _activities, _exclusions

_FIRST = "CC(=O)N[C@@H](CCC(=O)"
_LAST = "N[C@@H](CCC(=O)O)C(=O)O"
_ALPHA = _FIRST + "N[C@@H](CCC(=O)O)C(=O)" + _LAST + ")C(=O)O"
_GAMMA = _FIRST + "N[C@@H](CCC(=O)" + _LAST + ")C(=O)O)C(=O)O"


def test_terminal_alpha_does_not_mean_alpha_amino():
    assert check("coenzyme α-F420-3", _ALPHA)[0] == "consistent_chain"
    state, proof = check("oxidized coenzyme alpha-F420-3", _GAMMA)
    assert state == "terminal_bond_conflict"
    assert proof["chain"] == ["gamma", "gamma"]
    assert proof["expected"] == ["gamma", "alpha"]
    assert check("oxidized coenzyme gamma-F420-3", _GAMMA)[0] == "consistent_chain"
    assert check("alpha-F420-4", _ALPHA)[0] == "unresolved_length"
    assert check("oxidized factor 420-3", _GAMMA) is None


def test_resonance_and_free_carboxyl_do_not_move_the_bond():
    charged = _ALPHA.replace("C(=O)N", "C([O-])=N").replace("C(=O)O", "C(=O)[O-]")
    assert check("factor alpha-420-3", charged)[0] == "consistent_chain"
    assert check("factor alpha-420-3", "*CC")[0] == "variable_or_missing_graph"


def test_no_activity_negatives_do_not_generalize():
    sample = {"terms": [("CHEBI:57540", 0, 1)]}
    assert _exclusions("No activity with NAD(+).", sample) is None
    assert _exclusions("No activity with the second anomer.", sample) is None
    assert _exclusions("No activity with NADP(+).", sample) == ["CHEBI:58349"]
    assert _exclusions("No activity with NADP(+). -!- Does not accept the substrate.", sample) is None


def test_separate_catalytic_blocks_never_exchange_evidence():
    text = """ID   TEST Reviewed;
AC   Q0;
CC   -!- CATALYTIC ACTIVITY:
CC       Reaction=A = B; Xref=Rhea:RHEA:12345; EC=1.2.3.4;
CC   -!- CATALYTIC ACTIVITY:
CC       Reaction=C = D; Xref=Rhea:RHEA:12346; EC=1.2.3.5;
CC         Evidence={ECO:0000269|PubMed:123};
"""
    assert [a["rhea"] for a in _activities(text)] == ["12346"]


def test_proton_does_not_bind_pmf():
    term = dict(graph="[H+]", formula="H", charge=1, exact=["p", "pseudo"], role=0, q="-1")
    specs = {"p": ("H+", "H", 1, "[H+]"), "pseudo": ("PMF", "H", 1, "[H+]")}
    with sqlite3.connect(":memory:") as db:
        assert _bind(db, term, specs, {"[H+]": set()}) == ["p", 0, "-1"]
