"""No external resources, no activity, no open model changes."""
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_series_family as series


def _term(graph):
    mol = Chem.MolFromSmiles(graph)
    return dict(graph=Chem.MolToSmiles(mol), charge=Chem.GetFormalCharge(mol),
                formula=CalcMolFormula(mol).rstrip("+-"))


def test_counter_offset_is_not_physical_length():
    slot = dict(polymerizationIndex="n+1", formula="C2H6O(CH2)<i><sub>n+1</sub></i>",
                charge="(0)(0)<i><sub>n+1</sub></i>")
    spec = series._spec(slot)
    assert series._length(spec, _term("CCCCO")) == 1
    assert series._length(spec, _term("CCCO")) is None
    assert series._length(spec, _term("CCCC=O")) is None
    assert series._length(spec, dict(formula="C4H10O", charge=-1)) is None
    assert series._spec(dict(slot, polymerizationIndex="n")) is None
    assert series._spec(dict(slot, formula=slot["formula"].replace("CH2", "CH2R"))) is None


def test_exact_head_and_double_bond_geometry_both_required():
    base = _term("CC(C)=CCc1ccccc1O")["graph"]
    trans = _term("CC(C)=CCC/C(C)=C/Cc1ccccc1O")["graph"]
    cis = _term("CC(C)=CCC/C(C)=C\\Cc1ccccc1O")["graph"]
    other = _term("CC(C)=CCC/C(C)=C/Cc1cccc(O)c1")["graph"]
    assert series._reproduce(base, trans, 2, "C5H8")
    for unsuitable in (cis, other, base):
        assert not series._reproduce(base, unsuitable, 2, "C5H8")


def test_linear_expansion_does_not_authorize_branch_or_oxime_inversion():
    base = _term("CSCCC/C=N/O")["graph"]
    same = _term("CSCCCC/C=N/O")["graph"]
    branch = _term("CSCC(C)C/C=N/O")["graph"]
    inverted = _term("CSCCCC/C=N\\O")["graph"]
    assert series._reproduce(base, same, 2, "CH2")
    assert not series._reproduce(base, branch, 2, "CH2")
    assert not series._reproduce(base, inverted, 2, "CH2")


def test_fused_ring_pair_preserves_substitution_site():
    quinone = _term("CC1=CC(=O)c2ccccc2C1=O")
    correct = _term("Cc1cc(O)c2ccccc2c1O")
    moved = _term("Oc1ccc(O)c2cc(C)ccc12")
    assert series._core(correct, quinone) == "fused_quinone"
    assert series._core(quinone, moved) is None


def test_only_analytic_copy_of_phenolate_is_protonated():
    q = _term("COC1=C([O-])C(=O)C(C)=C(CC)C1=O")
    start = q.copy()
    reduced = _term("COc1c(O)c(O)c(C)c(CC)c1O")
    assert series._core(q, reduced) == "quinone"
    assert q == start
    assert series._neutral(_term("CC(=O)[O-]")) is None


def test_transport_and_unmatched_lengths_never_trigger_fixed_substitutions():
    a, b = "POLYMER:1", "POLYMER:2"
    slots = {a: dict(name="a", formula="f", charge="q"), b: dict(name="b", formula="g", charge="z")}
    pair = [dict(accession=a, signed_coefficient="-1", **slots[a]),
            dict(accession=b, signed_coefficient="1", **slots[b])]
    rec = dict(equation="a = b", participants=pair)
    pools = {a: {4: []}, b: {3: []}}
    for update, reason in [({}, "no_joint_witness_length"), ({"location": "out"}, "requires_topology"),
                           ({"signed_coefficient": "-3"}, "unpaired_stoichiometry")]:
        marked = dict(rec, participants=[dict(pair[0], **update), pair[1]])
        row, items = series._assemble(None, "1", marked, None, {}, pools, slots)
        assert not items
        assert row["issues"] == [dict(reason=reason)]
