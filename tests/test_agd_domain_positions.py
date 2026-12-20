"""Position controls for the five ChEBI graphs underlying the nine R16 pairs."""
import pytest
from rdkit import Chem

from src.agd_domain_positions import Unclear, _positions


# ChEBI 60332, 58601, 57695, 61381, 61953; keep input atom order for inversions.
MANN_6 = "O=P([O-])([O-])OC[C@H]1O[C@H](O)[C@@H](O)[C@@H](O)[C@@H]1O"
GLC_1 = "O=P([O-])([O-])O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
RIB_5 = "O=P([O-])([O-])OC[C@@H](O)[C@@H](O)[C@@H](O)CO"
MAN_1 = "O=P([O-])([O-])OC[C@@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"
MALTO_6 = (
    "OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@@H](O"
    "[C@H]3[C@H](O)[C@@H](O)[C@@H](O[C@H]4[C@H](O)[C@@H](O)[C@@H](O"
    "[C@H]5[C@H](O)[C@@H](O)[C@@H](O[C@H]6[C@H](O)[C@@H](O)[C@@H](O)"
    "O[C@@H]6CO)O[C@@H]5CO)O[C@@H]4CO)O[C@@H]3CO)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O"
)
HEXOSE = "alpha-D-Hexose 6-phosphate"
GLUCOSE = "D-glucopyranose 1-phosphate"
RIBITOL = "D-ribitol 5-phosphate"
MANNITOL = "D-Mannitol, 1-(dihydrogenphosphate)"
GLUCAN = "1,4-alpha-D-glucan"


@pytest.mark.parametrize("name,graph,flexible", [
    (HEXOSE, MANN_6, {10, 12, 14}),  # only C1 and C5 constrained
    (GLUCOSE, GLC_1, {5}),  # unspecified anomer
    (RIBITOL, RIB_5, set()),  # numbered from free alcohol
    (MANNITOL, MAN_1, set()),  # numbered from phosphate
    (GLUCAN, MALTO_6, {39}),  # only reducing C1 is free
    ("2-keto-L-gluconate", "O=C([O-])C(=O)[C@H](O)[C@@H](O)[C@@H](O)CO", set()),
])
def test_positions_survive_atom_renumbering_but_not_forbidden_epimers(name, graph, flexible):
    mol = Chem.MolFromSmiles(graph)
    rev = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    result = _positions(name, graph)
    assert result["state"] == "compatible"
    assert _positions(name, Chem.MolToSmiles(rev, canonical=False)) == result
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        i = atom.GetIdx()
        epimer = Chem.Mol(mol)
        epimer.GetAtomWithIdx(i).InvertChirality()
        state = _positions(name, Chem.MolToSmiles(epimer))["state"]
        assert state == ("compatible" if i in flexible else "conflict"), i


def test_beta_d_mannose_6p_does_not_match_alpha_descriptor():
    # Independent beta graph: MetaCyc CPD-15711 / ModelSEED cpd32192.
    beta = "O=P([O-])([O-])OC[C@H]1O[C@@H](O)[C@@H](O)[C@@H](O)[C@@H]1O"
    assert _positions("α-D-hexose 6-phosphate", beta)["state"] == "conflict"


@pytest.mark.parametrize("name,graph", [
    (HEXOSE, GLC_1), (GLUCOSE, MANN_6),
    (HEXOSE, MANN_6.replace("OC[C@H]", "OP(=O)([O-])OC[C@H]")),
    (RIBITOL, MAN_1), (MANNITOL, RIB_5),
    (RIBITOL, RIB_5.replace("[C@@H]", "C", 1)),
    (GLUCAN, "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),  # monomer
    (GLUCAN, "OC[C@H]1O[C@H](OC[C@H]2O[C@H](O)[C@H](O)[C@@H](O)[C@@H]2O)"
             "[C@H](O)[C@@H](O)[C@@H]1O"),  # 1->6
    (GLUCAN, "OC[C@H]1O[C@H](O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)"
             "[C@H](O)[C@@H](O)[C@@H]1O"),  # 1->1
])
def test_wrong_skeleton_placement_or_missing_parity_are_not_accepted(name, graph):
    with pytest.raises(Unclear):
        _positions(name, graph)
