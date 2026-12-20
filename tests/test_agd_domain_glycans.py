"""Controls for positional compatibility and conservation of intact carrier graphs."""
import pytest
from rdkit import Chem

from src.agd_domain_glycans import Unclear, glycan, pair_check


# Reference graphs: MNXM1365325, MNXM1371449, MNXM1363916, and Rhea 28759.
ARA_NAME = "Undecaprenyl phosphate-4-amino-4-deoxy-L-arabinose"
DI_NAME = "Undecaprenyl-diphospho-N-acetylglucosamine-N-acetylmannosaminuronate"
TRI_NAME = ("Undecaprenyl-diphospho N-acetylglucosamine-N-acetylmannosaminuronate-"
            "N-acetamido-4,6-dideoxy-D-galactose")
ARA = ("CC(C)=C" + "CC/C(C)=C/" * 2 + "CC/C(C)=C\\" * 8
       + "COP(=O)([O-])O[C@@H]1OC[C@H]([NH3+])[C@H](O)[C@H]1O")
CORE = ("CC(=O)N[C@@H]1[C@H](O[C@H]2[C@H](O)[C@@H](NC(C)=O)[C@@H](OP(=O)([O-])OP(=O)([O-])O"
        + "C/C=C(/C)C" * 8 + "C/C=C(\\C)C" * 2
        + "CC=C(C)C)O[C@@H]2CO)O[C@H](C(=O)[O-])[C@@H](O")
DI = CORE + ")[C@@H]1O"
TRI = CORE + "[C@H]2O[C@H](C)[C@H](NC(C)=O)[C@H](O)[C@H]2O)[C@@H]1O"
NUCLEOTIDE = "Cc1cn([C@H]2C[C@H](O)[C@@H](COP(=O)([O-])OP(=O)([O-])[O-])O2)c(=O)[nH]c1=O"
DONOR = ("CC(=O)N[C@@H]1[C@H](O)[C@@H](O)[C@@H](OP(=O)([O-])OP(=O)([O-])OC[C@H]2"
         "O[C@@H](n3cc(C)c(=O)[nH]c3=O)C[C@@H]2O)O[C@@H]1C")


def _original(graph):
    return Chem.MolToSmiles(Chem.MolFromSmiles(graph), isomericSmiles=False)


def _reorder(graph):
    mol = Chem.MolFromSmiles(graph)
    mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    return Chem.MolToSmiles(mol, canonical=False)


@pytest.mark.parametrize("name,graph", [(ARA_NAME, ARA), (DI_NAME, DI), (TRI_NAME, TRI)])
def test_ring_numbering_survives_renumbering_and_only_anomers_are_unspecified(name, graph):
    old = _original(graph)
    evidence = glycan(name, graph, old)
    assert evidence["state"] == "compatible"
    assert glycan(name, _reorder(graph), old) == evidence
    mol = Chem.MolFromSmiles(graph)
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        anomer = sum(a.GetAtomicNum() == 8 for a in atom.GetNeighbors()) == 2
        changed = Chem.Mol(mol)
        changed.GetAtomWithIdx(atom.GetIdx()).InvertChirality()
        result = glycan(name, Chem.MolToSmiles(changed), old)
        assert result["state"] == ("compatible" if anomer else "conflict")


@pytest.mark.parametrize("name,graph", [
    (ARA_NAME, ARA.replace("[C@H]([NH3+])", "C([NH3+])")),
    (ARA_NAME, ARA.replace("CC/C(C)=C/", "", 1)),
    (ARA_NAME, ARA.replace("P(=O)([O-])", "P(=O)([O-])OP(=O)([O-])")),
    (DI_NAME, TRI), (TRI_NAME, DI), (TRI_NAME, TRI + ".O"),
    (TRI_NAME, TRI.replace("C/C=C(/C)C", "CC=C(C)C", 1)),
    (DI_NAME, DI.replace("[C@@H](NC(C)=O)", "[C@@H](N)")),
])
def test_known_label_does_not_excuse_wrong_substituents_or_geometry(name, graph):
    with pytest.raises(Unclear):
        glycan(name, graph, _original(graph))


def _pair(*rows):
    slots = []
    specs = {}
    targets = {}
    for i, (name, graph, q, site) in enumerate(rows):
        mid, target = str(i), "target-" + str(i)
        slots.append(dict(mid=mid, target=target, coefficient=str(q), role=site))
        specs[mid] = name, None, None, _original(graph)
        specs[target] = name, None, None, graph
        targets[mid] = target
    return pair_check(dict(slots=slots), specs, targets)


@pytest.mark.parametrize("name,graph", [(ARA_NAME, ARA), (TRI_NAME, TRI)])
def test_transport_requires_the_same_intact_structure_and_opposite_amounts(name, graph):
    first = (name, graph, -1, 0)
    assert _pair(first, (name, _reorder(graph), 1, 1))["state"] == "compatible"
    for other in [(name, graph, 1, 0), (name, graph, 2, 1),
                  (name, graph.replace("\\", "/", 1), 1, 1)]:
        assert _pair(first, other)["state"] == "conflict"
    assert _pair(first)["state"] == "conflict"
    assert _pair(("unrelated", graph, 1, 0)) == {}


def test_transfer_requires_both_retained_graphs_and_the_same_terminal_residue():
    def run(di=DI, tri=TRI, donor=DONOR, nucleotide=NUCLEOTIDE):
        return _pair((TRI_NAME, tri, -1, 0), (DI_NAME, di, 1, 0),
                     ("nucleotide", nucleotide, -1, 0), ("donor", donor, 1, 0))
    assert run()["state"] == "compatible"
    assert run(*map(_reorder, [DI, TRI, DONOR, NUCLEOTIDE]))["state"] == "compatible"
    # MNXM1371447 is all-Z, unlike the retained 8Z/2E chain in the longer member.
    assert run(di=DI.replace("\\", "/"))["state"] == "conflict"
    # Same E/Z count but different locations are not interchangeable either.
    moved = DI.replace("\\", "/", 1).replace("(/C)", "(\\C)", 1)
    assert run(di=moved)["state"] == "conflict"
    assert run(nucleotide=NUCLEOTIDE.replace("[C@H]", "[C@@H]", 1))["state"] == "conflict"
    assert run(donor=DONOR.replace("[C@@H](OP", "[C@H](OP"))["state"] == "conflict"
    assert run(tri=TRI.replace("O[C@H]2O", "O[C@@H]2O"))["state"] == "conflict"
