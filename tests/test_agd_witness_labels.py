"""Evidence for a display label must not invent molecular structure."""
import pytest
from rdkit import Chem

from src.agd_witness_labels import _anomer_sites, _anomers, _context, _isotope, _source_molecule


_LIPID = "CCCCCCCCCCCCCCCC(=O)N[C@@H](COP(=O)([O-])OCC[N+](C)(C)C)[C@H](O)/C=C/CCCCCCCCCCCCC"
_LIPID_NAME = "(2S,3R)-sphingomyelin (d18:1/16:0)"
_PARENT = "OC[C@H]1OC(O)[C@H](O)[C@H](O)[C@@H]1O"
_CHILD = "OC[C@H]1O[C@@H](O)[C@H](O)[C@H](O)[C@@H]1O"


def test_disambiguation_preserves_all_locants_and_other_stereo_descriptors():
    mol = Chem.MolFromSmiles(_LIPID)
    detail = {}
    state, name = _isotope(_LIPID_NAME, dict(name=_LIPID_NAME), mol, {}, detail)
    assert (state, name) == ("not_isotope", _LIPID_NAME)
    assert detail["screen_name"] == "(2S,3R)-sphingomyelin (d-18:1/16:0)"
    assert _isotope(name, dict(name="unknown"), mol, {}, {})[0] == "unconfirmed_class_name"
    assert not _context(name, Chem.MolFromSmiles(_LIPID.replace("C", "[13CH3]", 1)))


@pytest.mark.parametrize("label", [
    "sphingomyelin (d17:1/16:0)", "sphingomyelin (d18:0/16:0)", "sphingomyelin (d18:1/16:1)",
    "sphingomyelin (d18:1/16:0)-d8", "sphingomyelin (d18:1/16:0) [2H]",
    "13C-sphingomyelin (d18:1/16:0)", "sphingomyelin (d8)", "prostaglandin D2",
])
def test_true_isotopes_wrong_tails_and_wrong_structural_classes_stay_blocked(label):
    assert not _context(label, Chem.MolFromSmiles(_LIPID))


def test_class_labels_need_the_corresponding_graph_not_just_a_word():
    d3 = Chem.MolFromSmiles("C=C1CC[C@@H](O)CC1=CC=C1CCC[C@]2(C)[C@@H]([C@H](C)CCCC(C)C)CC[C@@H]12")
    d4 = Chem.MolFromSmiles(r"CC/C=C\C/C=C\CC(O)/C=C/[C@H]1C(=O)CC(O)[C@H]1C/C=C/CCC(=O)[O-]")
    d2 = Chem.MolFromSmiles(r"CCCCC[C@H](O)/C=C/[C@H]1C(=O)C[C@H](O)[C@@H]1C/C=C\CCCC(=O)OCC(O)CO")
    assert _context("vitamin D3", d3) == "vitamin_series"
    assert _context("14-hydroxy-D4-neuroprostane", d4) == "neuroprostane_series"
    assert _context("1(3)-glyceryl-Prostaglandin D2", d2) == "prostaglandin_series"
    assert not _context("vitamin D3", d4)
    assert not _context("prostaglandin D2", d4)
    assert not _context("14-hydroxy-D4-neuroprostane", d2)


def test_molecule_checks_complete_graph_not_just_formula_or_key():
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(_PARENT))
    assert _source_molecule(_PARENT, "C6H12O6", 0, _PARENT, key)
    assert not _source_molecule(_PARENT, "C6H12O6", 1, _PARENT, key)
    assert not _source_molecule(_PARENT, "C6H11O6", 0, _PARENT, key)
    assert not _source_molecule(_PARENT, "C6H12O6", 0, _CHILD, key)
    assert not _source_molecule(_CHILD, "C6H12O6", 0, _CHILD, key)
    assert not _anomer_sites(Chem.MolFromSmiles("O=CC(O)C(O)C(O)C(O)CO"))
    assert not _anomer_sites(Chem.MolFromSmiles(_CHILD))
    assert not _anomer_sites(Chem.MolFromSmiles(_PARENT.replace("[C@H]", "C", 1)))


def test_only_explicit_checked_direct_children_survive_a_display_name_repair():
    parent = Chem.MolFromSmiles(_PARENT)
    child = Chem.MolFromSmiles(_CHILD)
    key = Chem.MolToInchiKey(parent)
    record = dict(name="D-allopyranose", formula="C6H12O6", charge=0, inchikey=key)
    owl = {"a": dict(names={"D-allopyranose"}),
           "b": dict(smiles_string=_CHILD, inchi_key_string=Chem.MolToInchiKey(child),
                     inchi_string=Chem.MolToInchi(child), generalized_empirical_formula="C6H12O6", charge="0")}
    registry = {"a": [(_PARENT, "C6H12O6", "0", "10", "CHECKED")],
                "b": [(_CHILD, "C6H12O6", "0", "11", "CHECKED")]}

    def run(children, raw=_PARENT):
        proof = dict(chebi="a", graph=_PARENT)
        result = _anomers("aldehydo-D-allose", record, parent, {"seed.compound": ["s"]}, proof,
                          {"s": (raw, "C6H12O6", 0, key)}, owl, {"a": children}, registry, {_CHILD})
        return result[0], proof.get("allowed_graphs")

    assert run(["b"]) == ("corrected", [_CHILD])
    assert run([]) == ("no_checked_anomer_graph", [])
    assert run(["b"], _CHILD)[0] == "conflicting_ring_structure"
    registry["b"] = [(_CHILD, "C6H12O6", "0", "11", "SUBMITTED")]
    assert run(["b"]) == ("no_checked_anomer_graph", [])
