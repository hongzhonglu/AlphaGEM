"""Positive and negative source controls for R9 molecular class reconciliation."""
from rdkit import Chem

from src.agd_reconcile_stereo import _anchors, _evaluate, _label, _protons, _routes, _single_center


def _record(smiles, f="C3H6O3", z=0, title="lactate"):
    mol = Chem.MolFromSmiles(smiles)
    return dict(smiles_string=smiles, generalized_empirical_formula=f, charge=str(z),
                inchi_string=Chem.MolToInchi(mol), inchi_key_string=Chem.MolToInchiKey(mol),
                names={title})


def test_acid_bridge_requires_a_closed_class_square_and_bidirectional_edits():
    # The old ion has no direct subclass link. Its acid has a named child.
    records = {"i": _record("CC(O)C(=O)[O-]", "C3H5O3", -1),
               "a": _record("CC(O)C(=O)O"),
               "b": _record("C[C@H](O)C(=O)O"),
               "j": _record("C[C@H](O)C(=O)[O-]", "C3H5O3", -1)}
    children = {"a": {"b"}}
    pairs = {"i": {"a"}, "b": {"j"}}
    _, (code, path, bridge) = list(_routes("i", records, children, pairs))
    assert (code, path) == ("j", ["a", "b"])
    assert bridge["parent"]["forward"][0][-1] == 1
    assert bridge["child"]["reverse"][0][-1] == -1
    assert len(list(_routes("i", records, {}, pairs))) == 1
    assert len(list(_routes("i", records, children, {"i": {"a"}}))) == 1
    assert not _protons("C[C@H](O)C(=O)[O-]", "C[C@@H](O)C(=O)O")
    assert not _protons("CC(O)C(=O)[O-]", "C[C@@H](O)C(=O)O")


def test_anchored_graphs_preserve_stereo_and_all_distinct_registered_children():
    parent = "CC(O)C(=O)O"
    refs = {("ChEBI", "p")}
    target = ("C3H6O3", 0, parent, "legacy", refs, [])
    records = {"p": _record(parent), "s": _record("C[C@H](O)C(=O)O"),
               "r": _record("C[C@@H](O)C(=O)O")}
    registry = {cid: [(row["smiles_string"], "C3H6O3", 0, cid, "CHECKED")]
                for cid, row in records.items()}
    anchors = _anchors(target, {("ChEBI", "p"): {"p": "original"}}, {}, records, {})
    assert not _anchors(target, {}, {}, records, {})
    assert not _anchors((*target[:-1], ["CONFLICT"]), {("ChEBI", "p"): {"p": "original"}}, {}, records, {})
    paths = {"p": list(_routes("p", records, {"p": {"r", "s"}}, {}))}
    hits, _ = _evaluate(target, "lactate", anchors, records, registry, paths)
    assert {hit["accession"] for hit in hits} == {"r", "s"}
    assert not any(hit["proof"]["member_only"] for hit in hits)
    records["r"]["inchi_string"] += "/wrong"
    hits, _ = _evaluate(target, "lactate", anchors, records, registry, paths)
    assert [hit["accession"] for hit in hits] == ["s"]
    registry["s"][0] = ("C[C@H](O)C(=O)O", "C3H6O3", -1, "s", "CHECKED")
    assert not _evaluate(target, "lactate", anchors, records, registry, paths)[0]


def test_named_anomer_does_not_authorize_its_opposite_or_a_mixture():
    old = "OC[C@H]1OC(O)[C@H](O)[C@@H]1O"
    a = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H]1O"
    b = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O"
    assert _label("alpha D-ribose", old, a, {"D-ribose"}, {"alpha-D-ribose"}) == "specific_synonym"
    assert not _label("alpha D-ribose", old, b, {"D-ribose"}, {"beta-D-ribose"})
    assert not _label("DL-ribose", old, a, {"DL-ribose"}, {"DL-ribose"})
    assert not _label("Ricinoleic acid, (R-(e))-isomer", old, a, set(), set())


def test_cip_for_one_missing_carbon_cannot_match_a_different_fixed_center():
    old = "CC(O)[C@@H](F)CO"
    first = "C[C@H](O)[C@@H](F)CO"
    second = "C[C@@H](O)[C@@H](F)CO"
    matches = [_single_center("(S)-sample", old, g, {"(S)-sample"}) for g in (first, second)]
    assert sorted(matches) == [False, True]
    assert not _single_center("(S)-sample", old, first, {"(R)-sample"})
