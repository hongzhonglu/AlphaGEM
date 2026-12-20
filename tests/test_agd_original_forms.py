"""Original signed columns, graph vetoes and positional negative controls."""
from fractions import Fraction

from rdkit import Chem

from src.agd_original_forms import _inositol, _ledger, _pyranose, _seed_column, _single_slot


def test_publisher_refinement_requires_signed_identical_fixed_slots():
    packet = dict(source="ModelSEED", status="OK", issue="", equation="(1) a[0] <=> (2) b[0]",
                  terms=[["a", "0", "-1"], ["b", "0", "2"]])
    old = _seed_column(packet)
    assert old and not _seed_column(dict(packet, equation="(1) a[0] <=> (1) b[0]"))
    assert _single_slot(old, [old[1], ("other", 0, -1)]) == ("a", "other")
    assert not _single_slot(old, [old[1], ("other", 0, 1)])
    assert not _single_slot(old, [old[1], ("other", 1, -1)])
    assert not _single_slot(old, [("other", 0, -1), ("second", 0, 2)])


def test_protons_must_close_in_the_same_site_and_cannot_repair_stereo():
    compounds = {
        "water": ("O", "H2O", 0), "ester": ("COC(=O)[C@H](C)O", "C4H8O3", 0),
        "alcohol": ("CO", "CH4O", 0), "proton": ("[H+]", "H", 1),
        "anion": ("C[C@@H](O)C(=O)[O-]", "C3H5O3", -1),
        "acid": ("C[C@@H](O)C(=O)O", "C3H6O3", 0),
        "other": ("C[C@H](O)C(=O)O", "C3H6O3", 0),
    }
    fixed = [("water", 0, Fraction(-1)), ("ester", 0, Fraction(-1)), ("alcohol", 0, Fraction(1))]
    source = fixed + [("anion", 0, Fraction(1)), ("proton", 0, Fraction(1))]
    target = fixed + [("acid", 0, Fraction(1))]
    state, proof = _ledger(source, [(m, k, -q) for m, k, q in target], compounds)
    assert state == "verified_column"
    assert proof["protons"] == {0: "-1"} and proof["scale"] == "-1"
    assert _ledger(source, fixed + [("other", 0, Fraction(1))], compounds)[0] != "verified_column"
    assert _ledger(source[:-1], target, compounds)[0] != "verified_column"
    cross_site = source[:-1] + [("proton", 1, Fraction(1))]
    assert _ledger(cross_site, target, compounds)[0] != "verified_column"


def test_pyranose_projection_distinguishes_face_from_series():
    fucose = "C[C@H]1O[C@H](OC)[C@H](O)[C@@H](O)[C@H]1O"
    arabinose = "CO[C@H]1OC[C@H](O)[C@H](O)[C@H]1O"
    assert _pyranose("α-D-fucopyranoside", fucose)["state"] == "compatible"
    assert _pyranose("β-D-fucopyranoside", fucose)["state"] == "conflict"
    assert _pyranose("beta-D-fucopyranoside", fucose.replace("@H](OC)", "@@H](OC)"))["state"] == "compatible"
    assert _pyranose("beta-L-arabinopyranoside", arabinose)["state"] == "compatible"
    assert _pyranose("alpha-L-arabinopyranoside", arabinose)["state"] == "conflict"
    assert _pyranose("D-arabinoside", arabinose)["state"] == "conflict"
    assert _pyranose("L-arabinoside", arabinose)["state"] == "compatible"


def test_myo_c2_reference_is_independent_of_acyl_group_and_smiles_order():
    core = "O[C@@H]1[C@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@H]1O[C@H]1OC[C@H](O)[C@H](O)[C@H]1O"
    for graph in (core, "CC(=O)" + core, Chem.MolToSmiles(Chem.MolFromSmiles(core), rootedAtAtom=8)):
        result = _inositol("myo-inositol 3-L-arabinoside", graph)
        assert result["state"] == "conflict" and result["distance"] == 2
        assert result["possible_positions"] == [4, 6]
        assert _inositol("myo-inositol 4-L-arabinoside", graph)["state"] == "not_excluded"
