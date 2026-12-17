"""Chain identity is stereochemical, not a count of carbon atoms."""
from rdkit import Chem

from src.agd_fatty_inventory import _chain, _heads, _validate


_COA = ("CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)"
        "[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCS")
_HEADS = _heads(_COA)


def test_oleate_forms_and_derivatives_recover_the_same_tail_without_changing_identity():
    chain = r"CCCCCCCC/C=C\CCCCCCC"
    acid = _validate(chain + "C(=O)O", "C18H34O2", "0", "", _HEADS)[1]
    anion = _validate(chain + "C(=O)[O-]", "C18H33O2", "-1", "", _HEADS)[1]
    assert acid["label"] == anion["label"] == "C18:1(9Z)"
    assert acid["tail"] == anion["tail"] == r"*CCCCCCC/C=C\CCCCCCCC"
    assert acid["smiles"] != anion["smiles"]
    for head, family in [("C(=O)OC", "methyl_ester"), ("C(=O)OCC", "ethyl_ester"),
                         ("C=O", "aldehyde"), ("CO", "alcohol")]:
        item = _chain(Chem.MolFromSmiles(chain + head), _HEADS)
        assert item["tail"] == acid["tail"] and item["family"] == family
    coa = _chain(Chem.MolFromSmiles(_COA + r"C(=O)CCCCCCC/C=C\CCCCCCCC"), _HEADS)
    assert coa["tail"] == acid["tail"] and coa["family"] == "acyl_coa"
    opposite = _COA.replace("[C@@H](O)C(=O)", "[C@H](O)C(=O)")
    assert not _chain(Chem.MolFromSmiles(opposite + "C(=O)CCCCCCC"), _HEADS)


def test_same_formula_can_have_distinct_locations_and_configurations():
    forms = {g: _validate(g, "C6H10O2", "0", "", _HEADS)[1] for g in
             ("CC/C=C/CC(=O)O", "CC/C=C\\CC(=O)O", "CCC/C=C/C(=O)O", "C=CCCCC(=O)O")}
    assert {r["positions"] for r in forms.values()} == {"3E", "3Z", "2E", "5"}
    assert len({r["tail"] for r in forms.values()}) == 4
    assert _validate("CCC=CCC(=O)O", "C6H10O2", "0", "", _HEADS)[0] == "unspecified_stereo"
    poly = _chain(Chem.MolFromSmiles(r"CC/C=C\C/C=C/C(=O)O"), _HEADS)
    assert poly["positions"] == "2E;5Z"


def test_reject_unproven_forms_and_out_of_scope_functional_groups():
    acid = "CCCCC(=O)O"
    assert _validate(acid, "C5H9O2", "0", "", _HEADS)[0] == "formula"
    assert _validate(acid, "C5H10O2", "-1", "", _HEADS)[0] == "charge"
    assert _validate(acid, "C5H10O2", "0", "wrong", _HEADS)[0] == "source_inchikey_mismatch"
    for g in ("CC(C)CC(=O)O", "C1CCCC1C(=O)O", "C#CCC(=O)O", "C=C=CC(=O)O",
              "O=C(O)CCCC(=O)O", "CCC(=O)OCCC", "CCSC(=O)CCCC", "OCC(O)CC(=O)O"):
        assert not _chain(Chem.MolFromSmiles(g), _HEADS)
