"""Separate VMH author drawings from the model's ionic formula columns."""
from copy import deepcopy

from rdkit import Chem

from src.agd_primary_vmh import _charged, _column, _drawn, _name_conflict, _stereo_conflict, _terms


def _row(graph, formula, charge):
    mol = Chem.MolFromSmiles(graph)
    return dict(smile=graph, inchiString=Chem.MolToInchi(mol), inchiKey=Chem.MolToInchiKey(mol),
                chargedFormula=formula, charge=str(charge))


def test_model_composition_must_be_separately_reproduced():
    row = _row("COP(=O)(O)O", "CH3O4P", -2)
    mol = _drawn(row)
    graph, edits = _charged(row, mol)
    assert len(edits) == 2 and graph == "COP(=O)([O-])[O-]"
    assert not _charged(dict(row, chargedFormula="CH5O4P"), mol)
    assert not _charged(dict(row, charge="0"), mol)
    # A nonphosphate hydroxyl is not a permissible compensator.
    assert not _charged(dict(row, chargedFormula="CH3O", charge="-1"), Chem.MolFromSmiles("CO"))


def test_stereo_mismatches_in_original_records_are_detected():
    row = _row("C[C@H](O)F", "C2H5FO", 0)
    assert _drawn(row)
    assert not _drawn(dict(row, smile="C[C@@H](O)F"))
    assert not _drawn(dict(row, inchiKey="mismatch"))
    assert _name_conflict(Chem.MolFromSmiles("CC(O)=CC(=O)SC"), "3(S)-Hydroxy-acyl CoA")
    assert not _name_conflict(Chem.MolFromSmiles("C[C@H](O)CC(=O)SC"), "3(S)-Hydroxy-acyl CoA")
    assert _name_conflict(Chem.MolFromSmiles("C[C@@H](O)CC(=O)SC"), "3(S)-Hydroxy-acyl CoA")
    assert _name_conflict(Chem.MolFromSmiles("CC(O)CC(=O)SC"), "3(S)-Hydroxy-acyl CoA")
    assert _stereo_conflict(Chem.MolFromSmiles("C/C=C/C=C\\CC"), [{"graph": "C/C=C\\C=C\\CC"}])
    assert _stereo_conflict(Chem.MolFromSmiles("C/C=C/C"), [{"graph": "C/C=C\\C"}])
    assert not _stereo_conflict(Chem.MolFromSmiles("C/C=C/C"), [{"graph": "C/C=C/C"}])


def test_source_protons_are_not_free_parameters():
    # The original uses molecular methyl phosphate. The model uses its
    # dianion and the same phosphate product; the free H+ coefficient differs.
    compounds = {"ester": _row("COP(=O)(O)O", "CH3O4P", -2),
                 "water": _row("O", "H2O", 0),
                 "alcohol": _row("CO", "CH4O", 0),
                 "phosphate": _row("O=P([O-])([O-])O", "HO4P", -2)}
    terms = _terms("ester[c] + water[c] -> alcohol[c] + phosphate[c]")
    slots = [dict(mid=c, graph=Chem.MolToSmiles(_drawn(compounds[c])), coefficient=str(q),
                  formula=compounds[c]["chargedFormula"], charge=int(compounds[c]["charge"]))
             for c, _, q in terms]
    slots[0].update(formula="CH5O4P", charge=0)
    slots.append(dict(mid="h", graph="[H+]", coefficient="2", formula="H", charge=1))
    assert _column(terms, compounds, "ester", slots[0], slots)
    assert not _column(terms, compounds, "ester", slots[0], slots[:-1])
    changed = deepcopy(slots)
    changed[1]["coefficient"] = "-2"
    assert not _column(terms, compounds, "ester", changed[0], changed)


def test_not_a_transport_or_repeat_parser():
    assert not _terms("a[c] -> a[e]")
    assert not _terms("a[c] + a[c] -> b[c]")
    assert not _terms("2 a[c] -> b[c]")
