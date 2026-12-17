"""Contradictions at the selected R bond, including ambiguous and multi-R cores."""

import pytest

from src.agd_formula_scope import scope_conflict


@pytest.mark.parametrize("name,pattern,target,pieces", [
    ("Alcohol", "*O", "OCCOP(=O)(O)O", ("*P(=O)(O)OCCO",)),
    ("Alcohol", "*O", "CC(=O)O", ("*C(C)=O",)),
    ("Alcohol", "*O", "Oc1ccccc1", ("*c1ccccc1",)),
    ("Aryl-Alcohol", "*O", "CCO", ("*CC",)),
    ("Aryl-Aldehyde", "*C=O", "O=CCc1ccccc1", ("*Cc1ccccc1",)),
    ("an_aldehyde", "*C=O", "NC=O", ("*N",)),
    ("Carboxylic acid", "*C(=O)O", "NC(=O)O", ("*N",)),
    ("Fatty-Acids", "*C(=O)O", "O=C(O)c1ccccc1", ("*c1ccccc1",)),
    ("Monocarboxylates", "*C(=O)O", "O=C(O)CC(=O)[O-]", ("*CC(=O)[O-]",)),
    ("Dialkyl ketone", "*C(*)=O", "CC(=O)c1ccccc1", ("*C", "*c1ccccc1")),
    ("Ketone", "*C(*)=O", "CC(=O)[O-]", ("*C", "*[O-]")),
    ("Ester", "*OC(*)=O", "CC(=O)OO", ("*C", "*O")),
    ("Thiol", "*S", "CC(=O)S", ("*C(=O)C",)),
    ("Thioether", "*S*", "CSSC", ("*C", "*SC")),
    ("Aralkylamine", "*[NH3+]", "c1ccccc1[NH3+]", ("*c1ccccc1",)),
    ("1-Haloalkanes", "*C*", "CCCCl", ("*C", "*CCl")),
    ("Alkanes", "*C", "CCO", ("*CO",)),
    ("Aromatic-L-Amino-Acids", "*[C@H]([NH3+])C(=O)[O-]",
     "C[C@H]([NH3+])C(=O)[O-]", ("*C",)),
])
def test_class_veto_at_the_actual_attachment(name, pattern, target, pieces):
    assert scope_conflict(name, pattern, target, pieces).startswith("scope_")


@pytest.mark.parametrize("name,pattern,target,pieces", [
    ("Alcohol", "*O", "OCCOP(=O)(O)O", ("*CCOP(=O)(O)O",)),
    ("Aryl-Alcohol", "*O", "OCc1ccccc1", ("*Cc1ccccc1",)),
    ("Aryl-Aldehyde", "*C=O", "O=Cc1ccccc1", ("*c1ccccc1",)),
    ("Fatty-Acid", "*C(=O)O", "CCCC(=O)O", ("*CCC",)),
    ("Carboxylic acid", "*C(=O)O", "O=C(O)CC(=O)[O-]", ("*CC(=O)[O-]",)),
    ("Dialkyl ketone", "*C(*)=O", "CCC(C)=O", ("*C", "*CC")),
    ("Ketone", "*C(*)=O", "CC(=O)c1ccccc1", ("*C", "*c1ccccc1")),
    ("Thiol", "*S", "Sc1ccccc1", ("*c1ccccc1",)),
    ("Aralkylamine", "*[NH3+]", "c1ccccc1C[NH3+]", ("*Cc1ccccc1",)),
    ("1-Haloalkanes", "*C*", "CCCCl", ("*CC", "*Cl")),
    ("Aromatic-L-Amino-Acids", "*[C@H]([NH3+])C(=O)[O-]",
     "c1ccccc1C[C@H]([NH3+])C(=O)[O-]", ("*Cc1ccccc1",)),
    ("unspecified acceptor", "*O", "OP(=O)(O)O", ("*P(=O)(O)O",)),
])
def test_no_blanket_veto(name, pattern, target, pieces):
    assert scope_conflict(name, pattern, target, pieces) == ""


def test_ester_uses_position_when_the_fragment_bag_is_identical():
    pieces = ("*C", "*C(C)=O")
    assert scope_conflict("Ester", "*OC(*)=O", "CC(=O)OC(C)=O", pieces, (6, 8))
    assert not scope_conflict("Ester", "*OC(*)=O", "COC(=O)C(C)=O", pieces, (8, 6))


@pytest.mark.parametrize("name", [
    "Acyl carrier protein", "Enzyme thiol", "citrate lyase (thiol form)",
    "tRNA", "aminoacyl-tRNAs", "acyl-ACP", "Peptidyl carrier",
])
def test_free_thiol_is_not_proof_of_a_bound_carrier(name):
    assert scope_conflict(name, "*S", "CCS", ("*CC",)).startswith("scope_unverified")
    assert not scope_conflict("coenzyme", "*S", "CCS", ("*CC",))


def test_ether_site_cannot_be_an_ester_on_the_same_glycerol():
    name, core = "1-O-alkyl-2-acyl-sn-glycerol", "*OC[C@H](CO)OC(*)=O"
    pieces = ("*C", "*C(C)=O")
    assert scope_conflict(name, core, "CC(=O)OC[C@H](CO)OC(C)=O", pieces, (6, 8))
    assert not scope_conflict(name, core, "COC[C@H](CO)OC(=O)C(C)=O", pieces, (8, 6))
    assert scope_conflict("O-alkylglycerol", "*OCC(O)CO", "CC(=O)OCC(O)CO", ("*C(C)=O",))


def test_free_ribose_is_not_a_nucleoside():
    assert scope_conflict("Nucleoside", "*C1OC(CO)C(O)C1O", "OC1OC(CO)C(O)C1O", ("*O",))


@pytest.mark.parametrize("smiles,allowed", [
    ("C[C@H](N)C(=O)O", True),                    # L-alanine
    ("C[C@H]([NH3+])C(=O)[O-]", True),           # same residue, zwitterion
    ("C[C@@H]([NH3+])C(=O)[O-]", False),         # D-alanine
    ("CC([NH3+])C(=O)[O-]", False),              # unspecified stereochemistry
    ("CC(=O)NCCCC[C@H]([NH3+])C(=O)[O-]", False),  # N6-acetyl-L-lysine
    ("NCCCC[C@H]([NH3+])C(=O)[O-]", True),       # L-lysine
    ("C[C@@H](O)[C@H]([NH3+])C(=O)[O-]", True),
    ("C[C@H](O)[C@H]([NH3+])C(=O)[O-]", False),  # allo-threonine
])
def test_standard_amino_group_uses_the_entire_residue(smiles, allowed):
    veto = scope_conflict("Amino-Acids-20", "*[C@H]([NH3+])C(=O)[O-]", smiles, ("*C",))
    assert bool(veto) != allowed


def test_nucleotide_phosphate_must_not_be_a_carrier_link():
    sugar = "OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O"
    for chain, allowed in (("OP(=O)(O)", True), ("OP(=O)(O)OP(=O)(O)", True),
                           ("CCOP(=O)(O)OP(=O)(O)", False)):
        veto = scope_conflict("Nucleotides", "*" + sugar, chain + sugar, (chain + "*",))
        assert bool(veto) != allowed


@pytest.mark.parametrize("name,core,target,piece", [
    ("RCHO", "*C=O", "O=CN", "*N"),
    ("2-Oxo-carboxylates", "*C(=O)C(=O)[O-]", "NC(=O)NC(=O)C(=O)[O-]", "*NC(N)=O"),
    ("2-Oxo acid", "*C(=O)C(=O)O", "OC(=O)C(=O)O", "*O"),
    ("Acyl-CoA", "*C(=O)SCC", "NC(=O)SCC", "*N"),
    ("a short-chain fatty alcohol", "*CCCO", "CCCCCCCCCCCCCCCCO", "*CCCCCCCCCCCCC"),
])
def test_group_specific_vetoes(name, core, target, piece):
    assert scope_conflict(name, core, target, (piece,))
