"""A directionally linked class member must retain its whole substrate graph."""
import re

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src.agd_clause_member import decide


_TRANSFER = "ATP + nucleoside diphosphate = ADP + nucleoside triphosphate"
_RIBO = "a ribonucleoside 5'-diphosphate + ATP = a ribonucleoside 5'-triphosphate + ADP"
_DEOXY = _RIBO.replace("ribonucleoside", "2'-deoxyribonucleoside")
_SUGAR = "ADP-sugar + H2O = AMP + alpha-D-aldose 1-phosphate"
_ADO = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO{})[C@@H](O)[C@H]1O"
_CYD = "Nc1nc(=O)n([C@@H]2O[C@H](CO{})[C@@H](O)[C@H]2O)cc1"
_DCYD = "Nc1nc(=O)n([C@H]2C[C@H](O)[C@@H](CO{})O2)cc1"
_P = "P(=O)(O)O"


def _hierarchy(reaction):
    ec = "2.7.4.6" if reaction == _TRANSFER else "3.6.1.21"
    return dict(ec=ec, code="R90001", parent="R90000", relation="child", role="child", issue="",
                reaction=reaction + " [RN:R90000]", all_reac="R90000 > R90001 R90002; (other) R90003",
                bases=["R90000"], brite=[["br08201", ec, "R90001"]],
                iubmb=[["br08202", ec, "R90000", "R90001"]])


def _rows(*graphs):
    result = []
    for i, graph in enumerate(graphs):
        mol = Chem.MolFromSmiles(graph)
        formula = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
        result.append(dict(mid=str(i), q="-1" if i < 2 else "1", graph=Chem.MolToSmiles(mol),
                           formula=formula, charge=Chem.GetFormalCharge(mol)))
    return result


def _transfer(acceptor, product=None):
    return _rows(_ADO.format(_P * 3), acceptor.format(_P * 2), _ADO.format(_P * 2),
                 (product or acceptor).format(_P * 3))


def _evaluate(reaction, statements, rows, target=None, **changes):
    h = _hierarchy(reaction)
    h.update(changes)
    return decide(h["ec"], statements, rows, target or rows, h)


def test_correct_ribose_and_deoxyribose_clauses_with_signed_orientation():
    for template, wanted, other in ((_CYD, _RIBO, _DEOXY), (_DCYD, _DEOXY, _RIBO)):
        rows = _transfer(template)
        inverse = [dict(t, q=str(-int(t["q"]))) for t in rows]
        verdict, info = _evaluate(_TRANSFER, {wanted, other}, rows, inverse)
        assert verdict == "registered" and info["statement"] == wanted and info["scale"] == -1
        assert _evaluate(_TRANSFER, {other}, rows)[0] == "no_matching_nucleoside_clause"
        assert _evaluate(_TRANSFER, {wanted}, inverse)[1]["orientation"] == -1


def test_no_inheritance_without_unique_reciprocal_child_and_primary_clause():
    rows = _transfer(_CYD)
    for change in (dict(role="step"), dict(relation="other"), dict(issue="wrong_parent"),
                   dict(all_reac="R90000 > R90002; (other) R90001"), dict(brite=[]),
                   dict(iubmb=[["br08202", "2.7.4.6", "R90002", "R90001"]]),
                   dict(reaction="(1a) " + _TRANSFER + " [RN:R90000]")):
        h = dict(_hierarchy(_TRANSFER), **change)
        assert decide(h["ec"], {_RIBO}, rows, rows, h)[0] == "unverified_class_hierarchy"


def test_same_formula_cannot_cover_a_base_switch_or_wrong_sugar_configuration():
    # Moving an identical substituent between two nucleobase carbons preserves mass.
    left, right = _CYD.replace("cc1", "c(C)c1"), _CYD.replace("cc1", "cc1C")
    rows = _transfer(left, right)
    assert _evaluate(_TRANSFER, {_RIBO}, rows)[0] == "nucleoside_not_conserved"
    assert _evaluate(_TRANSFER, {_RIBO}, _transfer(left), _transfer(right))[0] == "different_complete_column"
    wrong = _CYD.replace("[C@@H]2", "[C@H]2")
    assert _evaluate(_TRANSFER, {_RIBO}, _transfer(wrong))[0] == "not_linear_5_prime_nucleotide"
    three_prime = _CYD.replace("(CO{})[C@@H](O)", "(CO)[C@@H](O{})")
    assert _evaluate(_TRANSFER, {_RIBO}, _transfer(three_prime))[0] == "not_linear_5_prime_nucleotide"


def test_unaltered_alpha_d_sugar_and_not_a_relocated_phosphate():
    ribose = "[C@H]1O[C@H](CO)[C@@H](O)[C@H]1O"
    beta = ribose.replace("[C@H]1O", "[C@@H]1O", 1)
    distal = "C[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O"

    def hydrolysis(site, product):
        # Ring 1 is still open on the adenosine while the second sugar is read.
        rows = _rows(_ADO.format(_P * 2 + site.replace("1", "3")), "O", _ADO.format(_P), "O" + _P + product)
        return _evaluate(_SUGAR, {_SUGAR}, rows)

    assert hydrolysis(ribose, ribose)[0] == "registered"
    assert hydrolysis(beta, beta)[0] == "not_alpha_d_aldose_1_phosphate"
    verdict, evidence = hydrolysis(distal, ribose)
    assert verdict == "sugar_phosphate_linkage_not_conserved"
    assert evidence["hydrolysed"] != evidence["observed"]
