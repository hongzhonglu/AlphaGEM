"""Negative controls for coincident standard keys and an unrelated repeat slot."""
import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_series_member as names


def _record(cid, graph):
    mol = Chem.MolFromSmiles(graph)
    return dict(CID=cid, SMILES=graph, InChI=Chem.MolToInchi(mol), InChIKey=Chem.MolToInchiKey(mol),
                Charge=Chem.GetFormalCharge(mol), MolecularFormula=CalcMolFormula(mol), IUPACName=str(cid))


def _term(record):
    return dict(mid="CHEBI:x", graph=Chem.MolToSmiles(Chem.MolFromSmiles(record["SMILES"])),
                inchikey=record["InChIKey"], formula=record["MolecularFormula"],
                charge=record["Charge"], parent_mid="POLYMER:1", parent="CHEBI:p")


def test_same_key_charge_and_formula_do_not_choose_a_proton_site():
    neutral = _record(1, "NCC(=O)O")
    ion = _record(2, "[NH3+]CC(=O)[O-]")
    assert all(neutral[k] == ion[k] for k in ("Charge", "MolecularFormula", "InChIKey"))
    parsed = {"1": _term(neutral)["graph"], "2": _term(ion)["graph"]}
    chosen, rejected = names.paired._match(_term(ion), [neutral, ion], parsed)
    assert chosen == ion
    assert [item["cid"] for item in rejected] == [1]
    with pytest.raises(ValueError, match="exact structure"):
        names.paired._match(_term(ion), [neutral], parsed)


def test_name_that_drops_double_bond_configuration_is_insufficient():
    trans = _record(1, "C/C=C/C")
    with pytest.raises(ValueError, match="exact structure"):
        names.paired._match(_term(trans), [trans], {"1": "CC=CC"})


def test_exact_child_cannot_move_to_an_unrelated_polymer_slot():
    entry = _term(_record(1, "C/C=C/C"))
    proof = dict(member=entry["mid"], parent=entry["parent"], relation="rdfs:subClassOf",
                 owl_sha256=names.direct._CHEBI_SHA)
    term = dict(entry, name="trans-but-2-ene", evidence=proof)
    name = dict(name=term["name"], aliases=[])
    names._verify(term, entry, name)
    for wrong in (dict(term, parent_mid="POLYMER:2"), dict(term, evidence=dict(proof, parent="CHEBI:q"))):
        with pytest.raises(ValueError, match="Conflicting"):
            names._verify(wrong, entry, name)
