"""Independent cuts, symmetry and signed-identity controls."""
import json
import re
import sqlite3

import pytest
from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_acyl_members as members


@pytest.fixture()
def db():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_molecule(source, accession PRIMARY KEY, packet)")
    with rdBase.BlockLogs():
        yield db
    db.close()


def _row(db, terms):
    participants = []
    for number, q, smiles, name in terms:
        key = "CHEBI:" + str(number)
        mol = Chem.MolFromSmiles(smiles)
        formula = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol)).replace("*", "R")
        charge = Chem.GetFormalCharge(mol)
        ik = "" if "*" in smiles else Chem.MolToInchiKey(mol)
        data = dict(source="Rhea", id=key, name=name, smiles=smiles,
                    formula=formula, charge=charge, inchikey=ik)
        db.execute("INSERT OR IGNORE INTO annotation_molecule VALUES ('Rhea',?,?)",
                   (key, json.dumps(data)))
        participants.append(dict(accession=key, coefficient=str(abs(q)), charge=str(charge),
                                 formula=formula, inchikey=ik, signed_coefficient=str(q), name=name,
                                 side="left" if q < 0 else "right", location=""))
    return dict(participants=participants, complete_structure=all(t["inchikey"] for t in participants),
                rhea_status="Approved", known_source_locations=[], source_parse_issues=[],
                source_transport=False, source_balance=True)


def _equations(db, x, y, *, phospho=False, sense=1, label="an acyl-CoA", scale=1):
    fixed = [(1, -1, "O", "water"), (2, 2 if phospho else 1, "[H+]", "proton"),
             (3, 1, members._ADP if phospho else members._COA, "fixed")]
    core, name = ((members._PANT, "an acyl-4'-phosphopantetheine")
                  if phospho else (members._ACID, "a carboxylate"))
    outer = _row(db, fixed + [(4, -1, members._ACYL, label), (5, 1, core, name)])
    inner = fixed + [(6, -1, members.shared._join(members._ACYL, x), "a"),
                     (7, 1, members.shared._join(core, y), "b")]
    return outer, _row(db, [(k, q * sense * scale, g, n) for k, q, g, n in inner])


def test_double_end_requires_an_atom_permutation(db):
    tail = "*CCCCC(=O)[O-]"
    broad, concrete = _equations(db, tail, tail)
    proof = members.check(db, broad, concrete, 1)
    slot = proof["pair"][1]
    mol = Chem.MolFromSmiles(slot["graph"])
    witness = slot["symmetry"]
    i, j = (mol.GetBondWithIdx(k) for k in witness["bonds"])
    image = witness["atom_permutation"]
    assert sorted(image) == list(range(mol.GetNumAtoms()))
    assert {image[i.GetBeginAtomIdx()], image[i.GetEndAtomIdx()]} == {j.GetBeginAtomIdx(), j.GetEndAtomIdx()}
    assert not proof["direct_child_ec"] and not proof["parent_ec_transfer"]
    json.dumps(proof)


def test_inequivalent_carboxylate_ends_do_not_collapse():
    assert members._cut(members._ACID, members._canon("O=C([O-])[C@H](O)CCC(=O)[O-]")) is None


def test_preserve_bound_acyl_group_and_supplied_sign(db):
    broad, concrete = _equations(db, "*C/C=C/C", "*C/C=C/C", phospho=True, sense=-1)
    assert members.check(db, broad, concrete, 1) is None
    result = members.check(db, broad, concrete, -1)
    assert result["family"] == "acyl_diphosphate_cleavage"
    assert result["pair"][1]["symmetry"] is None
    concrete["source_transport"] = True
    assert members.check(db, broad, concrete, -1) is None


@pytest.mark.parametrize("x,y", [("*C/C=C/C", "*C/C=C\\C"), ("*[C@H](F)C", "*[C@@H](F)C"),
                                ("*CCC", "*C(C)C")])
def test_same_formula_different_acyl_graph_is_not_conservation(db, x, y):
    broad, concrete = _equations(db, x, y, phospho=True)
    assert members.check(db, broad, concrete, 1) is None


def test_graph_match_cannot_broaden_narrower_published_scope(db):
    broad, concrete = _equations(db, "*CCC", "*CCC", label="a fatty acyl-CoA")
    assert members.check(db, broad, concrete, 1) is None


def test_balanced_rescaling_does_not_replace_exact_fixed_terms(db):
    broad, concrete = _equations(db, "*C", "*C", scale=2)
    assert members.check(db, broad, concrete, 1) is None
