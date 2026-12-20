"""Offline controls for the R24 publication interface."""
from hashlib import sha256
import json
import sqlite3

import pytest
from rdkit import Chem

from src import agd_clause_kegg as kegg


def _compound(smiles="OP(=O)(O)O", formula="H3PO4", cid="C00001"):
    raw = Chem.MolToMolBlock(Chem.MolFromSmiles(smiles)) + f"\n> <ENTRY>\ncpd:{cid}\n\n$$$$\n"
    row = dict(FORMULA=formula, NAME="Phosphoric acid; Orthophosphate", REACTION="R00001 R00002")
    return kegg._molecule("C00001", (row, {"file": "entry"}), (raw, {"file": "mol"}))


def test_element_counts_charge_and_entry_identity_are_independent():
    acid = _compound()
    assert acid["issue"] == ""
    assert acid["formula"] == "H3PO4" and acid["drawing_formula"] == "H3O4P"
    assert acid["charge"] == 0
    assert _compound("OP(=O)(O)[O-]", "H2PO4")["charge"] == -1
    assert _compound("OP(=O)(O)[O-]")["issue"] == "different_composition"
    assert _compound(cid="C00002")["issue"] == "missing_identity"


def test_a_single_drawn_unit_cannot_certify_variable_length():
    result = _compound("CCO", "CH4O(CH2)n")
    assert result["issue"] == "variable_or_missing_formula"
    assert result["formula"] == "CH4O(CH2)n" and result["drawing_formula"] == "C2H6O"
    assert result["receipt"]["mol"]["file"] == "mol"


def test_no_ec_or_partial_ec_is_not_a_reason_to_discard_the_equation():
    data = dict(DEFINITION="Example transfer", EQUATION="2 C00001 + C00002 <=> C00003")
    record = kegg._equation((data, {}))
    assert not record["issue"] and record["ec"] == []
    assert record["name"] == data["DEFINITION"]
    assert record["terms"] == [["C00001", "0", "-2"], ["C00002", "0", "-1"], ["C00003", "0", "1"]]
    record = kegg._equation((dict(data, ENZYME="1.1.1.- 2.4.1.10"), {}))
    assert record["ec"] == ["1.1.1.-", "2.4.1.10"]
    assert record["complete_ec"] == ["2.4.1.10"]


def test_only_bound_ids_and_verified_bytes_are_read(tmp_path):
    folder = tmp_path / kegg._FOLDER
    folder.mkdir(parents=True)
    path = folder / "batch.txt"
    text = b"captured record"
    path.write_bytes(text)
    url = kegg._BASE + "rn:R00001+rn:R00002"
    receipt = dict(ids=["R00001", "R00002"], url=url, sha256=sha256(text).hexdigest())
    assert kegg._file(tmp_path, path.name, receipt)[0] == text.decode()
    with pytest.raises(ValueError, match="request"):
        kegg._file(tmp_path, path.name, dict(receipt, ids=["R00002"]))
    with pytest.raises(ValueError, match="response"):
        kegg._file(tmp_path, path.name, dict(receipt, final=kegg._BASE + "rn:R00001"))
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="Frozen input changed"):
        kegg._file(tmp_path, path.name, receipt)


def test_scope_is_derived_from_the_ledger_and_requires_unique_parents():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE acid_original(parent TEXT,detail TEXT)")
    db.executemany("INSERT INTO acid_original VALUES (?,?)",
                   [(str(i), json.dumps({"ledger": {"preferred": f"keggR:R{i:05d}"}})) for i in range(1, 96)])
    db.execute("INSERT INTO acid_original VALUES ('extra','{}')")
    assert len(kegg._codes(db)) == 95
    db.execute("UPDATE acid_original SET detail=(SELECT detail FROM acid_original WHERE parent='1') WHERE parent='2'")
    with pytest.raises(ValueError, match="unique"):
        kegg._codes(db)
