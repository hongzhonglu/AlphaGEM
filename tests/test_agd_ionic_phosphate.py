"""Controls for the R10 phosphate notation audit, independent of production assets."""
from fractions import Fraction
import json
import sqlite3

from rdkit import Chem

from src.agd_ionic_phosphate import _audit, _phosphate


def test_only_unambiguous_terminal_p_oh_is_edited():
    assert _phosphate(("C5H13O4P", 0, "CCC(C)OP(=O)(O)OC")) is None  # missing carbon stereo
    assert _phosphate(("C2H7O4P", 0, "CCOP(=O)(O)O")) is None  # two equivalent OH groups
    assert _phosphate(("C3H8O4P", 0, "CCOP(=O)(O)OC")) is None  # wrong formula
    assert _phosphate(("C3H9O4P", -1, "CCOP(=O)(O)OC")) is None  # wrong charge
    a, b = [_phosphate(("C5H13O4P", 0, g))
            for g in ("CC[C@@H](C)OP(=O)(O)OC", "CC[C@H](C)OP(=O)(O)OC")]
    assert a["id"] != b["id"] and a["inchikeys"][1] != b["inchikeys"][1]
    assert a["intermediate"] == "CC[C@@H](C)OP(=O)([O-])OC"
    assert a["charge"] == -1 and a["formula"] == "C5H12O4P"
    assert a["forward"] == [[7, 7, "O", -1]] and a["reverse"] == [[7, 7, "O", 1]]


def _transport(*, conflict=False, source="CCOP(=O)(O)OC", role="outside"):
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE annotation_molecule(source,accession,packet,graph,issue);
        CREATE TABLE annotation_origin(source,accession,prior_id);
        CREATE TABLE annotation_source(source,accession,packet);
        CREATE TABLE ionic_trial(parent,target,decision);
        CREATE TABLE ionic_phosphate(parent,decision,detail);
        INSERT INTO annotation_origin VALUES('MNX','R','T');
        INSERT INTO ionic_trial VALUES('T','prior','verified_column');
    """)
    mol = dict(source="MNX", id="A", smiles=source, formula="C3H9O4P", charge=0,
               inchikey="wrong" if conflict else Chem.MolToInchiKey(Chem.MolFromSmiles(source)))
    eq = dict(source="MNX", id="R", issue="", balance_flag="B", refs={},
              terms=[["A", "inside", "-1"], ["A", role, "1"]])
    db.execute("INSERT INTO annotation_molecule VALUES('MNX','A',?,'','graph_formula_charge_or_stereo')",
               (json.dumps(mol),))
    db.execute("INSERT INTO annotation_source VALUES('MNX','R',?)", (json.dumps(eq),))
    acid = "C3H9O4P", 0, "CCOP(=O)(O)OC"
    ion = _phosphate(acid)
    molecules = {"a": acid, "b": acid, "h": ("H", 1, "[H+]"),
                 ion["id"]: (ion["formula"], ion["charge"], ion["intermediate"])}
    cohort = {"T": ("transport", [("a", 0, Fraction(-1)), ("b", 1, Fraction(1))], {"a", "b"})}
    _audit(db, molecules, cohort, {"a": ion, "b": ion}, "h")
    status, raw = db.execute("SELECT decision,detail FROM ionic_phosphate").fetchone()
    db.close()
    return status, json.loads(raw)


def test_cross_membrane_repeated_graph_needs_opposite_local_protons():
    status, detail = _transport()
    assert status == "source_backed_normalization"
    assert detail["registered_targets"] == ["prior"]
    assert detail["flux_bounds"] == [0, 0] and not detail["ec"]
    assert not detail["independent_ionic_evidence"]
    assert detail["acid_edits"]["a"]["id"] == detail["acid_edits"]["b"]["id"]
    assert detail["protons"]["net_change"] == "0"
    assert detail["protons"]["transport_coupling_changed"]
    assert detail["protons"]["change"] == {"0": "-1", "1": "1"}
    assert [t for t in detail["calculated_terms"] if t[0] == "h"] == [["h", 0, "-1"], ["h", 1, "1"]]


def test_no_exact_original_for_wrong_key_isomer_or_compartment():
    for case in (dict(conflict=True), dict(source="CCCOP(=O)(O)O"), dict(role="inside")):
        status, detail = _transport(**case)
        assert status == "no_exact_original"
        assert not detail["originals"] and detail["rejected"]
