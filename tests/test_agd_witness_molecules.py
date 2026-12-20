"""R15 chemical controls: an authentic member drawing is not, alone, a complete column."""
from hashlib import sha256
import json
import sqlite3

import pytest
from rdkit import Chem

from src.agd_ionic_assignments import _signature
from src.agd_witness_molecules import _column, _joint


_OLD = "CC(O)C(=O)O"
_ACID = "C[C@H](O)C(=O)O"
_BASE = "C[C@H](O)C(=O)[O-]"
_GRAPH = {"acid": _ACID}
_SPEC = {"acid": ("lactic acid", "C3H6O3", 0, _OLD)}
_TARGET = _signature([("acid", 0, "-1", _ACID), ("base", 0, "1", _BASE), ("h", 0, "1", "[H+]")])
_HISTORY = "AH[0] <=> A[0] + H[0]"
_COPY = "1 metacycM:H@c + 1 metacycM:A@c = 1 metacycM:AH@c"
_PACKET = dict(source="MetaCyc", id="example", issue="", equation=_HISTORY, selected="history",
               terms=[["AH", "0", "-1"], ["A", "0", "1"], ["H", "0", "1"]],
               source_equations={"history": _HISTORY, "xref": _COPY})


@pytest.fixture
def example():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_molecule(source,accession,packet,graph,issue)")
    for cid, graph, f, z, key in (
        ("AH", _OLD, "C3H6O3", 0, "JVTAAEKCZFNVCJ-UHFFFAOYSA-N"),
        ("A", _BASE, "C3H5O3", -1, "JVTAAEKCZFNVCJ-REOHCLBHSA-M"),
        ("H", "[H+]", "H", 1, "GPRLSGONYQIRFK-UHFFFAOYSA-N"),
    ):
        packet = dict(id=cid, source="MetaCyc", name=cid, origin="structure_archive",
                      smiles=graph, formula=f, charge=z, historical_inchikey=key)
        unresolved = cid == "AH"
        db.execute("INSERT INTO annotation_molecule VALUES('MetaCyc',?,?,?,?)",
                   (cid, json.dumps(packet), "" if unresolved else graph,
                    "graph_formula_charge_or_stereo" if unresolved else ""))
    block = Chem.MolToMolBlock(Chem.MolFromSmiles(_ACID))
    digest = sha256(block.encode()).hexdigest()
    item = dict(source="MetaCyc", accession="AH", source_key="JVTAAEKCZFNVCJ-REOHCLBHSA-N",
                links=[dict(source="MetaCyc", accession="AH", direct=True)], sdf_sha256=digest,
                same_graph=False, geometry_not_in_key=False, archived_smiles=_OLD, wedge_atoms=[2],
                inchi="InChI=1S/C3H6O3/c1-2(4)3(5)6/h2,4H,1H3,(H,5,6)/t2-/m0/s1")
    materials = {"AH": [(block, digest)]}, {"AH": [(_OLD, "C3H6O3", "0")]}
    try:
        yield db, item, materials
    finally:
        db.close()


def _outcome(example, record=_TARGET, changes=_GRAPH, packet=_PACKET):
    db, item, materials = example
    return _joint(db, packet, "example", {"AH": [("acid", item)]}, changes, _SPEC, record, materials)[0]


def test_complete_column_and_opposite_orientations(example):
    assert _outcome(example) == "verified"
    reverse = _signature([("x", 0, "2", _ACID), ("y", 0, "-2", _BASE), ("z", 0, "-2", "[H+]")])
    assert _outcome(example, reverse) == "verified"


@pytest.mark.parametrize("xref", [
    "1 metacycM:A@c = 1 metacycM:AH@c",
    _COPY.replace("1 metacycM:H", "2 metacycM:H"),
    _COPY.replace("H@c +", "H@p +"),
    _COPY.replace("metacycM:A@", "keggC:A@"),
])
def test_history_and_replay_must_agree_on_signed_sites(xref):
    assert _column(dict(_PACKET, source_equations=dict(history=_HISTORY, xref=xref)), "example") is None


def test_every_slot_has_to_be_verified_together(example):
    assert _outcome(example, changes=dict(_GRAPH, other="O")) == "missing_joint_slot"
    lost_proton = _signature([("acid", 0, "-1", _ACID), ("base", 0, "1", _BASE)])
    assert _outcome(example, lost_proton) == "source_column_mismatch"
    example[0].execute("UPDATE annotation_molecule SET issue='ambiguous' WHERE accession='A'")
    assert _outcome(example) == "unconfirmed_fixed_slot"


def test_enantiomer_differs_despite_identical_formula_and_charge(example):
    opposite = _ACID.replace("@", "@@")
    other = _signature([("acid", 0, "-1", opposite), ("base", 0, "1", _BASE), ("h", 0, "1", "[H+]")])
    assert _outcome(example, other, {"acid": opposite}) == "source_stereo_mismatch"


def test_ligand_or_indirect_xref_cannot_replace_a_direct_source_frame(example):
    _, item, materials = example
    item["source"] = "CCD"
    assert _outcome(example) == "missing_direct_frame"
    item["source"] = "MetaCyc"
    item["links"][0]["direct"] = False
    assert _outcome(example) == "missing_direct_frame"
    item["links"][0]["direct"] = True
    materials[0]["AH"].append(materials[0]["AH"][0])
    assert _outcome(example) == "missing_direct_frame"
