"""The archived formula and historical ion SMILES must remain separate."""
from contextlib import closing
import json
import sqlite3

from src.agd_ionic_phosphate import _phosphate
from src.agd_primary_other import _member, _review
from src.agd_union_external import _parse


def _snapshot(code, name, acid, ion, key, charge="1"):
    slot = dict(mid="m" + code, preferred="metacycM:" + code, source_id="MNXM" + code,
                graph=acid, formula="C9H22N2O4P", charge=int(charge), inchikey=key + "O")
    edit = _phosphate((slot["formula"], slot["charge"], acid))
    source = dict(name=name, graph=acid, formula=slot["formula"], charge=slot["charge"], inchikey=key + "O")
    proof = dict(original=source, id=edit["id"], graph=ion, formula="C9H21N2O4P", charge=0, evidence=[],
                 inchikey=key + "N", source_id=slot["source_id"], forward=edit["forward"],
                 reverse=edit["reverse"], sites=edit["original_atom_sites"])
    archive = dict(external_id=code, smiles=acid, formula=slot["formula"], charge=charge)
    history = dict(id=code, smiles=ion, formula=slot["formula"], charge="10000000",
                   inchikey=key + "N", names=name)
    return slot, proof, archive, history


def _first():
    return _snapshot("1", "phosphinate", "COP(=O)(O)[C@@H](C)NC(=O)[C@@H]([NH3+])CC(C)C",
                     "COP(=O)([O-])[C@@H](C)NC(=O)[C@@H]([NH3+])CC(C)C", "FAFZUMKTUFBUAA-YUMQZZPRSA-")


def test_historical_key_is_for_the_ion_not_the_acid():
    slot, proof, archive, history = _first()
    result = _member(slot, proof, archive, history)
    assert result["form"] == "acid" and result["inchikey"] == slot["inchikey"]
    assert result["history"]["inchikey"] == proof["inchikey"]
    assert result["history"]["charge_unknown"] and not result["history"]["ion_record_verified"]
    for change in (dict(smiles=slot["graph"]), dict(inchikey=slot["inchikey"]),
                   dict(formula=proof["formula"]), dict(id="other")):
        assert not _member(slot, proof, archive, {**history, **change})
    assert not _member(slot, proof, dict(archive, charge="0"), history)
    assert not _member(slot, dict(proof, reverse=[]), archive, history)


def test_one_witness_cannot_rescue_an_incomplete_original_column():
    slot, proof, archive, history = _first()
    equation = "(1) 1[0] + (1) A[0] => (1) B[0] + (1) 2[0]"
    terms, issue = _parse(equation, "history")
    assert not issue
    packet = dict(source="MetaCyc", id="test", selected="history", equation=equation,
                  terms=terms, refs={"MNX": ["MNXR"]})
    # Deliberately incomplete: a plausible pair of molecules does not justify other slots.
    row = dict(ledger=dict(preferred="metacycR:test", slots=[dict(slot, role=0, coefficient="-1")]),
               proofs={slot["mid"]: proof}, protons=dict(transport_coupling_changed=False, net_change="0"),
               accession="MNXR")
    stock = ({"test": {"equation": equation}}, {"1": history}, {"1": archive},
             {k + "1": {slot["source_id"]} for k in ("metacycM:", "metacyc.compound:")})
    with closing(sqlite3.connect(":memory:")) as db:
        db.execute("CREATE TABLE annotation_origin(source,accession,prior_id)")
        db.execute("CREATE TABLE annotation_source(source,accession,packet)")
        db.execute("INSERT INTO annotation_origin VALUES('MetaCyc','test','p')")
        db.execute("INSERT INTO annotation_source VALUES('MetaCyc','test',?)", (json.dumps(packet),))
        assert not _review(db, "p", row, stock)
        assert not _review(db, "p", row, (*stock[:3], {}))
