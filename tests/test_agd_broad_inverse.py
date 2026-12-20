"""Test indexed reconstruction and independent evidence on an artificial alkene."""

from fractions import Fraction
import sqlite3

import pytest
from rdkit import Chem

from src.agd_broad_inverse import _candidate, _limits, _resolve, _unpack
from src.agd_ionic_assignments import _signature
from src.agd_variant_space import sites


def _fixture():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE annotation_origin(source,accession,prior_id,basis);
        CREATE TABLE replay_equation(strict_structure, chemical_key);
        CREATE TABLE annotation_term(equation_id,slot,mid,role,q);
        INSERT INTO annotation_origin VALUES('BiGG','X','P','["reaction_accession"]');
        INSERT INTO annotation_term VALUES('P',0,'a',0,'-2'),('P',1,'a',1,'2');
    """)
    graph = "C/C=C/C"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(graph))
    spec = ("2-butene", "C4H8", 0, "CC=CC")
    axes, _ = sites(spec[3])
    form = dict(spec=spec, axes=axes, records={})
    desc = dict(axes=[[["a"], 2, []]], size="2", coupling=False, edits={},
                column=[["a", 0, "-2"], ["a", 1, "2"]])
    col = [(m, k, Fraction(q), spec[3]) for m, k, q in desc["column"]]
    inputs = ({}, {"a": spec}, {"a": form}, {"P": desc}, {"P": col})
    screen = dict(size="2", retained="2", axes=[dict(mids=["a"], count="2", radix="2", exclude=[])])
    target = [("x", "left", Fraction(-1), graph), ("y", "right", Fraction(1), graph)]
    rec = dict(graph=graph, name=spec[0], formula=spec[1], charge=spec[2], inchikey=key)
    data = dict(packet=dict(prior_targets=["P"]), accession="X", molecules=dict(x=rec, y=rec),
                chemical_key=_signature(target)[1])
    records = {(ns, "example"): {graph: dict(rec, source=ns, accession="example", names=[spec[0]])}
               for ns in ("ChEBI", "MetaCyc")}
    bank = records, {key: set(records)}, {}
    return db, "P", data, dict(slots=[0, 1]), target, inputs, screen, bank, {}


def test_original_scale_retained_and_both_compartments_replayed():
    args = _fixture()
    assert _candidate(*args) == "verified_drawing"
    proof = args[-1]
    assert proof["ordinal"] == "1"
    assert [t[2] for t in proof["terms"]] == ["-2", "2"]
    assert not proof["annotation_transfer"]
    args[0].execute("UPDATE annotation_term SET q='1' WHERE slot=1")
    assert _candidate(*args) == "changed_original_slots"


def test_shared_solute_cannot_flip_only_one_side():
    args = _fixture()
    args[4][1] = ("y", "right", Fraction(1), "C/C=C\\C")
    assert _candidate(*args) == "inconsistent_repeat"


def test_full_key_without_independent_exact_graph_is_not_a_receipt():
    args = _fixture()
    rec = args[-2][0]["MetaCyc", "example"]["C/C=C/C"]
    rec["graph"] = "C/C=C\\C"
    assert _candidate(*args) == "missing_independent_drawing"
    rec["graph"] = "C/C=C/C"
    args[-2][0]["ChEBI", "example"]["C/C=C/C"]["names"] = ["1-butene"]
    assert _candidate(*args) == "missing_independent_drawing"


def test_same_origin_twice_and_conflicting_originals_are_not_votes():
    row = dict(ordinal="1", accession="one", source_chemical_key="a", terms=[], decision="verified_drawing")
    assert _resolve([row, row]) == ("ambiguous_mapping", [])
    other = dict(row, accession="two")
    assert _resolve([row, other])[0] == "verified_drawing"
    assert _resolve([row, dict(other, ordinal="0", source_chemical_key="b")]) == ("competing_originals", [])


def test_replay_masks_reject_truncation_overlap_and_out_of_range_bits():
    job = (["a"], {}, {}, 0, 2)
    row = dict(mids=["a"], start=0, end=2, mask="0x1", counts=dict(passed=1, rejected=1))
    assert _unpack([job], [row])[0]["a"] == 1
    for jobs, items in (([job], []), ([job, job], [row, row]), ([job], [dict(row, mask="0x4")])):
        with pytest.raises(ValueError):
            _unpack(jobs, items)


def test_repeated_graph_is_not_evidence_for_ambiguity_or_exhaustion():
    screen = dict(undetermined="100", axes=[dict(mids=["a"])],
                  replay={"0": dict(assignment_id="x"), "1": dict(assignment_id="x")})
    proof = _limits(screen, dict(a={"records": {}}))
    assert not proof["multiple_drawings"] and not proof["exhaustively_screened"]
    screen["replay"]["2"] = dict(assignment_id="y")
    assert _limits(screen, dict(a={"records": {}}))["multiple_drawings"]
