"""Synthetic signed columns: no sequence, species or EC assumptions."""
from copy import deepcopy
import json
import re

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_group_slots as slots


@pytest.fixture
def columns(monkeypatch):
    database = {}
    monkeypatch.setattr(slots.direct, "_material", lambda db, origin, mid: db[mid])

    def record(terms, concrete=True):
        participants = []
        for smiles, q, *class_formula in terms:
            mol = Chem.MolFromSmiles(smiles)
            mid = "CHEBI:" + smiles
            charge = Chem.GetFormalCharge(mol)
            f = class_formula[0] if class_formula else re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
            key = "" if class_formula else Chem.MolToInchiKey(mol)
            database[mid] = dict(smiles=smiles, charge=charge, formula=f, inchikey=key)
            participants.append(dict(accession=mid, location="", side="left" if q < 0 else "right",
                                     coefficient=str(abs(q)), signed_coefficient=str(q), formula=f,
                                     charge=str(charge), inchikey=key or None))
        return dict(rhea_status="Approved", source_transport=False, known_source_locations=[],
                    source_parse_issues=[], source_balance=True, complete_structure=concrete,
                    chemistry_issues=[] if concrete else ["missing_or_unsupported_composition"],
                    participants=participants)

    return database, record


def test_haloalkane_signed_column_and_halogen_site(columns):
    db, record = columns
    outer = record([("O", -1), ("[H+]", 1), ("*C*", -1, "CH2RX"),
                    ("*CO", 1, "CH3OR"), ("[*-]", 1, "X")], False)

    def child(a, b, x="[Cl-]", sign=1):
        return record([(a, -sign), ("O", -sign), (x, sign), (b, sign), ("[H+]", sign)])

    result = slots.check(db, outer, child("ClCCCl", "ClCCO"), 1)
    assert result["retained_halogen_count"] == 1 and len(result["equivalent_x_sites"]) == 2
    assert json.loads(json.dumps(result)) == result
    reverse = child("CCl", "CO", sign=-1)
    assert slots.check(db, outer, reverse, -1)["methyl_limit_r_is_h"]
    assert slots.check(db, outer, reverse, 1) is None
    assert slots.check(db, outer, child("CCBr", "CCO"), 1) is None
    assert slots.check(db, outer, child("CC(C)Cl", "CC(C)O"), 1) is None
    assert slots.check(db, outer, child("CCCCl", "CC(C)O"), 1) is None
    assert slots.check(db, outer, child("C=CCCl", "C=CCO"), 1) is None
    assert slots.check(db, outer, child("BrCCCl", "OCCCl", "[Br-]"), 1)
    assert slots.check(db, outer, child("BrCCCl", "OCCCl", "[Cl-]"), 1) is None


def test_haloacetate_requires_every_fixed_graph(columns):
    db, record = columns
    outer = record([("O", -1), ("[H+]", 1), ("*CC(=O)[O-]", -1, "C2H2O2X"),
                    ("OCC(=O)[O-]", 1), ("[*-]", 1, "X")], False)
    inner = record([("O", -1), ("[H+]", 1), ("ICC(=O)[O-]", -1),
                    ("OCC(=O)[O-]", 1), ("[I-]", 1)])
    assert slots.check(db, outer, inner, 1)["halogen"] == "I"
    for change in (dict(location="in"), dict(signed_coefficient="2"), dict(inchikey="changed")):
        bad = deepcopy(inner)
        bad["participants"][3].update(change)
        assert slots.check(db, outer, bad, 1) is None


def test_dipeptide_collapsed_occurrences_keep_order_and_stereo(columns):
    db, record = columns
    template = record([("O", -1), ("[NH3+][C@@H](*)C(=O)N[C@@H](*)C(=O)[O-]", -1, "C4H6N2O3R2"),
                       ("[NH3+][C@@H](*)C(=O)[O-]", 2, "C2H4NO2R")], False)
    ala = "[NH3+][C@@H](C)C(=O)[O-]"
    gly = "[NH3+]CC(=O)[O-]"
    ag = "[NH3+][C@@H](C)C(=O)NCC(=O)[O-]"
    ga = "[NH3+]CC(=O)N[C@@H](C)C(=O)[O-]"
    aa = "[NH3+][C@@H](C)C(=O)N[C@@H](C)C(=O)[O-]"

    def check(peptide, *products):
        child = record([("O", -1), (peptide, -1), *products])
        return slots.check(db, template, child, 1)

    one = check(ag, (gly, 1), (ala, 1))
    two = check(ga, (gly, 1), (ala, 1))
    assert one["ordered_members"] == two["ordered_members"][::-1]
    assert one["geometry"] == ["L_alpha_geometry", "achiral_glycine_r_is_h"]
    double = check(aa, (ala, 2))
    assert double["ordered_members"] == ["CHEBI:" + ala] * 2
    assert not check(aa, (ala, 1))
    # Both the drawn peptide and product have been inverted: matching the
    # cleavage products is insufficient without checking the parent's L class.
    assert not check(ag.replace("@@", "@"), (gly, 1), (ala.replace("@@", "@"), 1))
    assert not check(ag, (gly, 1), (ala.replace("@@", "@"), 1))
