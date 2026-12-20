"""Check identity, provenance and accounting of local phosphate projections."""
from contextlib import closing
import json
import sqlite3

import pytest
from rdkit import Chem

from src.agd_acid_register import _SCHEMA, _ion, _materialize, _sides
from src.agd_ionic_assignments import _signature
from src.agd_ionic_phosphate import _phosphate


_ACID = ("ethyl methyl phosphate", "C3H9O4P", 0, "CCOP(=O)(O)OC")
_ION = (_ACID[0], "C3H8O4P", -1, "CCOP(=O)([O-])OC")
_ACID_KEY = "XMNQCSOOUOJOLR-UHFFFAOYSA-N"
_ION_KEY = "XMNQCSOOUOJOLR-UHFFFAOYSA-M"


def _example():
    specs = {"a": _ACID, "w": ("water", "H2O", 0, "O"), "p": ("proton", "H", 1, "[H+]"),
             "b": ("ethanol", "C2H6O", 0, "CCO"), "c": ("methyl phosphate", "CH3O4P", -2, "COP(=O)([O-])[O-]")}
    slots = [["a", 0, "-1"], ["w", 0, "-1"], ["b", 0, "1"], ["c", 0, "1"], ["p", 0, "1"]]
    terms = [[m, k, q, _ION[3] if m == "a" else specs[m][3]] for m, k, q in slots]
    return specs, terms, _signature(terms)[1]


def test_acid_reference_does_not_prove_the_ionic_full_key():
    entry = dict(source="ChEBI", accession="CHEBI:12345", form="acid", inchikey=_ACID_KEY,
                 graph=_ACID[3], formula=_ACID[1], charge=0, inchi=Chem.MolToInchi(Chem.MolFromSmiles(_ACID[3])))
    proof = dict(original=dict(name=_ACID[0], graph=_ACID[3], formula=_ACID[1], charge=0, inchikey=_ACID_KEY),
                 graph=_ION[3], formula=_ION[1], charge=-1, inchikey=_ION_KEY, evidence=[entry],
                 id="P10_68e2840bfa3963bb0eca7c88aacc4190c472349c5b740b5ceb6462ac2ce4ea5d",
                 sites=[dict(center=3, element="P", hydroxyl=5, oxo=[4])],
                 forward=[[5, 5, "O", -1]], reverse=[[5, 5, "O", 1]])
    assert _ion(_ACID, proof)["inchikeys"] == [_ACID_KEY, _ION_KEY]
    for change in ({"evidence": []}, {"evidence": [dict(entry, accession="CHEBI:fixture")]},
                   {"inchikey": _ACID_KEY}, {"formula": _ACID[1]}, {"charge": 0},
                   {"evidence": [dict(entry, form="ion")]}, {"reverse": []}):
        with pytest.raises(ValueError):
            _ion(_ACID, {**proof, **change})


@pytest.mark.parametrize("reuse", [True, False])
def test_local_substitution_preserves_original_and_reuses_identical_ions(reuse):
    specs, terms, key = _example()
    ion = _phosphate(_ACID[1:])
    if reuse:
        specs["published"] = _ION
    graphs = {v[3]: [m] for m, v in specs.items()}
    currency = {("O", (("H", 2), ("O", 1)), 0): "CHEBI:15377",
                ("[H+]", (("H", 1),), 1): "CHEBI:15378"}
    with closing(sqlite3.connect(":memory:")) as db:
        for sql in _SCHEMA:
            db.execute(sql)
        child, drawing = _materialize(db, "example", key, terms, {"a": ion}, specs, graphs, currency)
        assert specs["a"] == _ACID and terms[0][0] == "a" and drawing[0][0] == ("published" if reuse else ion["id"])
        assert db.execute("SELECT count(*) FROM acid_compound").fetchone() == (int(not reuse),)
        assert db.execute("SELECT kind,strict_structure,ez_ready,flux_id FROM acid_equation WHERE id=?",
                          (child,)).fetchone() == ("derived", 1, 1, None)
        sides = [json.loads(x) for x, in db.execute("SELECT detail FROM acid_side")]
        assert len(sides) == 2 and all(x["assay_direction"] is None for x in sides)


def test_ledger_rejects_unbalanced_and_cross_site_protons_even_with_matching_signature():
    specs, terms, _ = _example()
    specs["a"] = _ION
    for wrong in (terms[:-1], terms[:-1] + [["p", 1, "1", "[H+]"]]):
        key = _signature(wrong)[1]
        with pytest.raises(ValueError, match="Unbalanced or changed"):
            _sides([t[:3] for t in wrong], key, specs, {})
