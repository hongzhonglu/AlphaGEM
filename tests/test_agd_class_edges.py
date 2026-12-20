"""A direct subclass needs more than related names or a common formula."""
from copy import deepcopy
from fractions import Fraction

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_class_edges as edges
from src.agd_formula_join import signature
from src.agd_union_catalogue import _encode_key


def _slot(mid, smiles, q):
    mol = Chem.MolFromSmiles(smiles)
    return dict(mid="CHEBI:" + mid, graph=Chem.MolToSmiles(mol), charge=0,
                formula=CalcMolFormula(mol), q=str(q), inchikey=Chem.MolToInchiKey(mol))


def _column():
    # Synthetic formal redox comparison; not used as data for the catalogue.
    return [_slot("1", "O=C1C=CC(=O)C=C1", -1), _slot("2", "Oc1ccc(O)cc1", 1),
            _slot("3", "CCO", -1), _slot("4", "CC=O", 1)]


def test_whole_column_orientation_and_fixed_participants():
    terms = _column()
    shape = dict(protons="0", fixed={"CHEBI:3": "-1", "CHEBI:4": "1"},
                 generic={"a": dict(graph=edges.parent._OX, q="-1"),
                          "b": dict(graph=edges.parent._RED, q="1")})
    assert edges._compare(terms, shape, 1)[0] == "verified"
    assert edges._compare(terms, shape, -1)[0] != "verified"
    inverse = [dict(t, q=str(-int(t["q"]))) for t in terms]
    assert edges._compare(inverse, shape, -1)[0] == "verified"
    for index, change in [(0, dict(q="-2")), (1, dict(role=1)), (2, dict(mid="CHEBI:17")),
                          (3, dict(mid="POLYMER:1")), (0, dict(q="1"))]:
        wrong = deepcopy(terms)
        wrong[index].update(change)
        assert edges._compare(wrong, shape, 1)[0] != "verified"
    pair = [_slot("2", "Oc1ccccc1O", 1), *terms[2:]]
    assert edges._compare([terms[0], *pair], shape, 1)[0] == "different_redox_graph"
    assert edges._compare(terms, dict(shape, protons="1"), 1)[0] == "proton_coupling_conflict"


def test_display_name_cannot_rescue_a_changed_graph_or_key(monkeypatch):
    source = _column()
    target = dict(partition="metabolic",
                  terms=[dict(t, mid=str(i), role=0, name="legacy") for i, t in enumerate(source)],
                  chemical_key=_encode_key(signature([(t["graph"], 0, Fraction(t["q"])) for t in source])))
    owl = {t["mid"]: dict(smiles_string=t["graph"], label="name", names={"name", "alias"},
                          inchi_key_string=t["inchikey"], inchi_string=Chem.MolToInchi(
                              Chem.MolFromSmiles(t["graph"]))) for t in source}

    def material(db, origin, code):
        return dict(smiles=owl[code]["smiles_string"], name="alias")

    monkeypatch.setattr(edges.direct, "_material", material)
    sign, rows = edges._identity(source, target, owl, None)
    assert sign == 1 and len(rows) == len(source)
    assert rows[0]["original_name"] == "legacy"
    assert rows[0]["chebi_name"] == "name" and rows[0]["rhea_name"] == "alias"
    for change in (dict(charge=-1), dict(q="-2"), dict(graph="O=C1C=CC=CC1=O"), dict(formula="C6H6O2")):
        bad = deepcopy(target)
        bad["terms"][0].update(change)
        with pytest.raises(ValueError):
            edges._identity(source, bad, owl, None)
    owl["CHEBI:1"]["inchi_key_string"] = source[0]["inchikey"][:-1] + "Z"
    with pytest.raises(ValueError):
        edges._identity(source, target, owl, None)


def test_uncertain_publisher_note_or_explicit_child_blocks_broadening():
    allowed = ("Unlike EC 7.1.1.2, this enzyme does not pump proteons of sodium ions "
               "across the membrane.")
    review = edges._notes(allowed)
    assert review[0]["reason"] == "no_ion_pumping_single_site"
    assert edges._notes(allowed + " It does not accept the substrate.") is None
    assert edges._notes(allowed + " -!- No activity with benzoquinone.") is None
    plain = dict(chemical_check="verified", source_ec=[], ec="ancestor", prior_link=False,
                 represented_by=[], adverse={}, note_review=review)
    assert edges._verdict(plain) == "verified"
    assert edges._verdict(dict(plain, source_ec=["other"], prior_link=True)) == "child_ec_conflict"
    assert edges._verdict(dict(plain, source_ec=["ancestor", "other"])) == "child_ec_conflict"
    assert edges._verdict(dict(plain, adverse={"origin": ["contradicted"]})) == "prior_counterevidence"
    assert edges._verdict(dict(plain, note_review=None)) == "negative_scope_note"
    assert edges._verdict(dict(plain, represented_by=["already"])) == "represented_ion"
    assert edges._verdict(dict(plain, prior_link=True)) == "prior_link"
