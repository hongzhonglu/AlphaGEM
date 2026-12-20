"""Read-only chemistry: reject flattened sites, accidental multipliers and isomer substitutions."""
import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_relative_series as relative


def _term(mid, g, f, z, q, role):
    return dict(mid=mid, graph=g, formula=f, charge=z, q=str(q), role=role)


def test_ionic_comparison_cannot_turn_local_acid_dissociation_into_a_proton_pump():
    acid = _term("acid", "CC(=O)O", "C2H4O2", 0, -1, 0)
    base = _term("base", "CC(=O)[O-]", "C2H3O2", -1, -1, 0)
    other = _term("water", "O", "H2O", 0, 1, 1)
    proton = _term("h", "[H+]", "H", 1, -1, 0)
    assert relative._relative_match([acid, other], [base, other, proton])
    assert not relative._relative_match([acid, other], [base, other, dict(proton, role=1)])
    assert not relative._relative_match([acid, other], [base, dict(other, role=0), proton])


def test_nonordinary_locations_are_not_invented_or_folded():
    slots = {"POLYMER:3": dict(strict_children=1), "POLYMER:4": dict(strict_children=1)}
    terms = [dict(location="In", accession="POLYMER:3", signed_coefficient="-1"),
             dict(location="Out", accession="POLYMER:4", signed_coefficient="1"),
             dict(location="", accession="X", signed_coefficient="-1")]
    record = dict(participants=terms, source_transport=True, rhea_status="Approved")
    assert relative._assign(record, slots, {}) == ("incomplete_relative_roles", [])
    terms[-1].update(location="Out", signed_coefficient=None)
    assert relative._assign(record, slots, {}) == ("independent_transport_multiplier", [])
    assert relative._assign(dict(record, rhea_status="Preliminary"), slots, {}) == ("preliminary", [])
    with pytest.raises(ValueError, match="Unmarked relative"):
        relative._assign(dict(record, source_transport=False), slots, {})


def test_shared_heavy_formula_does_not_hide_an_ionic_representative():
    # The two C2O2 graphs differ in oxidation state. An H+ edit applies
    # to the acid slot only, in the same relative position.
    a = _term("acid", "CC(=O)O", "C2H4O2", 0, -1, 1)
    b = _term("diol", "OCCO", "C2H6O2", 0, 1, 1)
    c = _term("water", "O", "H2O", 0, 1, 0)
    base = _term("base", "CC(=O)[O-]", "C2H3O2", -1, -1, 1)
    h = _term("h", "[H+]", "H", 1, -1, 1)
    assert relative._relative_match([a, b, c], [a, b, c])
    assert relative._relative_match([a, b, c], [b, c, base, h])
    assert not relative._relative_match([a, b, c], [b, c, base, dict(h, role=0)])
    assert not relative._relative_match([a, b, c], [dict(base, q="1"), c, base, h])


def test_relative_key_preserves_locations_even_if_global_mass_balance_holds():
    # A + B = C + D. Exchanging all labels is harmless; moving one species is not.
    ts = [_term("a", "CO", "CH4O", 0, -1, 0), _term("b", "C=C", "C2H4", 0, -1, 1),
          _term("c", "C", "CH4", 0, 1, 0), _term("d", "CC=O", "C2H4O", 0, 1, 1)]
    key = relative._key(ts)
    assert key == relative._key([dict(t, role=1-t["role"]) for t in ts])
    assert key != relative._key([dict(ts[0], role=1), *ts[1:]])
    with pytest.raises(ValueError, match="unbalanced"):
        relative._key([dict(ts[0], q="-2"), *ts[1:]])


def test_source_count_is_constrained_by_the_complete_carbon_difference():
    row = [dict(accession=k, side=side, coefficient=c, signed_coefficient=None if c == "N" else "1")
           for k, side, c in [("starter", "left", "1"), ("unit", "left", "N"),
                              ("end", "right", "1"), ("byproduct", "right", "N")]]
    fixed = {k: dict(graph="", formula=f) for k, f in zip(["starter", "unit", "end", "byproduct"],
             ["C15H25O7P2", "C5H9O7P2", "C55H89O7P2", "HO7P2"], strict=True)}
    graph = relative._prenyl_chain(0)
    fixed["starter"]["graph"] = graph
    relative._multiplier(row, fixed, 8)
    with pytest.raises(ValueError, match="multiplier"):
        relative._multiplier(row, fixed, 7)
    fixed["starter"]["graph"] = graph.replace("=C/", "=C\\", 1)
    with pytest.raises(ValueError, match="di-trans"):
        relative._multiplier(row, fixed, 8)


def test_prenyl_diphosphate_geometry_survives_the_offset():
    molecule = Chem.MolFromSmiles(relative._prenyl_chain(8))
    assert CalcMolFormula(molecule) == "C55H89O7P2-3"
    stereo = [b.GetStereo() for b in molecule.GetBonds() if b.GetStereo()]
    assert stereo == [Chem.BondStereo.STEREOE]*2 + [Chem.BondStereo.STEREOZ]*8
