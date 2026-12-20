"""Regression checks for original acids, ion forms and local proton accounting."""
from fractions import Fraction

import pytest
from rdkit import Chem

from src.agd_acid_originals import _align, _crosscheck, _primary, _projection
from src.agd_ionic_phosphate import _phosphate


def _example():
    # Synthetic hydrolysis of a mixed dialkyl phosphate.
    compounds = {
        "a": ("mixed phosphate", "C3H9O4P", 0, "CCOP(=O)(O)OC"),
        "w": ("water", "H2O", 0, "O"),
        "b": ("methyl phosphate", "CH5O4P", 0, "COP(=O)(O)O"),
        "e": ("ethanol", "C2H6O", 0, "CCO"),
        "h": ("proton", "H", 1, "[H+]"),
    }
    slots = [(m, 0, Fraction(v)) for m, v in zip("awbe", (-1, -1, 1, 1), strict=True)]
    ions = {"a": _phosphate(compounds["a"][1:])}
    return slots, compounds, ions


def _external(spec):
    _, formula, charge, graph = spec
    mol = Chem.MolFromSmiles(graph)
    return dict(smiles=graph, formula=formula, charge=charge, preferred="chebi:42",
                inchikey=Chem.MolToInchiKey(mol), inchi=Chem.MolToInchi(mol))


def test_hydrolysis_proton_is_added_to_the_reactant_site_only():
    slots, specs, ions = _example()
    state, result = _projection(slots, specs, ions, "h")
    assert state == "projected"
    assert result["protons"]["original"] == {"0": "0"}
    assert result["protons"]["final"] == {"0": "-1"}
    assert ["h", 0, "-1"] in result["calculated_terms"]
    assert [ions["a"]["id"], 0, "-1"] in result["calculated_terms"]
    assert specs["a"][2] == 0 and ions["a"]["charge"] == -1
    separated = [(m, int(m == "e"), q) for m, k, q in slots]
    assert _projection(separated, specs, ions, "h")[0] == "transport_coupling_changed"


def test_source_requires_each_fixed_structure_and_correct_coefficients():
    slots, specs, ions = _example()
    src = dict(source="MNX", issue="", refs={}, id="R", balance_flag="B", transport=False,
               equation="xa + xw = xb + xe", preferred="example",
               terms=[["x" + m, "site", str(q)] for m, k, q in slots])
    compounds = {"x" + m: _external(specs[m]) for m, k, q in slots}
    assert _crosscheck(src, compounds, slots, specs, ions)[0] == "exact_column"
    # Same composition, different connectivity: ethanol is not dimethyl ether.
    compounds["xe"] = _external(("ether", "C2H6O", 0, "COC"))
    assert _crosscheck(src, compounds, slots, specs, ions)[0] == "no_unique_slot_alignment"
    compounds["xe"] = _external(specs["e"])
    scaled = [(m, k, 2*q) for m, k, q in slots]
    assert _crosscheck(src, compounds, scaled, specs, ions)[0] == "changed_source_slots"
    src["terms"][0][2] = "-2"
    assert _crosscheck(src, compounds, slots, specs, ions)[0] == "unbalanced_publication"


def test_an_invalid_reverse_edit_or_false_ion_key_is_fatal():
    for field in ("reverse", "inchikeys"):
        slots, specs, ions = _example()
        ions["a"][field].clear()
        with pytest.raises(ValueError, match="Invalid reversible"):
            _projection(slots, specs, ions, "h")


def test_published_acid_does_not_prove_publication_of_its_ion():
    _, specs, ions = _example()
    term = dict(source_id="M", preferred="chebi:42", formula="C3H9O4P", charge=0)
    refs = {"metanetx.chemical": ["M"], "chebi": ["CHEBI:42"]}
    for state in ("acid", "ion"):
        ion = ions["a"]
        spec = specs["a"] if state == "acid" else ("ion", ion["formula"], ion["charge"], ion["intermediate"])
        source = _external(spec)
        entry = dict(smiles_string=source["smiles"], inchi_key_string=source["inchikey"],
                     inchi_string=source["inchi"], charge=str(source["charge"]),
                     generalized_empirical_formula=source["formula"])
        ontology = {"CHEBI:42": entry}
        status, proof = _primary(term, ion, refs, ontology)
        assert status == "verified" and proof[0]["form"] == state
        entry["charge"] = "-2"
        assert not _primary(term, ion, refs, ontology)[1]
    assert _primary(term, ions["a"], {}, ontology)[0] == "unlinked_source_chemical"


def test_relative_compartments_and_missing_protons_cannot_disappear():
    slots, specs, _ = _example()
    compounds = {m: (g, f, z) for m, (_, f, z, g) in specs.items()}
    assert not _align(slots, slots + [("h", 0, Fraction(1))], compounds)
    assert not _align(slots, [(m, int(m == "b"), q) for m, k, q in slots], compounds)
