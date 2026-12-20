"""Identity and whole-column controls for the R9 non-strict chemical ledger."""
from fractions import Fraction

from rdkit import Chem

from src.agd_formula_join import signature
from src.agd_reconcile_inorganic import _inspect, _kind, _original


def _evidence(g, f, z):
    mol = Chem.MolFromSmiles(g)
    record = dict(smiles_string=g, charge=str(z), generalized_empirical_formula=f,
                  inchi_string=Chem.MolToInchi(mol), inchi_key_string=Chem.MolToInchiKey(mol))
    return {"id": record}, {"id": [(g, f, str(z), "123", "CHECKED")]}


def test_atomic_charge_and_covalent_open_shell_are_distinct():
    for g, f, z, kind in (("[Fe+3]", "Fe", 3, "monatomic_ion"), ("[OH]", "HO", 0, "monoradical"),
                          ("[N]=O", "NO", 0, "monoradical")):
        data = _evidence(g, f, z)
        status, detail = _inspect(g, (g, f, z), {"id"}, [], *data)
        assert status == "verified_" + kind
        assert detail["strict_blocker"] == "isotope_map_or_radical"
    assert _kind(Chem.MolFromSmiles("Cl[C]Cl")) == "not_single_radical"
    assert _kind(Chem.MolFromSmiles("[Se]")) == "neutral_atomic_state"
    assert _kind(Chem.MolFromSmiles("[O-][Mg][O-]")) == "coordination_or_nonstandard_valence"
    assert _kind(Chem.MolFromSmiles("[O:1]")) == "atom_map_present"
    assert _kind(Chem.MolFromSmiles("[18O]")) == "isotope_identity_required"


def test_concordant_graph_cannot_rescue_a_wrong_full_key_or_unchecked_record():
    g, f, z = "[O][O-]", "O2", -1
    records, fresh = _evidence(g, f, z)
    args = (g, (g, f, z), {"id"}, [])
    records["id"]["inchi_key_string"] = "mismatch"
    assert _inspect(*args, records, fresh)[0] == "full_identifier_conflict"
    records, fresh = _evidence(g, f, z)
    fresh["id"][0] = (g, f, z, "123", "SUBMITTED")
    assert _inspect(*args, records, fresh)[0] == "requires_one_checked_registry"
    fresh["id"][0] = ("O=O", f, z, "123", "CHECKED")
    assert _inspect(*args, records, fresh)[0] == "registry_conflict"
    assert _inspect(g, (g, f, 0), {"id"}, [], records, fresh)[0] == "original_drawing_conflict"


def test_chemical_column_needs_full_compartment_replay_and_original_receipt():
    facts = {"X": ("[Mn+2]", "Mn", 2), "Y": ("[Na+]", "Na", 1)}
    terms = [["X", "in", "-1"], ["Y", "in", "-1"], ["X", "out", "1"], ["Y", "out", "1"]]
    record = dict(source="Rhea", id="demo", issue="", status="Approved", terms=terms)
    key = signature([(facts[m][0], site, Fraction(q)) for m, site, q in terms])

    def review(item):
        return _original(item, key, lambda source, m: facts.get(m))

    assert review(record) == "exact_column"
    assert review(dict(record, projection=True)) == "unverified_source"
    assert review(dict(record, status="Preliminary")) == "unverified_source"
    wrong = [terms[0], ["Y", "out", "-1"], terms[2], ["Y", "in", "1"]]
    assert review(dict(record, terms=wrong)) == "different_column"
    assert review(dict(record, terms=terms[:-1])) == "unbalanced_source"
    assert review(dict(record, terms=terms[:-1] + [["Z", "out", "1"]])) == "unverified_source_participant"
